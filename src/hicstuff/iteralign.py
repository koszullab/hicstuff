#!/usr/bin/env python3
"""Iterative alignment

Aligns iteratively reads from a 3C fastq file: reads
are trimmed with a range-sweeping number of basepairs
and each read set generated this way is mapped onto
the reference genome. This may result in a small
increase of properly mapped reads.

@author: Remi Montagne & cmdoret
"""

import contextlib
import os
import re
import shutil as st
import subprocess as sp
import sys
from os.path import join

import pysam as ps

import hicstuff.bwamem as hbm
import hicstuff.io as hio
from hicstuff.log import logger


def iterative_align(
    fq_in,
    tmp_dir,
    ref,
    n_cpu,
    bam_out,
    aligner="bowtie2",
    min_len=40,
    min_qual=30,
    read_len=None,
    backend=None,
):
    """Iterative alignment

    Aligns reads iteratively reads of fq_in with bowtie2, minimap2 or bwa. Reads are
    truncated to the 40 first nucleotides and unmapped reads are extended by 20
    nucleotides and realigned on each iteration.

    The first round is at 40 nucleotides rather than 20, which no aligner can
    align: bowtie2 --very-sensitive-local needs a score of 20 + 8 ln(20) = 44
    (--score-min G,20,8), and a 20 bp read scores 40 at most (--ma 2); bwa mem
    outputs alignments that score 30 (-T 30), and a 20 bp read scores 20 at
    most (-A 1); minimap2's sr preset seeds with 21-mers (-k 21), which a
    20 bp read does not hold.

    Parameters
    ----------

    fq_in : str
        Path to input fastq file to align iteratively.
    tmp_dir : str
        Path where temporary files should be written.
    ref : str
        Path to the reference genome if Minimap2 is used for alignment.
        Path to the index genome if Bowtie2/bwa is used for alignment.
    n_cpu : int
        The number of CPUs to use for the iterative alignment.
    bam_out : str
        Path where the final alignment should be written in BAM format.
    aligner : str
        Choose between minimap2, bwa or bowtie2 for the alignment.
    min_len : int
        The initial length of the fragments to align: 40 by default. Reads no
        longer than it are aligned at their length, then at full length.
    min_qual : int
        Minimum mapping quality required to keep Hi-C pairs.
    read_len : int
        Read length in the fasta file. If set to None, the length of the first read
        is used. Set this value to the longest read length in the file if you have
        different read lengths.
    backend : str
        How bwa runs: "binary" (the bwa program), "python" (in-process with
        pybwa) or "auto", for which see hicstuff.bwamem.resolve_backend. None
        reads the environment variable HICSTUFF_ALIGNER_BACKEND. In-process,
        the rounds run in memory, without temporary files.

    Examples
    --------

    iterative_align(fq_in='example_for.fastq', ref='example_bt2_index', bam_out='example_for.bam', aligner="bowtie2")
    iterative_align(fq_in='example_for.fastq', ref='example_genome.fa', bam_out='example_for.bam', aligner="minimap2")
    """
    # The aligner program that maps the truncated reads: an unknown aligner
    # is refused when mapping.
    program = _aligner_program(aligner)
    if program == "bwa" and hbm.resolve_backend(backend) == "python":
        index = hio.check_fasta_index(ref, mode="bwa")
        if index is None:
            logger.error(f"Reference index is missing, please build the {aligner} index first.")
            sys.exit(1)
        with hbm.loaded_index(index, tmp_dir) as loaded:
            hbm.iterative_align(
                fq_in,
                loaded,
                bam_out,
                threads=int(n_cpu),
                min_len=min_len,
                min_qual=min_qual,
                read_len=read_len,
            )
        return 0
    if program is not None:
        hio.require_tools([program], "for iterative alignment")

    # set with the name of the unaligned reads :
    remaining_reads = set()
    total_reads = 0
    # Store path of SAM containing aligned reads at each iteration.
    iter_out = []

    # If there is already a file with the same name as the output file,
    # remove it. Otherwise, ignore.
    with contextlib.suppress(FileNotFoundError):
        try:
            os.remove(bam_out)
        except IsADirectoryError:
            logger.error("You need to give the BAM output file, not a folder.")
            raise

    # Bowtie only accepts uncompressed fastq: uncompress it into a temp file
    if program == "bowtie2" and hio.is_compressed(fq_in):
        uncomp_path = join(tmp_dir, os.path.basename(fq_in) + ".tmp")
        with hio.read_compressed(fq_in) as inf, open(uncomp_path, "w") as uncomp:
            st.copyfileobj(inf, uncomp)
    else:
        uncomp_path = fq_in

    # throw error if index does not exist
    index = hio.check_fasta_index(ref, mode=program)
    if index is None:
        logger.error(f"Reference index is missing, please build the {aligner} index first.")
        sys.exit(1)
    # Counting reads
    with hio.read_compressed(uncomp_path) as inf:
        for _ in inf:
            total_reads += 1
    total_reads /= 4

    # Use first read to guess read length if not provided.
    if read_len is None:
        with hio.read_compressed(uncomp_path) as inf:
            # Skip first line (read header)
            inf.readline()
            # Stripping newline from sequence line.
            read_len = len(inf.readline().rstrip())

    # initial length of the fragments to align
    # In case reads are shorter than provided min_len
    if read_len > min_len:
        n = min_len
    else:
        logger.warning("min_len is longer than the reads. Iterative mapping will have no effect.")
        n = read_len
    logger.info(f"{int(total_reads)} reads to parse")

    first_round = True
    # iterative alignment per se
    while n <= read_len:
        logger.info(
            "Truncating unaligned reads to {size}bp and mapping{again}.".format(
                size=int(n), again="" if first_round else " again"
            )
        )
        iter_out += [join(tmp_dir, f"trunc_{n!s}.bam")]
        # Generate a temporary input fastq file with the n first nucleotids
        # of the reads.
        truncated_reads = _truncate_reads(tmp_dir, uncomp_path, remaining_reads, n, first_round)

        # Align the truncated reads on reference genome
        temp_alignment = join(tmp_dir, "temp_alignment.bam")
        map_args = {
            "fa": ref,
            "cpus": n_cpu,
            "fq": truncated_reads,
            "idx": index,
            "bam": temp_alignment,
        }
        if program == "minimap2":
            cmd = "minimap2 -x sr -a -t {cpus} {fa} {fq}".format(**map_args)
        elif program == "bwa":
            cmd = "bwa mem -t {cpus} -v 1 {idx} {fq}".format(**map_args)
        elif program == "bowtie2":
            cmd = ("bowtie2 -x {idx} -p {cpus} --quiet --very-sensitive-local -U {fq}").format(
                **map_args
            )
        else:
            raise ValueError("Unknown aligner. Select bowtie2, minimap2 or bwa.")

        map_process = sp.Popen(cmd, shell=True, stdout=sp.PIPE)
        hio.samtools_pipe(
            ["sort", "-n", "-@", n_cpu, "-O", "BAM", "-o", temp_alignment],
            stdin=map_process.stdout,
        )
        map_process.wait()

        # filter the reads: the reads whose truncated end was aligned are written
        # to the output file.
        # The reads whose truncated end was not aligned are kept for the next round.
        remaining_reads = _filter_bamfile(temp_alignment, iter_out[-1], min_qual)

        n += 20
        first_round = False

    # one last round without trimming
    logger.info(f"Trying to map unaligned reads at full length ({int(read_len)}bp).")

    truncated_reads = _truncate_reads(
        tmp_dir,
        infile=uncomp_path,
        unaligned_set=remaining_reads,
        trunc_len=n,
        first_round=first_round,
    )
    # The same aligner as the truncated rounds, whatever name it was given by
    if program == "minimap2":
        cmd = f"minimap2 -x sr -a -t {n_cpu} {ref} {truncated_reads}"
    elif program == "bwa":
        cmd = f"bwa mem -v 1 -t {n_cpu} {index} {truncated_reads}"
    else:
        cmd = f"bowtie2 -x {index} -p {n_cpu} --quiet --very-sensitive {truncated_reads}"
    map_process = sp.Popen(cmd, shell=True, stdout=sp.PIPE)
    # Keep reads sorted by name
    hio.samtools_pipe(
        ["sort", "-n", "-@", n_cpu, "-O", "BAM", "-o", temp_alignment],
        stdin=map_process.stdout,
    )
    map_process.wait()
    iter_out += [join(tmp_dir, f"trunc_{n!s}.bam")]
    remaining_reads = _filter_bamfile(temp_alignment, iter_out[-1], min_qual)

    # Report unaligned reads as well
    iter_out += [join(tmp_dir, "unaligned.bam")]
    temp_bam = ps.AlignmentFile(temp_alignment, "rb", check_sq=False)
    unmapped = ps.AlignmentFile(iter_out[-1], "wb", template=temp_bam)
    for r in temp_bam:
        # Only write primary records (keeping 1 alignment/read)
        if r.query_name in remaining_reads and _is_primary(r):
            unmapped.write(r)
    unmapped.close()
    temp_bam.close()

    # Merge all aligned reads and unmapped reads into a single bam
    ps.merge("-n", "-O", "BAM", "-@", str(n_cpu), bam_out, *iter_out)
    logger.info(
        f"{int(total_reads - len(remaining_reads))} reads aligned / {int(total_reads)} total reads."
    )

    return 0


#: Aligner programs, and the aligner names iterative_align runs them for.
_ALIGNER_PROGRAMS = {
    "minimap2": r"^(minimap[2]?|mm[2]?)$",
    "bwa": r"^(bwa)$",
    "bowtie2": r"^(bowtie[2]?|bt[2]?)$",
}


def _aligner_program(aligner):
    """The program that iterative_align maps reads with for ``aligner``, or
    None if it is not an aligner name."""
    for program, pattern in _ALIGNER_PROGRAMS.items():
        if re.match(pattern, aligner, flags=re.IGNORECASE):
            return program
    return None


def _truncate_reads(tmp_dir, infile, unaligned_set, trunc_len, first_round):
    """Trim read ends

    Writes the n first nucleotids of each sequence in infile to an auxiliary.
    file in the temporary folder.

    Parameters
    ----------

    tmp_dir : str
        Path to the temporary folder.
    infile : str
        Path to the fastq file to truncate.
    unaligned_set : set
        Contains the names of all reads that did not map unambiguously in
        previous rounds, as the aligner wrote them. bwa mem drops a ``/1``
        or ``/2`` suffix from the names it writes, so a read of infile is
        also looked up by its name without that suffix.
    trunc_len : int
        The number of basepairs to keep in each truncated sequence.
    first_round : bool
        If this is the first round, truncate all reads without checking mapping.

    Returns
    -------

    str :
        Path to the output fastq file containing truncated reads.
    """

    outfile = f"{tmp_dir}/truncated.fastq"
    with ps.FastxFile(infile, "r") as inf, open(outfile, "w") as outf:
        for entry in inf:
            # If the read did not align in previous round or this is the first round
            if (
                first_round
                or entry.name in unaligned_set
                or hio.strip_mate_suffix(entry.name) in unaligned_set
            ):
                entry.sequence = entry.sequence[:trunc_len]
                entry.quality = entry.quality[:trunc_len]
                outf.write(str(entry) + "\n")
    return outfile


def _is_primary(read):
    """Whether a BAM record is its read's primary record: the SAM format gives
    each read exactly one record that is neither secondary (0x100) nor
    supplementary (0x800)."""
    return not (read.is_secondary or read.is_supplementary)


def _filter_bamfile(temp_alignment, filtered_out, min_qual=30):
    """Filter alignment BAM files

    Reads all the reads in the input BAM alignment file.
    Write reads to the output file if they are aligned with a good
    quality, otherwise add their name in a set to stage them for the next round
    of alignment.

    A read is classified by its primary record alone, which is the only one
    written. Its secondary and supplementary records, such as those bwa mem
    and minimap2 report for the two sides of a ligation junction, are skipped:
    staging a read for the next round because of them would write it again in
    every remaining round, although its primary record was kept.

    Parameters
    ----------
    temp_alignment : str
        Path to the input temporary alignment.
    outfile : str
        Path to the output filtered temporary alignment.
    min_qual : int
        Minimum mapping quality required to keep a Hi-C pair.

    Returns
    -------
    set:
        Contains the names of the reads that did not align.
    """
    # Check the quality and status of each aligned fragment.
    # Write the ones with good quality in the final output file.
    # Keep those that do not map unambiguously for the next round.

    unaligned = set()
    temp_bam = ps.AlignmentFile(temp_alignment, "rb", check_sq=False)
    outf = ps.AlignmentFile(filtered_out, "wb", template=temp_bam)
    for r in temp_bam:
        # Each read has one primary record, which alone decides its fate.
        if not _is_primary(r):
            continue
        if r.flag in [0, 16] and r.mapping_quality >= min_qual:
            outf.write(r)
        else:
            unaligned.add(r.query_name)

    logger.info(f"{len(unaligned)} reads left to map.")
    temp_bam.close()
    outf.close()

    return unaligned
