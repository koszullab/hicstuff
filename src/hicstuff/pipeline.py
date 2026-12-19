"""
Handle generation of graal-compatible contact maps from fastq files.
cmdoret, 20190322
"""

import contextlib
import csv
import glob
import gzip
import io
import itertools
import json
import logging
import multiprocessing
import os
import re
import shlex
import shutil as st
import subprocess as sp
import sys
import time
import zlib
from datetime import datetime
from os.path import basename, join
from shutil import which

import click
import cooler
import matplotlib
import metacooler
import numpy as np
import pandas as pd
import pysam as ps
from Bio import SeqIO
from dateutil.relativedelta import relativedelta

import hicstuff.bwamem as hbm
import hicstuff.cutsite as hcc
import hicstuff.digest as hcd
import hicstuff.distance_law as hcdl
import hicstuff.enzyme as hce
import hicstuff.filter as hcf
import hicstuff.io as hio
import hicstuff.iteralign as hci
import hicstuff.log as hcl
import hicstuff.mnase as hmn
import hicstuff.nucleosomes as hnu
import hicstuff.report as hrep
import hicstuff.stats as hcs
from hicstuff import __version__
from hicstuff.log import logger


def align_reads(
    reads,
    genome,
    out_bam,
    tmp_dir=None,
    threads=1,
    aligner="bowtie2",
    iterative=False,
    min_qual=30,
    read_len=None,
    backend=None,
):
    """
    Select and call correct alignment method and generate logs accordingly.
    Alignments are filtered so that there at most one alignment per read.
    Alignments are sorted by read name in the output file.

    Parameters
    ----------
    reads : str
        Path to the fastq file with Hi-C reads.
    genome : str or pybwa.BwaIndex
        Path to the genome bowtie2/bwa index prefix if using bowtie2 or bwa, or to the
        fasta if using minimap2. With bwa in-process, an index loaded by
        hicstuff.bwamem.load_index also works, so that it is loaded once for
        several files; a path is loaded, or indexed if it has no index.
    out_bam : str
        Path to the output BAM file containing mapped Hi-C reads.
    tmp_dir : str
        Path where temporary files are stored.
    threads : int
        Number of threads to run alignments in parallel.
    aligner : bool
        Use minimap2 or bwa instead of bowtie2.
    iterative : bool
        Wether to use the iterative mapping procedure (truncating reads and
        extending iteratively)
    min_qual : int
        Minimum mapping quality required to keep an alignment during iterative
        mapping.
    read_len : int
        Maximum read length to expect in the fastq file. Optionally used in iterative
        alignment mode. Estimated from the first read by default. Useful if input fastq
        is a composite of different read lengths.
    backend : str
        How bwa runs: "binary" (the bwa program), "python" (in-process with
        pybwa) or "auto", for which see hicstuff.bwamem.resolve_backend. None
        reads the environment variable HICSTUFF_ALIGNER_BACKEND.
    """
    if tmp_dir is None:
        tmp_dir = os.getcwd()
    if aligner == "bwa" and hbm.resolve_backend(backend) == "python":
        with hbm.loaded_index(genome, tmp_dir) as index:
            if iterative:
                hbm.iterative_align(
                    reads, index, out_bam, threads=threads, min_qual=min_qual, read_len=read_len
                )
            else:
                hbm.align(reads, index, out_bam, threads=threads)
        return
    tmp_bam = out_bam + ".tmp"

    if iterative:
        iter_tmp_dir = hio.generate_temp_dir(tmp_dir)
        hci.iterative_align(
            reads,
            tmp_dir=iter_tmp_dir,
            ref=genome,
            n_cpu=threads,
            bam_out=tmp_bam,
            min_qual=min_qual,
            aligner=aligner,
            read_len=read_len,
        )
        st.rmtree(iter_tmp_dir)
        # Remove supplementary alignments
        ps.view(
            *("-F", "2048", "-h", "-@", str(threads), "-O", "BAM", tmp_bam, "-o", out_bam),
            catch_stdout=False,
        )
    else:
        hio.require_tools(
            [aligner if aligner in ("minimap2", "bwa") else "bowtie2"], "to align reads"
        )
        if aligner == "minimap2":
            map_cmd = "minimap2 -2 -t {threads} -ax sr {fasta} {fastq} > {sam}"
        elif aligner == "bwa":
            map_cmd = "bwa mem -t {threads} -v 1 {index} {fastq} > {sam}"
        else:
            map_cmd = "bowtie2 --very-sensitive-local -p {threads} -x {index} -U {fastq} > {sam}"
        map_args = {
            "threads": threads,
            "sam": tmp_bam,
            "fastq": reads,
            "fasta": genome,
            "index": genome,
        }
        sp.call(map_cmd.format(**map_args), shell=True)
        # Remove supplementary alignments and sort reads by name
        hio.samtools_pipe(
            ["view", "-F", "2048", "-h", "-@", threads, tmp_bam],
            ["sort", "-n", "-@", threads, "-o", out_bam, "-"],
        )
    os.remove(tmp_bam)


#: Digit runs in a read name, which ``samtools sort -n`` compares by value.
_DIGIT_RUNS = re.compile(r"([0-9]+)")


def _natural_key(name):
    """Sort key ordering read names as ``samtools sort -n`` does.

    samtools compares names character by character, except that runs of
    digits found at the same place in both names are compared by value
    (``strnum_cmp`` in samtools' ``bam_sort.c``): ``r9 < r10``, although
    ``"r9" > "r10"`` as strings. Leading zeros do not count: ``r010`` and
    ``r10`` are equal under this key, as under samtools 1.17 and later.
    samtools 1.16 and earlier put ``r010`` before ``r10``; only names whose
    numbers are zero-padded to different widths are ordered differently.

    Parameters
    ----------
    name : str
        Read name.

    Returns
    -------
    tuple
        Text runs at even positions and the values of digit runs at odd ones.
        A text run followed by digits ends with ``"0"``: samtools compares a
        digit with a non-digit character as characters, and every digit
        compares alike against a non-digit.

    Examples
    --------
    >>> sorted(["r10", "r9", "r1"], key=_natural_key)
    ['r1', 'r9', 'r10']
    >>> _natural_key("r010") == _natural_key("r10")
    True
    """
    parts = _DIGIT_RUNS.split(name)
    key = []
    for i in range(1, len(parts), 2):
        key.append(parts[i - 1] + "0")
        key.append(int(parts[i]))
    key.append(parts[-1])
    return tuple(key)


def _name_order_key(bam):
    """Sort key of the read name order of a BAM file sorted by name:
    :func:`_natural_key`, or ``str`` for lexicographical order.

    ``samtools sort -n`` sorts names in natural order, ``samtools sort -N``
    (samtools 1.19 and later) in lexicographical order, which it records as
    ``SS:queryname:lexicographical`` in the ``@HD`` line.
    """
    first_line = str(bam.header).split("\n", 1)[0]
    if first_line.startswith("@HD") and "SS:queryname:lexicographical" in first_line.split("\t"):
        return str
    return _natural_key


#: The columns of an indexed pairs file.
_IDX_PAIRS_COLUMNS = [
    "readID",
    "chr1",
    "pos1",
    "chr2",
    "pos2",
    "strand1",
    "strand2",
    "frag1",
    "frag2",
]


class _NameOrderError(Exception):
    """A BAM file is not sorted in the read name order it is walked in."""


class _NameSortedBam:
    """Walk an open BAM file, found at ``path``, read by read.

    Keeps the current read, its name without ``/1`` or ``/2`` suffix, whether
    it passes ``min_qual``, and, once :meth:`order_key` has computed it, the
    ``name_key`` of that name followed by ``key_suffix``. ``total`` counts the
    reads read, and ``mapped`` those passing ``min_qual``.
    """

    def __init__(self, bam, path, name_key, min_qual):
        self.bam = bam
        self.path = path
        self.name_key = name_key
        self.key_suffix = ""
        self.min_qual = min_qual
        self.total = self.mapped = 0
        self.last_key = None
        self.advance()

    def advance(self):
        """Move to the next read; ``read`` and ``name`` are None at the end."""
        read = self.read = next(self.bam, None)
        self.key = None
        if read is None:
            self.name, self.passed = None, False
            return
        self.name = hio.strip_mate_suffix(read.query_name)
        self.passed = passed = read.mapping_quality >= self.min_qual
        self.total += 1
        self.mapped += passed

    def order_key(self):
        """Sort key of the current read name, which must not come before the
        last one computed in this file: :class:`_NameOrderError` otherwise."""
        if self.key is None:
            self.key = self.name_key(self.name + self.key_suffix)
            if self.last_key is not None and self.key < self.last_key:
                raise _NameOrderError(self.path)
            self.last_key = self.key
        return self.key


def _pairs_field(text):
    """A field of a pairs file as csv.writer writes it, with tabs between
    fields: in quotes, those inside doubled, if it holds a tab, a quote or a
    line break.

    Examples
    --------
    >>> _pairs_field("r1")
    'r1'
    >>> _pairs_field('r"1')
    '"r""1"'
    """
    if '"' in text or "\t" in text or "\r" in text or "\n" in text:
        return '"' + text.replace('"', '""') + '"'
    return text


#: Pairs written at a time.
_PAIRS_BATCH = 1 << 16


def _pairs_header(info_contigs, sorting="readID", columns=_IDX_PAIRS_COLUMNS[:7]):
    """The header of a pairs file of the contigs of an info_contigs file, as
    bam2pairs writes it, with its #sorted and #columns lines."""
    # Chromosome order will be identical in info_contigs and pair files
    chroms = pd.read_csv(info_contigs, sep="\t").apply(
        lambda x: f"#chromsize: {x.contig} {x.length}\n", axis=1
    )
    return [
        "## pairs format v1.0\n",
        f"#sorted: {sorting}\n",
        f"#columns: {' '.join(columns)}\n",
        *chroms.tolist(),
    ]


def _odd_pair_line(name, end1, end2, pos1, pos2):
    """The line of a pair with a mate placed on no contig, or at no position,
    as csv.writer writes it: such fields are empty. A pair that has both is
    compared by position, which raises TypeError for one without."""
    # Flipping to get upper triangle
    if (end1.reference_id == end2.reference_id and pos1 > pos2) or (
        end1.reference_id > end2.reference_id
    ):
        end1, end2, pos1, pos2 = end2, end1, pos2, pos1
    line = io.StringIO()
    csv.writer(line, delimiter="\t").writerow(
        [
            name,
            end1.reference_name,
            pos1,
            end2.reference_name,
            pos2,
            "-" if end1.is_reverse else "+",
            "-" if end2.is_reverse else "+",
        ]
    )
    return line.getvalue()


def _pair_line(name, end1, end2, refs1, refs2, five_prime):
    """The line of a pair of alignments in a pairs file, the mate first in
    the genome first, as csv.writer writes it: fields separated by tabs, and
    \r\n at the end.

    Parameters
    ----------
    name : str
        The name of the pair.
    end1, end2 : pysam.AlignedSegment
        The alignments of the mates.
    refs1, refs2 : list of str
        The contigs of the files of end1 and end2, by reference id, each as
        _pairs_field writes it.
    five_prime : bool
        Whether a mate is at its aligned 5' end, rather than at the leftmost
        base of its alignment.
    """
    rev1, rev2 = end1.is_reverse, end2.is_reverse
    # 1-based: the aligned 5' end of a reverse-strand mate is the last base
    # of its alignment, its leftmost base the first one
    if five_prime:
        pos1 = end1.reference_end if rev1 else end1.reference_start + 1
        pos2 = end2.reference_end if rev2 else end2.reference_start + 1
    else:
        pos1, pos2 = end1.reference_start + 1, end2.reference_start + 1
    ref1, ref2 = end1.reference_id, end2.reference_id
    if ref1 < 0 or ref2 < 0 or pos1 is None or pos2 is None:
        return _odd_pair_line(name, end1, end2, pos1, pos2)
    name = _pairs_field(name)
    # Flipping to get upper triangle
    if (ref1 == ref2 and pos1 > pos2) or ref1 > ref2:
        return (
            f"{name}\t{refs2[ref2]}\t{pos2}\t{refs1[ref1]}\t{pos1}\t"
            f"{'-' if rev2 else '+'}\t{'-' if rev1 else '+'}\r\n"
        )
    return (
        f"{name}\t{refs1[ref1]}\t{pos1}\t{refs2[ref2]}\t{pos2}\t"
        f"{'-' if rev1 else '+'}\t{'-' if rev2 else '+'}\r\n"
    )


def _write_pairs(
    bam1, bam2, out_pairs, info_contigs, name_key, min_qual, five_prime=False, threads=1
):
    """Write the pairs of two BAM files sorted by read name in the order of
    ``name_key`` (see :func:`bam2pairs`), walking both files together.

    Mates are matched by name without ``/1`` or ``/2`` suffix. When the names
    differ, the read whose name comes first in the order of ``name_key`` has
    no mate left in the other file and is skipped. Both files compare a name
    alike: without suffix, or with ``/1`` if both files have suffixes, so that
    names are compared as they were sorted (``r1.5/1`` comes before ``r1/1``).
    Each name compared is checked to come no earlier than the previous one
    compared in the same file: had a read been skipped while its mate was
    still ahead, the mate would break that order when reached, so
    :class:`_NameOrderError` is raised rather than the pair lost. Files whose
    mates come in the same order, read by read, such as those of bwa mem
    -5SPM, are walked without comparing names but for equality. The files are
    decompressed on threads threads each.

    Returns
    -------
    dict
        Numbers of reads ("total"), of reads with MAPQ >= min_qual ("mapped")
        and of reads without a mate in the other file ("unmatched").
    """
    header = _pairs_header(info_contigs)
    unmatched = 0
    with (
        ps.AlignmentFile(bam1, "rb", threads=threads) as file1,
        ps.AlignmentFile(bam2, "rb", threads=threads) as file2,
    ):
        forward = _NameSortedBam(file1, bam1, name_key, min_qual)
        reverse = _NameSortedBam(file2, bam2, name_key, min_qual)
        # Compare names as both files sorted them: with a /1 suffix if both
        # files have suffixes, since r1.5/1 comes before r1/1 but r1 before r1.5.
        if all(
            bam.read is not None and bam.read.query_name != bam.name for bam in (forward, reverse)
        ):
            forward.key_suffix = reverse.key_suffix = "/1"
        # Each file's contigs, as its reads name them, and none for a read
        # placed on none, at index -1
        refs1, refs2 = ([*map(_pairs_field, f.references), ""] for f in (file1, file2))
        with open(out_pairs, "w") as pairs:
            pairs.writelines(header)
            lines = []
            # Iterate on both BAM simultaneously, skipping reads whose mate is
            # missing from the other file, until both files are exhausted.
            while forward.read is not None or reverse.read is not None:
                if forward.name == reverse.name:
                    # Keep only pairs where both reads have good quality
                    if forward.passed and reverse.passed:
                        lines.append(
                            _pair_line(
                                forward.name, forward.read, reverse.read, refs1, refs2, five_prime
                            )
                        )
                        if len(lines) >= _PAIRS_BATCH:
                            pairs.writelines(lines)
                            lines = []
                    forward.advance()
                    reverse.advance()
                    continue
                key1 = None if forward.read is None else forward.order_key()
                key2 = None if reverse.read is None else reverse.order_key()
                if key1 is not None and key1 == key2:
                    # Different names equal in that order (numbers zero-padded
                    # differently, r010 and r10) come in no set order: match
                    # every read with that key by name.
                    tied = []
                    for bam in (forward, reverse):
                        reads = {}
                        while bam.read is not None and bam.order_key() == key1:
                            reads.setdefault(bam.name, []).append((bam.read, bam.passed))
                            bam.advance()
                        tied.append(reads)
                    for name, ends1 in tied[0].items():
                        ends2 = tied[1].pop(name, [])
                        unmatched += abs(len(ends1) - len(ends2))
                        for (end1, passed1), (end2, passed2) in zip(ends1, ends2):
                            if passed1 and passed2:
                                lines.append(_pair_line(name, end1, end2, refs1, refs2, five_prime))
                    unmatched += sum(len(ends) for ends in tied[1].values())
                    continue
                # Skip the read that comes first: its mate, if any, would have
                # come before the other read.
                unmatched += 1
                if key2 is None or (key1 is not None and key1 < key2):
                    forward.advance()
                else:
                    reverse.advance()
            pairs.writelines(lines)
    return {
        "total": forward.total + reverse.total,
        "mapped": forward.mapped + reverse.mapped,
        "unmatched": unmatched,
    }


def bam2pairs(
    bam1, bam2, out_pairs, info_contigs, min_qual=30, tmp_dir=None, threads=1, five_prime=False
):
    """
    Make a .pairs file from two Hi-C bam files sorted by read names.
    The Hi-C mates are matched by read identifier, without /1 or /2 suffix,
    walking both files in the order they are sorted in: ``samtools sort -n``
    (natural) order, or ``samtools sort -N`` (lexicographical) order if both
    headers say so. Reads whose mate is missing from the other file are
    skipped. Files that turn out not to be in that order are walked in the
    other one, as other tools (Picard, sambamba sort -n) sort names in
    lexicographical order without saying so. Files in neither order are
    sorted again with ``samtools sort -n`` in a temporary directory, so that
    no pair is lost.
    Pairs where at least one reads maps with MAPQ below min_qual threshold are
    discarded. Pairs are sorted by readID and stored in upper triangle (first
    pair higher).

    Parameters
    ----------
    bam1 : str
        Path to the name-sorted BAM file with aligned Hi-C forward reads.
    bam2 : str
        Path to the name-sorted BAM file with aligned Hi-C reverse reads.
    out_pairs : str
        Path to the output space-separated .pairs file with columns
        readID, chr1 pos1 chr2 pos2 strand1 strand2
    info_contigs : str
        Path to the info contigs file, to get info on chromosome sizes and order.
    min_qual : int
        Minimum mapping quality required to keep a Hi-C pair.
    tmp_dir : str
        Directory in which to sort BAM files that are in neither read name
        order. Defaults to the directory of out_pairs.
    threads : int
        Number of threads to decompress each file with, and to sort them with.
    five_prime : bool
        Whether each mate's position is its aligned 5' end, the first base of
        the read that aligns, at the end of the sequenced molecule, as
        pairtools records it. Otherwise it is the leftmost base of the
        alignment: the 5' end of a forward-strand mate, but the 3' end of a
        reverse-strand one.
    """
    with ps.AlignmentFile(bam1, "rb") as forward, ps.AlignmentFile(bam2, "rb") as reverse:
        orders = {_name_order_key(forward), _name_order_key(reverse)}
    # Mates are matched by walking both files in the order they are sorted in
    declared = orders.pop() if len(orders) == 1 else _natural_key
    order_names = {_natural_key: "samtools sort -n", str: "samtools sort -N"}
    for name_key in (declared, str if declared is _natural_key else _natural_key):
        try:
            counts = _write_pairs(
                bam1, bam2, out_pairs, info_contigs, name_key, min_qual, five_prime, threads
            )
            break
        except _NameOrderError as err:
            # Pairs may have been missed: start again
            os.remove(out_pairs)
            unsorted = str(err)
            logger.info(
                "%s is not sorted by read name as %s sorts it.", unsorted, order_names[name_key]
            )
    else:
        sort_dir = hio.generate_temp_dir(tmp_dir or os.path.dirname(os.path.abspath(out_pairs)))
        logger.warning(
            "%s is in the read name order of neither samtools sort -n nor samtools sort -N: "
            "sorting both BAM files with samtools sort -n in %s.",
            unsorted,
            sort_dir,
        )
        sorted_bams = [join(sort_dir, "for.bam"), join(sort_dir, "rev.bam")]
        try:
            for bam, sorted_bam in zip((bam1, bam2), sorted_bams):
                ps.sort("-n", "-@", str(threads), "-o", sorted_bam, bam)
            counts = _write_pairs(
                *sorted_bams, out_pairs, info_contigs, _natural_key, min_qual, five_prime, threads
            )
        except _NameOrderError as still_unsorted:
            os.remove(out_pairs)
            bam = bam1 if str(still_unsorted) == sorted_bams[0] else bam2
            raise ValueError(
                f"Cannot match the mates of {bam1} and {bam2}: the read names of "
                f"{bam}, sorted with samtools sort -n (samtools "
                f"{ps.__samtools_version__}), are still not in the order expected."
            ) from None
        finally:
            st.rmtree(sort_dir)
    if counts["unmatched"] > 0:
        logger.warning("%d reads were only present in one BAM file.", counts["unmatched"])
    _log_mapped(counts, min_qual)


def _log_mapped(counts, min_qual):
    """Log the reads (single ends) of MAPQ min_qual or more ("mapped") among
    the reads ("total"), as hicstuff stats reads it."""
    logger.info(
        f"{100 * round(counts['mapped'] / counts['total'], 2):.2f}% reads (single ends) mapped with Q >= {min_qual} ({counts['mapped']}/{counts['total']})"
    )


def _five_spm_pairs(
    alignments,
    headers,
    out_pairs_idx,
    info_contigs,
    restriction_table,
    min_size=0,
    min_qual=30,
    bams=None,
    out_pairs=None,
    threads=1,
):
    """Write the indexed pairs of read pairs aligned with bwa mem -5SPM, each
    mate at its aligned 5' end, as they are aligned: the pairs that bam2pairs
    and attribute_fragments write from the BAM files of the alignments, in
    another order, which sort_pairs sorts into the same file. Pairs with a
    mate of MAPQ below min_qual, or on a contig shorter than min_size, are
    left out.

    Parameters
    ----------
    alignments : iterator of tuple
        The primary alignments of the mates of each pair, the first mate's
        first (pysam.AlignedSegment), from hicstuff.bwamem.paired_alignments.
    headers : tuple of pysam.AlignmentHeader
        The SAM headers of the alignments of each mate.
    out_pairs_idx : str
        The indexed pairs file to write, unsorted.
    info_contigs : str
        The info contigs file of the genome, for the header.
    restriction_table : dict
        The restriction table of each contig of the genome, in its order (see
        hicstuff.digest.attribute_fragments).
    min_size : int
        Contigs shorter than min_size have no fragment.
    min_qual : int
        The mapping quality of each mate of a pair kept.
    bams : tuple of str or None
        The BAM files to write the alignments of each mate to, in their
        order, as hicstuff.bwamem.align_pairs writes them. None writes none.
    out_pairs : str or None
        The pairs file to write the pairs to, without fragments, as bam2pairs
        writes them (those on contigs shorter than min_size too), in the order
        of the alignments. None writes none.
    threads : int
        Threads compressing each BAM file.

    Returns
    -------
    dict
        Numbers of reads ("total"), of reads with MAPQ >= min_qual ("mapped"),
        and of pairs with a mate on a contig shorter than min_size ("short"),
        and the set of those contigs ("too_short").
    """
    fragments = hcd._Fragments(restriction_table, min_size)
    shift_frags = {
        chrom: int(first) for chrom, first in zip(fragments.names, fragments.firsts.tolist())
    }
    refs = list(headers[0].references)
    # The contigs as a pairs file names them, and none for a mate placed on
    # none, at index -1; whether that name needs no quotes; and the code of
    # each contig in the fragments
    fields = [*map(_pairs_field, refs), ""]
    plain = [field == ref for field, ref in zip(fields, refs)] + [False]
    codes = np.array([*fragments.codes(refs), fragments.UNKNOWN], dtype=np.int64)
    # In the order of the alignments, sorted by nothing
    header = _pairs_header(info_contigs, "none")
    n_pairs = mapped = n_short = 0
    # The pairs kept, of 7 columns, and the reference id and position of each
    # mate, attributed to their fragments _PAIRS_BATCH at a time
    lines, tids1, positions1, tids2, positions2 = [], [], [], [], []
    with contextlib.ExitStack() as stack:
        idx_pairs = stack.enter_context(open(out_pairs_idx, "w"))
        idx_pairs.writelines(
            hcd._idx_header([line.rstrip() for line in header], fragments.too_short)
        )
        pairs = None
        if out_pairs is not None:
            pairs = stack.enter_context(open(out_pairs, "w"))
            pairs.writelines(header)
        outs = ()
        if bams is not None:
            outs = [
                stack.enter_context(ps.AlignmentFile(bam, "wb", header=sam_header, threads=threads))
                for bam, sam_header in zip(bams, headers)
            ]

        def attribute():
            nonlocal n_short
            if pairs is not None:
                pairs.writelines(f"{line}\r\n" for line in lines)
            batch_tids1, batch_tids2 = np.array(tids1), np.array(tids2)
            codes1, codes2 = codes[batch_tids1], codes[batch_tids2]
            batch_positions1, batch_positions2 = np.array(positions1), np.array(positions2)
            batch = lines
            kept = (codes1 != fragments.SHORT) & (codes2 != fragments.SHORT)
            if not kept.all():
                index = np.flatnonzero(kept)
                n_short += len(batch) - len(index)
                batch = [batch[i] for i in index]
                batch_tids1, batch_tids2 = batch_tids1[index], batch_tids2[index]
                codes1, codes2 = codes1[index], codes2[index]
                batch_positions1, batch_positions2 = (
                    batch_positions1[index],
                    batch_positions2[index],
                )
            frags1 = fragments.frags(codes1, batch_positions1, lambda i: refs[batch_tids1[i]])
            frags2 = fragments.frags(codes2, batch_positions2, lambda i: refs[batch_tids2[i]])
            idx_pairs.writelines(
                f"{line}\t{frag1}\t{frag2}\r\n"
                for line, frag1, frag2 in zip(batch, frags1.tolist(), frags2.tolist())
            )
            for batch_list in (lines, tids1, positions1, tids2, positions2):
                batch_list.clear()

        for end1, end2 in alignments:
            if outs:
                outs[0].write(end1)
                outs[1].write(end2)
            n_pairs += 1
            passed1 = end1.mapping_quality >= min_qual
            passed2 = end2.mapping_quality >= min_qual
            mapped += passed1 + passed2
            if not (passed1 and passed2):
                continue
            name = hio.strip_mate_suffix(end1.query_name)
            ref1, ref2 = end1.reference_id, end2.reference_id
            rev1, rev2 = end1.is_reverse, end2.is_reverse
            pos1 = end1.reference_end if rev1 else end1.reference_start + 1
            pos2 = end2.reference_end if rev2 else end2.reference_start + 1
            if (
                ref1 < 0
                or ref2 < 0
                or pos1 is None
                or pos2 is None
                or not (plain[ref1] and plain[ref2])
                or _pairs_field(name) is not name
            ):
                # A mate placed nowhere, or a field in quotes: the line of
                # bam2pairs, read and attributed as attribute_fragments reads
                # any line
                line = _pair_line(name, end1, end2, fields, fields, five_prime=True)
                if pairs is not None:
                    if lines:
                        attribute()
                    pairs.write(line)
                n_short += hcd._attribute_rows(
                    io.StringIO(line, newline=None),
                    restriction_table,
                    fragments.too_short,
                    shift_frags,
                    idx_pairs,
                )
                continue
            # Flipping to get upper triangle
            if (ref1 == ref2 and pos1 > pos2) or ref1 > ref2:
                ref1, ref2, pos1, pos2, rev1, rev2 = ref2, ref1, pos2, pos1, rev2, rev1
            lines.append(
                f"{name}\t{fields[ref1]}\t{pos1}\t{fields[ref2]}\t{pos2}\t"
                f"{'-' if rev1 else '+'}\t{'-' if rev2 else '+'}"
            )
            tids1.append(ref1)
            positions1.append(pos1)
            tids2.append(ref2)
            positions2.append(pos2)
            if len(lines) >= _PAIRS_BATCH:
                attribute()
        if lines:
            attribute()
    return {
        "total": 2 * n_pairs,
        "mapped": mapped,
        "short": n_short,
        "too_short": fragments.too_short,
    }


def _restriction_table(fasta, enzyme, circular=False):
    """The restriction table of each contig of a fasta file, plain or
    compressed, in its order (see hicstuff.digest.get_restriction_table)."""
    with hio.read_compressed(fasta) as handle:
        return {
            record.id: hcd.get_restriction_table(record.seq, enzyme, circular=circular)
            for record in SeqIO.parse(handle, "fasta")
        }


def generate_log_header(log_path, input1, input2, genome, enzyme, aligner=None, cmd=None):
    """Write the header of a run's log: its parameters, as it was given them.
    enzyme is None for a run given none, whose enzyme line is empty: the lines
    after the header say what it cut the genome with."""
    hcl.set_file_handler(log_path, formatter=logging.Formatter(""))
    logger.info("## hicstuff: v%s log file", __version__)
    logger.info("## date: %s", time.strftime("%Y-%m-%d %H:%M:%S"))
    if cmd is not None:
        logger.info("## cmd: %s", cmd)
    logger.info("## enzyme: %s", "" if enzyme is None else enzyme)
    logger.info("## input1: %s ", input1)
    logger.info("## input2: %s", input2)
    logger.info("## ref: %s", genome)
    if aligner is not None:
        logger.info("## aligner: %s", aligner)
    logger.info("---")
    hcl.set_file_handler(log_path, formatter=hcl.logfile_formatter)


#: Keys of the coordinate sort of a run's pairs, which comes before PCR
#: duplicate removal, in the order of the final pairs file (FINAL_SORT_KEYS),
#: which is then compressed as it is. The strands are keys too: filter_pcr_dup
#: compares each pair with the previous one only, so a pair at the same
#: positions on other strands must not sort between two duplicates.
COORD_SORT_KEYS = ["chr1", "chr2", "pos1", "pos2", "strand1", "strand2"]
#: The order of a final pairs file, the standard order of pairs files, which
#: its #sorted line names.
FINAL_SORT_KEYS = ["chr1", "chr2", "pos1", "pos2"]

# The formats of the contact matrix, and none for no matrix.
MATRIX_FORMATS = ("graal", "bg2", "cool", "metacool", "none")

# The size, in bp, of the chunks a run cuts the genome into when it is given
# no enzyme and its reads tell none, or it does not start from reads
DEFAULT_CHUNK = 5000

#: Why filtering 3C events (-f) is refused with an enzyme that cuts at no
#: site: its uncuts and loops are those of restriction fragments.
FILTER_NEEDS_SITES = (
    "Filtering 3C events (-f) needs restriction enzymes: MNase, DNase and chunk sizes cut at "
    "no site."
)

# From this many contigs in the matrix, a cool matrix is slow to write: cooler
# tries to store the contig of each bin as an HDF5 enum of one member per
# contig, which takes a time that grows with the square of their number, for
# every cooler it writes (about 2 s at 32,000 contigs, 30 s at 117,000), then
# is refused past a few thousand members, and stores integers. metacooler skips
# the enum. From this many contigs, the default matrix is a metacool matrix
# rather than a cool one, and a cool matrix asked for is warned of.
MANY_CONTIGS = 50_000

# Why a cool matrix of MANY_CONTIGS contigs is slow, in the warnings
_SLOW_COOL = (
    "cooler takes a time that grows with the square of the number of contigs for every "
    "cooler it writes: about 30 s at 117,000 contigs, four times more for twice as many"
)

# What the matrix formats that refuse the options of the cool matrix write
_WRITES = {"metacool": "is neither zoomified nor balanced", "none": "writes no matrix"}

# The options of the cool matrix, in the order the refusals name them
_COOL_OPTIONS = ("binning", "zoomify", "balancing_args", "exclude")


def _excluded(exclude):
    """The names of the contigs that exclude leaves out of the cool and
    metacool matrices: None, or comma-separated names, as pairs2cool reads
    them; or a list of names, which pairs2metacool and the formats that do not
    read it take."""
    if not exclude:
        return set()
    return set(exclude.split(",")) if isinstance(exclude, str) else set(exclude)


def _binned(binning):
    """Whether binning bins the matrix: a bin size in bp or a BED file of bins,
    rather than 0, one bin per fragment, an integer or its digits."""
    if isinstance(binning, str) and re.fullmatch(r"\s*-?\d+\s*", binning):
        binning = int(binning)
    return bool(binning != 0)


def parse_binning(binning):
    """
    The binning of the cool and metacool matrices, as full_pipeline takes it.

    Parameters
    ----------
    binning : int, str or os.PathLike
        0, for one bin per fragment; a bin size in bp, an integer or its
        digits; or the path of a BED file of bins.

    Returns
    -------
    int or str
        0 or the bin size, an int; or the path of the BED file, a str.

    Raises
    ------
    ValueError
        If binning is a negative number, or neither digits nor the path of a
        file.
    """
    if isinstance(binning, os.PathLike):
        binning = os.fspath(binning)
    if isinstance(binning, str) and re.fullmatch(r"\s*-?\d+\s*", binning):
        binning = int(binning)
    if isinstance(binning, (int, np.integer)):
        if binning < 0:
            raise ValueError(
                f"The binning must be 0, a bin size in bp or a BED file of bins, not {binning}."
            )
        return int(binning)
    if not os.path.isfile(binning):
        raise ValueError(
            f"The binning {binning!r} is neither a bin size in bp nor a BED file of bins: "
            "there is no such file."
        )
    return binning


def read_bins(bins_file):
    """
    The bins of a BED file: its first three columns, the contig, start and end
    of each bin, tab-separated, without a header line, as cooler and
    metacooler read them. Its other columns are left out.

    The bins of a contig must tile it, from 0, without gap or overlap, as
    `cooler makebins` and `cooler digest` write them, and as one bin per
    contig does: cooler and metacooler take the length of a contig from its
    last bin, and a position in a gap would be counted in the bin before it.
    full_pipeline checks, once it has read the genome, that the last one ends
    at the end of its contig.

    Parameters
    ----------
    bins_file : str
        Path to the BED file.

    Returns
    -------
    pandas.DataFrame
        The chrom, start and end columns of the bins, contig after contig, in
        the order the file names them, by start within a contig.

    Raises
    ------
    ValueError
        If the file has fewer than three columns or no bin, if its starts or
        ends are not integers (a header line, for example), if a bin ends at or
        before its start, or if the bins of a contig do not start at 0, leave a
        gap or overlap.
    """
    not_bed = f"{bins_file} is not a BED file of bins"
    try:
        bins = pd.read_csv(bins_file, sep="\t", header=None, usecols=[0, 1, 2], dtype={0: str})
    except pd.errors.EmptyDataError:
        raise ValueError(f"{not_bed}: it is empty.") from None
    except ValueError as err:
        raise ValueError(f"{not_bed}: {err}.") from None
    bins.columns = ["chrom", "start", "end"]
    if not all(pd.api.types.is_integer_dtype(bins[column]) for column in ("start", "end")):
        raise ValueError(
            f"{not_bed}: its second and third columns, the starts and ends of the bins, must be "
            "integers, without a header line."
        )
    empty = bins.end <= bins.start
    if empty.any():
        row = bins[empty].iloc[0]
        raise ValueError(f"{not_bed}: the bin {row.chrom}:{row.start}-{row.end} is empty.")
    # Contig after contig, in the order of the file, by start within a contig
    first_named, _ = pd.factorize(bins.chrom)
    bins = bins.iloc[np.lexsort((bins.start.to_numpy(), first_named))].reset_index(drop=True)
    chrom, start, end = bins.chrom.to_numpy(), bins.start.to_numpy(), bins.end.to_numpy()
    first = np.ones(len(bins), dtype=bool)
    first[1:] = chrom[1:] != chrom[:-1]
    late = np.flatnonzero(first & (start != 0))
    if late.size:
        row = bins.iloc[late[0]]
        raise ValueError(f"{not_bed}: the first bin of {row.chrom} starts at {row.start}, not 0.")
    # Each bin but the first of its contig starts where the one before ends
    apart = np.flatnonzero(~first[1:] & (start[1:] != end[:-1])) + 1
    if apart.size:
        before, after = bins.iloc[apart[0] - 1], bins.iloc[apart[0]]
        how = "overlap" if after.start < before.end else "leave a gap"
        raise ValueError(
            f"{not_bed}: the bins {before.chrom}:{before.start}-{before.end} and "
            f"{after.chrom}:{after.start}-{after.end} {how}."
        )
    return bins


def _check_bins(bins, bins_file, lengths, kept):
    """
    Refuse bins that are not of the genome, before the run aligns its reads.

    Parameters
    ----------
    bins : pandas.DataFrame
        The bins of bins_file, as read_bins reads them.
    bins_file : str
        Path to the BED file of the bins, which the errors name.
    lengths : dict
        The length of every contig of the genome, by name.
    kept : set of str
        The contigs of the matrix: those that the minimum contig size and the
        contigs to exclude keep. The bins of the others are left out.

    Raises
    ------
    ValueError
        If a bin is on a contig that is not in the genome, if the last bin of
        a contig does not end at its end, or if no bin is on a contig of the
        matrix.
    """
    unknown = sorted(set(bins.chrom) - set(lengths))
    if unknown:
        named = ", ".join(unknown[:5]) + (
            f", and {len(unknown) - 5:,} more" if len(unknown) > 5 else ""
        )
        raise ValueError(
            f"The bins of {bins_file} are on contigs that are not in the genome: {named}."
        )
    # The last bin of each contig, which read_bins orders by start
    last = bins.groupby("chrom", sort=False).tail(1)
    wrong = last[last.end.to_numpy() != last.chrom.map(lengths).to_numpy()]
    if len(wrong):
        row = wrong.iloc[0]
        raise ValueError(
            f"The last bin of {row.chrom} in {bins_file} ends at {row.end:,} bp, not at the end "
            f"of the contig, {lengths[row.chrom]:,} bp."
        )
    if not bins.chrom.isin(kept).any():
        raise ValueError(
            f"No bin of {bins_file} is on a contig of the matrix: those that the minimum contig "
            "size and the contigs to exclude keep."
        )


def _tile(names, lengths, binsize):
    """Cut the contigs of names, of lengths, into bins of binsize bp, the last
    one of each contig shorter, as cooler cuts them: in one pass, without a
    loop over the contigs, of which a metagenome may have millions."""
    lengths = np.asarray(lengths, dtype=np.int64)
    n_bins = -(-lengths // binsize)
    first = np.repeat(np.cumsum(n_bins) - n_bins, n_bins)
    start = (np.arange(int(n_bins.sum()), dtype=np.int64) - first) * binsize
    end = np.minimum(start + binsize, np.repeat(lengths, n_bins))
    chrom = np.repeat(np.asarray(names, dtype=object), n_bins)
    return pd.DataFrame({"chrom": chrom, "start": start, "end": end})


def matrix_bins(binning, info_contigs, exclude):
    """
    The bins of a binned cool or metacool matrix.

    Parameters
    ----------
    binning : int or str
        A bin size in bp, or the path of a BED file of bins.
    info_contigs : str
        Path to the info_contigs.txt of the run: the contigs of the matrix
        (those of the minimum contig size), and their lengths.
    exclude : None, str or list of str
        The contigs to leave out of the matrix, comma-separated or a list.

    Returns
    -------
    pandas.DataFrame
        The chrom, start and end columns of the bins: the contigs of
        info_contigs, but those of exclude, cut into bins of binning bp, or the
        bins of the BED file on those contigs; contig after contig, in the
        order of info_contigs.
    """
    contigs = pd.read_csv(info_contigs, sep="\t", usecols=[0, 1], dtype={0: str})
    contigs.columns = ["chrom", "length"]
    contigs = contigs[~contigs.chrom.isin(_excluded(exclude))]
    if not isinstance(binning, str):
        return _tile(contigs.chrom.to_numpy(), contigs.length.to_numpy(), binning)
    bins = read_bins(binning)
    rank = pd.Series(np.arange(len(contigs)), index=contigs.chrom.to_numpy())
    bins = bins[bins.chrom.isin(rank.index)]
    order = np.lexsort((bins.start.to_numpy(), bins.chrom.map(rank).to_numpy()))
    return bins.iloc[order].reset_index(drop=True)


def _cool_only_options(mat_fmt, binning=0, zoomify=None, balancing_args=None, exclude=None):
    """
    The options of the cool matrix that the matrix format mat_fmt refuses.

    metacool takes binning, and leaves contigs out of its matrix as cool does,
    but is neither zoomified nor balanced: zoomify True and balancing_args that
    is not blank are refused with it. none, which writes no matrix, refuses
    binning other than 0, balancing_args and exclude that are not blank.

    Parameters
    ----------
    mat_fmt : str or None
        The matrix format.
    binning : int or str
        0, a bin size in bp, or the path of a BED file of bins.
    zoomify : bool or None
        Whether to zoomify, asked for (True or False), or the default (None).
    balancing_args : str or None
        Extra arguments of cooler balance.
    exclude : None, str or list of str
        The contigs to leave out of the matrix.

    Returns
    -------
    list of str
        The names of the refused options, as full_pipeline takes them.
    """
    given = {
        "binning": mat_fmt == "none" and _binned(binning),
        "zoomify": mat_fmt == "metacool" and zoomify is True,
        "balancing_args": mat_fmt in ("metacool", "none")
        and bool(balancing_args and balancing_args.strip()),
        "exclude": mat_fmt == "none" and any(name.strip() for name in _excluded(exclude)),
    }
    return [name for name in _COOL_OPTIONS if given[name]]


def _refused_options_message(mat_fmt, options, subject=None):
    """Why options of the cool matrix are refused with the matrix format
    mat_fmt, the options named as the caller names them, and the format by
    subject ("The matrix format metacool" by default, "--matrix metacool")."""
    subject = subject or f"The matrix format {mat_fmt}"
    verb = "is an option" if len(options) == 1 else "are options"
    return f"{subject} {_WRITES[mat_fmt]}: {', '.join(options)} {verb} of the cool matrix."


def _zoomify_refused_message(bins_file, zoomify_name="zoomify"):
    """Why zoomify is refused with the bins of a BED file, the option named as
    the caller names it."""
    return (
        f"{zoomify_name} is refused with the bins of {bins_file}: a matrix is zoomified from a "
        "bin size in bp, which a BED file of bins does not give."
    )


def _default_metacool_message(n_contigs, options, matrix_cool="the matrix format cool"):
    """Why options of the cool matrix are refused with the default matrix,
    metacool from MANY_CONTIGS contigs, the options and the cool matrix
    format named as the caller names them."""
    verb = "is an option" if len(options) == 1 else "are options"
    return (
        f"{n_contigs:,} contigs in the matrix: its default format is metacool, which "
        f"{_WRITES['metacool']}: {', '.join(options)} {verb} of the cool matrix. Give "
        f"{matrix_cool} to write the cool matrix, which cooler is slow to write with this "
        f"many contigs ({_SLOW_COOL})."
    )


def _default_cool_message(
    n_contigs, option="sequences=False", matrix_metacool="the matrix format metacool"
):
    """Why sequences False, an option of the metacool matrix, is refused with
    the default matrix, cool below MANY_CONTIGS contigs, the option and the
    metacool matrix format named as the caller names them."""
    return (
        f"{n_contigs:,} contigs in the matrix: its default format is cool, which stores no "
        f"sequences: {option} is an option of the metacool matrix. Give {matrix_metacool} "
        f"to write the metacool matrix, or leave {option} out."
    )


class DefaultMatrixError(ValueError):
    """
    Options of one matrix format, given with the default matrix format when
    it is the other: options of the cool matrix when it is metacool, from
    MANY_CONTIGS contigs, or sequences False, an option of the metacool
    matrix, when it is cool, below.

    Attributes
    ----------
    n_contigs : int
        The number of contigs of the matrix.
    options : list of str
        The names of the refused options, as full_pipeline takes them.
    mat_fmt : str
        The default format: "metacool" or "cool".
    """

    def __init__(self, n_contigs, options, mat_fmt="metacool"):
        self.n_contigs = n_contigs
        self.options = list(options)
        self.mat_fmt = mat_fmt
        super().__init__(
            _default_metacool_message(n_contigs, self.options)
            if mat_fmt == "metacool"
            else _default_cool_message(n_contigs)
        )


class _Duplicates:
    """The PCR duplicates of the pairs of a pairs file sorted by
    COORD_SORT_KEYS, read one after the other (see filter_pcr_dup).

    A pair at the coordinates of the pair kept before it, every column but
    readID, is its duplicate; with umi, only if its read name carries the UMI
    of a pair kept at these coordinates (see hicstuff.io.read_umi): the first
    pair of each UMI is kept. The UMIs are only read at coordinates where a
    second pair comes. A pair whose name carries no UMI is compared with those
    that carry none, as samtools markdup compares them.

    ``coords`` and ``first`` are the coordinates of the pairs last read and
    the read name of the first pair at them; ``umis``, the UMIs of the pairs
    kept at them, once a second pair comes. Counts: ``read``, the pairs read;
    ``filtered``, the duplicates; ``kept_for_umi``,
    the pairs kept at the coordinates of a pair before them for their UMI;
    ``no_umi``, the pairs whose UMI was read, and whose name carries none.
    """

    __slots__ = ("coords", "filtered", "first", "kept_for_umi", "no_umi", "read", "umi", "umis")

    def __init__(self, umi=False):
        self.umi = umi
        self.coords = self.first = self.umis = None
        self.read = self.filtered = self.kept_for_umi = self.no_umi = 0

    def _umi(self, name):
        umi = hio.read_umi(name)
        self.no_umi += umi is None
        return umi

    def repeats(self, name):
        """Whether the pair named name, at the coordinates of the pair kept
        before it, is a duplicate: always without UMIs, and with them if a
        pair kept at these coordinates carries its UMI."""
        if self.umi:
            if self.umis is None:
                self.umis = {self._umi(self.first)}
            umi = self._umi(name)
            if umi not in self.umis:
                self.umis.add(umi)
                self.kept_for_umi += 1
                return False
        self.filtered += 1
        return True

    def is_duplicate(self, name, coords):
        """Whether the next pair, named name, at coords, is a duplicate."""
        self.read += 1
        if coords != self.coords:
            self.coords, self.first, self.umis = coords, name, None
            return False
        return self.repeats(name)


def _filter_pcr_dup_rows(pairs, filtered, duplicates):
    """Copy the pairs of the lines of an iterable that are not PCR duplicates,
    as duplicates, a _Duplicates, tells them, read and written with the csv
    module, which handles any line: one with quoted fields, or another number
    of columns. duplicates.coords holds the coordinates of the pairs read last,
    as a tuple of the columns but readID, or None."""
    # Columns used for comparison of coordinates
    coord_cols = [col for col in _IDX_PAIRS_COLUMNS if col != "readID"]
    pair_reader = csv.DictReader(pairs, delimiter="\t", fieldnames=_IDX_PAIRS_COLUMNS)
    filt_writer = csv.DictWriter(filtered, delimiter="\t", fieldnames=_IDX_PAIRS_COLUMNS)
    for pair in pair_reader:
        coords = tuple(pair[col] for col in coord_cols)
        if not duplicates.is_duplicate(pair["readID"], coords):
            filt_writer.writerow(pair)


def filter_pcr_dup(pairs_idx_file, filtered_file, umi=False):
    """
    Filter out PCR duplicates from a pairs file sorted by COORD_SORT_KEYS,
    using overrrepresented exact coordinates. If multiple fragments have two
    reads with the exact same coordinates, only one of those fragments is kept:
    the first in the file. A pair is a duplicate of the pair before it when
    every column but readID is the same.

    With umi, the pairs at the same coordinates are duplicates only if they
    carry the same UMI at the end of their read names (see
    hicstuff.io.read_umi): the first pair of each UMI at these coordinates is
    kept. A UMI alone, of a few bases, does not tell molecules apart: the
    coordinates still do. The UMIs are compared as they are, without
    tolerating a mismatch, as samtools markdup compares them.

    Parameters
    ----------
    pairs_idx_file : str
        Path to an indexed pairs file containing the Hi-C reads.
    filtered_file : str
        Path to the output pairs file after removing duplicates.
    umi : bool
        Whether the pairs at the same coordinates are duplicates only if they
        carry the same UMI.

    Returns
    -------
    int
        The number of pairs kept.
    """
    if umi:
        logger.info(
            "Removing PCR duplicates by UMI: the pairs at the same coordinates with the same UMI "
            "in their read names"
        )
    duplicates = _remove_pcr_duplicates(pairs_idx_file, filtered_file, umi=umi)
    reads_count, filter_count = duplicates.read, duplicates.filtered
    logger.info(
        f"{100 * round(filter_count / reads_count, 3):.1f}% PCR duplicates have been filtered out ({filter_count}/{reads_count} pairs)"
    )
    if umi:
        logger.info(
            f"{duplicates.kept_for_umi} pairs kept for their UMI: at the coordinates of a pair "
            "before them, but with another UMI"
        )
        _warn_no_umi(duplicates)
    logger.info(f"{reads_count - filter_count} pairs remaining after removing PCR duplicates")
    return reads_count - filter_count


def _warn_no_umi(duplicates):
    """Warn of the pairs compared for their UMI whose read names carry none."""
    if duplicates.no_umi:
        logger.warning(
            f"{duplicates.no_umi} pairs compared for their UMI carry none at the end of their "
            f"read names ({hio._UMI_FORMATS}): they were compared with the pairs without UMI at "
            "their coordinates"
        )


def _remove_pcr_duplicates(pairs_idx_file, filtered_file, umi=False):
    """Write the pairs of a pairs file sorted by COORD_SORT_KEYS without their
    PCR duplicates, the pairs at the coordinates of the pair before them, and
    with umi, at its UMI (see filter_pcr_dup), and return the _Duplicates that
    told them, with its counts."""
    duplicates = _Duplicates(umi)
    # Store header lines
    header = hio.get_pairs_header(pairs_idx_file)
    with open(pairs_idx_file) as pairs, open(filtered_file, "w") as filtered:
        # Copy header lines to filtered file
        for head_line in header:
            filtered.write(head_line + "\n")
            next(pairs)

        # Lines of 9 fields without quotes, as hicstuff writes them, are
        # compared as text: all but their read names. From the first other
        # line on, the csv module reads them, as it reads any line: a quoted
        # field may hold tabs, or even span lines. Lines are written as
        # csv.DictWriter writes them, ending with \r\n. The coordinates are
        # compared here, and duplicates only reads the pairs that repeat them.
        prev = None
        reads_count = 0
        kept = []
        for line in pairs:
            if line == "\n":
                # A blank line, which csv.DictReader skips
                continue
            if line.count("\t") != 8 or '"' in line:
                filtered.writelines(kept)
                kept = []
                duplicates.coords = None if prev is None else tuple(prev[1:].split("\t"))
                _filter_pcr_dup_rows(itertools.chain([line], pairs), filtered, duplicates)
                break
            reads_count += 1
            line = line.removesuffix("\n")
            tab = line.index("\t")
            coords = line[tab:]
            if coords == prev:
                if duplicates.repeats(line[:tab]):
                    continue
            else:
                prev = coords
                if umi:
                    duplicates.first, duplicates.umis = line[:tab], None
            kept.append(line + "\r\n")
            if len(kept) >= _PAIRS_BATCH:
                filtered.writelines(kept)
                kept = []
        filtered.writelines(kept)
    duplicates.read += reads_count
    return duplicates


#: The orientation maps of a run, after its prefix, and the orientations of
#: the pairs each holds: the strands of their mates as the pairs record them,
#: the mate first in the genome first. ++ and -- pairs face the same way,
#: +- pairs inwards, -+ pairs outwards.
ORIENTATION_MAPS = {"same_strand": ("++", "--"), "inward": ("+-",), "outward": ("-+",)}


def split_pairs_by_orientation(pairs_file, out_files):
    """Write the pairs of a pairs file to one file per orientation map
    (ORIENTATION_MAPS), by the strands of their mates as the file records
    them, each with the file's header.

    Parameters
    ----------
    pairs_file : str
        The pairs, plain or compressed with gzip.
    out_files : dict
        The file of each orientation map, by its name in ORIENTATION_MAPS.

    Returns
    -------
    dict
        The pairs written to each file, by the name of its map.
    """
    maps = {
        strands: name for name, orientations in ORIENTATION_MAPS.items() for strands in orientations
    }
    counts = dict.fromkeys(out_files, 0)
    handles = {name: open(path, "w") for name, path in out_files.items()}
    try:
        with hmn.open_pairs(pairs_file) as pairs:
            for line in pairs:
                if line.startswith("#"):
                    for handle in handles.values():
                        handle.write(line)
                    continue
                fields = line.split("\t", 7)
                name = maps.get(fields[5] + fields[6].rstrip("\r\n")) if len(fields) > 6 else None
                if name in handles:
                    handles[name].write(line)
                    counts[name] += 1
    finally:
        for handle in handles.values():
            handle.close()
    return counts


def _write_orientation_maps(
    pairs_file,
    maps,
    split_files,
    binning,
    fragments_list,
    info_contigs,
    exclude,
    shift,
    shift_metadata,
    tmp_dir,
    zoomified_cools=None,
):
    """Write the orientation maps of a run (ORIENTATION_MAPS): a cool matrix
    of the pairs of each orientation, with the bins of the run's cool matrix,
    zoomified as it is, shifted as it is, but not balanced. The metadata of
    each hold its orientations (orientation: "++,--", "+-" or "-+") beside the
    nucleosome shift of the run's matrix.

    Parameters
    ----------
    pairs_file : str
        The pairs the maps are built from.
    maps : dict
        The file of each map, by its name in ORIENTATION_MAPS: a .cool, or a
        .mcool to zoomify.
    split_files : dict
        The pairs file of each map, written there.
    binning, fragments_list, info_contigs, exclude : see full_pipeline
    shift, shift_metadata : see pairs2cool
    tmp_dir : str
        The temporary directory.
    zoomified_cools : dict
        Where the cool matrix of each map zoomified into its .mcool is written
        first, by its name.

    Returns
    -------
    dict
        The pairs of each map, by its name.
    """
    counts = split_pairs_by_orientation(pairs_file, split_files)
    for name, path in maps.items():
        cool = zoomified_cools[name] if zoomified_cools else path
        if not _binned(binning):
            pairs2cool(
                split_files[name], cool, fragments_list, exclude, shift, shift_metadata, tmp_dir
            )
        else:
            pairs2binnedcool(
                split_files[name],
                cool,
                binning,
                info_contigs,
                exclude,
                shift,
                shift_metadata,
                tmp_dir,
            )
        _store_metadata(cool, {"orientation": ",".join(ORIENTATION_MAPS[name])})
        if zoomified_cools:
            cool2mcool(cool, path)
    return counts


def compress_pairs(pairs_file, out_file, threads=1):
    """
    Compress a pairs file in the BGZF format, so that pairix can index it
    once it is sorted by chr1, chr2, pos1, pos2: with bgzip, on several
    threads, if it is installed, otherwise with pysam, on one thread.

    Parameters
    ----------
    pairs_file : str
        Path to the input, uncompressed pairs file.
    out_file : str
        Path to the output compressed pairs file.
    threads : int
        Number of threads used for bgzip compression.
    """
    if which("bgzip") is not None:
        with open(out_file, "wb") as out:
            sp.run(["bgzip", "-c", "-@", str(threads), pairs_file], stdout=out, check=True)
    else:
        ps.tabix_compress(pairs_file, out_file, force=True)


def sort_and_compress_pairs(pairs_file, out_file, tmp_dir=None, threads=1, buffer="2G"):
    """
    Sort a pairs file by chr1, chr2, pos1, pos2 (the standard order for
    pairs files) and compress it in the BGZF format, so that pairix can index
    it (see compress_pairs).

    Parameters
    ----------
    pairs_file : str
        Path to the input, uncompressed pairs file.
    out_file : str
        Path to the output sorted and compressed pairs file.
    tmp_dir : str
        Directory where temporary files will be created.
    threads : int
        Number of threads used for sorting and bgzip compression.
    buffer : str
        The memory of the sort (see hicstuff.io.sort_pairs).
    """
    sorted_tmp = out_file + ".tmp"
    hio.sort_pairs(
        pairs_file,
        sorted_tmp,
        keys=FINAL_SORT_KEYS,
        tmp_dir=tmp_dir,
        threads=threads,
        buffer=buffer,
    )
    try:
        compress_pairs(sorted_tmp, out_file, threads)
    finally:
        os.remove(sorted_tmp)


def _cooler_command(*names):
    """
    Return a `cooler` command by name, e.g. ``_cooler_command("cload", "pairs")``.

    The command is looked up through cooler's command-line entry point
    (``cooler.cli:cli``, the `cooler` program), so that hicstuff relies on
    cooler's command names and options, not on the modules defining them.
    """
    from cooler.cli import cli

    command = cli
    for name in names:
        command = command.commands[name]
    return command


def _run_cooler(command, args, what):
    """
    Run a `cooler` command in this process, as `cooler` would run it from the
    command line, and raise if it fails.

    Running cooler's own command, rather than its Python functions, keeps the
    command-line semantics (defaults, checks, and the free-form
    `balancing_args`) without needing a `cooler` program on PATH. cooler's
    progress records (one per chunk or balancing iteration) are kept out of
    hicstuff's log; its warnings are not.

    Parameters
    ----------
    command : click.Command
        The cooler command, e.g. ``_cooler_command("balance")``.
    args : list of str
        Its command-line arguments.
    what : str
        What is being run, for the error message.
    """
    cooler_logger = logging.getLogger("cooler")
    level = cooler_logger.level
    cooler_logger.setLevel(logging.WARNING)
    status = None
    try:
        status = command.main(args=list(args), prog_name="cooler", standalone_mode=False)
    except SystemExit as err:
        # Some commands exit rather than raise, e.g. on non-convergence
        status = err.code
    except click.exceptions.Abort as err:
        # click turns an interruption, but also an EOFError (e.g. from a
        # truncated gzip input), into Abort
        if isinstance(err.__cause__, KeyboardInterrupt):
            raise err.__cause__ from None
        # No local name for the cause: it would keep cooler's frames, and
        # with cooler < 0.11 its temporary files, alive until garbage collection
        raise RuntimeError(f"{what} failed: {err.__cause__ or err!r}") from (err.__cause__ or err)
    except Exception as err:
        raise RuntimeError(f"{what} failed: {err}") from err
    finally:
        cooler_logger.setLevel(level)
    # Without standalone mode, click returns the status of a `ctx.exit(status)`
    # rather than exiting
    if isinstance(status, (int, str)) and status not in (0, ""):
        raise RuntimeError(f"{what} failed (exit status {status}).")


def _run_cooler_program(names, args, what):
    """
    Run a `cooler` command in a new Python interpreter (`python -m cooler`),
    and raise if it fails, as :func:`_run_cooler` does in this process.

    Its standard output is hicstuff's; its log is kept and the last line of
    it given in the error.

    Parameters
    ----------
    names : list of str
        The names of the cooler command, e.g. ``["balance"]``.
    args : list of str
        Its command-line arguments.
    what : str
        What is being run, for the error message.
    """
    proc = sp.run(
        [sys.executable, "-m", "cooler", *names, *args],
        stderr=sp.PIPE,
        text=True,
    )
    if proc.returncode != 0:
        lines = [line for line in proc.stderr.splitlines() if line.strip()]
        reason = f": {lines[-1].strip()}" if lines else ""
        raise RuntimeError(f"{what} failed (exit status {proc.returncode}){reason}")


def _run_cooler_cload_pairs(bins, pairs_file, cool_file):
    """
    Run `cooler cload pairs` on a hicstuff pairs file and fail loudly if
    cooler does not succeed.

    Parameters
    ----------
    bins : str
        Bins argument passed to cooler: either a BED-like bins file or a
        ``chromsizes:binsize`` string.
    pairs_file : str
        Path to the pairs file containing input contact data.
    cool_file : str
        Path to the output cool file name to generate.
    """
    # Field numbers are one-based and follow the hicstuff pairs columns:
    # readID chr1 pos1 chr2 pos2 strand1 strand2 [frag1 frag2]
    args = ["--chrom1", "2", "--pos1", "3", "--chrom2", "4", "--pos2", "5"]
    _run_cooler(
        _cooler_command("cload", "pairs"),
        args + [bins, pairs_file, cool_file],
        f"`cooler cload pairs` generating {cool_file} from {pairs_file}",
    )


@contextlib.contextmanager
def _cooler_warnings_only():
    """Keep cooler's progress records out of hicstuff's log, as _run_cooler
    does; its warnings are kept."""
    cooler_logger = logging.getLogger("cooler")
    level = cooler_logger.level
    cooler_logger.setLevel(logging.WARNING)
    try:
        yield
    finally:
        cooler_logger.setLevel(level)


def _cooler_bins(bins):
    """The bins of a BINS argument of `cooler cload pairs`, as it reads them:
    the path of a BED-like file of bins, or ``<chromsizes file>:<bin size>``."""
    path, _, binsize = str(bins).rpartition(":")
    if path and binsize.isdigit() and os.path.exists(path):
        chromsizes = cooler.util.read_chromsizes(path, all_names=True)
        return cooler.util.binnify(chromsizes, int(binsize))
    return pd.read_csv(
        bins, sep="\t", names=["chrom", "start", "end"], usecols=[0, 1, 2], dtype={"chrom": str}
    )


def _cload_shifted_pairs(
    bins, pairs_file, cool_file, shift, metadata=None, tmp_dir=None, chunksize=5_000_000
):
    """
    Make a cool file from a hicstuff pairs file of 5' ends, each mate moved by
    shift bp towards the dyad of its nucleosome (hicstuff.mnase.shift_records)
    as its chunks are read, and count them as `cooler cload pairs` does: the
    same bins, the pairs whose mates cross reflected into the upper triangle,
    the pairs on contigs without bins left out. The pairs file is not changed.

    Parameters
    ----------
    bins : str
        The BINS of `cooler cload pairs`: a BED-like bins file or a
        ``chromsizes:binsize`` string.
    pairs_file : str
        The pairs: readID chr1 pos1 chr2 pos2 strand1 strand2 [frag1 frag2],
        1-based, plain or compressed with gzip.
    cool_file : str
        The cool file to write.
    shift : int
        The shift, in bp; 0 counts the pairs as they are.
    metadata : dict or None
        Stored in the cool file's metadata.
    tmp_dir : str or None
        Where cooler writes the cool files of the chunks, which it merges.
    chunksize : int
        The pairs read at a time.
    """
    from cooler.create import aggregate_records, create_cooler, sanitize_records

    bins = _cooler_bins(bins)
    lengths = bins.groupby("chrom", observed=True, sort=False)["end"].max().to_dict()
    sanitize = sanitize_records(
        bins,
        schema="pairs",
        decode_chroms=True,
        is_one_based=True,
        tril_action="reflect",
        sort=True,
        validate=True,
    )
    aggregate = aggregate_records(count=True, sort=False)

    def chunks():
        columns = ["chrom1", "pos1", "chrom2", "pos2", "strand1", "strand2"]
        header = 0
        with hmn.open_pairs(pairs_file) as handle:
            for line in handle:
                if not line.startswith("#"):
                    break
                header += 1
        reader = pd.read_csv(
            pairs_file,
            sep="\t",
            header=None,
            skiprows=header,
            usecols=range(1, 7),
            names=columns,
            dtype={
                "chrom1": str,
                "pos1": np.int64,
                "chrom2": str,
                "pos2": np.int64,
                "strand1": "category",
                "strand2": "category",
            },
            quoting=csv.QUOTE_NONE,
            chunksize=chunksize,
        )
        for chunk in reader:
            chunk = hmn.shift_records(chunk, shift, lengths)
            yield aggregate(sanitize(chunk.drop(columns=["strand1", "strand2"])))

    what = f"Counting the pairs of {pairs_file}, shifted by {shift} bp, into {cool_file}"
    with _cooler_warnings_only():
        try:
            create_cooler(
                cool_file,
                bins,
                chunks(),
                columns=["count"],
                metadata=metadata,
                mergebuf=chunksize,
                max_merge=200,
                temp_dir=tmp_dir,
                boundscheck=True,
                triucheck=False,
                dupcheck=False,
                ensure_sorted=False,
                symmetric_upper=True,
                ordered=False,
                mode="w",
            )
        except Exception as err:
            raise RuntimeError(f"{what} failed: {err}") from err


def _cload_pairs(bins, pairs_file, cool_file, shift=0, metadata=None, tmp_dir=None):
    """Make a cool file from a hicstuff pairs file: with `cooler cload pairs`,
    or, its mates shifted by shift bp towards the dyads of their nucleosomes,
    with _cload_shifted_pairs."""
    if shift:
        _cload_shifted_pairs(bins, pairs_file, cool_file, shift, metadata, tmp_dir)
    else:
        _run_cooler_cload_pairs(bins, pairs_file, cool_file)


def pairs2cool(pairs_file, cool_file, bins_file, exclude, shift=0, metadata=None, tmp_dir=None):
    """
    Make a cooler file from the pairs file. See: https://github.com/mirnylab/cooler/ for more informations.

    Parameters
    ----------

    pairs_file : str
        Path to the pairs file containing input contact data.
    cool_file : str
        Path to the output cool file name to generate.
    bins_file : str
        Path to the file containing genomic segmentation information. (fragments_list.txt).
    exclude : None or str
        The contigs to leave out of the matrix, comma-separated.
    shift : int
        Move each mate of the pairs, 5' ends, by this many bp towards the
        dyad of its nucleosome, by strand, as they are read (see
        hicstuff.mnase); 0 does not, and runs `cooler cload pairs`.
    metadata : dict or None
        Stored in the cool file's metadata, with a shift alone.
    tmp_dir : str or None
        Where cooler writes its temporary files, with a shift alone.
    """

    # Exclude some chromosomes from bins
    bins_tmp = bins_file + ".cooler"
    bins = pd.read_csv(bins_file, sep="\t", usecols=[1, 2, 3], skiprows=1, header=None)
    if exclude is not None:
        bins = bins[~bins[1].isin(exclude.split(","))]
    bins.to_csv(bins_tmp, sep="\t", header=False, index=False)

    # Make cool
    try:
        _cload_pairs(bins_tmp, pairs_file, cool_file, shift, metadata, tmp_dir)
    finally:
        os.remove(bins_tmp)


def pairs2binnedcool(
    pairs_file, cool_file, binning, info_contigs, exclude, shift=0, metadata=None, tmp_dir=None
):
    """
    Make a *binned* cooler file from the pairs file. See: https://github.com/mirnylab/cooler/ for more informations.

    Parameters
    ----------

    pairs_file : str
        Path to the pairs file containing input contact data.
    cool_file : str
        Path to the output cool file name to generate.
    binning : int or str
        The bin size in bp, or the path of a BED file of bins, whose bins on
        the contigs of info_contigs but those of exclude are the bins of the
        matrix (see matrix_bins).
    info_contigs : pathlib.Path or str
        The path to the contigs info file
    exclude : None or str
        The contigs to leave out of the matrix, comma-separated.
    shift : int
        Move each mate of the pairs, 5' ends, by this many bp towards the
        dyad of its nucleosome, by strand, as they are read (see
        hicstuff.mnase); 0 does not, and runs `cooler cload pairs`.
    metadata : dict or None
        Stored in the cool file's metadata, with a shift alone.
    tmp_dir : str or None
        Where cooler writes its temporary files, with a shift alone.
    """
    if isinstance(binning, str):
        # The bins of the BED file on the contigs of the matrix, in its order
        bins_tmp = info_contigs + ".bins"
        matrix_bins(binning, info_contigs, exclude).to_csv(
            bins_tmp, sep="\t", header=False, index=False
        )
        try:
            _cload_pairs(bins_tmp, pairs_file, cool_file, shift, metadata, tmp_dir)
        finally:
            os.remove(bins_tmp)
        return

    # Exclude some chromosomes from bins
    chroms_tmp = info_contigs + ".chroms"
    chroms = pd.read_csv(info_contigs, sep="\t", usecols=[0, 1], skiprows=1, header=None)
    if exclude is not None:
        chroms = chroms[~chroms[0].isin(exclude.split(","))]
    chroms.to_csv(chroms_tmp, index=False, sep="\t", header=False)

    # Run `cooler cload pairs`
    try:
        _cload_pairs(
            chroms_tmp + ":" + str(binning), pairs_file, cool_file, shift, metadata, tmp_dir
        )
    finally:
        os.remove(chroms_tmp)


def pairs2metacool(
    pairs_file,
    metacool_file,
    bins_file,
    exclude,
    threads=1,
    cmd=None,
    binning=0,
    info_contigs=None,
    enzyme=None,
    fasta=None,
    sequences=True,
    tmp_dir=None,
):
    """
    Make a metacool file from the pairs file, with one bin per fragment, or
    the bins of binning, with `metacooler create pairs`, through its Python
    function ``metacooler.from_pairs``. See: https://pypi.org/project/metacooler/.

    Given the genome, the file stores the sequences of its contigs, those of
    the matrix alone, as metacooler stores them (its ``/sequences``: their
    bases, a quarter of a byte per base, and the md5 of each), so that the
    tools that read it, as metaTOR, need not the genome beside it.

    The pairs are binned from their positions, as for a cool matrix: a binned
    metacool matrix holds the contacts that ``cooler cload pairs`` counts in
    the same bins, and metacooler's contact statistics, counted on the pairs.

    A metacool file is a cool file, which cooler reads, with metacooler's
    genomes and contigs on top of it. Its contigs are not yet assigned to
    genomes: all of them are in metacooler's ``__unbinned__`` genome, longest
    first, as `metacooler create pairs` orders them by default, until
    `metacooler reassign` assigns them. Unlike cooler, metacooler does not
    store the contig of each bin as an HDF5 enum, which takes a time that grows
    with the square of the number of contigs.

    Parameters
    ----------
    pairs_file : str
        Path to the pairs file containing input contact data.
    metacool_file : str
        Path to the output metacool file name to generate.
    bins_file : str
        Path to the file containing genomic segmentation information. (fragments_list.txt).
    exclude : None, str or list of str
        The contigs to leave out of the matrix, comma-separated, as in
        pairs2cool.
    threads : int
        Number of threads binning the pairs.
    cmd : str or None
        The command line that ran the pipeline, stored in the file's metadata
        as the command that made it. None stores no command.
    binning : int or str
        0, for one bin per fragment of bins_file; a bin size in bp; or the
        path of a BED file of bins (see matrix_bins).
    info_contigs : str or None
        Path to the info_contigs.txt of the run, whose contigs are binned
        with binning other than 0.
    enzyme : str, list of str, int or None
        The restriction enzymes of the library, as full_pipeline takes them:
        a name, names separated by commas, or a list of names. They are stored
        in the file's metadata as ``enzymes``, a list of names, so that the
        tools that read the file, as metaTOR, can find them there. A fragment
        size, mnase or dnase, which cut at no site, or None store none.
    fasta : str or None
        Path to the genome, FASTA, plain or compressed with gzip, whose
        sequences of the contigs of the matrix the file stores. None stores
        none.
    sequences : bool
        With fasta, store the bases of the contigs; False stores the md5 of
        each alone (``metacooler create pairs --no-sequences``), which names
        the genome without holding it. A genome whose sequences cannot be
        stored (a contig of another length than in the matrix) leaves the
        file without them, with a warning: the matrix is the same.
    tmp_dir : str or None
        Where metacooler copies a compressed genome, plain, as it reads it;
        None: the system's temporary directory.
    """
    if _binned(binning):
        if info_contigs is None:
            raise ValueError("A binned metacool matrix needs info_contigs: the contigs to bin.")
        bins = matrix_bins(binning, info_contigs, exclude)
    else:
        # The names of the contigs are text, even when they are numbers
        bins = pd.read_csv(
            bins_file, sep="\t", usecols=[1, 2, 3], skiprows=1, header=None, dtype={1: str}
        )
        bins.columns = ["chrom", "start", "end"]
        bins = bins[~bins.chrom.isin(_excluded(exclude))].reset_index(drop=True)
    metadata = {}
    if cmd:
        metadata["commands"] = [cmd]
    enzymes = _enzymes(enzyme)
    if enzymes:
        metadata["enzymes"] = enzymes
    metacooler.from_pairs(
        uri=metacool_file,
        bins=bins,
        pairs=pairs_file,
        # hicstuff has its distance law (--distance-law), and writes one file
        # for the matrix, as it does for a cool matrix.
        ps=False,
        nproc=threads,
        metadata=metadata or None,
        fasta=fasta,
        sequences=sequences,
        temp_dir=tmp_dir,
    )


def _cuts_at_no_site(enzyme):
    """Whether enzyme, as full_pipeline takes it, cuts the genome at no
    restriction site: a fragment size (an integer, or its digits), mnase or
    dnase, in any case.

    Examples
    --------
    >>> [_cuts_at_no_site(e) for e in (100, "5000", "MNase", "dnase", "DpnII", None)]
    [True, True, True, True, False, False]
    """
    if isinstance(enzyme, (int, np.integer)):
        return True
    if not isinstance(enzyme, str):
        return False
    name = enzyme.strip()
    return name.isdigit() or name.lower() in hmn.NUCLEASES


def _enzymes(enzyme):
    """The names of the restriction enzymes of enzyme, as pairs2metacool takes
    it, a list; None for a fragment size, mnase or dnase, which cut at no site,
    or for None."""
    if enzyme is None or _cuts_at_no_site(enzyme):
        return None
    if isinstance(enzyme, str):
        enzyme = enzyme.split(",")
    return [name.strip() for name in enzyme]


def cool2mcool(cool_file, output_file):
    """
    Zoomify a *binned* cooler file. See: https://github.com/mirnylab/cooler/ for more informations.

    Parameters
    ----------

    cool_file : str
        Path to an existing binned .cool file.
    output_file : str
        Path to the new multi-resolution .mcool file.
    """

    # Get resolutions
    clr = cooler.Cooler(cool_file)
    res = clr.binsize
    multires = [res, res * 2, res * 5, res * 10, res * 20, res * 50, res * 100]

    # Run cooler zoomify
    cooler.zoomify_cooler(clr.filename, output_file, multires, chunksize=10000000)
    # The metadata of the cool file, a nucleosome shift's, at every
    # resolution, whether cooler's version copies them there or not
    metadata = clr.info.get("metadata") or {}
    if metadata:
        _store_metadata(output_file, metadata)


def _store_metadata(mcool_file, metadata):
    """Add metadata to that of each resolution of a mcool file."""
    groups = cooler.fileops.list_coolers(mcool_file)
    with cooler.util.open_hdf5(mcool_file, "r+") as f:
        for group in groups:
            attrs = f[group].attrs
            stored = attrs.get("metadata", "{}")
            if isinstance(stored, bytes):
                stored = stored.decode()
            attrs["metadata"] = json.dumps({**(json.loads(stored) or {}), **metadata})


def _has_nucleosome_shift(nucleosome_shift, nuclease, mapping):
    """Whether a run is shifted to the dyads of its nucleosomes: given a
    number of bp (mapping mode 5spm alone takes one), or by default or auto,
    an MNase run in mapping mode 5spm."""
    if nucleosome_shift in ("default", "auto"):
        return nuclease == "mnase" and mapping == "5spm"
    return bool(nucleosome_shift)


def _estimate_told(estimate):
    """What the strand cross-correlation of an estimate that tells no shift
    told: where it peaks, outside VALID_PEAK, or that it has no peak."""
    low, high = hmn.VALID_PEAK
    if estimate.peak is not None:
        return f"peaks at {estimate.peak} bp, outside {low} to {high} bp"
    return "has no peak between {} and {} bp".format(*hmn.SEARCH_LAGS)


def _write_nucleosomes(pairs_file, shift, info_contigs, files, tmp_dir):
    """Write the nucleosomes' tracks and calls of a run's final pairs, at its
    shift (see hicstuff.nucleosomes), and log them in one line."""
    contigs = pd.read_csv(info_contigs, sep="\t", usecols=[0, 1], dtype={"contig": str})
    lengths = dict(zip(contigs.contig, contigs.length))
    with hnu.dyads_from_pairs(pairs_file, shift, lengths, tmp_dir=tmp_dir) as dyads:
        summary = hnu.write_nucleosomes(
            dyads, files[hnu.POSITIONS], files[hnu.CALLS], coverage=files[hnu.COVERAGE]
        )
    logger.info("%s", summary)


def _nucleosome_shift(nucleosome_shift, pairs_file, info_contigs, matrix=True):
    """The nucleosome shift of a run, in bp, logged, and the metadata of its
    cool matrix that records it.

    Parameters
    ----------
    nucleosome_shift : int or str
        A number of bp, as given (source user); "default",
        hicstuff.mnase.DEFAULT_SHIFT, which estimates nothing (source
        default); or "auto", estimated from pairs_file (see
        hicstuff.mnase.estimate_shift).
    pairs_file : str
        The run's final pairs, of 5' ends.
    info_contigs : str
        The run's contigs file, whose lengths bound the 5' ends.
    matrix : bool
        Whether the cool matrix is shifted: the log's ``Nucleosome shift:``
        line, which hicstuff report reads as the matrix's shift, and the
        warning of an estimate that tells none, are written then alone.

    Returns
    -------
    tuple
        The shift; the metadata: nucleosome_shift_bp,
        nucleosome_shift_source (default, auto or user) and, estimated with
        a peak, nucleosome_fragment_length_bp, the lag at which the strand
        cross-correlation peaks; and, with auto, the estimate
        (hicstuff.mnase.ShiftEstimate), else None.
    """

    def log(*args):
        # hicstuff report reads the line as the shift of the matrix
        if matrix:
            logger.info(*args)

    if nucleosome_shift == "default":
        log("Nucleosome shift: %d bp (default for -e mnase -m 5spm).", hmn.DEFAULT_SHIFT)
        metadata = {
            "nucleosome_shift_bp": hmn.DEFAULT_SHIFT,
            "nucleosome_shift_source": "default",
        }
        return hmn.DEFAULT_SHIFT, metadata, None
    if nucleosome_shift != "auto":
        log("Nucleosome shift: %d bp (given by --nucleosome-shift).", nucleosome_shift)
        metadata = {"nucleosome_shift_bp": nucleosome_shift, "nucleosome_shift_source": "user"}
        return nucleosome_shift, metadata, None
    contigs = pd.read_csv(info_contigs, sep="\t", usecols=[0, 1], dtype={"contig": str})
    estimate = hmn.estimate_shift(pairs_file, dict(zip(contigs.contig, contigs.length)))
    metadata = {"nucleosome_shift_bp": estimate.shift, "nucleosome_shift_source": "auto"}
    if estimate.peak is not None:
        metadata["nucleosome_fragment_length_bp"] = estimate.peak
    if estimate.valid:
        log(
            "Nucleosome shift: %d bp (strand cross-correlation peak at %d bp).",
            estimate.shift,
            estimate.peak,
        )
        return estimate.shift, metadata, estimate
    if matrix:
        logger.warning(
            "The strand cross-correlation of the 5' ends of the %d cis pairs %s: the nucleosome "
            "shift is %d bp, half the 146 bp between the 5' ends of the two reads of a "
            "nucleosome, which wraps 147 bp.",
            estimate.pairs,
            _estimate_told(estimate),
            estimate.shift,
        )
    log(
        "Nucleosome shift: %d bp (default, as the strand cross-correlation tells none).",
        estimate.shift,
    )
    return estimate.shift, metadata, estimate


def _balancing_args(balancing_args, threads=1):
    """
    Split `balancing_args` into `cooler balance` arguments, the way a shell
    would, and check them against cooler's own option definitions, so that
    a typo fails before the pipeline runs rather than after.

    Unless `balancing_args` sets it, the number of processes (--nproc) is
    `threads` rather than cooler's default of 8.

    Parameters
    ----------
    balancing_args : str or None
        Extra arguments passed to `cooler balance`.
    threads : int
        Number of processes used to balance, unless set in `balancing_args`.

    Returns
    -------
    list of str
    """
    invalid = f"Invalid balancing arguments {balancing_args!r}"
    try:
        args = shlex.split(balancing_args) if balancing_args else []
    except ValueError as err:  # e.g. an unclosed quote
        raise ValueError(f"{invalid}: {err}") from None
    command = _cooler_command("balance")
    try:
        ctx = command.make_context("cooler balance", args + ["COOL_PATH"])
    except click.ClickException as err:
        raise ValueError(f"{invalid}: {err.format_message()}") from None
    except click.exceptions.Exit:
        # --help: click printed cooler's help and asks to exit
        raise ValueError(f"{invalid}: they ask for help, printed above") from None
    if ctx.get_parameter_source("nproc") is click.core.ParameterSource.DEFAULT:
        args = ["--nproc", str(threads)] + args
    return args


def balance(cool_file, balancing_args, threads=1):
    """
    Balance a *binned* cooler file, every resolution of a .mcool file, with
    `cooler balance`. See: https://github.com/mirnylab/cooler/ for more informations.

    Balancing never stops the pipeline. When `cooler balance` fails at a
    resolution, a warning carrying cooler's error is logged and that
    resolution stays as it was; when the weights it stores did not
    converge, a warning says so. "Matrix balanced" is logged only for the
    resolutions that got weights.

    Parameters
    ----------

    cool_file : str
        Path to an existing binned .(m)cool file.
    balancing_args : str
        Extra arguments passed to `cooler balance` (default: None)
    threads : int
        Number of processes used to balance, unless set in `balancing_args`.

    Returns
    -------
    list of str
        The URIs of the resolutions that hold balancing weights.
    """
    args = _balancing_args(balancing_args, threads)
    command = _cooler_command("balance")
    params = command.make_context("cooler balance", args + ["COOL_PATH"]).params
    # The weight column cooler writes: --name, "weight" by default
    name = params["name"]
    # cooler's process pool starts its workers with Python's default start
    # method. Unless it is fork, every worker imports the script that called
    # hicstuff again (spawn on macOS, forkserver on Linux from Python 3.14),
    # which then fails unless that script guards its code with
    # `if __name__ == "__main__":`. Balance in a new `python -m cooler`
    # process then, whose main module is guarded.
    new_process = params["nproc"] > 1 and multiprocessing.get_start_method() != "fork"
    if cooler.fileops.is_multires_file(cool_file):
        uris = [cool_file + "::" + path for path in cooler.fileops.list_coolers(cool_file)]
    else:
        uris = [cool_file]
    balanced = []
    for uri in uris:
        try:
            what = f"`cooler balance` of {uri}"
            if new_process:
                _run_cooler_program(["balance"], args + [uri], what)
            else:
                _run_cooler(command, args + [uri], what)
        except RuntimeError as err:
            logger.warning("Continuing without balancing: %s", err)
            continue
        with cooler.Cooler(uri).open("r") as grp:
            weights = grp["bins"].get(name)
            # One flag per chromosome with --cis-only or --trans-only
            converged = weights is None or bool(np.all(weights.attrs.get("converged", True)))
        if weights is None:
            # e.g. --stdout, or --convergence-policy discard without convergence
            logger.warning("`cooler balance` stored no %r column in %s.", name, uri)
            continue
        if not converged:
            logger.warning(
                "`cooler balance` did not converge for %s: its %r column is "
                "stored with converged=False.",
                uri,
                name,
            )
        balanced.append(uri)
    if balanced:
        logger.info(
            "Matrix balanced with cooler balance%s.",
            "" if len(balanced) == len(uris) else f" ({len(balanced)} of {len(uris)} resolutions)",
        )
    return balanced


def pairs2matrix(
    pairs_file, mat_file, fragments_file, mat_fmt="graal", threads=1, tmp_dir=None, buffer="2G"
):
    """Generate the matrix by counting the number of occurences of each
    combination of restriction fragments in a pairs file.

    Parameters
    ----------
    pairs_file : str
        Path to a Hi-C pairs file, with frag1 and frag2 columns added.
    mat_file : str
        Path where the matrix will be written.
    fragments_file : str
        Path to the fragments_list.txt file. Used to know total
        matrix size in case some observations are not observed at the end.
    mat_fmt : str
        The format to use when writing the matrix. Can be graal or bg2 format.
    threads : int
        Number of threads to use in parallel.
    tmp_dir : str
        Temporary directory for sorting files. If None given, will use the system default.
    buffer : str
        The memory of the sort (see hicstuff.io.sort_pairs).
    """
    # Number of fragments is N lines in frag list - 1 for the header
    n_frags = sum(1 for line in open(fragments_file)) - 1
    frags = pd.read_csv(fragments_file, delimiter="\t")

    def write_mat_entry(frag1, frag2, contacts):
        """Write a single sparse matrix entry in either graal or bg2 format"""
        if mat_fmt == "graal":
            mat.write("\t".join(map(str, [frag1, frag2, contacts])) + "\n")
        elif mat_fmt == "bg2":
            frag1, frag2 = int(frag1), int(frag2)
            mat.write(
                "\t".join(
                    map(
                        str,
                        [
                            frags.chrom[frag1],
                            frags.start_pos[frag1],
                            frags.end_pos[frag1],
                            frags.chrom[frag2],
                            frags.start_pos[frag2],
                            frags.end_pos[frag2],
                            contacts,
                        ],
                    )
                )
                + "\n"
            )

    pre_mat_file = mat_file + ".pre.pairs"
    hio.sort_pairs(
        pairs_file,
        pre_mat_file,
        keys=["frag1", "frag2"],
        threads=threads,
        tmp_dir=tmp_dir,
        buffer=buffer,
    )
    header_size = len(hio.get_pairs_header(pre_mat_file))
    with open(pre_mat_file) as pairs, open(mat_file, "w") as mat:
        # Skip header lines
        for _ in range(header_size):
            next(pairs)
        prev_pair = None  # Pairs identified by [frag1, frag2]
        n_occ = 0  # Number of occurences of each frag combination
        n_nonzero = 0  # Total number of nonzero matrix entries
        n_pairs = 0  # Total number of pairs entered in the matrix
        pairs_reader = csv.reader(pairs, delimiter="\t")
        # First line contains nrows, ncols and number of nonzero entries.
        # Number of nonzero entries is unknown for now
        if mat_fmt == "graal":
            mat.write("\t".join(map(str, [n_frags, n_frags, "-"])) + "\n")
        for pair in pairs_reader:
            # Fragment ids are field 8 and 9
            curr_pair = [pair[7], pair[8]]
            # Increment number of occurences for fragment pair
            if prev_pair == curr_pair:
                n_occ += 1
            # Write previous pair and start a new one
            else:
                if n_occ > 0:
                    write_mat_entry(prev_pair[0], prev_pair[1], n_occ)
                    n_nonzero += 1
                    n_pairs += n_occ
                prev_pair = curr_pair
                n_occ = 1
        # Write the last value
        if n_occ > 0:
            write_mat_entry(prev_pair[0], prev_pair[1], n_occ)
            n_nonzero += 1
            n_pairs += n_occ

    # Edit header line to fill number of nonzero entries inplace in graal header
    if mat_fmt == "graal":
        with open(mat_file) as mat, open(pre_mat_file, "w") as tmp_mat:
            header = mat.readline()
            header = header.replace("-", str(n_nonzero))
            tmp_mat.write(header)
            st.copyfileobj(mat, tmp_mat)
        # Replace the matrix file with the one with corrected header
        os.rename(pre_mat_file, mat_file)
    else:
        os.remove(pre_mat_file)

    logger.info(
        "%d pairs used to build a contact map of %d bins with %d nonzero entries.",
        n_pairs,
        n_frags,
        n_nonzero,
    )


def check_tool(name):
    """Check whether `name` is on PATH and marked as executable."""

    return which(name) is not None


#: Characters that make an input of ``hicstuff pipeline`` a glob pattern
_GLOB_CHARS = re.compile(r"[*?[]")


def expand_inputs(arg):
    """The files that an input argument of ``hicstuff pipeline`` names.

    An argument that is a path that exists is that file, whatever characters
    its name holds. Otherwise, it is a comma-separated list of paths, each of
    which may be a glob pattern (with ``*``, ``?`` or ``[...]``), replaced by
    the files it matches, sorted by name.

    Parameters
    ----------
    arg : str
        A path, comma-separated paths, or glob patterns.

    Returns
    -------
    list of str
        The paths of the files, in the order given.

    Raises
    ------
    ValueError
        If a pattern matches no file, or a list holds an empty item.

    Examples
    --------
    >>> expand_inputs("lane1_R1.fq.gz,lane2_R1.fq.gz")
    ['lane1_R1.fq.gz', 'lane2_R1.fq.gz']
    """
    if os.path.exists(arg):
        return [arg]
    files = []
    for item in arg.split(","):
        if not item:
            raise ValueError(f"Empty path in the input list {arg!r}.")
        if _GLOB_CHARS.search(item) is None:
            files.append(item)
            continue
        matches = sorted(glob.glob(item))
        if not matches:
            raise ValueError(f"No file matches the input pattern {item!r}.")
        files.extend(matches)
    return files


def split_inputs(args, start_stage="fastq"):
    """The R1 and R2 files given by the input arguments of ``hicstuff pipeline``.

    Each argument is expanded by :func:`expand_inputs`. From fastq or BAM
    files, two arguments are the R1 files and the R2 files. More arguments,
    as the shell gives them for unquoted glob patterns such as
    ``lib1_*_R1.fq.gz lib1_*_R2.fq.gz``, must be even in number: the first
    half are the R1 files, the second half the R2 files. From pairs, every
    argument is a pairs file.

    Parameters
    ----------
    args : list of str
        The input arguments, as given on the command line.
    start_stage : str
        The start stage of the pipeline: "fastq", "bam", "pairs" or
        "pairs_idx".

    Returns
    -------
    tuple of (list of str, list of str)
        The R1 files and the R2 files, in matching order; the files and an
        empty list from pairs, or from a single argument.

    Raises
    ------
    ValueError
        If the R1 and R2 files cannot be told apart, or an argument names no
        file (see :func:`expand_inputs`).

    Examples
    --------
    >>> split_inputs(["a_R1.fq.gz,b_R1.fq.gz", "a_R2.fq.gz,b_R2.fq.gz"])
    (['a_R1.fq.gz', 'b_R1.fq.gz'], ['a_R2.fq.gz', 'b_R2.fq.gz'])
    >>> split_inputs(["a_R1.fq.gz", "b_R1.fq.gz", "a_R2.fq.gz", "b_R2.fq.gz"])
    (['a_R1.fq.gz', 'b_R1.fq.gz'], ['a_R2.fq.gz', 'b_R2.fq.gz'])
    """
    args = list(args)
    if start_stage in ("pairs", "pairs_idx"):
        return [f for arg in args for f in expand_inputs(arg)], []
    if len(args) > 2 and len(args) % 2:
        raise ValueError(
            f"{len(args)} input files: give the R1 files, then the R2 files, as many of each."
        )
    half = max(len(args) // 2, 1)
    forward = [f for arg in args[:half] for f in expand_inputs(arg)]
    reverse = [f for arg in args[half:] for f in expand_inputs(arg)]
    return forward, reverse


def _enzymes_of_run(for_files, rev_files, from_reads, filter_events=False):
    """What a run given no enzyme cuts the genome with, as -e takes it, and the
    inference it made (hicstuff.enzyme), or None: the enzymes its first reads
    tell, or chunks of DEFAULT_CHUNK bp when none stands out, or when the run
    does not start from reads (from_reads). Logged, after the log's header;
    exits on reads that cannot be read, and when filter_events (-f), which
    needs an enzyme, has none."""
    if not from_reads:
        logger.info(
            "--enzyme not specified, and the run does not start from reads, which would tell its "
            "enzymes: the genome is cut into chunks of %d bp.",
            DEFAULT_CHUNK,
        )
        return DEFAULT_CHUNK, None
    logger.info(
        "--enzyme not specified: inferring the restriction enzymes from the reads "
        "(see hicstuff enzyme)."
    )
    try:
        inference = hce.infer(hce.read_sample(for_files, rev_files))
    except ValueError as error:
        logger.error("The enzymes of the reads cannot be inferred: %s", error)
        sys.exit(1)
    hce.log_summary(inference)
    if inference.enzymes:
        return inference.found, inference
    if filter_events:
        logger.error(
            "Filtering 3C events (-f) needs a restriction enzyme: none stands out in the reads. "
            "Give it with -e."
        )
        sys.exit(1)
    logger.warning(
        "The genome is cut into chunks of %d bp instead. Give the enzymes with -e, or test "
        "every commercial enzyme with hicstuff enzyme -c all.",
        DEFAULT_CHUNK,
    )
    return DEFAULT_CHUNK, inference


def _input_files(value):
    """The list of files an input of full_pipeline gives: None, a path, or a
    list of paths."""
    if value is None:
        return []
    if isinstance(value, (str, os.PathLike)):
        return [os.fspath(value)]
    return [os.fspath(path) for path in value]


def _is_gzip(path):
    """Whether a file starts as a gzip file."""
    with open(path, "rb") as handle:
        return handle.read(2) == b"\x1f\x8b"


def _first_read_name(path):
    """The name of the first read of a fastq file, without the /1 or /2 that
    some files end it with, or None if the file holds no read."""
    with hio.read_compressed(path) as handle:
        header = handle.readline()
    if not header.startswith("@"):
        return None
    fields = header[1:].split(maxsplit=1)
    if not fields:
        return None
    return re.sub(r"/[12]$", "", fields[0])


def _first_bam_name(path):
    """The name of the first read of a BAM file, without the /1 or /2 that
    some aligners end it with, or None if the file holds no read."""
    with ps.AlignmentFile(path, "rb", check_sq=False) as bam:
        read = next(bam, None)
    return None if read is None else hio.strip_mate_suffix(read.query_name)


def _first_pair_name(path):
    """The read name of the first pair of a pairs file, plain or compressed,
    as the csv module reads it, or None if the file holds no pair."""
    with hio.read_compressed(path) as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            return next(csv.reader([line], delimiter="\t"))[0]
    return None


#: The first read name of an input file, by start stage.
_FIRST_NAME = {
    "fastq": _first_read_name,
    "bam": _first_bam_name,
    "pairs": _first_pair_name,
    "pairs_idx": _first_pair_name,
}


def _check_umis(files, start_stage="fastq"):
    """Check that the reads of the input files of a run carry a UMI, which
    PCR duplicate removal by UMI reads at the end of their names (see
    hicstuff.io.read_umi): the first read of each file must carry one. Files
    that do not exist, hold no read or cannot be read are left to the checks
    that tell them.

    Parameters
    ----------
    files : list of str
        The input files: fastq, BAM or pairs files, as start_stage says.
    start_stage : str
        The start stage of the run: "fastq", "bam", "pairs" or "pairs_idx".

    Raises
    ------
    ValueError
        If the first read of a file carries no UMI.
    """
    first_name = _FIRST_NAME[start_stage]
    for path in files:
        if not os.path.isfile(path):
            continue
        try:
            name = first_name(path)
        except (OSError, EOFError, ValueError, zlib.error):
            # Not a file of the start stage, or a damaged one: the checks
            # that read it whole tell it
            continue
        if name is not None and hio.read_umi(name) is None:
            raise ValueError(
                f"--umi removes PCR duplicates by UMI, but the reads of {path} carry none: its "
                f"first read is named {name}. The UMI ends the read name: {hio._UMI_FORMATS}. "
                "Leave out --umi to remove the duplicates by coordinates alone (-D)."
            )


def check_fastq_pairs(forward, reverse):
    """Check that several pairs of fastq files can be read as one library.

    Every file must exist and be given once, and the R1 and R2 files of each
    pair must start with the same read: Illumina names both mates of a read
    pair alike, with an optional /1 or /2.

    Parameters
    ----------
    forward : list of str
        The R1 files.
    reverse : list of str
        The R2 files, in the order of their R1 files.

    Raises
    ------
    ValueError
        If a file is missing or given twice, or the files of a pair do not
        start with the same read.
    """
    files = forward + reverse
    missing = [path for path in files if not os.path.exists(path)]
    if missing:
        raise ValueError(f"Input file not found: {', '.join(missing)}")
    seen = {}
    for path in files:
        real = os.path.realpath(path)
        if real in seen:
            raise ValueError(f"Input file given twice: {seen[real]} and {path}.")
        seen[real] = path
    for fq1, fq2 in zip(forward, reverse):
        name1, name2 = _first_read_name(fq1), _first_read_name(fq2)
        if name1 != name2:
            raise ValueError(
                f"{fq1} and {fq2} are not the R1 and R2 files of the same reads: they start "
                f"with reads {name1} and {name2}. Give the R1 files, then the R2 files, in "
                "the same order."
            )


def concatenate_fastq(files, out_file):
    """Concatenate fastq files into one, gzip-compressed if any of them is.

    The gzip files are copied as they are, which makes a valid gzip file of
    several members, read as one by Python, htslib and the aligners. With a
    gzip file among them, the plain files are compressed; otherwise the
    output is a plain file. A plain file that does not end with a newline
    gets one.

    Parameters
    ----------
    files : list of str
        The fastq files, plain or gzip-compressed, in the order to write them.
    out_file : str
        Path of the concatenated file.
    """
    gzipped = [_is_gzip(path) for path in files]
    with open(out_file, "wb") as out:
        for path, is_gzip in zip(files, gzipped):
            with open(path, "rb") as src:
                if is_gzip:
                    st.copyfileobj(src, out, 1 << 20)
                elif any(gzipped):
                    # A temporary file, read again soon: compressed fast
                    with gzip.GzipFile(fileobj=out, mode="wb", compresslevel=1) as dst:
                        _copy_lines(src, dst)
                else:
                    _copy_lines(src, out)


def _copy_lines(src, dst):
    """Copy a text file, adding the newline it may lack at its end."""
    last = b""
    for block in iter(lambda: src.read(1 << 20), b""):
        dst.write(block)
        last = block[-1:]
    if last not in (b"", b"\n"):
        dst.write(b"\n")


def full_pipeline(
    genome,
    input1,
    input2=None,
    aligner=None,
    centromeres=None,
    exclude=None,
    circular=False,
    distance_law=False,
    enzyme=None,
    filter_events=False,
    force=False,
    mapping="normal",
    mat_fmt=None,
    binning=0,
    zoomify=None,
    balancing_args=None,
    min_qual=30,
    min_size=0,
    no_cleanup=False,
    out_dir=None,
    pcr_duplicates=False,
    plot=False,
    prefix=None,
    read_len=None,
    remove_centros=None,
    start_stage="fastq",
    threads=1,
    tmp_dir=None,
    skip_count=False,
    aligner_backend=None,
    cmd=None,
    report=True,
    sequences=True,
    nucleosome_shift="default",
    sort_buffer="2G",
    nucleosome_tracks=True,
    orientation_maps=True,
    umi=False,
):
    """
    Run the whole hicstuff pipeline. Starting from fastq files and a genome to
    obtain a contact matrix.

    Parameters
    ----------
    genome : str
        Path to the bowtie2/bwa index prefix if using bowtie2/bwa or to the genome
        in fasta format if using minimap2.
    input1 : str or list of str
        Path to the Hi-C reads in fastq format (forward), the aligned Hi-C reads
        in BAM format, or the pairs file, depending on the value of start_stage.
        From fastq, a list of files: the R1 files of several pairs of fastq
        files (lanes or runs of a library), read as one library.
    input2 : str or list of str
        Path to the Hi-C reads in fastq format (reverse), the aligned Hi-C reads
        in BAM format, or None, depending on the value of start_stage. From
        fastq, a list of files: the R2 files, in the order of their R1 files.
        Each pair must start with the same read; the R1 files are concatenated
        in the temporary directory, as are the R2 files, and aligned as one
        pair of files.
    binning : int or str
        The bins of the cool or metacool matrix: 0, the default, for one bin
        per fragment; a bin size in bp; or the path of a BED file of bins, tab
        separated, without a header line, whose bins on the contigs of the
        matrix are its bins, those of each contig tiling it from 0 to its end
        (see read_bins). The pairs are binned from their positions. Checked
        before the run starts (see parse_binning), and a BED file against the
        genome, before the reads are aligned.
    zoomify : bool or None
        Whether to zoomify a cool matrix binned at a bin size into a
        multi-resolution .mcool. None, the default, zoomifies it, and is
        ignored where zoomify does not apply: a metacool matrix, which is
        neither zoomified nor balanced, and the bins of a BED file, which give
        no bin size. True is refused there.
    balancing_args : str
        Extra arguments passed to `cooler balance` (default: None), which
        balances a binned cool matrix. Refused with metacool and none, but
        blank.
    enzyme : int, str or None
        The restriction enzyme, or several separated by commas (DpnII,HinfI),
        or a fragment size in bp; mnase or dnase, in any case, cut the genome
        into chunks of 100 bp, the log's header naming the nuclease, in lower
        case. A metacool matrix stores the enzymes in its
        metadata (see pairs2metacool). None, the default, infers them from
        the first reads, as hicstuff enzyme does (hicstuff.enzyme): the log's
        header has an empty enzyme, its first lines a summary of what the
        reads tell, and the run's report the whole of it. When none stands
        out, or the run does not start from reads, the genome is cut into
        chunks of DEFAULT_CHUNK bp.
    circular : bool
        Use if the genome is circular.
    out_dir : str or None
        Path where output files should be written. Current directory by default.
    tmp_dir : str or None
        Path where temporary files will be written. Creates a "tmp" folder in
        out_dir by default.
    plot : bool
        Whether plots should be generated at different steps of the pipeline.
        Plots are saved in a "plots" directory inside out_dir.
    min_qual : int
        Minimum mapping quality required to keep a pair of Hi-C reads.
    min_size : int
        Minimum contig size required to keep it. Shorter contigs are left out
        of the fragments list, and pairs with a mate on one of them are
        discarded.
    threads : int
        Number of threads to use for parallel operations.
    no_cleanup : bool
        Whether temporary files should be deleted at the end of the pipeline.
    mapping : str
        normal|iterative|cutsite|5spm. Use normal, iterative, cutsite or 5spm
        mapping. "normal": Normal alignement. "iterative": Truncates and extends
        reads until unambiguous alignment. "cutsite": Digest reads at religation
        sites and build new pairs from the fragments created. "5spm": Align the
        mates with ``bwa mem -5SPM``, which makes the 5'-most alignment of a read
        its primary one, as the 4DN, Juicer and Arima pipelines do; it aligns
        with bwa, in-process with pybwa unless aligner_backend says otherwise.
        The pairs of mode 5spm record each mate at its aligned 5' end, those of
        the other modes at the leftmost base of its alignment.
    filter_events : bool
        Filter spurious or uninformative 3C events. Requires a restriction
        enzyme, given or inferred from the reads: a fragment size, mnase or
        dnase (in any case), which cut at no site, raise ValueError before
        the run writes anything.
    force : bool
        If True, overwrite existing files with the same name as output.
    prefix : str or None
        Choose a common name for output files instead of default graal names.
    start_stage : str
        Step at which the pipeline should start. Can be "fastq", "bam", "pairs"
        or "pairs_idx". With starting from bam allows to skip alignment and start
        from named-sorted bam files. With
        "pairs", a single pairs file is given as input, and with "pairs_idx", the
        pairs in the input must already be attributed to fragments and fragment
        attribution is skipped.
    mat_fmt : str or None
        Select the output matrix format. Can be either "bg2" for the
        bedgraph2 format, "cool" for Mirnylab's cool format, "metacool" for
        metacooler's cool format for metagenomes, with one bin per fragment
        or the bins of binning, but neither zoomified nor balanced, graal for
        a plain text COO format compatible with Koszullab's instagraal
        software, or "none" for no matrix: the run ends with its pairs file,
        which tools that build their own contact maps read (metaTOR,
        metacooler). Options of the cool matrix are refused with metacool,
        zoomify True and balancing_args that is not blank, and with none,
        binning other than 0, and balancing_args and exclude that are not
        blank; zoomify True is refused with the bins of a BED file too. None,
        the default, writes a cool matrix, or a metacool matrix,
        with a warning, when it holds MANY_CONTIGS contigs or more (those that
        min_size and exclude keep), with or without binning: then zoomify True
        and balancing_args that is not blank raise DefaultMatrixError, once
        the genome is read, before the reads are aligned.
    aligner : str
        Read alignment software to use. Can be either "minimap2", "bwa" or
        "bowtie2". Defaults to bowtie2, and to bwa in mapping mode 5spm, which
        only aligns with bwa.
    pcr_duplicates : bool
        If True, PCR duplicates will be filtered based on genomic positions.
        Pairs where both reads have exactly the same coordinates are considered
        duplicates and only one of those will be conserved. umi sets it.
    distance_law : bool
        If True, generates a distance law file with the values of the probabilities
        to have a contact between two distances for each chromosomes or arms if the
        file with the positions has been given. The values are not normalized, or
        averaged.
    centromeres : None or str
        If not None, path of file with Positions of the centromeres separated by a
        space and in the same order than the chromosomes.
    exclude : None or str
        If not None, the name of the chromosomes to remove (e.g. "2u,chrM")
    read_len : int
        Maximum read length to expect in the fastq file. Optionally used in iterative
        alignment mode. Estimated from the first read by default. Useful if input fastq
        is a composite of different read lengths.
    remove_centros : None or int
        If the distance law is computed, this is the number of kb that will be removed
        around the centromere position given by in the centromere file.
    skip_count : bool
        If True, skip counting reads in the input FASTQ files. Useful for very
        large files where counting is slow.
    aligner_backend : str
        How bwa runs: "binary" (the bwa program), "python" (in-process with
        pybwa) or "auto". None reads the environment variable
        HICSTUFF_ALIGNER_BACKEND, and is auto if it is not set. auto runs the
        bwa program if it is on PATH and pybwa otherwise, and in mapping mode
        5spm pybwa first.
    cmd : str
        The command line that ran the pipeline, written to the log header after
        the date. None leaves it out.
    report : bool
        Write the report of the run at its end, in out_dir:
        <prefix>.report.txt, <prefix>.report_mqc.yaml and
        <prefix>.report.html, or hicstuff.report.* without a prefix (see
        hicstuff.report). An existing report is refused when the run starts,
        as its other outputs are, unless force is set.
    sequences : bool
        Whether a metacool matrix stores the bases of the contigs of its
        matrix, read from the genome (see pairs2metacool), so that metaTOR
        and metacooler read them without the genome; False stores the md5 of
        each alone, which names the genome without holding it. Unused with
        the other formats given; with the default format, False raises
        DefaultMatrixError when it is cool, which stores no sequences, once
        the genome is read, before the reads are aligned.
    nucleosome_shift : str, int or None
        How far each mate of an MNase library (Micro-C) is moved towards the
        dyad of its nucleosome, by strand, when the cool matrix is built:
        "default", "auto", "none" (or None, or 0), or a number of bp up to
        hicstuff.mnase.MAX_SHIFT (see hicstuff.mnase). "default", the
        default, is hicstuff.mnase.DEFAULT_SHIFT, 73 bp, in a run given
        enzyme mnase in mapping mode 5spm, and shifts nothing in other runs;
        "auto" estimates the shift from the final pairs of such a run, and
        shifts nothing in other runs either; a number shifts the pairs of any
        run in mapping mode 5spm, whose pairs record the 5' ends of the
        mates, and raises ValueError in the other modes, before the run
        writes anything. The shift, its source (default, auto or user) and
        the peak it was estimated from are stored in the metadata of the
        cool matrix (nucleosome_shift_bp, nucleosome_shift_source and
        nucleosome_fragment_length_bp). The pairs files keep the positions as
        aligned, and graal, bg2 and metacool matrices are not shifted.
    sort_buffer : str
        The memory of each sort of the pairs: a number and a unit (b, K, M, G
        or T, kibibytes by default), or a percentage of the physical memory
        (50%), as sort -S takes it (see hicstuff.io.sort_pairs). Pairs that do
        not fit are sorted in parts, written to tmp_dir, then merged. Checked
        before the run writes anything.
    nucleosome_tracks : bool
        Whether a run with a nucleosome shift writes the tracks and calls of
        its nucleosomes, from its final pairs, at that shift, whatever its
        matrix (see hicstuff.nucleosomes): <prefix>.nucleosome_positions.bw,
        <prefix>.nucleosome_coverage.bw and <prefix>.nucleosomes.bed, in
        out_dir, or without a prefix nucleosome_positions.bw, … A run
        without a shift writes none, and neither does a run whose shift auto
        falls back on the default, without a peak of the strand
        cross-correlation, as a library without nucleosomes leaves it: the
        log says so. Existing files are refused when the run starts, unless
        force is set.
    orientation_maps : bool
        Whether a run whose matrix is cool writes three more cool matrices
        beside it, its orientation maps, of the pairs of each orientation
        (ORIENTATION_MAPS): same strand (++ and --), inward (+-) and outward
        (-+), as the pairs record the strands of their mates, the mate first
        in the genome first. They have the bins of the cool matrix, are
        zoomified as it is, and shifted as it is (nucleosome_shift), but not
        balanced; they are built from the pairs before filter_events, their
        PCR duplicates removed with pcr_duplicates: <prefix>.same_strand.mcool,
        <prefix>.inward.mcool and <prefix>.outward.mcool, or .cool for a
        matrix that is not zoomified, and without a prefix
        abs_fragments_contacts_weighted.same_strand.mcool, … Existing files
        are refused when the run starts, unless force is set.
    umi : bool
        Whether the PCR duplicates are removed by UMI (see filter_pcr_dup),
        which sets pcr_duplicates: pairs at the same coordinates are
        duplicates only if they carry the same UMI at the end of their read
        names, @<read>_<UMI> as umi_tools extract and autobcl2fastq write it,
        or @<read>:<UMI> as BCL Convert does (see hicstuff.io.read_umi). The
        first read of each input file must carry one: ValueError otherwise,
        before the run writes anything.
    """
    # PCR duplicates removed by UMI are PCR duplicates removed
    pcr_duplicates = pcr_duplicates or umi
    if mapping == "5spm":
        if aligner not in (None, "bwa"):
            msg = (
                f"Mapping mode 5spm aligns with bwa mem -5SPM, not with {aligner}: "
                "leave out the aligner, or set it to bwa."
            )
            logger.error(msg)
            raise ValueError(msg)
        aligner = "bwa"
    elif aligner is None:
        aligner = "bowtie2"
    if aligner_backend is not None and aligner != "bwa" and aligner_backend.lower() == "python":
        msg = f"pybwa runs bwa only: --aligner-backend python cannot align with {aligner}."
        logger.error(msg)
        raise ValueError(msg)
    if aligner not in ("bowtie2", "minimap2", "bwa"):
        logger.error("Incompatible aligner software, choose bowtie2, minimap2 or bwa.")
        raise ValueError("aligner should be either bowtie2, minimap2 or bwa.")
    if mat_fmt is not None and mat_fmt not in MATRIX_FORMATS:
        msg = f"Unknown matrix format {mat_fmt!r}: choose graal, bg2, cool, metacool or none."
        logger.error(msg)
        raise ValueError(msg)
    # The uncuts and loops of filtering are those of restriction fragments
    if filter_events and _cuts_at_no_site(enzyme):
        logger.error(FILTER_NEEDS_SITES)
        raise ValueError(FILTER_NEEDS_SITES)
    # The options of the cool matrix that metacool and none refuse, then the
    # binning, a bin size or a BED file of bins, which is read: all before the
    # run writes anything.
    cool_only = _cool_only_options(mat_fmt, binning, zoomify, balancing_args, exclude)
    if cool_only:
        msg = _refused_options_message(mat_fmt, cool_only)
        logger.error(msg)
        raise ValueError(msg)
    try:
        binning = parse_binning(binning)
        bins_file = binning if isinstance(binning, str) else None
        bins = read_bins(bins_file) if bins_file else None
    except ValueError as err:
        logger.error(str(err))
        raise
    # With the default format too: metacool, from MANY_CONTIGS contigs, would
    # refuse zoomify as well
    if mat_fmt in ("cool", None) and bins_file and zoomify:
        msg = _zoomify_refused_message(bins_file)
        logger.error(msg)
        raise ValueError(msg)
    # None is cool, or metacool with many contigs
    if mat_fmt in ("cool", None):
        try:
            import cooler
        except ImportError:
            logger.error(
                "The cooler package is require to return matrix in cool format, please install it first."
            )
            raise ImportError("The cooler package is required.") from None
        if _binned(binning):
            # Fail now on invalid balancing arguments, not after the alignment
            _balancing_args(balancing_args)
    # A nucleosome shift moves the 5' ends of the mates, which the pairs of
    # mapping mode 5spm alone record
    try:
        nucleosome_shift = hmn.parse_shift(nucleosome_shift)
    except ValueError as err:
        logger.error(str(err))
        raise
    if nucleosome_shift not in ("default", "auto", 0) and mapping != "5spm":
        msg = hmn.shift_needs_five_prime(nucleosome_shift)
        logger.error(msg)
        raise ValueError(msg)
    # The sorts of the pairs come after the alignment: their memory is checked
    # now
    try:
        hio._sort_buffer_bytes(sort_buffer)
    except ValueError as err:
        logger.error(str(err))
        raise
    # mnase and dnase, in any case, cut the genome into chunks: the log's
    # header names the nuclease, the line after it the chunks
    nuclease = None
    if isinstance(enzyme, str) and enzyme.strip().lower() in hmn.NUCLEASES:
        nuclease = enzyme = enzyme.strip().lower()

    # Pipeline can start from 3 input types
    start_time = datetime.now()
    stages = {"fastq": 0, "bam": 1, "pairs": 2, "pairs_idx": 3}
    stage_name, start_stage = start_stage, stages[start_stage]

    # Check if the genome is an index or fasta file
    idx = hio.check_fasta_index(genome, mode=aligner)
    is_fasta = hio.check_is_fasta(genome)
    # The genome is a fasta file, or the prefix of a bowtie2 or bwa index from
    # which its sequence is read, for the digestion and the fragments.
    # minimap2 reads a fasta file only.
    if not (is_fasta or (idx is not None and aligner != "minimap2")):
        logger.error(
            "The genome must be a fasta file, or the prefix of a %s index: %s",
            "bowtie2 or bwa" if aligner == "minimap2" else aligner,
            genome,
        )
        sys.exit(1)
    # Check that the third parties the run uses can be run: the aligner only
    # aligns reads from fastq files. bwa runs as a program or in-process.
    backend = None
    if start_stage == 0:
        if aligner == "bwa":
            backend = hbm.resolve_backend(aligner_backend, prefer_python=mapping == "5spm")
        if backend != "python":
            hio.require_tools(
                hio.alignment_tools(aligner, idx),
                f"to align the reads of start stage {stage_name}",
                alternative=(
                    "run with -a bwa, which aligns in-process with pybwa"
                    if aligner != "bwa" and hbm.pybwa_version() is not None
                    else None
                ),
            )
    if aligner == "bowtie2" and not is_fasta:
        hio.require_tools(
            ["bowtie2-inspect"], f"to extract the genome sequence from the bowtie2 index {idx}"
        )

    # Check if the number of input files is correct
    for_files, rev_files = _input_files(input1), _input_files(input2)
    if start_stage <= 1:
        if not for_files or not rev_files:
            logger.error("You must provide 2 input files when --start-stage is fastq or bam.")
            sys.exit(1)
        if len(for_files) != len(rev_files):
            logger.error(
                "%d R1 files and %d R2 files: each R1 file needs its R2 file.",
                len(for_files),
                len(rev_files),
            )
            sys.exit(1)
        if start_stage == 1 and len(for_files) > 1:
            logger.error(
                "Several pairs of input files are read from fastq only: give one BAM file per mate."
            )
            sys.exit(1)
    else:
        if rev_files or len(for_files) != 1:
            logger.error(
                "You must provide a single input file when --start-stage is pairs or pairs_idx."
            )
            sys.exit(1)
    # Filtering 3C events needs an enzyme, which a run given none infers from
    # its reads (_enzymes_of_run)
    if enzyme is None and filter_events and start_stage > 0:
        logger.error(
            "Filtering 3C events (-f) needs a restriction enzyme: the run does not start from "
            "reads, which would tell it. Give it with -e."
        )
        sys.exit(1)
    # Several pairs of fastq files are concatenated into one pair of files
    several_pairs = len(for_files) > 1
    if several_pairs:
        try:
            check_fastq_pairs(for_files, rev_files)
        except ValueError as error:
            logger.error(str(error))
            sys.exit(1)
    # PCR duplicates removed by UMI need reads that carry one: the first read
    # of each input file tells it, before the run writes anything
    if umi:
        try:
            _check_umis(for_files + rev_files, stage_name)
        except ValueError as error:
            logger.error(str(error))
            raise
    input1 = ",".join(for_files)
    input2 = ",".join(rev_files) if rev_files else None
    # Remember whether fragments_file has been generated during this run
    fragments_updated = False

    if out_dir is None:
        out_dir = os.getcwd()

    if tmp_dir is None:
        tmp_dir = join(out_dir, "tmp")

    os.makedirs(out_dir, exist_ok=True)
    os.makedirs(tmp_dir, exist_ok=True)

    # Define figures output paths
    if plot:
        fig_dir = join(out_dir, "plots")
        os.makedirs(fig_dir, exist_ok=True)
        if prefix:
            frag_plot = join(fig_dir, prefix + "_frags_hist.pdf")
            dist_plot = join(fig_dir, prefix + "_event_distance.pdf")
            pie_plot = join(fig_dir, prefix + "_event_distribution.pdf")
            distance_law_plot = join(fig_dir, prefix + "_distance_law.pdf")
        else:
            frag_plot = join(fig_dir, "frags_hist.pdf")
            dist_plot = join(fig_dir, "event_distance.pdf")
            pie_plot = join(fig_dir, "event_distribution.pdf")
            distance_law_plot = join(fig_dir, "distance_law.pdf")
        matplotlib.use("Agg")
    else:
        fig_dir = None
        dist_plot = pie_plot = frag_plot = None

    # Use current time for logging and to identify files
    now = time.strftime("%Y%m%d%H%M%S")

    def _tmp_file(fname):
        if prefix:
            fname = prefix + "." + fname
        full_path = join(tmp_dir, fname)
        if not force and os.path.exists(full_path):
            raise OSError(f"Temporary file {full_path} already exists. Use --force to overwrite")
        return full_path

    def _out_file(fname):
        if prefix:
            fname = prefix + "." + fname
        full_path = join(out_dir, fname)
        if not force and os.path.exists(full_path):
            raise OSError(f"Output file {full_path} already exists. Use --force to overwrite")

        return full_path

    # Define temporary file names
    log_file = _out_file("hicstuff_" + now + ".log")
    # The report, written at the end of the run: one that exists is refused
    # now, as the other outputs are, rather than once the run is done
    if report:
        for path in hrep.report_paths(out_dir, prefix or hrep.UNNAMED):
            if not force and os.path.lexists(path):
                raise OSError(f"Output file {path} already exists. Use --force to overwrite")
    # The nucleosomes' tracks and calls, of a run with a nucleosome shift: those
    # that exist are refused now too
    nucleosome_files = None
    if nucleosome_tracks and _has_nucleosome_shift(nucleosome_shift, nuclease, mapping):
        nucleosome_files = {
            name: _out_file(name) for name in (hnu.POSITIONS, hnu.COVERAGE, hnu.CALLS)
        }
    bam1 = _tmp_file("for.bam")
    bam2 = _tmp_file("rev.bam")
    pairs = _tmp_file("valid.pairs")
    pairs_idx = _tmp_file("valid_idx.pairs")
    pairs_filtered = _tmp_file("valid_idx_filtered.pairs")
    pairs_pcr = _tmp_file("valid_idx_pcrfree.pairs")
    reads_cat = []
    if several_pairs:
        reads_cat = [
            _tmp_file(f"{mate}.fq.gz" if any(map(_is_gzip, files)) else f"{mate}.fq")
            for mate, files in (("for", for_files), ("rev", rev_files))
        ]

    # Enable file logging
    hcl.set_file_handler(log_file)
    # The logs of bwa in-process, or in mapping mode 5spm, name the aligner;
    # other runs log what they did before these existed. The header's enzyme
    # is the one the run was given: none, for a run that infers them.
    generate_log_header(
        log_file,
        input1,
        input2,
        genome,
        enzyme,
        aligner=(
            hbm.describe(backend, five_spm=mapping == "5spm")
            if backend == "python" or mapping == "5spm"
            else None
        ),
        cmd=cmd,
    )
    # The enzymes, when the run was given none: those its first reads tell,
    # or chunks of DEFAULT_CHUNK bp. Its log says which, after its header.
    inference = None
    if nuclease is not None:
        logger.info("Enzyme is '%s', setting chunk size to %d bp.", nuclease, hmn.NUCLEASE_CHUNK)
        enzyme = hmn.NUCLEASE_CHUNK
    if enzyme is None:
        enzyme, inference = _enzymes_of_run(
            for_files, rev_files, from_reads=start_stage == 0, filter_events=filter_events
        )
    # sanitize enzyme
    enzyme = str(enzyme)

    # The genome has two roles: fasta is the file its sequences are read from
    # (digestion, fragments), index the prefix of the aligner's index. What
    # this run writes from the genome goes to a directory of its own, which
    # cleanup removes: the sequence read from an index without fasta, the
    # index built from a fasta file without one, or the files pybwa loads.
    # Nothing is written next to the genome, and a fasta file is not copied.
    genome_dir = None
    if (start_stage == 0 and (backend == "python" or idx is None)) or not is_fasta:
        genome_dir = hio.generate_temp_dir(tmp_dir)
    if is_fasta:
        fasta = genome
    elif aligner == "bwa":
        # A bwa index without fasta: its .pac file holds the sequence
        fasta = join(genome_dir, "genome.fa.gz")
        with gzip.open(fasta, "wb", compresslevel=6) as dst:
            hbm.write_fasta(idx, dst)
    else:
        # A bowtie2 index without fasta: bowtie2-inspect reads the sequence
        fasta = join(genome_dir, "genome.fa.gz")
        bt2fa = sp.Popen(
            ["bowtie2-inspect", idx],
            stdout=sp.PIPE,
            stderr=sp.PIPE,
        )
        # At gzip's default level, as `gzip -c` compressed it
        with gzip.open(fasta, "wb", compresslevel=6) as dst:
            st.copyfileobj(bt2fa.stdout, dst, 1 << 20)
        _, bt2err = bt2fa.communicate()
        # bowtie2-inspect still has return code 0 when crashing, need to
        # actively look for error in stderr
        if re.search(r"[Ee]rror", bt2err.decode()):
            logger.error(bt2err)
            logger.error(
                "bowtie2-inspect has failed, make sure you provided "
                "the path to the bowtie2 index without the extension."
            )
            sys.exit(1)

    # Check for spaces in fasta headers and issue error if found, and count
    # the contigs of the matrix (those --size and --exclude keep), before an
    # index is built: the default format follows from it, and its warnings
    # come first.
    # With a BED file of bins, the contigs of the genome and their lengths,
    # which its bins must be on, are kept too.
    excluded = _excluded(exclude)
    n_contigs = 0
    lengths, kept = {}, set()
    for record in SeqIO.parse(hio.read_compressed(fasta), "fasta"):
        in_matrix = len(record.seq) >= int(min_size) and record.id not in excluded
        n_contigs += in_matrix
        if bins_file:
            lengths[record.id] = len(record.seq)
            if in_matrix:
                kept.add(record.id)
        if " " in record.id:
            logger.error("Sequence identifiers contain spaces. Please clean the input genome.")
    # The default matrix: metacool from MANY_CONTIGS contigs, binned or not;
    # cool otherwise. The options of the cool matrix that metacool refuses are
    # refused with it, and sequences False, which only the metacool matrix
    # takes, with the cool matrix, which stores no sequences.
    default_fmt = mat_fmt is None
    if default_fmt:
        mat_fmt = "metacool" if n_contigs >= MANY_CONTIGS else "cool"
        cool_only = _cool_only_options(mat_fmt, binning, zoomify, balancing_args, exclude)
        if cool_only:
            error = DefaultMatrixError(n_contigs, cool_only)
            logger.error(str(error))
            raise error
        if mat_fmt == "cool" and not sequences:
            error = DefaultMatrixError(n_contigs, ["sequences"], "cool")
            logger.error(str(error))
            raise error
    if bins_file and mat_fmt in ("cool", "metacool"):
        try:
            _check_bins(bins, bins_file, lengths, kept)
        except ValueError as err:
            logger.error(str(err))
            raise
    del bins, lengths, kept
    # A cool matrix binned at a bin size is zoomified, but with zoomify False
    zoomified = (
        mat_fmt == "cool" and bins_file is None and _binned(binning) and zoomify is not False
    )
    if default_fmt and mat_fmt == "metacool":
        logger.warning(
            f"{n_contigs:,} contigs in the matrix: it will be a metacool matrix, written with "
            "metacooler, rather than a cool matrix, which cooler is slow to write with this many "
            f"contigs ({_SLOW_COOL})."
            + (" It is binned, but neither zoomified nor balanced." if _binned(binning) else "")
            + " --matrix cool writes the cool matrix all the same."
        )
    elif mat_fmt == "cool" and n_contigs >= MANY_CONTIGS:
        same_bins = (
            "with the same bins, but neither zoomified nor balanced"
            if _binned(binning)
            else "with one bin per fragment"
        )
        logger.warning(
            f"{n_contigs:,} contigs in the cool matrix: it will be slow to write ({_SLOW_COOL}). "
            f"--matrix metacool writes it with metacooler, which does not pay that time, "
            f"{same_bins}; --matrix none ends the run with its pairs file; --matrix bg2 and "
            "graal write a text matrix."
        )
    if mat_fmt == "cool":
        logger.info(
            "The default output format is now `.cool`. The Hi-C "
            "matrix will be generated with cooler v%s "
            "(Abdennur & Mirny, Bioinformatics 2020).",
            cooler.__version__,
        )
    elif mat_fmt == "metacool":
        logger.info(
            "The Hi-C matrix will be generated with metacooler v%s.", metacooler.__version__
        )

    # A fasta file without bowtie2 or bwa index is indexed in genome_dir when
    # reads are aligned, read where it is, plain or compressed. pybwa indexes
    # it when it loads it, below.
    index = idx
    if idx is not None and idx != genome and (start_stage == 0 or not is_fasta):
        # Found at the FASTA path without its extension
        logger.info("Found the %s index of %s at %s.", aligner, genome, idx)
    if idx is None and start_stage == 0:
        if aligner == "bwa" and os.path.isfile(genome + ".bwt.2bit.64"):
            logger.warning(
                "Found a bwa-mem2 index at %s, which bwa and pybwa cannot read: "
                "a bwa index is built instead.",
                genome,
            )
        if backend != "python":
            index = join(genome_dir, "genome")
            logger.info(
                "%s index not found at %s, building a temporary one in %s.",
                aligner,
                genome,
                genome_dir,
            )
            if aligner == "bowtie2":
                sp.run(["bowtie2-build", "-q", fasta, index], stderr=sp.PIPE)
            else:
                sp.run(["bwa", "index", "-p", index, fasta], stderr=sp.PIPE)

    # Define output file names (tsv files)
    if prefix:
        fragments_list = _out_file("frags.tsv")
        info_contigs = _out_file("chr.tsv")
        if mat_fmt != "none":
            mat = _out_file("mat.tsv")
        # If matrix has a different format, give it the right extension
        if mat_fmt not in ("graal", "none"):
            mat = _out_file(mat_fmt)
    else:
        # Default graal file names
        fragments_list = _out_file("fragments_list.txt")
        info_contigs = _out_file("info_contigs.txt")
        if mat_fmt != "none":
            mat = _out_file("abs_fragments_contacts_weighted.txt")
        if mat_fmt not in ("graal", "none"):
            mat = _out_file("abs_fragments_contacts_weighted." + mat_fmt)
    # The orientation maps of a cool matrix, of the pairs before --filter: those
    # that exist are refused now, as the matrix is
    orientation_files = orientation_split = orientation_cools = pairs_unfiltered_pcr = None
    if orientation_maps and mat_fmt == "cool":
        stem = "" if prefix else "abs_fragments_contacts_weighted."
        extension = "mcool" if zoomified else "cool"
        orientation_files = {
            name: _out_file(f"{stem}{name}.{extension}") for name in ORIENTATION_MAPS
        }
        orientation_split = {
            name: _tmp_file(f"valid_idx_{name}.pairs") for name in ORIENTATION_MAPS
        }
        if zoomified:
            orientation_cools = {name: _tmp_file(f"{name}.cool") for name in ORIENTATION_MAPS}
        if filter_events and pcr_duplicates:
            pairs_unfiltered_pcr = _tmp_file("valid_idx_unfiltered_pcrfree.pairs")
    # Define what input files are given
    if start_stage == 0:
        reads1, reads2 = for_files[0], rev_files[0]
    elif start_stage == 1:
        bam1, bam2 = input1, input2
    elif start_stage == 2:
        pairs = input1
    # From indexed pairs, the run sorts the input into its own pairs_idx file,
    # below: the input is read, never written.

    # Perform genome alignment
    nreads_input1 = 0
    if start_stage == 0:
        if skip_count:
            logger.info("Skipping read count check (--skip-count).")
        else:
            # Check number of reads in both fastqs, of each pair of files
            logger.info("Checking content of fastq files.")
            nreads_input2 = 0
            counts_differ = False
            for fq1, fq2 in zip(for_files, rev_files):
                nreads1 = hio.check_fastq_entries(fq1, threads)
                nreads2 = hio.check_fastq_entries(fq2, threads)
                nreads_input1 += nreads1
                nreads_input2 += nreads2
                counts_differ = counts_differ or nreads1 != nreads2
                if several_pairs and nreads1 != nreads2:
                    logger.error(
                        "Fastq files %s and %s do not have the same number of reads: %d and %d.",
                        fq1,
                        fq2,
                        nreads1,
                        nreads2,
                    )
                elif several_pairs:
                    logger.info("%d reads in each of %s and %s.", nreads1, fq1, fq2)
            if counts_differ:
                logger.error("Fastq files do not have the same number of reads.")
            else:
                logger.info(f"{int(nreads_input1)} reads found in each fastq file.")

        if several_pairs:
            logger.info(
                "Concatenating %d pairs of fastq files into %s and %s.",
                len(for_files),
                *reads_cat,
            )
            for files, out in zip((for_files, rev_files), reads_cat):
                concatenate_fastq(files, out)
            reads1, reads2 = reads_cat

        # Define mapping choice (default normal):
        if mapping == "normal":
            iterative = False
        elif mapping == "iterative":
            iterative = True
        elif mapping == "cutsite":
            # If no enzyme given use iterative alignment.
            try:
                int(enzyme)
                logger.warning(
                    "No enzyme has been given. Can't map using cutsite, iterative mapping will be used instead."
                )
                iterative = True
            # If cutsite enabled and enzyme given, cut the reads before making a
            # normal alignment.
            except ValueError:
                iterative = False
                digest_for = _tmp_file("digest_for.fq.gz")
                digest_rev = _tmp_file("digest_rev.fq.gz")
                hcc.cut_ligation_sites(
                    fq_for=reads1,
                    fq_rev=reads2,
                    digest_for=digest_for,
                    digest_rev=digest_rev,
                    enzyme=enzyme,
                    mode="for_vs_rev",
                    seed_size=20,
                    n_cpu=threads,
                )
                reads1, reads2 = digest_for, digest_rev
        elif mapping != "5spm":
            logger.error("mapping must be either normal, iterative, cutsite or 5spm.")
            raise ValueError

        # bwa in-process loads the index once, for both mates, and builds it
        # from the fasta if there is none
        if backend == "python":
            logger.info("Aligning with %s.", hbm.describe(backend, five_spm=mapping == "5spm"))
            index = hbm.load_index(fasta if index is None else index, genome_dir)
        if mapping == "5spm":
            # Aligned below, once the fragments are known: the indexed pairs
            # are written as bwa aligns the reads, without BAM files but with
            # -n (no_cleanup)
            logger.info("Now mapping R1 and R2 reads with bwa mem -5SPM...")
        else:
            logger.info("Now separately mapping R1 and R2 reads...")
            for reads, bam in ((reads1, bam1), (reads2, bam2)):
                align_reads(
                    reads,
                    index,
                    bam,
                    tmp_dir=tmp_dir,
                    threads=threads,
                    aligner=aligner,
                    iterative=iterative,
                    min_qual=min_qual,
                    read_len=read_len,
                    backend=backend,
                )

    # Detect if multiple enzymes are given
    if re.search(",", enzyme):
        enzyme = enzyme.split(",")

    # Mapping mode 5spm aligns the reads into indexed pairs
    five_spm = start_stage == 0 and mapping == "5spm"
    # Pairs with a mate on a contig shorter than min_size, which has no
    # fragment in the fragments list
    small_contig_pairs = 0
    # Starting from bam files
    if start_stage <= 1:
        # Check number of reads in both fastqs
        if bam1 == input1:
            logger.info("Checking content of bam files.")
            nreads_input1 = hio.check_bam_entries(bam1)
            nreads_input2 = hio.check_bam_entries(bam2)
            if nreads_input1 != nreads_input2:
                logger.error("Bam files do not have the same number of reads.")
            else:
                logger.info(f"{nreads_input1} reads found in each bam file.")

        fragments_updated = True
        # Generate info_contigs and fragments_list output files
        hcd.write_frag_info(
            fasta,
            enzyme,
            min_size=min_size,
            circular=circular,
            output_contigs=info_contigs,
            output_frags=fragments_list,
        )

        if five_spm:
            # The indexed pairs of the mates' aligned 5' ends, as bam2pairs
            # and attribute_fragments write them from the alignments, which
            # are written to BAM files, and the pairs to a pairs file, with
            # -n (no_cleanup) alone
            with hbm.paired_alignments(
                reads1, reads2, index, threads=threads, backend=backend, tmp_dir=tmp_dir
            ) as (headers, alignments):
                counts = _five_spm_pairs(
                    alignments,
                    headers,
                    pairs_idx,
                    info_contigs,
                    _restriction_table(fasta, enzyme, circular),
                    min_size=min_size,
                    min_qual=min_qual,
                    bams=(bam1, bam2) if no_cleanup else None,
                    out_pairs=pairs if no_cleanup else None,
                    threads=threads,
                )

        # Log fragment size distribution
        hcd.frag_len(frags_file_name=fragments_list, plot=plot, fig_path=frag_plot)

        if five_spm:
            # What bam2pairs, then attribute_fragments log
            _log_mapped(counts, min_qual)
            small_contig_pairs = counts["short"]
            hcd._log_short_contig_pairs(small_contig_pairs, counts["too_short"], min_size)
        else:
            # Make pairs file (readID, chr1, chr2, pos1, pos2, strand1,
            # strand2). Mode 5spm records the mates' aligned 5' ends.
            bam2pairs(
                bam1,
                bam2,
                pairs,
                info_contigs,
                min_qual=min_qual,
                tmp_dir=tmp_dir,
                threads=threads,
                five_prime=mapping == "5spm",
            )

    # Starting from pairs file
    if start_stage <= 2 and not five_spm:
        restrict_table = _restriction_table(fasta, enzyme, circular)

        # Add fragment index to pairs (readID, chr1, pos1, chr2,
        # pos2, strand1, strand2, frag1, frag2), without the pairs on contigs
        # shorter than min_size
        small_contig_pairs = hcd.attribute_fragments(
            pairs, pairs_idx, restrict_table, min_size=min_size
        )

    # Sort pairs file by coordinates (and strands, for PCR duplicate removal)
    # for next steps, in the order of the final pairs file, which is then
    # compressed as it is: the indexed pairs given, from start stage
    # pairs_idx, are sorted into the run's own file, never in place (they
    # were, which replaced a compressed input with plain text under its name).
    n_pairs = hio.sort_pairs(
        input1 if start_stage == 3 else pairs_idx,
        pairs_idx + ".sorted",
        keys=COORD_SORT_KEYS,
        threads=threads,
        tmp_dir=tmp_dir,
        buffer=sort_buffer,
        sorted_by=FINAL_SORT_KEYS,
    )
    os.rename(pairs_idx + ".sorted", pairs_idx)

    # Count total pairs, including those discarded on small contigs
    tot_pairs = small_contig_pairs + n_pairs
    if nreads_input1 != 0:
        logger.info(
            f"{tot_pairs} pairs successfully mapped ({round(100 * tot_pairs / (nreads_input1), 2)}%)"
        )
    else:
        logger.info(f"{tot_pairs} pairs successfully mapped")

    # Filter pairs if requested
    if filter_events:
        uncut_thr, loop_thr = hcf.get_thresholds(
            pairs_idx, plot_events=plot, fig_path=dist_plot, prefix=prefix
        )
        n_pairs = hcf.filter_events(
            pairs_idx,
            pairs_filtered,
            uncut_thr,
            loop_thr,
            plot_events=plot,
            fig_path=pie_plot,
            prefix=prefix,
        )
        use_pairs = pairs_filtered
    else:
        use_pairs = pairs_idx

    # Generate fragments file if it has not been already
    if not fragments_updated:
        hcd.write_frag_info(
            fasta,
            enzyme,
            min_size=min_size,
            circular=circular,
            output_contigs=info_contigs,
            output_frags=fragments_list,
        )

    # Generate distance law table if enabled
    if distance_law:
        out_distance_law = _out_file("distance_law.txt")
        if remove_centros is None:
            remove_centros = 0
        remove_centros = int(remove_centros)
        x_s, p_s, _ = hcdl.get_distance_law(
            pairs_idx,
            fragments_list,
            centro_file=centromeres,
            base=1.1,
            out_file=out_distance_law,
            circular=circular,
            rm_centro=remove_centros,
        )
        # Generate distance law figure is plots are enabled
        if plot:
            # Retrieve chrom labels from distance law file
            _, _, chr_labels = hcdl.import_distance_law(out_distance_law)
            chr_labels = [lab[0] for lab in chr_labels]
            chr_labels_idx = np.unique(chr_labels, return_index=True)[1]
            chr_labels = [chr_labels[index] for index in sorted(chr_labels_idx)]
            p_s = hcdl.normalize_distance_law(x_s, p_s)
            hcdl.plot_ps_slope(x_s, p_s, labels=chr_labels, fig_path=distance_law_plot)

    # Filter out PCR duplicates if requested
    if pcr_duplicates:
        n_pairs = filter_pcr_dup(use_pairs, pairs_pcr, umi=umi)
        use_pairs = pairs_pcr

    # Build matrix from pairs.
    if mat_fmt in ("cool", "metacool"):
        # Log which pairs file is being used and how many pairs are listed
        logger.info(
            "Generating matrix from pairs file %s (%d pairs in the file) ",
            use_pairs,
            n_pairs,
        )

    # The nucleosome shift: given; or, by default, 73 bp, or, auto, estimated
    # from the final pairs, for an MNase library in mapping mode 5spm, whose
    # pairs record the 5' ends of the mates. A cool matrix alone is shifted.
    if nucleosome_shift in ("default", "auto") and not (nuclease == "mnase" and mapping == "5spm"):
        if nuclease == "mnase" and mat_fmt == "cool":
            logger.info(
                "The pairs record the leftmost base of each mate, not its 5' end: the contacts "
                "are not moved to the dyads of their nucleosomes. Map with -m 5spm to centre "
                "them on the dyads (--nucleosome-shift)."
            )
        nucleosome_shift = 0
    # The shift is resolved for the cool matrix, and for the nucleosomes'
    # tracks, whatever the matrix: the log's line on it is the matrix's
    shift, shift_metadata, estimate = 0, None, None
    if nucleosome_shift and (mat_fmt == "cool" or nucleosome_files is not None):
        shift, shift_metadata, estimate = _nucleosome_shift(
            nucleosome_shift, use_pairs, info_contigs, matrix=mat_fmt == "cool"
        )
    if nucleosome_shift and mat_fmt not in ("cool", "none"):
        logger.info(
            "The nucleosome shift applies to the cool matrix alone: the %s matrix holds the "
            "contacts of the pairs as aligned.",
            mat_fmt,
        )
    # The nucleosomes' tracks and calls, from the final pairs, at the shift of
    # the matrix; none from a library whose strand cross-correlation shows no
    # nucleosomes
    if nucleosome_files is not None and shift:
        if estimate is not None and not estimate.valid:
            logger.info(
                "No nucleosome tracks nor calls: the strand cross-correlation of the 5' ends %s, "
                "as a library without nucleosomes, a bacterium's, leaves it; calls would be "
                "noise. --nucleosome-shift 73 writes them all the same.",
                _estimate_told(estimate),
            )
        else:
            _write_nucleosomes(use_pairs, shift, info_contigs, nucleosome_files, tmp_dir)

    if mat_fmt == "metacool":
        pairs2metacool(
            use_pairs,
            mat,
            fragments_list,
            exclude,
            threads=threads,
            cmd=cmd,
            binning=binning,
            info_contigs=info_contigs,
            enzyme=enzyme,
            fasta=fasta,
            sequences=sequences,
            tmp_dir=tmp_dir,
        )
    elif mat_fmt == "cool":
        # Name matrix file in .cool
        mat = os.path.splitext(mat)[0] + ".cool"

        # If binning is **not** set, parse the pairs into a **un-binned** cool
        if not _binned(binning):
            ## THIS NEEDS TO BE FIXED AT SOME POINT
            pairs2cool(use_pairs, mat, fragments_list, exclude, shift, shift_metadata, tmp_dir)

        # If binning is set, proceed to bin the pairs instead
        else:
            cool_file = os.path.splitext(mat)[0] + ".cool"
            pairs2binnedcool(
                use_pairs,
                cool_file,
                binning,
                info_contigs,
                exclude,
                shift,
                shift_metadata,
                tmp_dir,
            )
            mat = cool_file

            # Zoomify a cool matrix binned at a bin size, but with zoomify False
            if zoomified:
                mcool_file = os.path.splitext(mat)[0] + ".mcool"
                cool2mcool(mat, mcool_file)
                mat = mcool_file

            # Balance binned matrix
            balance(mat, balancing_args, threads=threads)
    elif mat_fmt == "none":
        logger.info("No matrix (--matrix none): the run ends with its pairs file.")
    else:
        pairs2matrix(
            use_pairs,
            mat,
            fragments_list,
            mat_fmt=mat_fmt,
            threads=threads,
            tmp_dir=tmp_dir,
            buffer=sort_buffer,
        )

    # The orientation maps, unbalanced: of the pairs before --filter, without
    # their PCR duplicates with -D, shifted as the cool matrix is
    if orientation_files is not None:
        source, told = use_pairs, "the final pairs"
        if filter_events:
            source, told = pairs_idx, "the pairs before --filter"
            if pcr_duplicates:
                duplicates = _remove_pcr_duplicates(pairs_idx, pairs_unfiltered_pcr, umi=umi)
                source = pairs_unfiltered_pcr
                told += f", without their {duplicates.filtered} PCR duplicates"
                if umi:
                    told += " by UMI"
        counts = _write_orientation_maps(
            source,
            orientation_files,
            orientation_split,
            binning,
            fragments_list,
            info_contigs,
            exclude,
            shift,
            shift_metadata,
            tmp_dir,
            orientation_cools,
        )
        logger.info(
            "Orientation maps, unbalanced, of %s: %s.",
            told,
            ", ".join(
                f"{basename(path)} ({counts[name]} pairs)"
                for name, path in orientation_files.items()
            ),
        )

    # Get stats on the pipeline
    try:
        logger.info("Fetching mapping and pairing stats")
        stats = hcs.get_pipeline_stats(log_file)
        logger.info(stats)
    except IndexError:
        logger.warning("IndexError. Stats not compiled.")
        pass

    # The final pairs file, compressed into out_dir: it is sorted already.
    # The uncompressed file is left where it is, a temporary file, which -n
    # (no_cleanup) keeps.
    compress_pairs(use_pairs, join(out_dir, os.path.basename(use_pairs) + ".gz"), threads)

    # Clean temporary files
    if not no_cleanup:
        tempfiles = [
            pairs,
            pairs_idx,
            pairs_filtered,
            pairs_pcr,
            bam1,
            bam2,
            # The concatenated fastq files of several pairs of files
            *reads_cat,
            # The pairs and the cool matrices the orientation maps are made from
            *(orientation_split or {}).values(),
            *(orientation_cools or {}).values(),
            *([pairs_unfiltered_pcr] if pairs_unfiltered_pcr else []),
        ]
        # The genome sequence and the index this run wrote, if any
        if genome_dir is not None:
            st.rmtree(genome_dir)
        # Do not delete files that were given as input
        try:
            tempfiles.remove(input1)
            tempfiles.remove(input2)
        except ValueError:
            pass

        # Delete single-resolution matrix if `--zoomify` is set
        if zoomified:
            try:
                tempfiles.append(cool_file)
            except ValueError:
                pass

        # Remove the rest of tempfiles
        for file in tempfiles:
            try:
                os.remove(file)
            except FileNotFoundError:
                pass

    end_time = datetime.now()
    duration = relativedelta(end_time, start_time)
    made = "Pairs" if mat_fmt == "none" else "Contact map"
    # The report of the run, from what it wrote, as hicstuff report writes it,
    # before the log's last line. A report that fails leaves the run's outputs
    # as they are, and hicstuff report writes it again.
    if report:
        try:
            hrep.write_report(
                out_dir,
                log=log_file,
                sample=prefix or None,
                force=True,
                duration_s=int((end_time - start_time).total_seconds()),
                enzyme=inference,
            )
        except Exception as error:
            logger.error(
                "The report of the run failed: %s. `hicstuff report %s` writes it again.",
                error,
                out_dir,
            )
    logger.info(f"{made} generated after {duration.hours}h {duration.minutes}m {duration.seconds}s")
