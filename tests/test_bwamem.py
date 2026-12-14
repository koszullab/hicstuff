"""bwa in-process with pybwa: the backend that runs, the index it loads, and
alignments that are those of the bwa program."""

import io
import os
import random
import re
import shutil
import subprocess as sp
import sys

import cooler
import pysam
import pytest
from click.testing import CliRunner

import hicstuff.bwamem as hbm
import hicstuff.io as hio
import hicstuff.iteralign as hci
import hicstuff.pipeline as hpi
from hicstuff.cli import cli
from tests import synthetic as syn

pybwa = pytest.importorskip("pybwa")

MAPPINGS = ("normal", "iterative", "cutsite")


def _content(path):
    """Lines of a pairs file, or pixels of a cool file."""
    if str(path).endswith(".cool"):
        return cooler.Cooler(str(path)).pixels()[:].values.tolist()
    with hio.read_compressed(str(path)) as handle:
        return handle.read().splitlines()


def _records(bam):
    with pysam.AlignmentFile(str(bam), "rb", check_sq=False) as handle:
        return [record.to_string() for record in handle]


def _needs_bwa():
    if shutil.which("bwa") is None:
        pytest.skip("the bwa program is needed to compare with")


# ---------------------------------------------------------------------------
# backend
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("program", "module", "prefer_python", "expected"),
    [
        (True, True, False, "binary"),
        (False, True, False, "python"),
        (True, False, False, "binary"),
        (True, True, True, "python"),
        (True, False, True, "binary"),
    ],
)
def test_auto_backend(program, module, prefer_python, expected, hide_tools, monkeypatch):
    """auto runs the bwa program first, so that runs align as they did, and
    pybwa first for mapping mode 5spm."""
    _needs_bwa()
    if not program:
        hide_tools("bwa")
    if not module:
        monkeypatch.setattr(hbm, "pybwa_version", lambda: None)
    assert hbm.resolve_backend("auto", prefer_python=prefer_python) == expected


def test_backend_errors_name_the_fixes(hide_tools, monkeypatch):
    hide_tools("bwa")
    with pytest.raises(
        ImportError,
        match="^bwa is not installed or not on PATH, and needed to align reads with "
        "--aligner-backend binary: install it, or use --aligner-backend python",
    ):
        hbm.resolve_backend("binary")
    monkeypatch.setattr(hbm, "pybwa_version", lambda: None)
    with pytest.raises(
        ImportError,
        match=r"^pybwa is not installed, and needed to align reads with --aligner-backend "
        r"python: install it \(pip install pybwa",
    ):
        hbm.resolve_backend("python")
    with pytest.raises(ImportError, match="^Neither the bwa program nor pybwa is installed"):
        hbm.resolve_backend("auto")
    with pytest.raises(ValueError, match="Unknown aligner backend 'gpu'"):
        hbm.resolve_backend("gpu")


def test_backend_from_the_environment(monkeypatch):
    """HICSTUFF_ALIGNER_BACKEND chooses the backend when none is given."""
    _needs_bwa()
    monkeypatch.setenv("HICSTUFF_ALIGNER_BACKEND", "Python")
    assert hbm.resolve_backend() == "python"
    assert hbm.resolve_backend(None, prefer_python=False) == "python"
    assert hbm.resolve_backend("binary") == "binary"
    monkeypatch.setenv("HICSTUFF_ALIGNER_BACKEND", "")
    assert hbm.resolve_backend() == "binary"


def test_pybwa_not_installed(monkeypatch):
    monkeypatch.setitem(sys.modules, "pybwa", None)
    assert hbm.pybwa_version() is None


# ---------------------------------------------------------------------------
# index
# ---------------------------------------------------------------------------


def test_load_index_writes_nothing_next_to_the_genome(indexed_genome, tmp_path):
    """The index of the bwa program is linked into tmp_dir with a sequence
    dictionary of names and lengths, as the bwa program's SAM header."""
    genome_dir = os.path.dirname(indexed_genome)
    before = sorted(os.listdir(genome_dir))
    index = hbm.load_index(indexed_genome, str(tmp_path))
    assert sorted(os.listdir(genome_dir)) == before
    with pysam.FastxFile(indexed_genome) as fasta:
        sequences = [{"SN": record.name, "LN": len(record.sequence)} for record in fasta]
    assert index.header.to_dict()["SQ"] == sequences
    (index_dir,) = tmp_path.iterdir()
    links = sorted(path.name for path in index_dir.iterdir() if path.is_symlink())
    assert links == [f"index{suffix}" for suffix in hbm.INDEX_SUFFIXES]
    assert (index_dir / "index.dict").read_text().startswith("@SQ\tSN:")


def test_load_index_builds_bwa_index(synthetic_lib, tmp_path):
    """A reference without index is indexed into tmp_dir, with the files that
    bwa index writes."""
    _needs_bwa()
    genome = tmp_path / "genome.fa"
    shutil.copy(synthetic_lib.genome, genome)
    work = tmp_path / "work"
    work.mkdir()
    hbm.load_index(str(genome), str(work))
    assert sorted(os.listdir(tmp_path)) == ["genome.fa", "work"]
    expected = tmp_path / "expected"
    expected.mkdir()
    sp.run(
        ["bwa", "index", "-p", str(expected / "genome"), str(genome)], check=True, stderr=sp.DEVNULL
    )
    (index_dir,) = work.iterdir()
    for suffix in hbm.INDEX_SUFFIXES:
        built = (index_dir / f"index{suffix}").read_bytes()
        assert built == (expected / f"genome{suffix}").read_bytes(), suffix


def test_write_fasta_reads_the_sequence_of_a_bwa_index(tmp_path):
    """The sequences of a bwa index are those of its fasta file, in
    uppercase: N and the other IUPAC codes in runs at any position, and
    sequences of any length."""
    rng = random.Random(1)

    def bases(n):
        return "".join(rng.choice("ACGT") for _ in range(n))

    sequences = {
        "chr1": "NNNN" + bases(1001) + "acgtnnnRYK" + bases(123) + "NNN",
        "chr2": bases(1),
        "chrN": "N" * 7,
        "chr3": bases(240) + "N" + bases(7),
    }
    fasta = tmp_path / "genome.fa"
    fasta.write_text("".join(f">{name} comment\n{seq}\n" for name, seq in sequences.items()))
    hbm.build_index(str(fasta), str(tmp_path / "index"))
    out = tmp_path / "out.fa"
    with open(out, "wb") as handle:
        hbm.write_fasta(str(tmp_path / "index"), handle, line_length=60)
    with pysam.FastxFile(str(out)) as records:
        assert {record.name: record.sequence for record in records} == {
            name: seq.upper() for name, seq in sequences.items()
        }
    assert max(len(line) for line in out.read_text().splitlines()) == 60


@pytest.mark.parametrize(("min_length", "method"), [(100, "RB2"), (1000, "BWTSW")])
def test_build_index_runs_the_algorithm_of_bwa_index(min_length, method, tmp_path, monkeypatch):
    """bwtsw above 50 Mb, is below: pybwa 2.3 runs them for RB2 and BWTSW."""
    methods = []

    class Index:
        @classmethod
        def index(cls, fasta, method, prefix):
            methods.append(method)

    monkeypatch.setattr(pybwa, "BwaIndex", Index)
    monkeypatch.setattr(hbm, "BWTSW_MIN_LENGTH", min_length)
    fasta = tmp_path / "genome.fa"
    fasta.write_text(">a\n" + "ACGT" * 25 + "\n>b\n" + "ACGT" * 15 + "\n")
    hbm.build_index(str(fasta), str(tmp_path / "index"))
    assert methods == [getattr(pybwa.BwaIndexBuildMethod, method)]


def test_pybwa_rb2_runs_bwtsw(synthetic_lib, tmp_path, capfd):
    """pybwa 2.3 passes its index methods to bwa off by one, which
    build_index relies on: its RB2 runs bwtsw. A pybwa that fixes it must
    come with a change of build_index."""
    pybwa.set_bwa_verbosity(pybwa.BwaVerbosity.INFO)
    try:
        method = pybwa.BwaIndexBuildMethod.RB2
        pybwa.BwaIndex.index(synthetic_lib.genome, method=method, prefix=str(tmp_path / "index"))
    finally:
        pybwa.set_bwa_verbosity(pybwa.BwaVerbosity.ERROR)
    assert "[BWTIncCreate]" in capfd.readouterr().err


# ---------------------------------------------------------------------------
# alignments
# ---------------------------------------------------------------------------


def test_read_names_as_bwa_writes_them(indexed_genome, synthetic_lib, tmp_path):
    """Names lose a final "/" and digit, as bwa trims them, when longer than
    two characters."""
    _needs_bwa()
    names = ["r1/1", "r2/2", "r3/7", "r4/x", "/1", "r5/12", "r6"]
    with pysam.FastxFile(str(synthetic_lib.reads1)) as reads:
        records = [next(reads) for _ in names]
    fastq = tmp_path / "reads.fq"
    fastq.write_text(
        "".join(f"@{n}\n{r.sequence}\n+\n{r.quality}\n" for n, r in zip(names, records))
    )
    sam = sp.run(
        ["bwa", "mem", "-v", "1", indexed_genome, str(fastq)],
        capture_output=True,
        text=True,
        check=True,
    ).stdout
    expected = [line.split("\t")[0] for line in sam.splitlines() if not line.startswith("@")]
    out = tmp_path / "out.bam"
    hbm.align(str(fastq), hbm.load_index(indexed_genome, str(tmp_path)), str(out))
    with pysam.AlignmentFile(str(out)) as bam:
        assert sorted(record.query_name for record in bam) == sorted(expected)
    assert sorted(expected) == ["/1", "r1", "r2", "r3", "r4/x", "r5/12", "r6"]


def test_five_spm_makes_the_5_end_primary(tmp_path):
    """Of a read cut by a ligation junction, the primary alignment is the
    longest part, and with -5SPM the 5' one."""
    rng = random.Random(5)
    chroms = {name: "".join(rng.choices("ACGT", k=5000)) for name in ("chr1", "chr2")}
    genome = tmp_path / "genome.fa"
    genome.write_text("".join(f">{name}\n{seq}\n" for name, seq in chroms.items()))
    read = chroms["chr1"][1000:1050] + chroms["chr2"][2000:2070]
    fastq = tmp_path / "read.fq"
    fastq.write_text(f"@chimeric\n{read}\n+\n{'I' * len(read)}\n")
    index = hbm.load_index(str(genome), str(tmp_path))
    primaries = {}
    for five_spm in (False, True):
        out = tmp_path / f"{five_spm}.bam"
        hbm.align(str(fastq), index, str(out), five_spm=five_spm)
        with pysam.AlignmentFile(str(out)) as bam:
            records = list(bam)
        primaries[five_spm] = [r.reference_name for r in records if not r.is_secondary]
        # Supplementary records are dropped, and with -5SPM the secondary ones
        assert not any(r.is_supplementary for r in records)
        assert all(not r.is_secondary for r in records) or not five_spm
    assert primaries == {False: ["chr2"], True: ["chr1"]}


@pytest.mark.parametrize("iterative", [False, True])
def test_align_reads_loads_the_index(
    iterative, indexed_genome, synthetic_lib, tmp_path, monkeypatch
):
    """align_reads given the reference with pybwa loads its index, writes the
    alignments of the bwa program, and leaves nothing in its temporary
    directory, the working directory by default."""
    _needs_bwa()
    monkeypatch.chdir(tmp_path)
    for backend in ("binary", "python"):
        hpi.align_reads(
            str(synthetic_lib.reads1),
            indexed_genome,
            f"{backend}.bam",
            aligner="bwa",
            iterative=iterative,
            backend=backend,
        )
    assert sorted(os.listdir(tmp_path)) == ["binary.bam", "python.bam"]
    assert _records(tmp_path / "python.bam") == _records(tmp_path / "binary.bam")


def test_iteralign_and_align_pairs_remove_the_index(indexed_genome, synthetic_lib, tmp_path):
    """The index that pybwa loads for iterative_align and align_pairs is
    removed from their temporary directory."""
    work = tmp_path / "work"
    work.mkdir()
    reads = str(synthetic_lib.reads1), str(synthetic_lib.reads2)
    bam1, bam2 = str(tmp_path / "for.bam"), str(tmp_path / "rev.bam")
    hci.iterative_align(
        reads[0], str(work), indexed_genome, 1, bam1, aligner="bwa", backend="python"
    )
    hbm.align_pairs(*reads, indexed_genome, bam1, bam2, backend="python", tmp_dir=str(work))
    assert list(work.iterdir()) == []


@pytest.mark.parametrize("iterative", [False, True])
def test_align_in_batches(iterative, indexed_genome, synthetic_lib, tmp_path):
    """Reads aligned in batches have one primary record each, and those of
    MAPQ 30 or more are where they are aligned in one batch: only ties
    between equal-score alignments, which have none, can differ."""
    index = hbm.load_index(indexed_genome, str(tmp_path))
    align = hbm.iterative_align if iterative else hbm.align
    alignments = []
    for batch_size in (hbm.BATCH_SIZE, 1000):
        out = tmp_path / f"{batch_size}.bam"
        align(str(synthetic_lib.reads1), index, str(out), batch_size=batch_size)
        with pysam.AlignmentFile(str(out)) as bam:
            records = list(bam)
        assert len(records) == len({r.query_name for r in records}) == 6000
        alignments.append(
            [
                (r.query_name, r.reference_name, r.reference_start, r.cigarstring)
                for r in records
                if r.mapping_quality >= 30
            ]
        )
    assert alignments[0] == alignments[1]


def test_iterative_align_reads_shorter_than_min_len(
    indexed_genome, synthetic_lib, tmp_path, caplog
):
    """Reads no longer than min_len are aligned at their length, then at full
    length, as iteralign aligns them."""
    _needs_bwa()
    bams = {}
    for backend in ("binary", "python"):
        bams[backend] = tmp_path / f"{backend}.bam"
        work = tmp_path / backend
        work.mkdir()
        hci.iterative_align(
            str(synthetic_lib.reads1),
            str(work),
            indexed_genome,
            1,
            str(bams[backend]),
            aligner="bwa",
            min_len=500,
            backend=backend,
        )
    assert _records(bams["python"]) == _records(bams["binary"])
    assert caplog.text.count("min_len is longer than the reads") == 2


def test_iterative_align_needs_a_bwa_index(synthetic_lib, tmp_path):
    """iteralign needs the reference indexed, also in-process."""
    genome = tmp_path / "genome.fa"
    shutil.copy(synthetic_lib.genome, genome)
    with pytest.raises(SystemExit):
        hci.iterative_align(
            str(synthetic_lib.reads1),
            str(tmp_path),
            str(genome),
            1,
            str(tmp_path / "out.bam"),
            aligner="bwa",
            backend="python",
        )


@pytest.mark.parametrize("mapping", MAPPINGS)
def test_fastq_run_with_pybwa(mapping, fastq_run, run_pipeline, hide_tools):
    """Without the bwa program, -a bwa aligns in-process with pybwa, and writes
    the alignments, pairs and matrix of the bwa program."""
    _needs_bwa()
    ref = fastq_run("bwa", mapping)
    hide_tools("bwa")
    run = run_pipeline(f"bwa_{mapping}_pybwa", **ref.kwargs)
    assert f"## aligner: bwa mem in-process, pybwa {hbm.pybwa_version()}" in run.log_text
    assert "## aligner" not in ref.log_text
    for name in ("fragments_list.txt", "info_contigs.txt"):
        assert run.path(name).read_bytes() == ref.path(name).read_bytes()
    for name in ("valid_idx_pcrfree.pairs.gz", "abs_fragments_contacts_weighted.cool"):
        assert _content(run.path(name)) == _content(ref.path(name))
    for bam in ("for.bam", "rev.bam"):
        assert _records(run.tmp(bam)) == _records(ref.tmp(bam))
        with pysam.AlignmentFile(str(run.tmp(bam))) as handle:
            (bwa,) = [pg for pg in handle.header.to_dict()["PG"] if pg["ID"] == "bwa"]
        assert bwa["VN"] == f"{hbm.PYBWA_BWA_VERSION} (pybwa {hbm.pybwa_version()})"


def test_fastq_run_indexes_with_pybwa(synthetic_lib, fastq_run, run_pipeline, hide_tools, tmp_path):
    """Without the bwa program nor an index, pybwa indexes the reference."""
    ref = fastq_run("bwa", "normal")
    genome = tmp_path / "genome.fa"
    shutil.copy(synthetic_lib.genome, genome)
    hide_tools("bwa")
    run = run_pipeline("bwa_normal_pybwa_index", **dict(ref.kwargs, genome=str(genome)))
    assert "bwa index not found" in run.log_text
    assert sorted(os.listdir(tmp_path)) == ["genome.fa"]
    for name in ("valid_idx_pcrfree.pairs.gz", "abs_fragments_contacts_weighted.cool"):
        assert _content(run.path(name)) == _content(ref.path(name))


# ---------------------------------------------------------------------------
# mapping mode 5spm
# ---------------------------------------------------------------------------


def _five_spm_kwargs(synthetic_lib, indexed_genome):
    return dict(
        genome=indexed_genome,
        input1=str(synthetic_lib.reads1),
        input2=str(synthetic_lib.reads2),
        mapping="5spm",
        enzyme=syn.LIBRARY_ENZYME,
        filter_events=True,
        pcr_duplicates=True,
        no_cleanup=True,
    )


def test_5spm_backends_write_the_same_pairs(synthetic_lib, indexed_genome, run_pipeline):
    """Mapping mode 5spm aligns with bwa, in-process first: the bwa program,
    which aligns both mates in one call, writes the same pairs and matrix."""
    _needs_bwa()
    kwargs = _five_spm_kwargs(synthetic_lib, indexed_genome)
    binary = run_pipeline("5spm_binary", aligner_backend="binary", **kwargs)
    python = run_pipeline("5spm_python", **kwargs)
    assert "## aligner: bwa mem -5SPM, bwa program" in binary.log_text
    assert f"## aligner: bwa mem -5SPM in-process, pybwa {hbm.pybwa_version()}" in python.log_text
    for name in ("valid_idx_pcrfree.pairs.gz", "abs_fragments_contacts_weighted.cool"):
        assert _content(python.path(name)) == _content(binary.path(name))
    # The mates' alignments of MAPQ 30 or more are the same. Only the bwa
    # program's are paired: unmapped mates are placed next to their mate.
    for bam in ("for.bam", "rev.bam"):
        alignments = []
        for run in (binary, python):
            with pysam.AlignmentFile(str(run.tmp(bam))) as handle:
                records = list(handle)
            assert not any(r.is_secondary or r.is_supplementary for r in records)
            alignments.append(
                [
                    (r.query_name, r.reference_name, r.reference_start, r.is_reverse, r.cigarstring)
                    for r in records
                    if r.mapping_quality >= 30
                ]
            )
        assert alignments[0] == alignments[1]
        assert len(alignments[0]) > 4000


def _messages(run):
    """The messages of a run's log, its output directory and its log named
    alike, but the duration of the run."""
    return [
        re.sub(
            r"hicstuff_\d+\.log", "LOG", line.split(" :: ", 2)[2].replace(str(run.out_dir), "OUT")
        )
        for line in run.log_text.splitlines()
        if " :: " in line and " generated after " not in line
    ]


def test_5spm_without_no_cleanup_writes_no_bam(
    synthetic_lib, indexed_genome, run_pipeline, monkeypatch
):
    """Without -n, mapping mode 5spm writes the pairs as bwa aligns the
    reads, and writes no BAM file: the run writes what a run with -n writes,
    and logs the same numbers."""
    kwargs = _five_spm_kwargs(synthetic_lib, indexed_genome)
    reference = run_pipeline("5spm_python", **kwargs)
    modes, open_alignments = [], pysam.AlignmentFile

    def recorded(path, mode="r", *args, **kwargs):
        modes.append(mode)
        return open_alignments(path, mode, *args, **kwargs)

    monkeypatch.setattr(pysam, "AlignmentFile", recorded)
    run = run_pipeline("5spm_python_cleanup", **dict(kwargs, no_cleanup=False))
    monkeypatch.undo()
    assert not [mode for mode in modes if "w" in mode]
    assert not run.tmp_dir.exists() or not list(run.tmp_dir.iterdir())
    for name in ("valid_idx_pcrfree.pairs.gz", "abs_fragments_contacts_weighted.cool"):
        assert _content(run.path(name)) == _content(reference.path(name))
    assert _messages(run) == _messages(reference)


def test_5spm_records_the_aligned_5_ends(synthetic_lib, indexed_genome, run_pipeline):
    """Mapping mode 5spm records each mate at its aligned 5' end, the end of
    the sequenced molecule: a reverse-strand mate at the last base of its
    alignment, not the first."""
    run = run_pipeline("5spm_python", **_five_spm_kwargs(synthetic_lib, indexed_genome))
    mates = {}
    for bam in ("for.bam", "rev.bam"):
        with pysam.AlignmentFile(str(run.tmp(bam))) as handle:
            for r in handle:
                if r.mapping_quality >= 30:
                    five_end = r.reference_end if r.is_reverse else r.reference_start + 1
                    strand = "-" if r.is_reverse else "+"
                    mates.setdefault(r.query_name, []).append(
                        (r.reference_id, five_end, r.reference_name, strand)
                    )
    expected = []
    for name, ends in mates.items():
        if len(ends) == 2:
            # In the upper triangle
            (_, pos1, chr1, strand1), (_, pos2, chr2, strand2) = sorted(ends, key=lambda e: e[:2])
            expected.append([name, chr1, str(pos1), chr2, str(pos2), strand1, strand2])
    with open(run.tmp("valid.pairs")) as handle:
        pairs = [line.rstrip("\n").split("\t") for line in handle if not line.startswith("#")]
    assert sorted(pairs) == sorted(expected)
    assert sum("-" in pair[5:] for pair in pairs) > 2000


def _index_only(genome, prefix):
    """Copy the bwa index of genome to prefix, without the fasta file."""
    prefix.parent.mkdir()
    for suffix in hbm.INDEX_SUFFIXES:
        shutil.copy(genome + suffix, str(prefix) + suffix)
    return str(prefix)


def test_bwa_index_genome(run_pipeline, hide_tools, tmp_path):
    """The genome sequence is read from a bwa index without fasta file, by
    hicstuff: the run writes what a run from the fasta file writes."""
    hbm.build_index("test_data/genome/seq.fa", str(tmp_path / "seq"))
    index = _index_only(str(tmp_path / "seq"), tmp_path / "index" / "seq")
    runs = {}
    for name, genome in (("fasta", "test_data/genome/seq.fa"), ("index", index)):
        # Each run gets its own copy of the input pairs
        pairs = tmp_path / f"{name}.pairs"
        shutil.copy("test_data/valid.pairs", pairs)
        if name == "index":
            hide_tools("bowtie2", "bowtie2-build", "bowtie2-inspect", "bwa", "minimap2")
        runs[name] = run_pipeline(
            f"bwa_{name}_genome",
            genome=genome,
            aligner="bwa",
            input1=str(pairs),
            start_stage="pairs",
            enzyme="DpnII",
            mat_fmt="graal",
        )
    for name in ("fragments_list.txt", "info_contigs.txt", "abs_fragments_contacts_weighted.txt"):
        assert runs["index"].path(name).read_bytes() == runs["fasta"].path(name).read_bytes()


def test_5spm_from_a_bwa_index_without_fasta(synthetic_lib, indexed_genome, run_pipeline, tmp_path):
    """Reads are aligned to a bwa index without fasta file as to the index of
    the fasta file."""
    kwargs = _five_spm_kwargs(synthetic_lib, indexed_genome)
    fasta = run_pipeline("5spm_python", **kwargs)
    kwargs["genome"] = _index_only(indexed_genome, tmp_path / "index" / "genome")
    index = run_pipeline("5spm_python_index_only", **kwargs)
    for name in ("fragments_list.txt", "info_contigs.txt"):
        assert index.path(name).read_bytes() == fasta.path(name).read_bytes()
    for name in ("valid_idx_pcrfree.pairs.gz", "abs_fragments_contacts_weighted.cool"):
        assert _content(index.path(name)) == _content(fasta.path(name))


def test_5spm_only_aligns_with_bwa(synthetic_lib, indexed_genome, tmp_path):
    kwargs = _five_spm_kwargs(synthetic_lib, indexed_genome)
    out_dir = tmp_path / "out"
    with pytest.raises(ValueError, match="Mapping mode 5spm aligns with bwa mem -5SPM, not with"):
        hpi.full_pipeline(aligner="bowtie2", out_dir=str(out_dir), **kwargs)
    with pytest.raises(ValueError, match="pybwa runs bwa only"):
        hpi.full_pipeline(
            **dict(kwargs, mapping="normal"),
            aligner="minimap2",
            aligner_backend="python",
            out_dir=str(out_dir),
        )
    assert not out_dir.exists()


def test_5spm_mates_named_differently(synthetic_lib, indexed_genome, tmp_path):
    """bwa stops on mates named differently, after it has written alignments:
    the error is raised with its message, and nothing is left of them."""
    _needs_bwa()
    reads2 = tmp_path / "reads2.fq"
    with pysam.FastxFile(str(synthetic_lib.reads2)) as reads:
        records = list(reads)
    records[-1].name = "another_name"
    reads2.write_text("".join(f"{record}\n" for record in records))
    bams = [tmp_path / "for.bam", tmp_path / "rev.bam"]
    with pytest.raises(RuntimeError, match="paired reads have different names"):
        hbm.align_pairs(
            str(synthetic_lib.reads1),
            str(reads2),
            indexed_genome,
            *map(str, bams),
            backend="binary",
        )
    assert sorted(os.listdir(tmp_path)) == ["reads2.fq"]


def test_5spm_bwa_fails_before_writing(synthetic_lib, tmp_path):
    """bwa without index stops before it writes its SAM header: its error is
    raised, and nothing is written."""
    _needs_bwa()
    bams = [tmp_path / "for.bam", tmp_path / "rev.bam"]
    with pytest.raises(RuntimeError, match="fail to locate the index files"):
        hbm.align_pairs(
            str(synthetic_lib.reads1),
            str(synthetic_lib.reads2),
            str(tmp_path / "no_index"),
            *map(str, bams),
            backend="binary",
        )
    assert os.listdir(tmp_path) == []


def _first_reads(reads, n_reads, path, renamed=None):
    """Write the first n_reads reads of a fastq file to path, the read at
    each index of renamed named as it says."""
    with pysam.FastxFile(str(reads)) as handle:
        records = list(handle)[:n_reads]
    for index, name in (renamed or {}).items():
        records[index].name = name
    path.write_text("".join(f"{record}\n" for record in records))
    return path


def _paired(reads1, reads2, genome, tmp_path, backend, **kwargs):
    """The contigs of the alignments that paired_alignments reads, and the
    primary alignments of each pair: the name of each mate, and its contig,
    position, strand, CIGAR and MAPQ, or None for an unmapped mate, which
    the bwa program places next to its mate."""

    def alignment(end):
        if end.is_unmapped:
            return end.query_name, None
        return end.query_name, (
            end.reference_name,
            end.reference_start,
            end.is_reverse,
            end.cigarstring,
            end.mapping_quality,
        )

    with hbm.paired_alignments(
        str(reads1), str(reads2), genome, backend=backend, tmp_dir=str(tmp_path), **kwargs
    ) as (headers, pairs):
        assert headers[0].references == headers[1].references
        return headers[0].references, [(alignment(end1), alignment(end2)) for end1, end2 in pairs]


def test_paired_alignments_backends_agree(synthetic_lib, indexed_genome, tmp_path):
    """The bwa program and pybwa give the same primary alignment of each
    mate, pair by pair, in the order of the fastq files, however many reads
    pybwa aligns at a time."""
    _needs_bwa()
    reads = (synthetic_lib.reads1, synthetic_lib.reads2)
    binary = _paired(*reads, indexed_genome, tmp_path, "binary", threads=2)
    python = _paired(*reads, indexed_genome, tmp_path, "python", threads=2)
    assert binary == python
    assert _paired(*reads, indexed_genome, tmp_path, "python", batch_size=7) == python
    contigs, pairs = python
    assert list(contigs) == list(synthetic_lib.chroms)
    with pysam.FastxFile(str(synthetic_lib.reads1)) as handle:
        names = [record.name for record in handle]
    assert [(end1[0], end2[0]) for end1, end2 in pairs] == list(zip(names, names))
    assert sum(end[1] is None for pair in pairs for end in pair) > 100
    assert os.listdir(tmp_path) == []


@pytest.mark.parametrize("backend", ["binary", "python"])
@pytest.mark.parametrize("n_reads", [(50, 47), (49, 50)], ids=["first-longer", "second-longer"])
def test_paired_alignments_stop_at_the_end_of_the_shorter_file(
    backend, n_reads, synthetic_lib, indexed_genome, tmp_path, caplog
):
    """Both backends align the reads of the shorter file, and those of the
    longer one up to its last: the bwa program leaves out the others, and
    pybwa does too, aligning a batch of 7 reads of each file at a time, the
    shorter file ending within a batch, or with one."""
    if backend == "binary":
        _needs_bwa()
    files = [
        _first_reads(reads, n, tmp_path / f"reads{mate}.fq")
        for mate, (reads, n) in enumerate(
            zip((synthetic_lib.reads1, synthetic_lib.reads2), n_reads), 1
        )
    ]
    _, pairs = _paired(*files, indexed_genome, tmp_path, backend, batch_size=7)
    assert len(pairs) == min(n_reads)
    assert all(end1[0] == end2[0] for end1, end2 in pairs)
    shorter, longer = files if n_reads[0] < n_reads[1] else files[::-1]
    assert [(r.levelname, r.getMessage()) for r in caplog.records] == [
        (
            "WARNING",
            f"{shorter} has fewer reads than {longer}: bwa mem leaves out the reads of "
            f"{longer} after the last of {shorter}.",
        )
    ]


@pytest.mark.parametrize("backend", ["binary", "python"])
def test_paired_alignments_refuse_mates_named_differently(
    backend, synthetic_lib, indexed_genome, tmp_path
):
    """Both backends stop on mates named differently, as the bwa program
    words it."""
    if backend == "binary":
        _needs_bwa()
    reads1 = _first_reads(synthetic_lib.reads1, 20, tmp_path / "reads1.fq")
    reads2 = _first_reads(synthetic_lib.reads2, 20, tmp_path / "reads2.fq", {12: "another"})
    with pytest.raises(
        RuntimeError, match=r'paired reads have different names: "sim000012", "another"'
    ):
        _paired(reads1, reads2, indexed_genome, tmp_path, backend)


def test_paired_alignments_stop_bwa(synthetic_lib, indexed_genome, monkeypatch):
    """A block that ends before the pairs do, or raises, stops the bwa
    program: the error raised is the block's."""
    _needs_bwa()
    started, popen = [], hbm.sp.Popen

    def recorded(*args, **kwargs):
        started.append(popen(*args, **kwargs))
        return started[-1]

    monkeypatch.setattr(hbm.sp, "Popen", recorded)
    reads = (str(synthetic_lib.reads1), str(synthetic_lib.reads2))
    with hbm.paired_alignments(*reads, indexed_genome, backend="binary") as (_, pairs):
        next(pairs)
    with (
        pytest.raises(KeyError, match="stopped"),
        hbm.paired_alignments(*reads, indexed_genome, backend="binary") as (_, pairs),
    ):
        next(pairs)
        raise KeyError("stopped")
    # Stopped by a signal, before the end of the alignments
    assert [proc.returncode < 0 for proc in started] == [True, True]


class _Record:
    """A SAM record of a read, by name and flag."""

    def __init__(self, name, flag):
        self.query_name, self.flag = name, flag


class _Program:
    """The bwa program, which ends with returncode, or runs on until killed."""

    def __init__(self, returncode=0, running=False):
        self.code = returncode
        self.returncode = None if running else returncode
        self.killed = False

    def poll(self):
        return self.returncode

    def kill(self):
        self.killed = True
        self.returncode = -9

    def wait(self):
        if self.returncode is None:
            self.returncode = self.code
        return self.returncode


#: Flags of the first and second mates, and of their other alignments
FIRST, SECOND, SECONDARY, SUPPLEMENTARY = 0x41, 0x81, 0x100, 0x800


def _program_pairs(records, program, stderr=b""):
    """The pairs that _program_pairs reads from records that the bwa program
    wrote, and stderr, as names and flags."""
    return [
        (end1.query_name, end1.flag, end2.query_name, end2.flag)
        for end1, end2 in hbm._program_pairs(
            records, program, io.BytesIO(stderr), "reads1.fq", "reads2.fq"
        )
    ]


@pytest.mark.parametrize(("mate", "shorter", "longer"), [("1st", 1, 2), ("2nd", 2, 1)])
def test_program_pairs(mate, shorter, longer, caplog):
    """The primary alignments of the mates of each read, one after the other,
    are paired; the other alignments are left out. A file with fewer reads,
    which bwa says on stderr, is warned of, as pybwa warns of it."""
    records = [
        _Record("a", FIRST),
        _Record("a", FIRST | SECONDARY),
        _Record("a", SECOND),
        _Record("a", SECOND | SUPPLEMENTARY),
        _Record("b", FIRST),
        _Record("b", SECOND),
    ]
    stderr = f"[M::mem_pestat] skip orientation FF\n[W::bseq_read] the {mate} file has fewer sequences.\n"
    assert _program_pairs(iter(records), _Program(), stderr.encode()) == [
        ("a", FIRST, "a", SECOND),
        ("b", FIRST, "b", SECOND),
    ]
    assert [r.getMessage() for r in caplog.records] == [
        f"reads{shorter}.fq has fewer reads than reads{longer}.fq: bwa mem leaves out the reads "
        f"of reads{longer}.fq after the last of reads{shorter}.fq."
    ]


@pytest.mark.parametrize(
    ("records", "name"),
    [
        ([("a", FIRST), ("b", FIRST)], "a"),
        ([("b", SECOND)], "b"),
        ([("a", FIRST), ("b", SECOND)], "a"),
        ([("a", FIRST), ("a", SECOND), ("c", FIRST)], "c"),
    ],
    ids=["two-first-mates", "second-mate-first", "mate-of-another-read", "first-mate-last"],
)
def test_program_pairs_refuse_mates_apart(records, name):
    """Mates that do not come one after the other, the first one first, are
    refused, by the name of the first read whose mate is not next to it."""
    with pytest.raises(
        RuntimeError,
        match=f"bwa mem -5SPM did not write the alignments of the mates of {name} one after the "
        "other.",
    ):
        _program_pairs(iter([_Record(*record) for record in records]), _Program())


def test_program_pairs_raise_the_error_of_bwa():
    """bwa that fails, once its records are read, raises with the last line
    of its stderr."""
    stderr = b'[M::process] read 40 sequences\n[mem_sam_pe] paired reads have different names: "a", "b"\n'
    with pytest.raises(
        RuntimeError,
        match=r"^bwa mem -5SPM failed \(exit code 1\): \[mem_sam_pe\] paired reads have different "
        r'names: "a", "b"$',
    ):
        _program_pairs(iter([_Record("a", FIRST), _Record("a", SECOND)]), _Program(1), stderr)


def _cut_short(records, error):
    """records, then error, as a SAM output that stops short."""
    yield from records
    raise error


@pytest.mark.parametrize(
    ("stderr", "reason"),
    [(b"[E::bwa_idx_load] fail to load\n", "[E::bwa_idx_load] fail to load"), (b"", "truncated")],
)
def test_program_pairs_cut_short(stderr, reason):
    """Output that stops short stops bwa, and raises with the last line of
    its stderr, or else the error of the output, once the pairs before have
    been read."""
    program = _Program(running=True)
    pairs = hbm._program_pairs(
        _cut_short([_Record("a", FIRST), _Record("a", SECOND)], OSError("truncated")),
        program,
        io.BytesIO(stderr),
        "reads1.fq",
        "reads2.fq",
    )
    assert next(pairs)[0].query_name == "a"
    with pytest.raises(RuntimeError, match=re.escape(f"failed (exit code -9): {reason}")):
        next(pairs)
    assert program.killed


def test_unknown_mapping_mode(synthetic_lib, indexed_genome, tmp_path, caplog):
    kwargs = dict(_five_spm_kwargs(synthetic_lib, indexed_genome), mapping="5spn", aligner="bwa")
    with pytest.raises(ValueError):
        hpi.full_pipeline(out_dir=str(tmp_path / "out"), **kwargs)
    assert "mapping must be either normal, iterative, cutsite or 5spm." in caplog.text


def test_5spm_command_line(synthetic_lib, indexed_genome, tmp_path):
    """-m 5spm is accepted in any case, and only aligns with bwa."""
    args = ["pipeline", "-m", "5SPM", "-a", "minimap2", "-g", indexed_genome]
    args += ["-o", str(tmp_path / "out"), str(synthetic_lib.reads1), str(synthetic_lib.reads2)]
    result = CliRunner().invoke(cli, args)
    assert "Mapping mode 5spm aligns with bwa mem -5SPM, not with minimap2" in str(result.exception)


# ---------------------------------------------------------------------------
# iteralign, missview
# ---------------------------------------------------------------------------


def test_iteralign_with_pybwa(synthetic_lib, indexed_genome, hide_tools, tmp_path):
    """iteralign aligns in-process the reads that the bwa program aligns."""
    _needs_bwa()
    work = tmp_path / "work"
    work.mkdir()
    bams = {}
    for backend in ("binary", "python"):
        bams[backend] = tmp_path / f"{backend}.bam"
        args = ["iteralign", "-a", "bwa", "--aligner-backend", backend, "-g", indexed_genome]
        args += ["-T", str(work), "-o", str(bams[backend]), str(synthetic_lib.reads1)]
        result = CliRunner().invoke(cli, args)
        assert result.exit_code == 0, result.output
        hide_tools("bwa")
    assert _records(bams["python"]) == _records(bams["binary"])
    assert list(work.iterdir()) == []


def test_missview_with_pybwa(synthetic_lib, hide_tools, tmp_path):
    """missview aligns its reads in-process without the bwa program, and
    writes the matrix that the bwa program gives."""
    _needs_bwa()
    genome = tmp_path / "small.fa"
    genome.write_text(">chr3\n" + synthetic_lib.chroms["chr3"][:4000] + "\n")
    matrices = []
    for backend in ("binary", "python"):
        work = tmp_path / backend
        args = ["missview", "-R", "60", "-a", "bwa", "--aligner-backend", backend]
        args += ["-T", str(work), str(genome), str(tmp_path / f"{backend}.png")]
        result = CliRunner().invoke(cli, args)
        assert result.exit_code == 0, result.output
        matrices.append((work / "abs_fragments_contacts_weighted.txt").read_text())
        hide_tools("bwa")
    assert matrices[0] == matrices[1]
