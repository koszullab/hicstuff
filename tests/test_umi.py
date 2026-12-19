"""PCR duplicates removed by UMI: hicstuff pipeline --umi.

The UMI ends the read name, @<read>_<UMI> as umi_tools extract and
autobcl2fastq write it, or @<read>:<UMI> as BCL Convert writes it: pairs at the
same coordinates are duplicates only if they carry the same UMI. The first
pair of each UMI at given coordinates is kept.
"""

import csv
import gzip
import logging
import re
from pathlib import Path

import click
import numpy as np
import pandas as pd
import pysam
import pytest
from click.testing import CliRunner

import hicstuff.io as hio
import hicstuff.pipeline as hpi
import hicstuff.stats as hcs
from hicstuff.cli import cli
from tests import synthetic as syn

HEADER = (
    "## pairs format v1.0\n#sorted: chr1-chr2-pos1-pos2\n"
    "#columns: readID chr1 pos1 chr2 pos2 strand1 strand2 frag1 frag2\n"
)
#: The columns of the coordinates of a pair: all but readID.
COORDS = ["chr1", "pos1", "chr2", "pos2", "strand1", "strand2", "frag1", "frag2"]


# ---------------------------------------------------------------------------
# The UMI of a read name
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("name", "umi"),
    [
        # umi_tools extract, autobcl2fastq
        ("VH01234:12:AAAKWNFM5:1:1101:1000:2000_ACGTACGTA", "ACGTACGTA"),
        ("VH01234:12:AAAKWNFM5:1:1101:1000:2000_ACGTNNNNN", "ACGTNNNNN"),
        # after a cell barcode, as umi_tools extract writes both: the last
        ("SRR1234.5_CCGGTTAA_ACGTACGT", "ACGTACGT"),
        # BCL Convert: the 8th field, two UMIs joined by + for dual UMIs
        ("A00123:8:HV2KTDSXY:1:1101:1000:2000:ACGTAC", "ACGTAC"),
        ("A00123:8:HV2KTDSXY:1:1101:1000:2000:ACGTAC+TTGANN", "ACGTAC+TTGANN"),
        # fastp, with a prefix
        ("NB551106:9:H5Y5GBGX2:1:22306:18028:6489:UMI_GAGTCCGA", "GAGTCCGA"),
        # the pairs that mapping mode cutsite makes from a read pair
        ("VH01234:12:AAAKWNFM5:1:1101:1000:2000_ACGTACGTA:01", "ACGTACGTA"),
        ("A00123:8:HV2KTDSXY:1:1101:1000:2000:ACGTAC+TTGANN:12", "ACGTAC+TTGANN"),
        # a mate suffix
        ("VH01234:12:AAAKWNFM5:1:1101:1000:2000_ACGTACGTA/2", "ACGTACGTA"),
        # no UMI
        ("VH01234:12:AAAKWNFM5:1:1101:1000:2000", None),
        ("VH01234:12:AAAKWNFM5:1:1101:1000:2000:01", None),
        ("VH01234:12:AAAKWNFM5:1:1101:1000:2000/1", None),
        ("SRR1234.5", None),
        ("ACGTACGT", None),
        ("read_acgt", None),
        ("read_ACGU", None),
        ("read_", None),
        ("read_ACGT+", None),
        ("read_+ACGT", None),
        ("read_ACGT+TT+GG", None),
        # bases after a colon that is not the 8th field's: the index that ends
        # a FASTQ comment joined to the name, or a name of another form
        ("A00123:8:HV2KTDSXY:1:1101:1000:2000_1:N:0:ACGTACGT", None),
        ("A00123:8:HV2KTDSXY:1:1101:1000:2000_1:N:0:ACGTACGT+TTGATTGA", None),
        ("SRR1234.5:ACGTACGT", None),
        ("x:N", None),
    ],
)
def test_read_umi(name, umi):
    assert hio.read_umi(name) == umi


# ---------------------------------------------------------------------------
# filter_pcr_dup
# ---------------------------------------------------------------------------

#: Pairs sorted by coordinates, as the pipeline sorts them, at three
#: coordinates, with the UMIs of umi_tools (_) and of BCL Convert (:).
UMI_PAIRS = [
    "rA_AAAA\tseq1\t10\tseq1\t50\t+\t+\t1\t2\n",
    "rB_AAAA\tseq1\t10\tseq1\t50\t+\t+\t1\t2\n",  # rA's UMI: a duplicate
    "rC_CCCC\tseq1\t10\tseq1\t50\t+\t+\t1\t2\n",  # another UMI: kept
    "rD_AAAA\tseq1\t10\tseq1\t50\t+\t+\t1\t2\n",  # rA's UMI, after rC: a duplicate
    "rE:1:FC:1:1101:10:20:CCCC\tseq1\t10\tseq1\t50\t+\t+\t1\t2\n",  # rC's UMI, BCL Convert's
    "rF_AAAA\tseq1\t10\tseq1\t60\t+\t+\t1\t2\n",  # other coordinates: kept
    "rG_GGGG:01\tseq1\t20\tseq1\t60\t+\t-\t1\t2\n",  # a pair of mapping mode cutsite
    "rH_GGGG:10\tseq1\t20\tseq1\t60\t+\t-\t1\t2\n",  # rG's UMI: a duplicate
    "rI_GG+TT\tseq1\t20\tseq1\t60\t+\t-\t1\t2\n",  # dual UMIs, another: kept
]
#: The pairs kept with and without UMI.
KEPT_BY_UMI = ["rA_AAAA", "rC_CCCC", "rF_AAAA", "rG_GGGG:01", "rI_GG+TT"]
KEPT_BY_COORDINATES = ["rA_AAAA", "rF_AAAA", "rG_GGGG:01"]


def _quoted(line):
    """A pairs line with its read name in quotes, which the csv module reads."""
    name, rest = line.split("\t", 1)
    return f'"{name}"\t{rest}'


def _kept(path):
    """The read names of the pairs of a pairs file, as the csv module reads them."""
    with open(path, newline="") as handle:
        lines = [line for line in handle if not line.startswith("#")]
    return [row[0] for row in csv.reader(lines, delimiter="\t")]


@pytest.mark.parametrize(
    "quoted_from",
    [None, 0, 1, 2, 4],
    ids=["text", "csv", "csv-from-a-duplicate", "csv-from-a-new-umi", "csv-from-a-repeated-umi"],
)
@pytest.mark.parametrize("umi", [True, False], ids=["umi", "coordinates"])
def test_filter_pcr_dup_by_umi(umi, quoted_from, tmp_path, caplog, monkeypatch):
    """With umi, the first pair of each UMI at given coordinates is kept,
    whichever separator its read name has; without, the first pair at them.
    The lines with quotes, read by the csv module from the first on, are told
    as the plain ones are, at coordinates whose pairs the text comparison
    began (rB, after rA; rE, after rA and rC)."""
    monkeypatch.setattr(hpi, "_PAIRS_BATCH", 2)
    caplog.set_level(logging.INFO)
    lines = list(UMI_PAIRS)
    if quoted_from is not None:
        lines[quoted_from] = _quoted(lines[quoted_from])
    pairs, pcr_free = tmp_path / "sorted.pairs", tmp_path / "pcrfree.pairs"
    pairs.write_text(HEADER + "".join(lines))
    kept = KEPT_BY_UMI if umi else KEPT_BY_COORDINATES
    assert hpi.filter_pcr_dup(str(pairs), str(pcr_free), umi=umi) == len(kept)
    assert _kept(pcr_free) == kept
    assert pcr_free.read_text().startswith(HEADER)
    filtered = len(UMI_PAIRS) - len(kept)
    assert (
        f"PCR duplicates have been filtered out ({filtered}/{len(UMI_PAIRS)} pairs)" in caplog.text
    )
    assert ("2 pairs kept for their UMI" in caplog.text) is umi
    assert ("Removing PCR duplicates by UMI" in caplog.text) is umi
    assert "carry none" not in caplog.text


def test_filter_pcr_dup_by_umi_without_umi(tmp_path, caplog):
    """Pairs whose read names carry no UMI are duplicates of the pairs without
    UMI at their coordinates, as samtools markdup tells them; the run warns
    of those compared for their UMI."""
    caplog.set_level(logging.INFO)
    lines = [
        "rA\tseq1\t10\tseq1\t50\t+\t+\t1\t2\n",
        "rB_AAAA\tseq1\t10\tseq1\t50\t+\t+\t1\t2\n",
        "rC\tseq1\t10\tseq1\t50\t+\t+\t1\t2\n",
        "rD\tseq1\t20\tseq1\t50\t+\t+\t1\t2\n",
    ]
    pairs, pcr_free = tmp_path / "sorted.pairs", tmp_path / "pcrfree.pairs"
    pairs.write_text(HEADER + "".join(lines))
    assert hpi.filter_pcr_dup(str(pairs), str(pcr_free), umi=True) == 3
    assert _kept(pcr_free) == ["rA", "rB_AAAA", "rD"]
    # rA, once rB comes, and rC; rD is alone at its coordinates
    assert "2 pairs compared for their UMI carry none" in caplog.text
    assert "1 pairs kept for their UMI" in caplog.text


def test_filter_pcr_dup_reads_umis_of_repeated_coordinates_only(tmp_path, monkeypatch):
    """The UMIs are read at coordinates where a second pair comes, and there
    alone: a run of mostly unique pairs reads few."""
    read = []

    def read_umi(name):
        read.append(name)
        return name.rsplit("_", 1)[1]

    monkeypatch.setattr(hio, "read_umi", read_umi)
    pairs, pcr_free = tmp_path / "sorted.pairs", tmp_path / "pcrfree.pairs"
    pairs.write_text(HEADER + "".join(UMI_PAIRS[4:7]))
    hpi.filter_pcr_dup(str(pairs), str(pcr_free), umi=True)
    # rE, rF and rG, each alone at its coordinates
    assert read == []
    pairs.write_text(HEADER + "".join(UMI_PAIRS[:3]))
    hpi.filter_pcr_dup(str(pairs), str(pcr_free), umi=True)
    assert read == ["rA_AAAA", "rB_AAAA", "rC_CCCC"]


# ---------------------------------------------------------------------------
# The reads of a run must carry a UMI
# ---------------------------------------------------------------------------


def _fastq(path, name, mate=1):
    """A FASTQ file of one read, compressed if its name ends with .gz."""
    record = f"@{name} {mate}:N:0:ACGTACGT+TTGATTGA\nACGTACGTAC\n+\nIIIIIIIIII\n"
    if str(path).endswith(".gz"):
        with gzip.open(path, "wt") as handle:
            handle.write(record)
    else:
        Path(path).write_text(record)
    return str(path)


def _bam(path, name):
    """A BAM file of one unmapped read."""
    header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "seq1", "LN": 1000}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as bam:
        read = pysam.AlignedSegment(bam.header)
        read.query_name, read.flag = name, 4
        read.query_sequence, read.query_qualities = "ACGT", pysam.qualitystring_to_array("IIII")
        bam.write(read)
    return str(path)


def _pairs(path, name):
    """A pairs file of one pair, compressed if its name ends with .gz."""
    text = HEADER + f"{name}\tseq1\t10\tseq1\t50\t+\t+\t1\t2\n"
    if str(path).endswith(".gz"):
        with gzip.open(path, "wt") as handle:
            handle.write(text)
    else:
        Path(path).write_text(text)
    return str(path)


@pytest.mark.parametrize(
    ("stage", "write", "suffix"),
    [
        ("fastq", _fastq, ".fq.gz"),
        ("fastq", _fastq, ".fq"),
        ("bam", _bam, ".bam"),
        ("pairs", _pairs, ".pairs"),
        ("pairs_idx", _pairs, ".pairs.gz"),
    ],
)
def test_check_umis(stage, write, suffix, tmp_path):
    """The first read of each input, of any start stage, must carry a UMI:
    the error names the file, the read and the UMIs read."""
    with_umi = [
        write(tmp_path / f"umi{suffix}", "VH01234:12:AAAKWNFM5:1:1101:1000:2000_ACGTACGTA"),
        write(tmp_path / f"bcl{suffix}", "A00123:8:HV2KTDSXY:1:1101:1000:2000:ACGTAC+TTGANN"),
    ]
    hpi._check_umis(with_umi, stage)
    without = write(tmp_path / f"plain{suffix}", "VH01234:12:AAAKWNFM5:1:1101:1000:2000")
    with pytest.raises(ValueError, match="carry none") as error:
        hpi._check_umis([*with_umi, without], stage)
    message = str(error.value)
    assert without in message
    assert "first read is named VH01234:12:AAAKWNFM5:1:1101:1000:2000." in message
    assert hio._UMI_FORMATS in message


def test_check_umis_leaves_missing_empty_and_unreadable_files(tmp_path):
    """A file that does not exist, holds no read, or cannot be read, is left
    to the checks that tell them."""
    empty = tmp_path / "empty.fq"
    empty.write_text("")
    binary = tmp_path / "binary.fq"
    binary.write_bytes(bytes(range(256)) * 4)
    damaged = tmp_path / "damaged.fq.gz"
    damaged.write_bytes(gzip.compress(b"@r_ACGT\nACGT\n+\nIIII\n")[:12])
    hpi._check_umis([str(tmp_path / "missing.fq.gz"), str(empty), str(binary), str(damaged)])
    pairs = tmp_path / "empty.pairs"
    pairs.write_text(HEADER)
    hpi._check_umis([str(pairs)], "pairs_idx")
    hpi._check_umis([str(binary)], "bam")


def test_full_pipeline_umi_refuses_reads_without_umi(tmp_path, caplog):
    """umi=True with reads that carry no UMI raises ValueError before the run
    writes anything."""
    out_dir = tmp_path / "out"
    with pytest.raises(ValueError, match="carry none"):
        hpi.full_pipeline(
            genome="test_data/genome/seq.fa",
            input1="test_data/sample.reads_for.fastq.gz",
            input2="test_data/sample.reads_rev.fastq.gz",
            mapping="5spm",
            aligner_backend="python",
            enzyme="DpnII",
            out_dir=str(out_dir),
            umi=True,
        )
    assert not out_dir.exists()
    assert "test_data/sample.reads_for.fastq.gz carry none" in caplog.text


def test_pipeline_umi_refuses_reads_without_umi(tmp_path):
    """hicstuff pipeline --umi with reads that carry no UMI is a usage error,
    before the run starts."""
    out_dir = tmp_path / "out"
    result = CliRunner().invoke(
        cli,
        [
            "pipeline",
            "--umi",
            "-e",
            "DpnII",
            "-g",
            "test_data/genome/seq.fa",
            "-o",
            str(out_dir),
            "test_data/sample.reads_for.fastq.gz",
            "test_data/sample.reads_rev.fastq.gz",
        ],
    )
    output = click.unstyle(result.output)
    assert result.exit_code == 2, output
    assert "--umi removes PCR duplicates by UMI" in output
    assert "NS500199:33:H3LCGBGXX:3:23603:9127:17653" in output
    assert not out_dir.exists()


def test_pipeline_umi_refuses_pairs_without_umi(tmp_path):
    """From pairs too: the read name of the first pair must carry a UMI."""
    out_dir = tmp_path / "out"
    result = CliRunner().invoke(
        cli,
        [
            "pipeline",
            "--umi",
            "-S",
            "pairs_idx",
            "-e",
            "DpnII",
            "-g",
            "test_data/genome/seq.fa",
            "-o",
            str(out_dir),
            "test_data/valid_idx.pairs",
        ],
    )
    output = click.unstyle(result.output)
    assert result.exit_code == 2, output
    assert "test_data/valid_idx.pairs carry none" in output
    assert not out_dir.exists()


# ---------------------------------------------------------------------------
# Runs
# ---------------------------------------------------------------------------


def _dedup(pairs_file, umi):
    """The read names of the pairs that removing the PCR duplicates of a pairs
    file sorted by coordinates keeps, told with pandas: the first pair at
    each coordinates, and with umi, of each UMI at them."""
    names = ["readID", *COORDS]
    pairs = pd.read_csv(pairs_file, sep="\t", comment="#", names=names, dtype=str)
    keys = list(COORDS)
    if umi:
        pairs["umi"] = [hio.read_umi(name) for name in pairs.readID]
        assert pairs.umi.notna().all()
        keys.append("umi")
    return pairs.drop_duplicates(subset=keys, keep="first").readID.tolist()


def test_full_pipeline_umi_from_indexed_pairs(tmp_path, caplog):
    """A run from indexed pairs with umi, which sets pcr_duplicates, keeps the
    first pair of each UMI at given coordinates: of a read pair and its PCR
    duplicate, which carries its UMI, one stays; a pair at its coordinates
    with another UMI, another molecule, stays with it. By coordinates alone,
    one pair stays at each. The pairs of test_data already share coordinates
    (a fourth of them): each of their read pairs has a UMI of its own."""
    caplog.set_level(logging.INFO)
    with open("test_data/valid_idx.pairs") as handle:
        header = [line for line in handle if line.startswith("#")]
    with open("test_data/valid_idx.pairs") as handle:
        lines = [line.split("\t", 1) for line in handle if not line.startswith("#")]
    rng = np.random.default_rng(7)
    given, copies, molecules = [], {}, {}
    for k, (name, rest) in enumerate(lines):
        umi = "".join(rng.choice(list("ACGT"), 8))
        given.append(f"{name}_{umi}\t{rest}")
        if k % 10 == 0:  # a PCR duplicate, its UMI
            copies[f"{name}.dup_{umi}"] = f"{name}_{umi}"
            given.append(f"{name}.dup_{umi}\t{rest}")
        elif k % 10 == 5:  # another molecule at its coordinates, another UMI
            other = "".join(rng.choice(list("ACGT"), 8))
            while other == umi:
                other = "".join(rng.choice(list("ACGT"), 8))
            molecules[f"{name}.other_{other}"] = f"{name}_{umi}"
            given.append(f"{name}.other_{other}\t{rest}")
    pairs = tmp_path / "given.pairs"
    pairs.write_text("".join(header) + "".join(given))
    kept = {}
    for name, umi in (("umi", True), ("coordinates", False)):
        out_dir = tmp_path / name
        hpi.full_pipeline(
            genome="test_data/genome/seq.fa",
            input1=str(pairs),
            start_stage="pairs_idx",
            enzyme="DpnII",
            out_dir=str(out_dir),
            mat_fmt="graal",
            pcr_duplicates=not umi,
            umi=umi,
            no_cleanup=True,
        )
        with gzip.open(out_dir / "valid_idx_pcrfree.pairs.gz", "rt") as handle:
            kept[name] = _kept_names(handle)
        # As pandas tells them, from the run's pairs sorted by coordinates
        assert kept[name] == _dedup(out_dir / "tmp" / "valid_idx.pairs", umi)
    by_umi, by_coordinates = set(kept["umi"]), set(kept["coordinates"])
    for group in [*copies.items(), *molecules.items()]:
        assert len(by_coordinates.intersection(group)) <= 1
    for group in copies.items():
        assert len(by_umi.intersection(group)) == 1
    for group in molecules.items():
        assert set(group) <= by_umi
    log = (tmp_path / "umi").glob("hicstuff_*.log")
    log_text = next(log).read_text()
    removed = len(given) - len(kept["umi"])
    assert removed >= len(copies)
    assert f"PCR duplicates have been filtered out ({removed}/{len(given)} pairs)" in log_text
    extra = len(kept["umi"]) - len(kept["coordinates"])
    assert extra >= len(molecules)
    assert f"{extra} pairs kept for their UMI" in log_text


def _kept_names(handle):
    return [line.split("\t", 1)[0] for line in handle if not line.startswith("#")]


@pytest.fixture(scope="session")
def umi_lib(synthetic_lib, tmp_path_factory):
    """The synthetic library, its read names ending with a UMI, as
    autobcl2fastq writes them: @<read>_<UMI> <comment>. Each read pair has a
    random UMI; half of its PCR duplicates carry it, and the other half
    another one: they are then other molecules at its coordinates."""
    rng = np.random.default_rng(2026)
    truth = synthetic_lib.truth

    def draw():
        return "".join(rng.choice(list("ACGT"), 9))

    umis = {name: draw() for name in truth.read_id}
    same, other = [], []
    duplicates = truth[truth.kind == "duplicate"]
    for k, (name, original) in enumerate(zip(duplicates.read_id, duplicates.dup_of, strict=True)):
        if k % 2:
            while umis[name] == umis[original]:
                umis[name] = draw()
            other.append(name)
        else:
            umis[name] = umis[original]
            same.append(name)
    root = tmp_path_factory.mktemp("umi_reads")
    reads = []
    for mate, source in ((1, synthetic_lib.reads1), (2, synthetic_lib.reads2)):
        dest = root / f"reads_R{mate}.fq.gz"
        with gzip.open(source, "rt") as src, gzip.open(dest, "wt") as dst:
            for k, line in enumerate(src):
                if k % 4 == 0:
                    name = line[1:].split()[0]
                    line = f"@{name}_{umis[name]} {mate}:N:0:ACGTACGT+TTGATTGA\n"
                dst.write(line)
        reads.append(str(dest))
    return {"reads": reads, "umis": umis, "same": same, "other": other, "truth": truth}


def _dedup_input(run):
    """The read names of the pairs whose PCR duplicates a run removed."""
    with open(run.tmp("valid_idx_filtered.pairs")) as handle:
        return _kept_names(handle)


def _five_spm_run(run_pipeline, indexed_genome, umi_lib, name, **extra):
    return run_pipeline(
        name,
        genome=indexed_genome,
        input1=umi_lib["reads"][0],
        input2=umi_lib["reads"][1],
        mapping="5spm",
        enzyme=syn.LIBRARY_ENZYME,
        filter_events=True,
        no_cleanup=True,
        **extra,
    )


def test_5spm_run_removes_duplicates_by_umi(umi_lib, indexed_genome, run_pipeline):
    """A run from reads whose names end with a UMI, aligned in mapping mode
    5spm: with umi, the PCR duplicates that carry the UMI of their read pair
    go, and those with another UMI stay, as other molecules; by coordinates
    alone, both go. Each run keeps the pairs that pandas keeps from its
    sorted pairs, filtered of their 3C events."""
    by_umi = _five_spm_run(run_pipeline, indexed_genome, umi_lib, "umi_5spm", umi=True)
    by_coordinates = _five_spm_run(
        run_pipeline, indexed_genome, umi_lib, "umi_reads_5spm", pcr_duplicates=True
    )
    kept = {}
    for name, run in (("umi", by_umi), ("coordinates", by_coordinates)):
        with gzip.open(run.path("valid_idx_pcrfree.pairs.gz"), "rt") as handle:
            kept[name] = _kept_names(handle)
        assert kept[name] == _dedup(run.tmp("valid_idx_filtered.pairs"), name == "umi")
    # The read pairs and their PCR duplicates, by the truth table: one stays
    # by coordinates; by UMI, one of each UMI
    present = {name.rsplit("_", 1)[0] for name in _dedup_input(by_umi)}
    by_umi_names = {name.rsplit("_", 1)[0] for name in kept["umi"]}
    by_coordinate_names = {name.rsplit("_", 1)[0] for name in kept["coordinates"]}
    truth = umi_lib["truth"]
    groups = {}
    for name, original in zip(truth.read_id, truth.dup_of, strict=True):
        if original:
            groups.setdefault(original, [original]).append(name)
    told = {"same": 0, "other": 0}
    for members in groups.values():
        if not present.issuperset(members):
            continue
        umis = {umi_lib["umis"][name] for name in members}
        assert len(by_umi_names.intersection(members)) == len(umis)
        assert len(by_coordinate_names.intersection(members)) == 1
        told["same"] += any(name in umi_lib["same"] for name in members)
        told["other"] += len(umis) > 1
    assert told["same"] and told["other"]
    # The pairs kept for their UMI: those of the run by UMI alone
    extra = len(kept["umi"]) - len(kept["coordinates"])
    assert extra >= told["other"]
    assert f"{extra} pairs kept for their UMI" in by_umi.log_text
    assert "Removing PCR duplicates by UMI" in by_umi.log_text
    assert "carry none" not in by_umi.log_text
    # hicstuff stats reads the duplicates of the run by UMI as those of any run
    numbers = hcs.log_numbers(by_umi.log)
    assert numbers["pcr_duplicates"] > 0
    stats = hcs.get_pipeline_stats(by_umi.log)
    assert stats["PCR duplicates"] == numbers["pcr_duplicates"]
    # The orientation maps hold the pairs before the filter, without their
    # duplicates by UMI
    assert re.search(
        r"Orientation maps, unbalanced, of the pairs before --filter, without their \d+ PCR "
        r"duplicates by UMI: ",
        by_umi.log_text,
    )


def test_cutsite_run_removes_duplicates_by_umi(umi_lib, indexed_genome, run_pipeline):
    """Mapping mode cutsite names the pairs it makes from a read pair after it,
    followed by the numbers of their pieces (_<UMI>:01): their UMIs are read
    all the same."""
    run = run_pipeline(
        "umi_cutsite",
        genome=indexed_genome,
        input1=umi_lib["reads"][0],
        input2=umi_lib["reads"][1],
        aligner="bowtie2",
        mapping="cutsite",
        enzyme=syn.LIBRARY_ENZYME,
        umi=True,
        no_cleanup=True,
    )
    with gzip.open(run.path("valid_idx_pcrfree.pairs.gz"), "rt") as handle:
        kept = _kept_names(handle)
    assert all(re.fullmatch(r"sim\d{6}_[ACGT]{9}:\d+", name) for name in kept)
    assert kept == _dedup(run.tmp("valid_idx.pairs"), umi=True)
    assert "carry none" not in run.log_text
    assert re.search(r"[1-9]\d* pairs kept for their UMI", run.log_text)


def test_pipeline_command_removes_duplicates_by_umi(umi_lib, indexed_genome, tmp_path):
    """hicstuff pipeline --umi, which sets -D, removes the PCR duplicates by
    UMI: the log's command and lines say so."""
    out_dir = tmp_path / "out"
    result = CliRunner().invoke(
        cli,
        [
            "pipeline",
            "--umi",
            "-m",
            "5spm",
            "-e",
            syn.LIBRARY_ENZYME,
            "-M",
            "none",
            "-g",
            indexed_genome,
            "-o",
            str(out_dir),
            *umi_lib["reads"],
        ],
    )
    assert result.exit_code == 0, result.output
    log = next(out_dir.glob("hicstuff_*.log")).read_text()
    assert re.search(r"^## cmd: \S+ pipeline --umi -m 5spm ", log, re.MULTILINE)
    assert "Removing PCR duplicates by UMI" in log
    assert "PCR duplicates have been filtered out" in log
    assert (out_dir / "valid_idx_pcrfree.pairs.gz").is_file()
