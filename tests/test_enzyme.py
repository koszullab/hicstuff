"""hicstuff enzyme: the restriction enzymes of a library, inferred from its reads.

The libraries here are random reads (GC 50 %), into which the marks of an
enzyme are written: its ligation junction at a random place of a share of the
reads, or its end at the start of a share of them, as a library whose reads
were cut at their junctions holds them.
"""

import gzip
import logging
import re
import shutil
from pathlib import Path

import numpy as np
import pytest
from click.testing import CliRunner

import hicstuff.cutsite as hcc
import hicstuff.digest as hcd
import hicstuff.enzyme as hce
import hicstuff.log as hcl
import hicstuff.pipeline as hpi
import hicstuff.report as hrep
from hicstuff._report import read_txt
from hicstuff.cli import _library_name, cli
from tests.conftest import skip_unless_can_align
from tests.test_synthetic_cli import text

_BASES = np.array(list("ACGT"))


def _fill(rng, seq):
    """seq, of IUPAC's codes, with a base for each code that stands for more."""
    return "".join(rng.choice(list(hce._IUPAC[code])) for code in seq)


def _write_fastq(path, seqs):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "wt") as handle:
        for i, seq in enumerate(seqs):
            handle.write(f"@r{i}\n{seq}\n+\n{'I' * len(seq)}\n")
    return path


def _reads(rng, n, length, junctions=(), starts=(), share=0.1):
    """n random reads of length: a share of them with one of junctions at a
    random place, and a share starting with one of starts."""
    seqs = []
    for _ in range(n):
        seq = list(rng.choice(_BASES, length))
        if junctions and rng.random() < share:
            junction = _fill(rng, junctions[rng.integers(len(junctions))])
            at = int(rng.integers(0, length - len(junction)))
            seq[at : at + len(junction)] = junction
        if starts and rng.random() < share:
            start = _fill(rng, starts[rng.integers(len(starts))])
            seq[: len(start)] = start
        seqs.append("".join(seq))
    return seqs


def _library(directory, name="lib", n=4000, length=100, seed=0, **marks):
    """A library of read pairs, its R1 and R2 FASTQ files, gzipped."""
    rng = np.random.default_rng(seed)
    return tuple(
        _write_fastq(directory / f"{name}_R{mate}.fq.gz", _reads(rng, n, length, **marks))
        for mate in (1, 2)
    )


def _infer(directory, which="hic", **library):
    return hce.infer(hce.read_sample(*_library(directory, **library)), which)


def _row(inference, name):
    table = inference.tables["enzyme_candidates"]
    return table[table["enzyme"] == name].iloc[0]


# ---------------------------------------------------------------------------
# The candidates
# ---------------------------------------------------------------------------


def test_candidate_ends():
    dpnii, hinfi = hce.candidate("DpnII"), hce.candidate("HinfI")
    assert (dpnii.left, dpnii.right, dpnii.junctions, dpnii.starts) == (
        "GATC",
        "GATC",
        ("GATCGATC",),
        ("GATC",),
    )
    assert (hinfi.left, hinfi.right, hinfi.junctions, hinfi.starts) == (
        "GANT",
        "ANTC",
        ("GANTANTC",),
        ("ANTC",),
    )
    assert "MboI" in dpnii.isoschizomers
    assert hce.candidate("HindIII").junctions == ("AAGCTAGCTT",)
    # A site that is not its reverse complement's: both strands' junctions
    bbvci = hce.candidate("BbvCI")
    assert len(bbvci.junctions) == 2
    assert bbvci.junctions[0] == hce._reverse_complement(bbvci.junctions[1])


@pytest.mark.parametrize(
    "name, why",
    [
        ("NlaIII", "leaves no 5' overhang"),
        ("EcoRV", "leaves no 5' overhang"),
        ("NotAnEnzyme", "is not a restriction enzyme"),
        ("CommOnly", "is not a restriction enzyme"),
        ("Aba13301I", "Biopython does not know where Aba13301I"),
    ],
)
def test_candidate_refused(name, why):
    with pytest.raises(ValueError, match=why):
        hce.candidate(name)


def test_guards():
    # An enzyme whose cuts are unknown has no ends; a count against none
    # expected, or a share of nothing, no number
    from Bio.Restriction import Aba13301I

    assert hce._ends(Aba13301I) is None
    assert hce._ratio(3, 0) is None
    assert hce._pct(1, 0) is None
    # A site of too many codes to expand holds, and begins with, none
    many = ("N" * 7,)
    assert hce._stands_for(many[0]) > hce._MOST_EXPANSIONS
    assert not hce._holds(many, ("GATC",))
    assert not hce._begins(many, ("GATC",))


def test_candidates():
    assert [enzyme.name for enzyme in hce.candidates("hic")] == list(hce.PANEL)
    assert [enzyme.name for enzyme in hce.candidates("HIC")] == list(hce.PANEL)
    # Isoschizomers are one candidate, the first named
    assert [enzyme.name for enzyme in hce.candidates("DpnII, MboI,HinfI")] == ["DpnII", "HinfI"]
    assert [enzyme.name for enzyme in hce.candidates(["HinfI"])] == ["HinfI"]
    every = hce.candidates("all")
    names = [enzyme.name for enzyme in every]
    assert len(every) > 100
    assert len({enzyme.site for enzyme in every}) == len(every)
    # Named after the enzyme of the panel of their site
    assert {"DpnII", "HinfI", "HpaII"} <= set(names)
    assert not {"MboI", "MspI", "NlaIII"} & set(names)
    with pytest.raises(ValueError, match="No enzyme"):
        hce.candidates(" , ")


# ---------------------------------------------------------------------------
# The reads
# ---------------------------------------------------------------------------


def test_read_sample(tmp_path, caplog):
    r1, r2 = _library(tmp_path, n=300, length=50)
    sample = hce.read_sample(r1, r2, n=100)
    assert (sample.paired, sample.read_pairs, sample.reads) == (True, 100, 200)
    assert sample.files == ((str(r1),), (str(r2),))
    with gzip.open(r1, "rt") as handle:
        first = handle.read().split("\n")[1]
    assert bytes(sample.buffers[0][:50]) == first.encode()
    assert sample.heads[0][: hce._HEAD] == first[: hce._HEAD].encode()
    assert hce.read_sample(r1, r2, n=0).read_pairs == 300
    single = hce.read_sample(r1, n=None)
    assert (single.paired, single.read_pairs, single.reads, single.files) == (
        False,
        300,
        300,
        ((str(r1),),),
    )
    # Files of a mate are read one after the other, and those after the
    # first n reads are not opened
    assert hce.read_sample([r1, r1], [r2, r2], n=500).read_pairs == 500
    missing = tmp_path / "missing.fq.gz"
    assert hce.read_sample([r1, missing], [r2, missing], n=100).read_pairs == 100
    # Mates of different lengths: the pairs of the shorter
    short = _write_fastq(tmp_path / "short.fq", ["ACGT" * 10] * 40)
    with caplog.at_level(logging.WARNING, logger="hicstuff"):
        sample = hce.read_sample(r1, short)
    assert sample.read_pairs == 40
    assert [len(lengths) for lengths in sample.lengths] == [40, 40]
    assert len(sample.buffers[0]) == 40 * 51
    assert "do not hold as many reads" in caplog.text


def test_read_sample_refuses_no_read(tmp_path):
    empty = tmp_path / "empty.fq"
    empty.write_text("")
    with pytest.raises(ValueError, match="No read in"):
        hce.read_sample(empty)


def test_composition():
    rng = np.random.default_rng(1)
    reads = "\n".join("".join(rng.choice(_BASES, 100)) for _ in range(2000)).encode()
    composition = hce.Composition.of([reads])
    assert composition.probability("GATC") == pytest.approx(1 / 256, rel=0.1)
    # IUPAC's codes stand for their bases
    assert composition.probability("GANTC") == pytest.approx(1 / 256, rel=0.1)
    assert composition.probability("W") == pytest.approx(0.5, rel=0.05)
    assert composition.probability("N") == pytest.approx(1)
    assert composition.probability("AC") == pytest.approx(1 / 16, rel=0.1)
    # A composition of nothing expects every sequence alike
    assert hce.Composition.of([b"", b"AC"]).probability("GATC") == pytest.approx(1 / 256)


# ---------------------------------------------------------------------------
# The inference
# ---------------------------------------------------------------------------


def test_infer_junctions(tmp_path):
    inference = _infer(tmp_path, junctions=("GATCGATC",))
    assert inference.enzymes == ["DpnII"]
    assert inference.found == "DpnII"
    section = inference.section
    assert (section["enzymes"], section["top_candidate"]) == ("DpnII", "DpnII")
    assert section["top_enrichment"] > 20
    assert (section["paired"], section["read_pairs"], section["reads"]) == (True, 4000, 8000)
    # A tenth of the reads, and those with a junction by chance
    assert 9 < section["junction_reads_pct"] < 11
    assert section["junction_reads_pct"] == pytest.approx(
        (section["r1_junction_reads_pct"] + section["r2_junction_reads_pct"]) / 2
    )
    assert section["junction_pairs_pct"] > section["r1_junction_reads_pct"]
    # Those whose junction leaves pieces longer than the seed size
    assert 5 < section["cut_reads_pct"] < section["junction_reads_pct"]
    table = inference.tables["enzyme_candidates"]
    assert list(table.columns) == list(hce._CANDIDATE_COLUMNS)
    assert table.iloc[0]["enzyme"] == "DpnII"
    assert bool(table.iloc[0]["called"])
    assert table["called"].sum() == 1
    # BamHI and BglII flank DpnII's junction by chance: DpnII's marks
    for name in ("BamHI", "BglII"):
        assert _row(inference, name)["explained_by"] == "DpnII"
    per_read = inference.tables["enzyme_junctions_per_read"]
    assert per_read["reads"].sum() == 8000
    assert list(per_read["junctions"]) == ["0", "1", "2", "3", "4+"]
    positions = inference.tables["enzyme_junction_positions"]
    assert positions["junctions"].sum() == per_read["reads"].iloc[1:].mul([1, 2, 3, 4]).sum()
    assert inference.tables["enzyme_hybrids"].empty


def test_infer_two_enzymes_and_their_hybrids(tmp_path):
    junctions = ("GATCGATC", "GANTANTC", "GATCANTC", "GANTGATC")
    inference = _infer(tmp_path, junctions=junctions, share=0.6)
    assert sorted(inference.enzymes) == ["DpnII", "HinfI"]
    hybrids = inference.tables["enzyme_hybrids"]
    assert len(hybrids) == 1
    assert set(hybrids.iloc[0]["enzymes"].split("+")) == {"DpnII", "HinfI"}
    assert hybrids.iloc[0]["junction_enrichment"] > 4


def test_infer_starts(tmp_path):
    # Reads cut at their junctions start with an end of the enzyme
    inference = _infer(tmp_path, starts=("GATC", "ANTC"), share=0.3)
    assert sorted(inference.enzymes) == ["DpnII", "HinfI"]
    assert _row(inference, "DpnII")["start_enrichment"] > 4
    assert inference.section["site_start_reads_pct"] > 25


def test_infer_a_longer_site(tmp_path):
    # BglII's junction holds DpnII's, which is BglII's
    inference = _infer(tmp_path, junctions=("AGATCGATCT",), share=0.2)
    assert inference.enzymes == ["BglII"]
    assert _row(inference, "DpnII")["explained_by"] == "BglII"


def _marks_of(junctions, junction_enrichment, starts, start_enrichment, distinct=1000):
    """The marks of an enzyme, as _marks counts them, of these enrichments."""
    return hce._Marks(
        junctions=junctions,
        distinct_junctions=distinct,
        expected_junctions=junctions / junction_enrichment,
        junction_reads=junctions,
        starts=starts,
        distinct_starts=distinct,
        expected_starts=starts / start_enrichment,
    )


def test_call_an_enzyme_beside_another():
    marks = {
        "DpnII": _marks_of(50_000, 30, 200_000, 20),
        # Both marks over 2 times as frequent as expected, under 4
        "HinfI": _marks_of(26_000, 2.8, 67_000, 2.3),
        # Both too, but its marks hold DpnII's, a tenth of them: DpnII's
        "BglII": _marks_of(5_000, 3, 20_000, 3),
        # One mark over 2 times as frequent, the other not
        "MluCI": _marks_of(1_900, 2.5, 11_000, 1.0),
        # Both, in too few distinct sequences
        "DdeI": _marks_of(30, 3, 60, 3, distinct=10),
    }
    assert hce._call(hce.candidates(list(marks)), marks) == ({"DpnII", "HinfI"}, {"BglII": "DpnII"})
    # Without an enzyme whose marks stand out on their own, none
    del marks["DpnII"]
    assert hce._call(hce.candidates(list(marks)), marks) == (set(), {})


def _beside(directory, dpnii=True, **hinfi):
    """The enzymes of a library of read pairs: in half its reads, DpnII's
    junctions (a fifth of them), or none; in the other half, HinfI's marks
    (as _reads takes them) in 7.5 % of them, 2 to 4 times as frequent as
    expected."""
    rng = np.random.default_rng(5)
    files = []
    for mate in (1, 2):
        seqs = _reads(rng, 2000, 100, junctions=("GATCGATC",) if dpnii else (), share=0.2)
        seqs += _reads(rng, 2000, 100, share=0.075, **hinfi)
        files.append(_write_fastq(directory / f"beside_R{mate}.fq.gz", seqs))
    return hce.infer(hce.read_sample(*files))


@pytest.mark.parametrize(
    "dpnii, hinfi, found",
    [
        # HinfI's two marks, under 4 times as frequent as expected: beside
        # DpnII, whose marks stand out on their own, its marks are the library's
        (True, {"junctions": ("GANTANTC",), "starts": ("ANTC",)}, ["DpnII", "HinfI"]),
        # Its junctions alone are not enough
        (True, {"junctions": ("GANTANTC",)}, ["DpnII"]),
        # Nor its two marks without an enzyme whose marks stand out
        (False, {"junctions": ("GANTANTC",), "starts": ("ANTC",)}, []),
    ],
)
def test_infer_an_enzyme_beside_another(tmp_path, dpnii, hinfi, found):
    inference = _beside(tmp_path, dpnii, **hinfi)
    assert inference.enzymes == found
    row = _row(inference, "HinfI")
    assert hce.MIN_BOTH_ENRICHMENT <= row["junction_enrichment"] < hce.MIN_ENRICHMENT
    if "starts" in hinfi:
        assert hce.MIN_BOTH_ENRICHMENT <= row["start_enrichment"] < hce.MIN_ENRICHMENT
    else:
        assert row["start_enrichment"] < hce.MIN_BOTH_ENRICHMENT
    assert bool(row["called"]) is ("HinfI" in found)


def test_summary_and_report_of_an_enzyme_beside_another(tmp_path):
    inference = _beside(tmp_path, junctions=("GANTANTC",), starts=("ANTC",))
    assert inference.section["min_both_enrichment"] == hce.MIN_BOTH_ENRICHMENT
    # The summary says why HinfI is the library's
    lines = hce.summary(inference)
    assert lines[0] == "Enzymes inferred from the first 4,000 read pairs: DpnII,HinfI."
    assert lines[1].startswith("DpnII (N^GATC_N): ")
    assert lines[1].endswith(" times as often.")
    assert lines[2].startswith("HinfI (G^ANT_C): ")
    assert lines[2].endswith(" times as often; both at least 2 times, beside DpnII.")
    # The junctions between the two
    assert inference.tables["enzyme_hybrids"]["enzymes"].tolist() == ["DpnII+HinfI"]
    # The page says so, and its plot draws the bar of both marks, dotted
    _, page, _ = hce.write_report(inference, tmp_path / "beside")
    html = Path(page).read_text()
    assert "or, beside an enzyme whose marks do, both its marks at least 2 times" in html
    assert "the dotted line: 2 times, both marks of an enzyme beside one found" in html
    plot = hce.figures(inference.section, inference.tables)["plot-enzyme-candidates"]
    assert [(shape["x0"], shape["line"]["dash"]) for shape in plot["layout"]["shapes"]] == [
        (hce.MIN_ENRICHMENT, "dash"),
        (hce.MIN_BOTH_ENRICHMENT, "dot"),
    ]
    # A report written before that bar was a key holds neither
    del inference.section["min_both_enrichment"]
    _, page, _ = hce.write_report(inference, tmp_path / "before")
    html = Path(page).read_text()
    assert "both its marks" not in html
    assert "the dotted line" not in html
    plot = hce.figures(inference.section, inference.tables)["plot-enzyme-candidates"]
    assert len(plot["layout"]["shapes"]) == 1


def test_infer_nothing_in_random_reads(tmp_path):
    inference = _infer(tmp_path, n=2000)
    assert inference.enzymes == []
    assert inference.found is None
    assert inference.section["enzymes"] is None
    assert inference.section["top_enrichment"] < hce.MIN_ENRICHMENT
    assert inference.section["junction_reads_pct"] is None
    assert inference.tables["enzyme_junctions_per_read"].empty
    assert inference.tables["enzyme_junction_positions"].empty
    lines = hce.summary(inference)
    assert len(lines) == 1
    assert lines[0].startswith("No restriction enzyme stands out in the first 2,000 read pairs")
    assert lines[0].endswith(" times as frequent.")


def test_duplicates_make_no_enzyme(tmp_path):
    # A read and its copies: MluCI's junction enriched, in one sequence
    rng = np.random.default_rng(3)
    seqs = _reads(rng, 2000, 100)
    copy = seqs[0][:40] + "AATTAATT" + seqs[0][48:]
    seqs[:60] = [copy] * 60
    r1 = _write_fastq(tmp_path / "dup_R1.fq", seqs)
    r2 = _write_fastq(tmp_path / "dup_R2.fq", _reads(rng, 2000, 100))
    inference = hce.infer(hce.read_sample(r1, r2))
    row = _row(inference, "MluCI")
    assert row["junction_enrichment"] > hce.MIN_ENRICHMENT
    assert row["distinct_junctions"] < hce.MIN_COUNT
    assert inference.enzymes == []
    # Its marks are the strongest, though too few for an enzyme: the summary
    # and the page say so
    assert inference.section["top_candidate"] == "MluCI"
    (line,) = hce.summary(inference)
    assert f"The strongest marks, MluCI's, are {row['junction_enrichment']:g} times" in line
    assert line.endswith(
        "in too few distinct sequences: copies of a few loci, PCR duplicates or a repeat."
    )
    _, page, _ = hce.write_report(inference, str(tmp_path / "dup"))
    html = open(page).read()
    assert "MluCI&#39;s, are" in html or "MluCI's, are" in html
    assert "in too few distinct sequences: copies of a few loci" in html


def test_all_candidates(tmp_path):
    inference = _infer(tmp_path, which="all", n=1000, junctions=("GATCGATC",), share=0.2)
    assert inference.enzymes == ["DpnII"]
    assert inference.section["candidates"] == "all"
    assert inference.section["tested"] == len(hce.candidates("all"))


@pytest.mark.parametrize("seed_size", [0, 4, 20, 40])
def test_pieces_as_cutsite_cuts(seed_size):
    rng = np.random.default_rng(seed_size)
    seqs = _reads(rng, 300, 60, junctions=("GATCGATC",), share=0.6)
    seqs += ["GATCGATC" + seq[8:] for seq in seqs[:20]] + ["ACGT", "GATCGATCAA", ""]
    regex = hcd.gen_enzyme_religation_regex("DpnII")
    expected_pieces = expected_cut = 0
    for seq in seqs:
        pieces, _ = hcc.cutsite_read(regex, seq, "I" * len(seq), seed_size)
        expected_pieces += len(pieces)
        expected_cut += len(pieces) > 1
    lengths = np.array([len(seq) for seq in seqs])
    reads, at = [], []
    for index, seq in enumerate(seqs):
        for match in regex.finditer(seq):
            reads.append(index)
            at.append(match.start())
    pieces, cut = hce._pieces(lengths, np.array(reads, dtype=np.int64), np.array(at), seed_size)
    assert (pieces, cut) == (expected_pieces, expected_cut)


# ---------------------------------------------------------------------------
# Its summary and its report
# ---------------------------------------------------------------------------


def test_summary_and_log(tmp_path, caplog):
    inference = _infer(tmp_path, junctions=("GATCGATC",))
    lines = hce.summary(inference)
    assert lines[0] == "Enzymes inferred from the first 4,000 read pairs: DpnII."
    assert lines[1].startswith("DpnII (N^GATC_N): its ligation junction in ")
    caplog.clear()
    with caplog.at_level(logging.INFO, logger="hicstuff"):
        hce.log_summary(inference)
    assert [record.levelname for record in caplog.records] == ["INFO", "INFO"]
    none = _infer(tmp_path, name="random", n=500)
    caplog.clear()
    with caplog.at_level(logging.INFO, logger="hicstuff"):
        hce.log_summary(none)
    assert [record.levelname for record in caplog.records] == ["WARNING"]
    assert hce._shown(None, ".2f") == "NA"
    assert hce._shown(float("nan"), "g") == "NA"


def _without_written(path):
    return re.sub(r"(?m)^written .*$", "", path.read_text())


def test_write_report_and_read_it_back(tmp_path):
    inference = _infer(tmp_path, junctions=("GATCGATC", "GANTANTC"), starts=("GATC",), share=0.2)
    txt, html, mqc = hce.write_report(
        inference, tmp_path / "out" / "lib", command="hicstuff enzyme"
    )
    assert (txt, html, mqc) == hce.report_paths(tmp_path / "out" / "lib")
    text = (tmp_path / "out" / "lib.enzyme_report.txt").read_text()
    assert "# hicstuff enzyme report of lib" in text
    assert "[enzyme]" in text
    assert "[commands]\nenzyme  hicstuff enzyme" in text
    for name in hce.TABLES:
        assert f"[table: {name}]" in text
    page = (tmp_path / "out" / "lib.enzyme_report.html").read_text()
    for heading in (
        "<h2>Enzymes</h2>",
        "<h2>Junctions</h2>",
        "<h2>Reads</h2>",
        "Between two enzymes",
    ):
        assert heading in page
    for plot in ("plot-enzyme-candidates", "plot-enzyme-per-read", "plot-enzyme-positions"):
        assert f'id="{plot}"' in page
    assert "junction_reads_pct" in (tmp_path / "out" / "lib.enzyme_report_mqc.yaml").read_text()
    # Read back, the report is written again as it was
    again = hce.read_inference(*read_txt(txt))
    assert again.enzymes == inference.enzymes
    assert again.section["paired"] is True
    assert isinstance(again.section["reads"], int)
    assert set(hce.figures(again.section, again.tables)) == set(
        hce.figures(inference.section, inference.tables)
    )
    copy = tmp_path / "copy" / "lib"
    hce.write_report(again, copy, command="hicstuff enzyme")
    assert _without_written(tmp_path / "copy" / "lib.enzyme_report.txt") == _without_written(
        tmp_path / "out" / "lib.enzyme_report.txt"
    )
    # A report of no inference
    assert hce.read_inference({"report": {}}, {}) is None


def test_write_report_replaces_a_link(tmp_path):
    # A link at a report's path is replaced, not written through
    inference = _infer(tmp_path, n=300)
    target = tmp_path / "target.txt"
    target.write_text("kept\n")
    link = tmp_path / "linked.enzyme_report.txt"
    link.symlink_to(target)
    hce.write_report(inference, tmp_path / "linked")
    assert not link.is_symlink()
    assert link.read_text().startswith("# hicstuff enzyme report of linked")
    assert target.read_text() == "kept\n"


def test_write_report_of_nothing_found(tmp_path):
    inference = _infer(tmp_path, n=500)
    _, html, _ = hce.write_report(
        inference, tmp_path / "random", command="hicstuff cutsite", step="cutsite"
    )
    page = (tmp_path / "random.enzyme_report.html").read_text()
    assert "No enzyme stands out" in page
    assert "no junction to count" in page
    assert "plot-enzyme-per-read" not in page
    assert (
        "[commands]\ncutsite  hicstuff cutsite"
        in (tmp_path / "random.enzyme_report.txt").read_text()
    )


def test_figures_of_nothing():
    assert hce.figures({}, {}) == {}


# ---------------------------------------------------------------------------
# The command line
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "name, expected",
    [
        ("sample_R1.fq.gz", "sample"),
        ("lib_S1_L001_R1_001.fastq.gz", "lib_S1_L001"),
        ("reads.1.fastq", "reads"),
        ("x.FQ.GZ", "x"),
        ("sample.reads_for.fastq.gz", "sample.reads_for"),
        ("reads.txt", "reads.txt"),
        ("R1.fq.gz", "R1"),
    ],
)
def test_library_name(name, expected):
    assert _library_name(f"some/dir/{name}") == expected


def test_enzyme_command(tmp_path):
    r1, r2 = _library(tmp_path, junctions=("GATCGATC",))
    runner = CliRunner()
    result = runner.invoke(
        cli, ["enzyme", "-F", str(r1), "-R", str(r2), "-p", str(tmp_path / "out" / "lib")]
    )
    assert result.exit_code == 0, result.output
    assert result.stdout == "DpnII\n"
    for path in hce.report_paths(tmp_path / "out" / "lib"):
        assert Path(path).exists()
    # The command line, as CliRunner names hicstuff
    report = (tmp_path / "out" / "lib.enzyme_report.txt").read_text()
    assert f"[commands]\nenzyme  cli enzyme -F {r1}" in report


def test_enzyme_command_defaults(tmp_path, monkeypatch):
    r1, _ = _library(tmp_path, n=500, starts=("GATC",), share=0.5)
    monkeypatch.chdir(tmp_path)
    result = CliRunner().invoke(cli, ["enzyme", "-F", str(r1), "-n", "200", "-c", "DpnII,HinfI"])
    assert result.exit_code == 0, result.output
    assert result.stdout == "DpnII\n"
    sections, _ = read_txt(tmp_path / "lib.enzyme_report.txt")
    assert sections["enzyme"]["paired"] == "false"
    assert (sections["enzyme"]["reads"], sections["enzyme"]["tested"]) == ("200", "2")
    assert sections["enzyme"]["candidates"] == "DpnII,HinfI"


def test_enzyme_command_finds_none(tmp_path):
    r1, r2 = _library(tmp_path, n=500)
    result = CliRunner().invoke(
        cli, ["enzyme", "-F", f"{r1},{r1}", "-R", f"{r2},{r2}", "-p", str(tmp_path / "x")]
    )
    assert result.exit_code == 0, result.output
    assert result.stdout == ""
    assert (tmp_path / "x.enzyme_report.html").exists()


@pytest.mark.parametrize(
    "args, code, message",
    [
        (["-c", "NotAnEnzyme"], 2, "NotAnEnzyme is not a restriction enzyme"),
        (["-c", "NlaIII"], 2, "leaves no 5' overhang"),
        (["-n", "-1"], 2, "-1 is not in the range"),
    ],
)
def test_enzyme_command_refuses(tmp_path, args, code, message):
    r1, _ = _library(tmp_path, n=10)
    result = CliRunner().invoke(cli, ["enzyme", "-F", str(r1), "-p", str(tmp_path / "x"), *args])
    assert result.exit_code == code
    assert message in text(result)
    assert not (tmp_path / "x.enzyme_report.txt").exists()


def test_enzyme_command_refuses_a_file_without_reads(tmp_path):
    empty = tmp_path / "empty.fq"
    empty.write_text("")
    result = CliRunner().invoke(cli, ["enzyme", "-F", str(empty), "-p", str(tmp_path / "x")])
    assert result.exit_code == 1
    assert "No read in" in text(result)


def test_cutsite_infers_the_enzymes(tmp_path):
    r1, r2 = _library(tmp_path, n=1000, junctions=("GATCGATC",), share=0.3)
    prefix = tmp_path / "cut" / "lib"
    result = CliRunner().invoke(cli, ["cutsite", "-F", str(r1), "-R", str(r2), "-p", str(prefix)])
    assert result.exit_code == 0, result.output
    assert (tmp_path / "cut" / "lib_R1.fq.gz").exists()
    sections, _ = read_txt(tmp_path / "cut" / "lib.enzyme_report.txt")
    assert sections["enzyme"]["enzymes"] == "DpnII"
    assert sections["commands"]["cutsite"].startswith("cli cutsite -F")
    # The reads cut as -e DpnII cuts them
    given = tmp_path / "given"
    result = CliRunner().invoke(
        cli, ["cutsite", "-F", str(r1), "-R", str(r2), "-p", str(given), "-e", "DpnII"]
    )
    assert result.exit_code == 0, result.output
    for mate in ("R1", "R2"):
        with (
            gzip.open(tmp_path / "cut" / f"lib_{mate}.fq.gz") as inferred,
            gzip.open(tmp_path / f"given_{mate}.fq.gz") as chosen,
        ):
            assert inferred.read() == chosen.read()
    assert not (tmp_path / "given.enzyme_report.txt").exists()


def test_cutsite_stops_without_an_enzyme(tmp_path):
    r1, _ = _library(tmp_path, n=500)
    result = CliRunner().invoke(
        cli, ["cutsite", "-F", str(r1), "-m", "single", "-p", str(tmp_path / "x")]
    )
    assert result.exit_code == 1
    assert "No restriction enzyme stands out in the reads: give them with -e." in text(result)
    assert (tmp_path / "x.enzyme_report.html").exists()
    assert not (tmp_path / "x.fq.gz").exists()


# ---------------------------------------------------------------------------
# The pipeline
# ---------------------------------------------------------------------------


def test_pipeline_infers_the_enzymes(synthetic_lib, indexed_genome, run_pipeline, tmp_path):
    run = run_pipeline(
        "inferred_enzyme",
        genome=indexed_genome,
        input1=str(synthetic_lib.reads1),
        input2=str(synthetic_lib.reads2),
        aligner="bowtie2",
        prefix="lib",
    )
    # The header holds what the run was given, no enzyme; the lines after it,
    # what it inferred
    header, _, body = run.log_text.partition("---\n")
    assert "## enzyme: \n" in header
    first, inferred = body.splitlines()[:2]
    assert first.endswith(
        "--enzyme not specified: inferring the restriction enzymes from the reads "
        "(see hicstuff enzyme)."
    )
    assert inferred.endswith("Enzymes inferred from the first 6,000 read pairs: DpnII.")
    assert "Looking for" not in run.log_text
    sections, tables = read_txt(run.path("report.txt"))
    assert sections["run"]["enzyme"] == "DpnII"
    assert sections["fragments"]["enzyme"] == "DpnII"
    assert sections["enzyme"]["enzymes"] == "DpnII"
    assert set(hce.TABLES) <= set(tables)
    assert list(sections)[:4] == ["report", "run", "commands", "enzyme"]
    page = run.path("report.html").read_text()
    assert '<section id="enzyme"' in page
    assert '<a href="#enzyme">Enzyme</a>' in page
    # The pipeline wrote no file of the inference's own
    assert not list(run.out_dir.glob("*enzyme_report*"))
    # hicstuff report takes the inference from the run's report again
    copy = tmp_path / "run"
    shutil.copytree(run.out_dir, copy, ignore=shutil.ignore_patterns("tmp"))
    before = _without_written(copy / "lib.report.txt").replace(str(run.out_dir), str(copy))
    result = CliRunner().invoke(cli, ["report", str(copy), "--force"])
    assert result.exit_code == 0, result.output
    assert _without_written(copy / "lib.report.txt") == before
    result = CliRunner().invoke(
        cli, ["report", str(copy), "-o", str(tmp_path / "other"), "-p", "other"]
    )
    assert result.exit_code == 0, result.output
    assert read_txt(tmp_path / "other" / "other.report.txt")[0]["enzyme"] == sections["enzyme"]


def test_report_of_another_run_is_not_taken(synthetic_lib, indexed_genome, run_pipeline, tmp_path):
    run = run_pipeline(
        "inferred_enzyme",
        genome=indexed_genome,
        input1=str(synthetic_lib.reads1),
        input2=str(synthetic_lib.reads2),
        aligner="bowtie2",
        prefix="lib",
    )
    copy = tmp_path / "run"
    shutil.copytree(run.out_dir, copy, ignore=shutil.ignore_patterns("tmp"))
    report = copy / "lib.report.txt"
    report.write_text(
        re.sub(r"(?m)^started( +)\S+$", r"started\g<1>2001-01-01T00:00:00", report.read_text())
    )
    hrep.write_report(str(copy), force=True)
    sections, tables = read_txt(report)
    assert "enzyme" not in sections
    assert not set(hce.TABLES) & set(tables)


def test_unreadable_report_holds_no_inference(tmp_path):
    # A run's report that cannot be read is passed over: no inference
    run = type("Run", (), {"outdir": str(tmp_path), "sample": "lib"})()
    report = hrep.report_paths(str(tmp_path), "lib")[0]
    Path(report).write_bytes(b"\xff\xfe[run]\nstarted  2026-01-01T00:00:00\n")
    assert hrep._inferred(run, "2026-01-01T00:00:00", "lib", str(tmp_path)) is None


def test_pipeline_from_pairs_cuts_chunks(tmp_path, caplog):
    with caplog.at_level(logging.INFO, logger="hicstuff"):
        try:
            hpi.full_pipeline(
                genome="test_data/genome/seq.fa",
                input1="test_data/valid.pairs",
                start_stage="pairs",
                mat_fmt="none",
                out_dir=str(tmp_path),
                report=False,
            )
        finally:
            hcl.remove_file_handler()
    log = next(tmp_path.glob("hicstuff_*.log")).read_text()
    header, _, body = log.partition("---\n")
    assert "## enzyme: \n" in header
    assert body.splitlines()[0].endswith(
        "--enzyme not specified, and the run does not start from reads, which would tell its "
        f"enzymes: the genome is cut into chunks of {hpi.DEFAULT_CHUNK} bp."
    )
    # The report's enzyme is what the run cut the genome with
    assert hrep._run_section(log.splitlines())["enzyme"] == str(hpi.DEFAULT_CHUNK)


def test_pipeline_filters_with_an_enzyme_alone(tmp_path, caplog):
    skip_unless_can_align("bowtie2")
    r1, r2 = _library(tmp_path, n=500)
    with pytest.raises(SystemExit), caplog.at_level(logging.ERROR, logger="hicstuff"):
        hpi.full_pipeline(
            genome="test_data/genome/seq.fa",
            input1=str(r1),
            input2=str(r2),
            filter_events=True,
            out_dir=str(tmp_path / "out"),
        )
    assert "Filtering 3C events (-f) needs a restriction enzyme: none stands out" in caplog.text
    with pytest.raises(SystemExit), caplog.at_level(logging.ERROR, logger="hicstuff"):
        hpi.full_pipeline(
            genome="test_data/genome/seq.fa",
            input1="test_data/valid.pairs",
            start_stage="pairs",
            filter_events=True,
            out_dir=str(tmp_path / "pairs"),
        )
    assert "the run does not start from reads, which would tell it" in caplog.text


def test_pipeline_refuses_reads_without_reads(tmp_path, caplog):
    skip_unless_can_align("bowtie2")
    empty = tmp_path / "empty.fq"
    empty.write_text("")
    with pytest.raises(SystemExit), caplog.at_level(logging.ERROR, logger="hicstuff"):
        hpi.full_pipeline(
            genome="test_data/genome/seq.fa",
            input1=str(empty),
            input2=str(empty),
            out_dir=str(tmp_path / "out"),
        )
    assert "The enzymes of the reads cannot be inferred: No read in" in caplog.text


def test_enzymes_of_run(tmp_path, caplog):
    # Reads in which no enzyme stands out: chunks, with a warning
    r1, r2 = _library(tmp_path, n=300)
    with caplog.at_level(logging.INFO, logger="hicstuff"):
        enzyme, inference = hpi._enzymes_of_run([str(r1)], [str(r2)], from_reads=True)
    assert enzyme == hpi.DEFAULT_CHUNK
    assert inference.enzymes == []
    assert [record.levelname for record in caplog.records] == ["INFO", "WARNING", "WARNING"]
    messages = [record.getMessage() for record in caplog.records]
    assert messages[0].startswith("--enzyme not specified: inferring")
    assert messages[-1].startswith("The genome is cut into chunks of 5000 bp instead.")
    # Filtering 3C events (-f) stops there
    caplog.clear()
    with pytest.raises(SystemExit), caplog.at_level(logging.ERROR, logger="hicstuff"):
        hpi._enzymes_of_run([str(r1)], [str(r2)], from_reads=True, filter_events=True)
    assert "Filtering 3C events (-f) needs a restriction enzyme: none stands out" in caplog.text
    # A run that does not start from reads infers nothing
    caplog.clear()
    with caplog.at_level(logging.INFO, logger="hicstuff"):
        assert hpi._enzymes_of_run([], [], from_reads=False) == (hpi.DEFAULT_CHUNK, None)
    assert [record.levelname for record in caplog.records] == ["INFO"]


@pytest.mark.parametrize(
    ("body", "enzyme"),
    [
        ("Enzymes inferred from the first 1,000 read pairs: DpnII,HinfI.", "DpnII,HinfI"),
        ("Enzymes inferred from the first 1,000 reads: DpnII.", "DpnII"),
        ("The genome is cut into chunks of 5000 bp instead. Give the enzymes with -e.", "5000"),
        ("Aligning the reads.", None),
    ],
)
def test_the_enzyme_of_a_run_given_none(body, enzyme):
    # Its log's header has an empty enzyme: the report's is what the lines
    # after the header say the run cut the genome with
    lines = ["## enzyme: ", "---", f"2026-12-08,01:46:28 :: INFO :: {body}"]
    assert hrep._run_section(lines)["enzyme"] == enzyme
    assert hrep._run_section(["## enzyme: DpnII", "---", lines[-1]])["enzyme"] == "DpnII"
