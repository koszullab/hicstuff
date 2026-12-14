"""The nucleosomes of a library (hicstuff.nucleosomes): their positions,
their coverage and their calls; ``hicstuff nucleosomes``; and the tracks and
calls of ``hicstuff pipeline`` for Micro-C runs.

The synthetic library of ``tests/synthetic.py`` (generate_nucleosomes) places
nucleosomes at known dyads, every 160 bp give or take 10, with stretches
without any, and draws the 5' ends of Micro-C mates about them, a ~ N(73, 6)
bp away, or a ~ N(59, 6) for a second library. The BAM tests write the
paired-end MNase-seq reads they read with pysam.
"""

import gzip
import re
import shutil

import numpy as np
import pandas as pd
import pyBigWig
import pysam
import pytest
from click.testing import CliRunner

import hicstuff.mnase as hmn
import hicstuff.nucleosomes as hnu
import hicstuff.pipeline as hpi
from hicstuff.cli import cli
from tests import synthetic as syn


@pytest.fixture(scope="session")
def nuc_lib(tmp_path_factory):
    """Mates whose 5' ends are a ~ N(73, 6) bp from their dyads."""
    return syn.generate_nucleosomes(tmp_path_factory.mktemp("nucleosomes"))


@pytest.fixture(scope="session")
def nuc_59(tmp_path_factory):
    """Mates whose 5' ends are a ~ N(59, 6) bp from their dyads."""
    params = syn.NucleosomeParams(seed=59, shift=59.0)
    return syn.generate_nucleosomes(tmp_path_factory.mktemp("nucleosomes_59"), params)


@pytest.fixture(scope="session")
def written(nuc_lib, tmp_path_factory):
    """The nucleosomes of nuc_lib at 73 bp, written whole, and in windows of
    7 kb."""
    out = tmp_path_factory.mktemp("written")
    runs = {}
    for name, window in (("whole", None), ("windows", 7_000)):
        files = hnu.output_paths(out, name)
        with hnu.dyads_from_pairs(nuc_lib.pairs, 73) as dyads:
            summary = hnu.write_nucleosomes(
                dyads,
                files[hnu.POSITIONS],
                files[hnu.CALLS],
                coverage=files[hnu.COVERAGE],
                window=window,
            )
        runs[name] = (files, summary)
    return runs


def read_bed(path):
    """The header lines of a BED file of calls, and its calls."""
    with open(path) as handle:
        header = [line.rstrip("\n") for line in handle if line.startswith("#")]
    calls = pd.read_csv(
        path, sep="\t", comment="#", header=None, names=hnu.BED_COLUMNS, na_values="NA"
    )
    return header, calls


def track(path):
    """The values of a bigWig track, by chromosome: 0 where it has none."""
    with pyBigWig.open(str(path)) as bw:
        return {
            name: np.nan_to_num(bw.values(name, 0, length, numpy=True))
            for name, length in bw.chroms().items()
        }


def recall(called, dyads, within=10):
    """The share of the dyads with a call within so many bp."""
    found = []
    for name, true in dyads.items():
        calls = np.sort(np.asarray(called.get(name, []), dtype=np.int64))
        if not len(true):
            continue
        if not len(calls):
            found.append(np.zeros(len(true), dtype=bool))
            continue
        idx = np.searchsorted(calls, true)
        left = np.abs(true - calls[np.clip(idx - 1, 0, len(calls) - 1)])
        right = np.abs(calls[np.clip(idx, 0, len(calls) - 1)] - true)
        found.append(np.minimum(left, right) <= within)
    return np.concatenate(found).mean()


def bed_dyads(calls):
    """The dyads of a BED file's calls, by chromosome: one bp after start, but
    for a call clipped at a chromosome's start."""
    return {name: (group.start + 1).to_numpy() for name, group in calls.groupby("chrom")}


def write_pairs(path, rows, sizes):
    """A pairs file of rows (readID, chr1, pos1, chr2, pos2, strand1,
    strand2), with the #chromsize lines of sizes."""
    with open(path, "w") as handle:
        handle.write("## pairs format v1.0\n")
        for name, size in sizes.items():
            handle.write(f"#chromsize: {name} {size}\n")
        for row in rows:
            handle.write("\t".join(str(field) for field in row) + "\n")
    return path


# ---------------------------------------------------------------------------
# The dyads
# ---------------------------------------------------------------------------


def test_dyads_of_pairs_are_their_5_prime_ends_moved_along_their_strand(tmp_path, caplog):
    """Each mate, of cis and trans pairs, gives a dyad: its 5' end, 0-based,
    plus the shift on the forward strand, less it on the reverse strand,
    clipped to its chromosome. The mates on an unknown chromosome are left
    out, with a warning."""
    sizes = {"a": 1000, "b": 500}
    rows = [
        ("p1", "a", 101, "a", 600, "+", "-"),
        ("p2", "a", 950, "b", 10, "+", "-"),
        ("p3", "b", 300, "x", 5, "-", "+"),
    ]
    pairs = write_pairs(tmp_path / "p.pairs", rows, sizes)
    with hnu.dyads_from_pairs(pairs, 73) as dyads:
        assert dyads.total == 5
        chroms = {chrom.name: chrom for chrom in dyads.chromosomes()}
    assert chroms["a"].dyads.tolist() == [100 + 73, 599 - 73, 999]
    assert chroms["b"].dyads.tolist() == [0, 299 - 73]
    # The DNA each protects: 2h + 1 bp about its dyad, before it is clipped
    a = chroms["a"]
    assert (a.ends - a.starts).tolist() == [147] * 3 and a.span == 147
    assert a.starts.tolist() == [173 - 73, 526 - 73, 1022 - 73]
    assert "1 mates on chromosomes without a length are left out" in caplog.text


def test_dyads_of_trans_pairs_count(tmp_path):
    sizes = {"a": 1000, "b": 1000}
    rows = [(f"p{i}", "a", 200 + i, "b", 300 + i, "+", "-") for i in range(10)]
    with hnu.dyads_from_pairs(write_pairs(tmp_path / "t.pairs", rows, sizes), 50) as dyads:
        found = {chrom.name: chrom.dyads.tolist() for chrom in dyads.chromosomes()}
    assert dyads.total == 20
    assert found == {"a": [249 + i for i in range(10)], "b": [249 + i for i in range(10)]}


def test_dyads_are_spilled_to_disk_and_read_back(nuc_lib, tmp_path):
    """Past max_in_memory, the dyads go to files of the temporary directory,
    which closing removes; each chromosome reads the same."""
    with hnu.dyads_from_pairs(nuc_lib.pairs, 73) as dyads:
        expected = [chrom.dyads for chrom in dyads.chromosomes()]
    spilled = hnu.dyads_from_pairs(
        nuc_lib.pairs, 73, tmp_dir=tmp_path, chunksize=1000, max_in_memory=1500
    )
    with spilled:
        assert len(list(tmp_path.iterdir())) == 1
        assert len(spilled._store.spills) > 3
        found = [chrom.dyads for chrom in spilled.chromosomes()]
        assert spilled.total == len(nuc_lib.mates)
    assert all(np.array_equal(a, b) for a, b in zip(found, expected, strict=True))
    assert not list(tmp_path.iterdir())


def test_chunks_without_known_chromosomes(tmp_path):
    rows = [("p1", "x", 10, "y", 20, "+", "-")]
    with hnu.dyads_from_pairs(write_pairs(tmp_path / "x.pairs", rows, {"a": 100}), 73) as dyads:
        assert dyads.total == 0
        assert [len(chrom.dyads) for chrom in dyads.chromosomes()] == [0]


def test_pairs_without_chromosome_sizes_are_refused(tmp_path):
    pairs = write_pairs(tmp_path / "n.pairs", [("p", "a", 1, "a", 9, "+", "-")], {})
    with pytest.raises(ValueError, match="has no #chromsize lines"):
        hnu.dyads_from_pairs(pairs, 73)


# ---------------------------------------------------------------------------
# The tracks
# ---------------------------------------------------------------------------


def test_tracks_are_clipped_at_the_ends_of_a_chromosome():
    # A dyad at 0 covers [0, 20), one at the last bp its last 20 bp
    positions = hnu.positions_track(np.array([0, 999]), 1000)
    assert positions[:20].tolist() == [1] * 20 and positions[20:979].sum() == 0
    assert positions[979:].tolist() == [1] * 21
    # A window of the track is the same bp of the whole one
    assert np.array_equal(hnu.positions_track(np.array([0, 999]), 1000, 10, 990), positions[10:990])
    coverage = hnu.coverage_track(np.array([-146, 990]), np.array([1, 1137]), 1000)
    assert coverage.sum() == 1 + 10 and coverage[0] == 1 and coverage[990:].tolist() == [1] * 10


def test_tracks_are_in_counts_per_million_dyads(written, nuc_lib):
    """Each dyad adds 40 bp to the positions track and 2h + 1 to the
    coverage track, in counts per million dyads; the chromosome without
    nucleosomes has no entries."""
    files, summary = written["whole"]
    positions, coverage = track(files[hnu.POSITIONS]), track(files[hnu.COVERAGE])
    # Background mates near the ends of the chromosomes are clipped
    assert sum(values.sum() for values in positions.values()) == pytest.approx(40e6, rel=1e-3)
    assert sum(values.sum() for values in coverage.values()) == pytest.approx(147e6, rel=1e-3)
    assert not positions["chr3"].any() and not coverage["chr3"].any()
    with pyBigWig.open(str(files[hnu.POSITIONS])) as bw:
        assert bw.chroms() == nuc_lib.lengths
        assert bw.intervals("chr3") is None
        # Runs of equal value, zeros left out
        runs = bw.intervals("chr1")
        assert all(value > 0 for _, _, value in runs)
        assert all(a[2] != b[2] for a, b in zip(runs, runs[1:]) if a[1] == b[0])
    one = 1e6 / summary.dyads
    assert np.allclose(positions["chr1"] / one, np.round(positions["chr1"] / one), atol=1e-3)


def test_write_bigwig_from_whole_tracks(tmp_path):
    """Runs of equal value, zeros left out, scaled; a chromosome of length 0
    is left out of the header, one without a track has no entries."""
    lengths = {"a": 100, "b": 50, "c": 0}
    tracks = {"a": np.array([0] * 10 + [2] * 20 + [4] * 5 + [0] * 65)}
    hnu.write_bigwig(tmp_path / "w.bw", lengths, tracks, scale=0.5)
    with pyBigWig.open(str(tmp_path / "w.bw")) as bw:
        assert bw.chroms() == {"a": 100, "b": 50}
        assert bw.intervals("a") == ((10, 30, 1.0), (30, 35, 2.0))
        assert bw.intervals("b") is None
    starts, ends, values = hnu._runs(np.zeros(0, dtype=int))
    assert not len(starts) and not len(ends) and not len(values)


def test_bigwig_writer_without_numpy(tmp_path):
    """A pyBigWig built without numpy takes lists."""
    with hnu.BigWigWriter(tmp_path / "l.bw", {"a": 100}) as writer:
        writer._numpy = False
        writer.add("a", 20, np.array([1, 1, 3, 0]), scale=2.0)
        writer.add("a", 24, np.zeros(10, dtype=int))
    with pyBigWig.open(str(tmp_path / "l.bw")) as bw:
        assert bw.intervals("a") == ((20, 22, 2.0), (22, 23, 6.0))


# ---------------------------------------------------------------------------
# The calls
# ---------------------------------------------------------------------------


def test_calls_find_the_nucleosomes(written, nuc_lib):
    """At least 95 % of the dyads have a call within 10 bp, and the calls
    are spaced as the nucleosomes, 160 bp apart."""
    files, summary = written["whole"]
    header, calls = read_bed(files[hnu.CALLS])
    assert recall(bed_dyads(calls), nuc_lib.dyads) >= 0.95
    assert abs(summary.spacing_bp - nuc_lib.params.nrl) <= 5
    assert summary.called == len(calls)
    assert summary.dyads == len(nuc_lib.mates)
    assert summary.genome_bp == sum(nuc_lib.lengths.values())
    assert summary.per_kb == pytest.approx(1000 * len(calls) / summary.genome_bp)
    assert str(summary) == (
        f"Nucleosomes: {summary.dyads} dyads, {len(calls)} called "
        f"({summary.per_kb:.1f} per kb, spacing {summary.spacing_bp} bp), h = 73 bp"
    )
    assert "chr3" not in set(calls.chrom)


def test_windowed_calls_are_those_of_the_whole_chromosome(written, nuc_lib):
    """Called in windows of 7 kb, the chromosomes give the same calls and
    tracks as whole: the windows read MARGIN bp on either side."""
    whole, windows = written["whole"], written["windows"]
    with open(whole[0][hnu.CALLS]) as a, open(windows[0][hnu.CALLS]) as b:
        assert a.read() == b.read()
    for name in (hnu.POSITIONS, hnu.COVERAGE):
        first, second = track(whole[0][name]), track(windows[0][name])
        assert all(np.array_equal(first[c], second[c]) for c in first)
    with hnu.dyads_from_pairs(nuc_lib.pairs, 73) as dyads:
        for chrom in dyads.chromosomes():
            one = hnu.call_chromosome(chrom, window=None)
            many = hnu.call_chromosome(chrom, window=3_000)
            for field in ("dyads", "signal", "prominence"):
                assert np.array_equal(getattr(one, field), getattr(many, field)), field
            assert np.array_equal(one.peak_to_flank, many.peak_to_flank, equal_nan=True)
            # The width at half the prominence is interpolated from the
            # indices of the bp: the same to rounding
            assert np.allclose(one.fuzziness, many.fuzziness, rtol=0, atol=1e-9)


def test_select_by_distance_keeps_the_highest_and_the_first_of_equals():
    """As scipy's find_peaks keeps them, but of peaks as high, the first."""
    from scipy.signal import find_peaks

    rng = np.random.default_rng(3)
    signal = np.convolve(rng.random(20_000), np.ones(25) / 25, mode="same")
    peaks, _ = find_peaks(signal)
    expected, _ = find_peaks(signal, distance=100)
    assert np.array_equal(hnu.select_by_distance(peaks, signal[peaks], 100), expected)
    peaks = np.array([10, 50, 300, 360])
    assert hnu.select_by_distance(peaks, np.array([1.0, 1.0, 2.0, 2.0])).tolist() == [10, 300]
    assert hnu.select_by_distance(peaks[:1], np.array([1.0])).tolist() == [10]


def test_calls_without_dyads():
    calls = hnu.call_nucleosomes(np.zeros(5000, dtype=int), np.zeros(5000, dtype=int))
    assert len(calls) == 0
    assert len(hnu.call_chromosome(hnu.Chromosome("c", 10, *[np.zeros(0, int)] * 3, 0))) == 0


def test_scores_of_a_call():
    """The signal is the positions track at the dyad, scaled; peak_to_flank
    the mean of its 10 bp about the dyad over that of the outer 10 bp at each
    end of 147 bp; NaN without flanks."""
    counts = np.zeros(2000, dtype=int)
    counts[1000] = 10
    counts[[1000 - 68, 1000 + 68]] = 1
    positions = hnu.positions_track(np.repeat(np.arange(2000), counts), 2000)
    calls = hnu.call_nucleosomes(counts, positions, scale=2.0)
    (index,) = np.flatnonzero(calls.dyads == 1000)
    assert calls.signal[index] == 2 * positions[1000]
    centre = positions[995:1005].mean()
    flank = np.concatenate([positions[927:937], positions[1063:1073]]).mean()
    assert calls.peak_to_flank[index] == pytest.approx(centre / flank)
    assert calls.prominence[index] > 0 and calls.fuzziness[index] > 0
    alone = np.zeros(2000, dtype=int)
    alone[1000] = 5
    calls = hnu.call_nucleosomes(alone, hnu.positions_track(np.full(5, 1000), 2000))
    assert np.isnan(calls.peak_to_flank).all()


def test_spacing_mode():
    lattice = np.arange(0, 100_000, 162)
    assert hnu.spacing_mode([lattice]) == 162
    assert hnu.spacing_mode([np.array([0, 50, 300])]) is None
    assert hnu.spacing_mode([]) is None


# ---------------------------------------------------------------------------
# The BED file
# ---------------------------------------------------------------------------


def test_bed_file_of_the_calls(written):
    """BED6+4: a header line naming the columns, one saying what the dyads
    are, then the calls in order, named nuc1, nuc2, …, 3 bp centred on their
    dyad, scored 100 times their peak_to_flank, at most 1000."""
    header, calls = read_bed(written["whole"][0][hnu.CALLS])
    assert header == ["#" + "\t".join(hnu.BED_COLUMNS), "#nucleosome_shift_bp=73"]
    assert calls.name.tolist() == [f"nuc{i}" for i in range(1, len(calls) + 1)]
    assert ((calls.end - calls.start) == 3).all() and (calls.strand == ".").all()
    expected = [hnu.bed_score(value) for value in calls.peak_to_flank]
    assert calls.score.tolist() == expected
    assert calls.score.between(0, 1000).all()
    for _, group in calls.groupby("chrom", sort=False):
        assert group.start.is_monotonic_increasing
    assert list(dict.fromkeys(calls.chrom)) == ["chr1", "chr2"]


def test_bed_lines_clip_to_the_chromosome_and_say_na(tmp_path):
    calls = hnu.Calls(
        dyads=np.array([0, 50, 99]),
        signal=np.array([1.23456, 2.0, 3.0]),
        prominence=np.array([0.5, 0.25, 0.125]),
        peak_to_flank=np.array([np.nan, 12.3, 1.875]),
        fuzziness=np.array([61.5, 40.2, 30.0]),
    )
    path = tmp_path / "c.bed"
    assert hnu.write_bed(path, {"a": calls}, {"a": 100, "b": 10}) == 3
    lines = path.read_text().splitlines()
    assert lines[0].startswith("#chrom\tstart\tend\tname\tscore")
    assert lines[1:] == [
        "a\t0\t2\tnuc1\t0\t.\t1.235\t0.5\tNA\t62",
        "a\t49\t52\tnuc2\t1000\t.\t2\t0.25\t12.3\t40",
        "a\t98\t100\tnuc3\t188\t.\t3\t0.125\t1.875\t30",
    ]
    assert hnu.bed_score(1.874) == 187


# ---------------------------------------------------------------------------
# Paired-end MNase-seq: a BAM file
# ---------------------------------------------------------------------------

#: The fragments of the BAM file: (name, chromosome, start, length, flag of
#: the forward mate), and whether its dyad counts.
_FRAGMENTS = [
    ("odd", 0, 1000, 147, 99, True),
    ("even", 0, 2000, 146, 99, True),
    ("smallest", 0, 3000, 130, 99, True),
    ("largest", 1, 500, 200, 163, True),
    ("short", 0, 4000, 129, 99, False),
    ("long", 0, 5000, 201, 99, False),
    ("duplicate", 0, 6000, 150, 99 | 0x400, False),
    ("qcfail", 0, 6100, 150, 99 | 0x200, False),
    ("secondary", 0, 6200, 150, 99 | 0x100, False),
    ("supplementary", 0, 6300, 150, 99 | 0x800, False),
    ("improper", 0, 6400, 150, 97, False),
]


def write_bam(path, fragments=_FRAGMENTS, read_length=50):
    """A BAM file of the pairs of fragments: the forward mate of each, with
    its flag and a positive template length, and its reverse mate, after it,
    with a negative one."""
    header = {"HD": {"VN": "1.6", "SO": "unsorted"}, "SQ": [{"SN": "I", "LN": 10_000}]}
    header["SQ"].append({"SN": "II", "LN": 3_000})
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for name, chrom, start, length, flag, _ in fragments:
            mate_start = start + length - read_length
            for forward in (True, False):
                read = pysam.AlignedSegment(out.header)
                read.query_name = name
                read.query_sequence = "A" * read_length
                read.query_qualities = pysam.qualitystring_to_array("I" * read_length)
                read.reference_id = read.next_reference_id = chrom
                read.cigarstring = f"{read_length}M"
                read.mapping_quality = 60
                if forward:
                    read.flag = flag
                    read.reference_start, read.next_reference_start = start, mate_start
                    read.template_length = length
                else:
                    # The reverse mate: reverse, first or second as the other
                    read.flag = (flag & ~0x60 & ~0xC0) | 0x10 | (0x80 if flag & 0x40 else 0x40)
                    read.flag |= 0x20 if flag & 0x10 else 0
                    read.reference_start, read.next_reference_start = mate_start, start
                    read.template_length = -length
                out.write(read)
    return path


def test_dyads_of_a_bam_are_the_centres_of_its_fragments(tmp_path):
    """The forward mate of each proper pair counts once, but duplicates,
    QC failures, secondary and supplementary records; the sizes are kept
    both included; the dyad of an odd fragment is its centre, of an even one
    the left of its two central bases."""
    bam = write_bam(tmp_path / "f.bam")
    with hnu.dyads_from_bam(bam) as dyads:
        assert dyads.lengths == {"I": 10_000, "II": 3_000}
        assert dyads.total == 4 and dyads.fragment_sizes == (130, 200)
        chroms = {chrom.name: chrom for chrom in dyads.chromosomes()}
    assert chroms["I"].dyads.tolist() == [1000 + 73, 2000 + 72, 3000 + 64]
    assert chroms["II"].dyads.tolist() == [500 + 99]
    assert chroms["I"].starts.tolist() == [1000, 2000, 3000]
    assert chroms["I"].ends.tolist() == [1147, 2146, 3130]
    assert chroms["II"].span == 200
    with hnu.dyads_from_bam(bam, sizes=(140, 150)) as dyads:
        assert [chrom.dyads.tolist() for chrom in dyads.chromosomes()] == [[1073, 2072], []]
        assert dyads.describe() == ("fragment_sizes_bp=140,150", "fragments of 140 to 150 bp")
    # Read in batches of two fragments, the same
    with hnu.dyads_from_bam(bam, batch=2) as dyads:
        assert [chrom.dyads.tolist() for chrom in dyads.chromosomes()] == [
            [1073, 2072, 3064],
            [599],
        ]


def test_coverage_of_a_bam_is_that_of_its_fragments(tmp_path):
    bam = write_bam(tmp_path / "f.bam")
    files = hnu.output_paths(tmp_path, "mnase")
    with hnu.dyads_from_bam(bam) as dyads:
        summary = hnu.write_nucleosomes(
            dyads, files[hnu.POSITIONS], files[hnu.CALLS], coverage=files[hnu.COVERAGE]
        )
    coverage = track(files[hnu.COVERAGE])
    expected = np.zeros(10_000)
    for start, length in ((1000, 147), (2000, 146), (3000, 130)):
        expected[start : start + length] += 1e6 / 4
    assert np.allclose(coverage["I"], expected)
    assert coverage["II"][500:700].tolist() == [1e6 / 4] * 200
    assert str(summary).endswith("fragments of 130 to 200 bp")
    header, calls = read_bed(files[hnu.CALLS])
    assert header[1] == "#fragment_sizes_bp=130,200"
    assert (calls.start + 1).tolist() == [1073, 2072, 3064, 599]


# ---------------------------------------------------------------------------
# hicstuff nucleosomes
# ---------------------------------------------------------------------------


def run_command(args):
    return CliRunner().invoke(cli, ["nucleosomes", *[str(arg) for arg in args]])


def plain(output):
    """A command's output, without the box rich-click draws around an error,
    on one line. rich-click forces a terminal, hence ANSI styling, when
    GITHUB_ACTIONS or FORCE_COLOR is set: the escape codes are stripped too,
    as test_synthetic_cli.text does."""
    output = re.sub(r"\x1b\[[0-9;]*m", "", output)
    return " ".join(re.sub("[\u2500-\u257f]", " ", output).split())


def test_command_on_pairs(nuc_lib, tmp_path, caplog):
    """--pairs writes the three files, at 73 bp by default, and logs them."""
    result = run_command(["--pairs", nuc_lib.pairs, "-o", tmp_path / "out", "-P", "s"])
    assert result.exit_code == 0, (result.output, result.exception)
    files = hnu.output_paths(tmp_path / "out", "s")
    assert all(path.endswith(name) for name, path in files.items())
    header, calls = read_bed(files[hnu.CALLS])
    assert header[1] == "#nucleosome_shift_bp=73"
    assert recall(bed_dyads(calls), nuc_lib.dyads) >= 0.95
    assert track(files[hnu.COVERAGE])["chr1"].any()
    assert f"Nucleosomes: {len(nuc_lib.mates)} dyads, {len(calls)} called" in caplog.text


def test_command_on_gzipped_pairs_reads_the_same(nuc_lib, tmp_path):
    compressed = tmp_path / "n.pairs.gz"
    with open(nuc_lib.pairs, "rb") as src, gzip.open(compressed, "wb") as dst:
        shutil.copyfileobj(src, dst)
    for name, pairs in (("plain", nuc_lib.pairs), ("gzipped", compressed)):
        result = run_command(["--pairs", pairs, "-o", tmp_path, "-P", name, "--no-coverage"])
        assert result.exit_code == 0, result.output
    assert (tmp_path / "plain.nucleosomes.bed").read_text() == (
        tmp_path / "gzipped.nucleosomes.bed"
    ).read_text()
    assert not (tmp_path / "plain.nucleosome_coverage.bw").exists()


@pytest.mark.parametrize("shift, expected", [("59", 59), ("auto", 59)])
def test_command_shift(shift, expected, nuc_59, tmp_path, caplog):
    """A library whose 5' ends are 59 bp from their dyads, at the shift
    given or estimated."""
    args = ["--pairs", nuc_59.pairs, "-o", tmp_path, "-P", "s", "--nucleosome-shift", shift]
    result = run_command(args)
    assert result.exit_code == 0, (result.output, result.exception)
    header, calls = read_bed(tmp_path / "s.nucleosomes.bed")
    assert header[1] == f"#nucleosome_shift_bp={expected}"
    assert recall(bed_dyads(calls), nuc_59.dyads) >= 0.95
    if shift == "auto":
        assert "Nucleosome shift: 59 bp (strand cross-correlation peak at 118 bp)." in caplog.text


def test_command_auto_shift_without_nucleosomes(microc_215, tmp_path):
    """auto stops, saying why, when the strand cross-correlation tells no
    shift, as a library without nucleosomes leaves it."""
    pairs = syn.truth_pairs(microc_215, tmp_path / "wide.pairs")
    result = run_command(
        ["--pairs", pairs, "-o", tmp_path, "-P", "s", "--nucleosome-shift", "auto"]
    )
    assert result.exit_code == 1
    message = plain(result.output)
    assert "peaks at 214 bp, outside 100 to 200 bp" in message
    assert "Leave out --nucleosome-shift for the default, 73 bp" in message
    assert not list(tmp_path.glob("s.*"))


def test_command_on_a_bam(tmp_path):
    """--bam writes the positions and the calls, and the coverage with
    --coverage alone; --fragment-sizes keeps the sizes given."""
    bam = write_bam(tmp_path / "f.bam")
    result = run_command(["--bam", bam, "-o", tmp_path / "out", "-P", "m"])
    assert result.exit_code == 0, (result.output, result.exception)
    assert {path.name for path in (tmp_path / "out").iterdir()} == {
        "m.nucleosome_positions.bw",
        "m.nucleosomes.bed",
    }
    args = ["--bam", bam, "-o", tmp_path / "out", "-P", "n", "--coverage"]
    result = run_command([*args, "--fragment-sizes", "140,150"])
    assert result.exit_code == 0, result.output
    header, calls = read_bed(tmp_path / "out" / "n.nucleosomes.bed")
    assert header[1] == "#fragment_sizes_bp=140,150" and len(calls) == 2
    assert (tmp_path / "out" / "n.nucleosome_coverage.bw").exists()


@pytest.mark.parametrize(
    "args, message",
    [
        ([], "Give the pairs of a Micro-C library (--pairs), or a BAM (--bam)."),
        (["--pairs", "{pairs}", "--bam", "{bam}"], "or a BAM (--bam)"),
        (["--bam", "{bam}", "--nucleosome-shift", "60"], "the fragments of a BAM give"),
        (["--pairs", "{pairs}", "--fragment-sizes", "130,200"], "keeps the fragments of a --bam"),
        (["--pairs", "{pairs}", "--nucleosome-shift", "0"], "a number of bp from 1 to 200"),
        (["--pairs", "{pairs}", "--nucleosome-shift", "none"], "a number of bp from 1 to 200"),
        (["--pairs", "{pairs}", "--nucleosome-shift", "201"], "a number of bp from 1 to 200"),
        (["--bam", "{bam}", "--fragment-sizes", "200,130"], "1 <= MIN <= MAX"),
        (["--bam", "{bam}", "--fragment-sizes", "130"], "1 <= MIN <= MAX"),
        (["--pairs", "missing.pairs"], "No such file: missing.pairs"),
    ],
)
def test_command_refuses(args, message, nuc_lib, tmp_path):
    bam = write_bam(tmp_path / "f.bam")
    args = [arg.format(pairs=nuc_lib.pairs, bam=bam) for arg in args]
    result = run_command([*args, "-o", tmp_path / "out", "-P", "s"])
    assert result.exit_code == 2, result.output
    assert message in plain(result.output)
    assert not (tmp_path / "out").exists()


def test_command_parameter_types():
    """--nucleosome-shift takes default (73 bp) and auto, in any case;
    --fragment-sizes, a tuple as given from Python."""
    from hicstuff.cli import _FragmentSizes, _TrackShift

    assert _TrackShift().convert("Default", None, None) == 73
    assert _TrackShift().convert("AUTO", None, None) == "auto"
    assert _FragmentSizes().convert((140, 160), None, None) == (140, 160)
    assert _FragmentSizes().convert("140,160", None, None) == (140, 160)


def test_command_refuses_existing_files_without_force(nuc_lib, tmp_path):
    args = ["--pairs", nuc_lib.pairs, "-o", tmp_path, "-P", "s"]
    (tmp_path / "s.nucleosomes.bed").write_text("old")
    result = run_command(args)
    assert result.exit_code == 1
    assert "Use --force to overwrite them" in plain(result.output)
    assert (tmp_path / "s.nucleosomes.bed").read_text() == "old"
    assert run_command([*args, "-F"]).exit_code == 0
    assert (tmp_path / "s.nucleosomes.bed").read_text().startswith("#chrom")


def test_command_refuses_pairs_without_chromosome_sizes(tmp_path):
    pairs = write_pairs(tmp_path / "n.pairs", [("p", "a", 1, "a", 9, "+", "-")], {})
    result = run_command(["--pairs", pairs, "-o", tmp_path, "-P", "s"])
    assert result.exit_code == 1 and "has no #chromsize lines" in plain(result.output)


# ---------------------------------------------------------------------------
# hicstuff pipeline
# ---------------------------------------------------------------------------


@pytest.fixture(scope="session")
def microc_215(tmp_path_factory):
    """A Micro-C library of fragments of 215 bp, whose strand
    cross-correlation peaks at 214 bp, outside 100 to 200: auto tells no
    shift."""
    params = syn.MicroCParams(protected=215, n_pairs=2000)
    return syn.generate_microc(tmp_path_factory.mktemp("microc_215"), params)


@pytest.fixture(scope="session")
def nucleosome_run(run_pipeline):
    """Runs of the pipeline from the pairs of a library of nucleosomes, in
    mapping mode 5spm, given mnase, cached by name."""

    def _run(name, lib, **kwargs):
        defaults = dict(
            genome=str(lib.genome),
            input1=str(lib.pairs),
            start_stage="pairs",
            enzyme="mnase",
            mapping="5spm",
            binning=100,
            zoomify=False,
            prefix="nuc",
        )
        return run_pipeline(f"nucleosomes_{name}", **dict(defaults, **kwargs))

    return _run


def outputs(run):
    """The nucleosome files of a run that exist."""
    return {name for name in (hnu.POSITIONS, hnu.COVERAGE, hnu.CALLS) if run.path(name).exists()}


def test_pipeline_writes_the_nucleosomes_by_default(nucleosome_run, nuc_lib):
    """A run with -e mnase -m 5spm writes the tracks and calls at its
    shift, 73 bp by default, from its final pairs, and logs them."""
    run = nucleosome_run("default", nuc_lib)
    assert outputs(run) == {hnu.POSITIONS, hnu.COVERAGE, hnu.CALLS}
    header, calls = read_bed(run.path(hnu.CALLS))
    assert header[1] == "#nucleosome_shift_bp=73"
    assert recall(bed_dyads(calls), nuc_lib.dyads) >= 0.95
    assert "Nucleosome shift: 73 bp (default for -e mnase -m 5spm)." in run.log_text
    assert f"INFO :: Nucleosomes: {len(nuc_lib.mates)} dyads, {len(calls)} called (" in run.log_text
    # The same as hicstuff nucleosomes on its final pairs
    with hnu.dyads_from_pairs(run.path("valid_idx.pairs.gz"), 73) as dyads:
        assert dyads.total == len(nuc_lib.mates)


@pytest.mark.parametrize(
    "name, kwargs, header, line",
    [
        ("auto", dict(nucleosome_shift="auto"), 59, "(strand cross-correlation peak at 118 bp)"),
        ("given", dict(nucleosome_shift=59), 59, "(given by --nucleosome-shift)"),
    ],
)
def test_pipeline_nucleosomes_at_the_shift_of_the_run(
    name, kwargs, header, line, nuc_59, nucleosome_run
):
    run = nucleosome_run(f"59_{name}", nuc_59, **kwargs)
    assert f"Nucleosome shift: 59 bp {line}." in run.log_text
    bed_header, calls = read_bed(run.path(hnu.CALLS))
    assert bed_header[1] == f"#nucleosome_shift_bp={header}"
    assert recall(bed_dyads(calls), nuc_59.dyads) >= 0.95
    assert ", h = 59 bp" in run.log_text


def test_pipeline_nucleosomes_of_a_run_without_a_cool_matrix(nucleosome_run, nuc_lib):
    """A graal matrix is not shifted, and its log has no Nucleosome shift:
    line, but the tracks and calls are written, at the shift of the run."""
    run = nucleosome_run("graal", nuc_lib, mat_fmt="graal", binning=0)
    assert outputs(run) == {hnu.POSITIONS, hnu.COVERAGE, hnu.CALLS}
    assert "Nucleosome shift:" not in run.log_text
    assert "the graal matrix holds the contacts of the pairs as aligned" in run.log_text
    assert ", h = 73 bp" in run.log_text
    default = nucleosome_run("default", nuc_lib)
    assert run.path(hnu.CALLS).read_text() == default.path(hnu.CALLS).read_text()


@pytest.mark.parametrize(
    "name, kwargs",
    [
        ("none", dict(nucleosome_shift="none")),
        ("off", dict(nucleosome_tracks=False)),
        ("dpnii", dict(enzyme="DpnII")),
        ("normal", dict(mapping="normal")),
    ],
)
def test_pipeline_without_nucleosomes(name, kwargs, nucleosome_run, nuc_lib):
    """No shift, no tracks: with --nucleosome-shift none, with
    --no-nucleosome-tracks (the matrix is shifted all the same), in a DpnII
    run without a shift, and in an MNase run of leftmost positions."""
    run = nucleosome_run(f"without_{name}", nuc_lib, **kwargs)
    assert not outputs(run)
    assert "Nucleosomes:" not in run.log_text
    assert ("Nucleosome shift: 73 bp" in run.log_text) == (name == "off")


def test_pipeline_skips_the_nucleosomes_of_a_library_without_them(
    microc_215, run_pipeline, tmp_path_factory
):
    """With auto, a strand cross-correlation that tells no shift shifts the
    matrix by 73 bp, with a warning, and writes no tracks, saying why."""
    pairs = syn.truth_pairs(microc_215, tmp_path_factory.mktemp("truth_215") / "t.pairs")
    run = run_pipeline(
        "nucleosomes_215",
        genome=str(microc_215.genome),
        input1=str(pairs),
        start_stage="pairs",
        enzyme="mnase",
        mapping="5spm",
        prefix="mc",
        nucleosome_shift="auto",
    )
    assert "Nucleosome shift: 73 bp (default, as the strand cross-correlation tells none)." in (
        run.log_text
    )
    assert (
        "No nucleosome tracks nor calls: the strand cross-correlation of the 5' ends peaks at "
        "214 bp, outside 100 to 200 bp" in run.log_text
    )
    assert not outputs(run)


def test_pipeline_skips_without_a_matrix_too(microc_215, run_pipeline, tmp_path_factory):
    """Without a cool matrix, auto logs no shift, but why the tracks are not
    written."""
    pairs = syn.truth_pairs(microc_215, tmp_path_factory.mktemp("truth_215_none") / "t.pairs")
    run = run_pipeline(
        "nucleosomes_215_none",
        genome=str(microc_215.genome),
        input1=str(pairs),
        start_stage="pairs",
        enzyme="mnase",
        mapping="5spm",
        mat_fmt="none",
        nucleosome_shift="auto",
    )
    assert "Nucleosome shift:" not in run.log_text
    assert "strand cross-correlation of the 5' ends of the" not in run.log_text
    assert "No nucleosome tracks nor calls" in run.log_text
    assert not outputs(run)


def test_pipeline_refuses_existing_nucleosome_files(nuc_lib, tmp_path):
    """Before it starts, as the other outputs, unless force is set."""
    out_dir = tmp_path / "out"
    out_dir.mkdir()
    (out_dir / "nucleosomes.bed").write_text("old")
    kwargs = dict(start_stage="pairs", enzyme="mnase", mapping="5spm", out_dir=str(out_dir))
    with pytest.raises(OSError, match="nucleosomes.bed already exists"):
        hpi.full_pipeline(str(nuc_lib.genome), str(nuc_lib.pairs), **kwargs)
    assert sorted(path.name for path in out_dir.iterdir()) == ["nucleosomes.bed", "tmp"]
    hpi.full_pipeline(str(nuc_lib.genome), str(nuc_lib.pairs), force=True, **kwargs)
    assert (out_dir / "nucleosomes.bed").read_text().startswith("#chrom")
    assert (out_dir / "nucleosome_positions.bw").exists()


def test_pipeline_command_without_nucleosome_tracks(nuc_lib, tmp_path):
    """--no-nucleosome-tracks reaches the pipeline."""
    for flag in ("--nucleosome-tracks", "--no-nucleosome-tracks"):
        out_dir = tmp_path / flag
        args = ["pipeline", "-S", "pairs", "-m", "5spm", "-e", "mnase", "-M", "none", flag]
        args += ["-g", nuc_lib.genome, "-o", out_dir, nuc_lib.pairs]
        result = CliRunner().invoke(cli, [str(arg) for arg in args])
        assert result.exit_code == 0, (result.output, result.exception)
        assert (out_dir / "nucleosomes.bed").exists() == (flag == "--nucleosome-tracks")


def test_estimate_told():
    assert hpi._estimate_told(hmn.ShiftEstimate(73, None, 0)) == (
        "has no peak between 80 and 220 bp"
    )
