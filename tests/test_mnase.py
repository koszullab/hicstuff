"""MNase libraries (Micro-C): the nucleosome shift of hicstuff.mnase and of
``hicstuff pipeline --nucleosome-shift``.

The synthetic Micro-C library (``tests/synthetic.py``, generate_microc) has the
genome of the synthetic Hi-C library, whose index serves both. Its truth gives
the 5' end of each mate and the dyad of its nucleosome: the pairs of mapping
mode 5spm are its 5' ends, and the shift moves them onto its dyads. Most runs
start from the pairs of the truth (``-S pairs``), which need no aligner.
"""

import dataclasses
import gzip
import json
import shutil

import cooler
import h5py
import numpy as np
import pandas as pd
import pytest
from click.testing import CliRunner

import hicstuff.mnase as hmn
import hicstuff.pipeline as hpi
import hicstuff.report as hrep
from hicstuff.cli import cli
from tests import synthetic as syn

#: The bin size at which the contacts of a nucleosome pair fall in one pixel.
DYAD_BIN = 10


@pytest.fixture(scope="session")
def microc_lib(synthetic_lib, tmp_path_factory):
    """A Micro-C library of nucleosomes protecting 147 bp, a tenth of its
    pairs from unligated spans of two or three nucleosomes."""
    params = syn.MicroCParams(unligated_fraction=0.1)
    lib = syn.generate_microc(tmp_path_factory.mktemp("microc"), params)
    # The genome of the synthetic Hi-C library: its index serves both
    assert lib.genome.read_bytes() == synthetic_lib.genome.read_bytes()
    return lib


@pytest.fixture(scope="session")
def microc_125(tmp_path_factory):
    """A Micro-C library of nucleosomes protecting 125 bp."""
    params = syn.MicroCParams(protected=125, unligated_fraction=0.1)
    return syn.generate_microc(tmp_path_factory.mktemp("microc_125"), params)


@pytest.fixture(scope="session")
def truth_pairs(microc_lib, tmp_path_factory):
    """The pairs of the Micro-C library as mapping mode 5spm writes them: its
    5' ends."""
    return syn.truth_pairs(microc_lib, tmp_path_factory.mktemp("truth") / "truth.pairs")


@pytest.fixture(scope="session")
def microc_run(microc_lib, truth_pairs, run_pipeline):
    """Runs of the pipeline on the Micro-C library, cached by name: from its
    reads, or with ``start_stage="pairs"`` from the pairs of its truth."""

    def _run(name, **kwargs):
        reads = kwargs.get("start_stage", "fastq") == "fastq"
        defaults = dict(
            genome=str(microc_lib.genome) if not reads else None,
            input1=str(microc_lib.reads1 if reads else truth_pairs),
            input2=str(microc_lib.reads2) if reads else None,
            enzyme="mnase",
            mapping="5spm",
            binning=DYAD_BIN,
            no_cleanup=True,
            prefix="mc",
        )
        return run_pipeline(f"microc_{name}", **dict(defaults, **kwargs))

    return _run


@pytest.fixture(scope="session")
def aligned_run(microc_run, indexed_genome):
    """The Micro-C library from its reads, in mapping mode 5spm, given
    ``MNase``: the shift estimated (auto)."""
    return microc_run("aligned", genome=indexed_genome, enzyme="MNase", nucleosome_shift="auto")


def _cool_content(path):
    """What a cool file or a resolution of a mcool file holds: its datasets
    and attributes, but the date it was written, and the weights of `cooler
    balance`, which a run adds to it."""
    content = {}
    with h5py.File(str(path).split("::")[0], "r") as f:
        group = f[str(path).split("::")[1]] if "::" in str(path) else f

        def visit(name, item):
            if name.startswith("bins/weight"):
                return
            for key, value in item.attrs.items():
                if key != "creation-date":
                    content[f"{name}@{key}"] = value
            if isinstance(item, h5py.Dataset):
                content[name] = item[()]

        visit("", group)
        group.visititems(visit)
    return content


def _assert_same_content(path1, path2):
    content1, content2 = _cool_content(path1), _cool_content(path2)
    assert content1.keys() == content2.keys()
    for key, value in content1.items():
        assert np.array_equal(value, content2[key]), key


def _pixels(path):
    """The pixels of a cool file, joined to their bins."""
    return cooler.Cooler(str(path)).pixels(join=True)[:].reset_index(drop=True)


def _dyad_fraction(path, lib):
    """The cis pairs of the truth of lib whose contact a cool matrix at
    DYAD_BIN bp holds in the pixel of the dyads of their nucleosomes."""
    clr = cooler.Cooler(str(path))
    offsets = {name: clr.offset(name) for name in clr.chromnames}
    pixels = clr.pixels()[:]
    counts = dict(zip(zip(pixels.bin1_id, pixels.bin2_id), pixels["count"], strict=True))
    cis = lib.truth[lib.truth.chr1 == lib.truth.chr2]
    wanted = {}
    for row in cis.itertuples():
        bins = sorted(
            offsets[chrom] + (dyad - 1) // DYAD_BIN
            for chrom, dyad in ((row.chr1, row.dyad1), (row.chr2, row.dyad2))
        )
        wanted[tuple(bins)] = wanted.get(tuple(bins), 0) + 1
    found = sum(min(n, counts.get(key, 0)) for key, n in wanted.items())
    return found / len(cis)


def _write_pairs(df, path, sizes):
    """Write the 7 columns of a pairs DataFrame as hicstuff writes them."""
    with open(path, "w") as handle:
        handle.write("## pairs format v1.0\n")
        for name, size in sizes.items():
            handle.write(f"#chromsize: {name} {size}\n")
        df[["readID", "chr1", "pos1", "chr2", "pos2", "strand1", "strand2"]].to_csv(
            handle, sep="\t", header=False, index=False
        )
    return path


# ---------------------------------------------------------------------------
# The shift, and its estimate
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "value, expected",
    [("auto", "auto"), ("AUTO", "auto"), ("none", 0), (None, 0), ("0", 0), (0, 0)]
    + [("default", "default"), ("DEFAULT", "default"), (" Default ", "default")]
    + [("60", 60), (" 73 ", 73), (200, 200), (np.int64(5), 5)],
)
def test_parse_shift(value, expected):
    assert hmn.parse_shift(value) == expected


@pytest.mark.parametrize("value", ["-1", -1, "201", 201, "abc", "6O", True, 1.5, ""])
def test_parse_shift_refuses(value):
    with pytest.raises(ValueError, match="auto, none or a number of bp from 0 to 200"):
        hmn.parse_shift(value)


def test_shift_records_moves_each_mate_towards_its_dyad_by_strand():
    chunk = pd.DataFrame(
        {
            "chrom1": ["a", "a", "a", "b"],
            "pos1": [100, 30, 950, 10],
            "strand1": ["+", "-", "+", "-"],
            "chrom2": ["a", "a", "b", "c"],
            "pos2": [400, 960, 500, 20],
            "strand2": ["-", "+", "+", "-"],
        }
    )
    shifted = hmn.shift_records(chunk, 73, {"a": 1000, "b": 2000})
    # '+' downstream, '-' upstream; clipped to 1 and to the chromosome's
    # length; on a chromosome without a length, clipped to 1 alone
    assert shifted.pos1.tolist() == [173, 1, 1000, 1]
    assert shifted.pos2.tolist() == [327, 1000, 573, 1]
    # The mates are not ordered again, and the chunk is left as it was
    assert shifted.chrom1.tolist() == chunk.chrom1.tolist()
    assert chunk.pos1.tolist() == [100, 30, 950, 10]
    assert hmn.shift_records(chunk, 0, {}).equals(chunk)


def test_shift_from_peak():
    assert [hmn.shift_from_peak(peak) for peak in (146, 147, 124, 100, 200)] == [
        73,
        74,
        62,
        50,
        100,
    ]
    assert [hmn.shift_from_peak(peak) for peak in (None, 99, 214)] == [73] * 3


@pytest.mark.parametrize("protected", [147, 125])
def test_estimate_shift_is_half_of_the_fragment(protected, microc_lib, microc_125, tmp_path):
    """The strand cross-correlation of the 5' ends peaks at F, the protected
    length less one, and the shift is within 3 bp of half of it."""
    lib = microc_lib if protected == 147 else microc_125
    estimate = hmn.estimate_shift(syn.truth_pairs(lib, tmp_path / "truth.pairs"))
    assert abs(estimate.peak - (protected - 1)) <= 2
    assert abs(estimate.shift - (protected - 1) / 2) <= 3
    assert estimate.valid
    assert estimate.pairs == (lib.truth.chr1 == lib.truth.chr2).sum()


def test_estimate_shift_reads_compressed_pairs_and_their_sizes(truth_pairs, tmp_path):
    compressed = tmp_path / "truth.pairs.gz"
    with open(truth_pairs, "rb") as src, gzip.open(compressed, "wb") as dst:
        shutil.copyfileobj(src, dst)
    assert hmn.read_chromsizes(compressed) == hmn.read_chromsizes(truth_pairs)
    assert hmn.estimate_shift(compressed) == hmn.estimate_shift(truth_pairs)
    lags, corr = hmn.strand_cross_correlation(compressed)
    assert lags[0] == hmn.SEARCH_LAGS[0] and lags[-1] == hmn.SEARCH_LAGS[1]
    assert lags[np.argmax(corr)] == 146


def test_estimate_shift_falls_back_without_a_peak_in_range(microc_lib, tmp_path):
    """A peak outside 100 to 200 bp, or none, gives the default shift."""
    params = dataclasses.replace(microc_lib.params, protected=215, n_pairs=2000)
    lib = syn.generate_microc(tmp_path / "wide", params)
    estimate = hmn.estimate_shift(syn.truth_pairs(lib, tmp_path / "wide.pairs"))
    assert estimate.peak == 214
    assert estimate.shift == hmn.DEFAULT_SHIFT and not estimate.valid
    empty = _write_pairs(pd.DataFrame(columns=hmn._COLUMNS), tmp_path / "empty.pairs", {})
    estimate = hmn.estimate_shift(empty)
    assert estimate == hmn.ShiftEstimate(shift=hmn.DEFAULT_SHIFT, peak=None, pairs=0)


def test_estimate_shift_samples_the_same_pairs_whatever_their_order(truth_pairs, tmp_path):
    """Past max_pairs, the pairs of the smallest hashes of their names are
    kept: the same in any order, and in chunks of any size."""
    pairs = syn.read_pairs(truth_pairs)
    sizes = hmn.read_chromsizes(truth_pairs)
    shuffled = _write_pairs(pairs.sample(frac=1, random_state=3), tmp_path / "s.pairs", sizes)
    ends = []
    for path, chunksize in ((truth_pairs, 100_000), (shuffled, 700)):
        sample = hmn.FivePrimeEnds(max_pairs=1500)
        for chunk in hmn.pairs_chunks(path, chunksize=chunksize):
            sample.add(chunk)
        assert sample.pairs == 1500
        ends.append(sample)
    names = [set(np.sort(sample.parts[0][0])) for sample in ends]
    assert names[0] == names[1]
    lags = np.arange(0, 301)
    assert np.allclose(ends[0].cross_correlation(lags), ends[1].cross_correlation(lags))
    # A sample of 1500 pairs still finds the peak
    assert abs(hmn.estimate_shift(truth_pairs, max_pairs=1500).shift - 73) <= 3


def test_ends_products_sparse_and_dense_agree():
    """The pairs of a '+' end at x and a '-' end at x + k, counted by
    searching sorted ends or by products of counts per position."""
    rng = np.random.default_rng(7)
    length, lags = 5000, np.arange(0, 60)
    for n in (40, 4000):
        plus = rng.integers(1, length + 1, n)
        minus = rng.integers(1, length + 1, n)
        expected = np.array([np.sum(plus[:, None] + k == minus[None, :]) for k in lags])
        assert np.array_equal(hmn._ends_products(plus, minus, length, lags), expected)
    assert not hmn._ends_products(np.array([]), minus, length, lags).any()


# ---------------------------------------------------------------------------
# The cool matrix of shifted pairs
# ---------------------------------------------------------------------------


@pytest.fixture
def bins_args(tmp_path):
    """The BINS of `cooler cload pairs` that the pipeline gives: chromosome
    sizes and a bin size, and a BED-like file of bins without seq2."""
    contigs = pd.read_csv("test_data/info_contigs.txt", sep="\t", usecols=[0, 1])
    sizes = tmp_path / "chroms"
    contigs.to_csv(sizes, sep="\t", header=False, index=False)
    frags = pd.read_csv("test_data/fragments_list.txt", sep="\t", usecols=[1, 2, 3])
    bed = tmp_path / "bins"
    frags[frags.chrom == "seq1"].to_csv(bed, sep="\t", header=False, index=False)
    return [f"{sizes}:1000", str(bed)]


@pytest.mark.parametrize("bins", [0, 1], ids=["bin size", "bins file"])
@pytest.mark.parametrize("chunksize", [5_000_000, 997], ids=["one chunk", "chunks"])
def test_shifted_cool_counts_pairs_as_cooler_cload_pairs(bins_args, bins, chunksize, tmp_path):
    """Without a shift, _cload_shifted_pairs writes what `cooler cload pairs`
    writes; with one, what it writes from the pairs shifted beforehand, whose
    mates may cross (reflected) or leave their chromosome (clipped)."""
    bins = bins_args[bins]
    pairs = "test_data/valid.pairs"
    hpi._run_cooler_cload_pairs(bins, pairs, str(tmp_path / "cload.cool"))
    hpi._cload_shifted_pairs(bins, pairs, str(tmp_path / "api.cool"), 0, chunksize=chunksize)
    _assert_same_content(tmp_path / "cload.cool", tmp_path / "api.cool")

    shift = 150
    raw = syn.read_pairs(pairs)
    lengths = hmn.read_chromsizes(pairs)
    columns = {"chr1": "chrom1", "chr2": "chrom2"}
    moved = hmn.shift_records(raw.rename(columns=columns), shift, lengths)
    assert (moved.pos1 > moved.pos2)[moved.chrom1 == moved.chrom2].any()
    assert ((moved.pos1 == 1) | (moved.pos2 == 1)).any()
    _write_pairs(
        moved.rename(columns={v: k for k, v in columns.items()}), tmp_path / "moved.pairs", lengths
    )
    hpi._run_cooler_cload_pairs(bins, str(tmp_path / "moved.pairs"), str(tmp_path / "ref.cool"))
    metadata = {"nucleosome_shift_bp": shift}
    hpi._cload_shifted_pairs(
        bins, pairs, str(tmp_path / "shifted.cool"), shift, metadata, str(tmp_path), chunksize
    )
    assert _pixels(tmp_path / "shifted.cool").equals(_pixels(tmp_path / "ref.cool"))
    assert cooler.Cooler(str(tmp_path / "shifted.cool")).info["metadata"] == metadata


def test_shifted_cool_failure_is_raised(bins_args, tmp_path):
    """A pairs file whose positions are past its chromosomes fails, as
    `cooler cload pairs` does."""
    pairs = syn.read_pairs("test_data/valid.pairs")
    pairs.loc[0, "pos1"] = 10**9
    bad = _write_pairs(pairs, tmp_path / "bad.pairs", {})
    with pytest.raises(RuntimeError, match="shifted by 0 bp.* failed"):
        hpi._cload_shifted_pairs(bins_args[0], str(bad), str(tmp_path / "bad.cool"), 0)


# ---------------------------------------------------------------------------
# The pipeline
# ---------------------------------------------------------------------------


def test_5spm_pairs_are_the_5_prime_ends(aligned_run, microc_lib):
    """Mapping mode 5spm records each mate of a Micro-C pair at its 5' end:
    the pairs of the run are those of the truth, as aligned, not shifted."""
    pairs = syn.read_pairs(aligned_run.path("valid_idx.pairs.gz"))
    truth = syn.read_pairs(syn.truth_pairs(microc_lib, aligned_run.out_dir / "truth.pairs"))
    columns = ["readID", "chr1", "pos1", "chr2", "pos2", "strand1", "strand2"]
    observed = pairs[columns].sort_values("readID").reset_index(drop=True)
    expected = truth[columns].sort_values("readID").reset_index(drop=True)
    pd.testing.assert_frame_equal(observed, expected)


def test_auto_shift_is_estimated_and_stored(aligned_run, microc_lib):
    """An MNase run in mapping mode 5spm estimates its shift from its final
    pairs, logs it, and stores it in each resolution of its mcool."""
    assert "## enzyme: mnase\n" in aligned_run.log_text
    assert "Enzyme is 'mnase', setting chunk size to 100 bp." in aligned_run.log_text
    assert "Nucleosome shift: 73 bp (strand cross-correlation peak at 146 bp)." in (
        aligned_run.log_text
    )
    mcool = aligned_run.path("mcool")
    expected = {
        "nucleosome_shift_bp": 73,
        "nucleosome_shift_source": "auto",
        "nucleosome_fragment_length_bp": 146,
    }
    for uri in cooler.fileops.list_coolers(str(mcool)):
        assert cooler.Cooler(f"{mcool}::{uri}").info["metadata"] == expected, uri
    # The chunks of 100 bp, named mnase in the report
    frags = pd.read_csv(aligned_run.path("frags.tsv"), sep="\t")
    assert (frags["size"].iloc[:10] == 100).all()
    sections, _ = hrep.read_report(aligned_run.path("report.txt"))
    assert sections["run"]["enzyme"] == sections["fragments"]["enzyme"] == "mnase"


def test_shift_puts_contacts_on_the_dyads(aligned_run, microc_run, microc_lib):
    """Shifted, most contacts are in the pixel of the dyads of their two
    nucleosomes at 10 bp; as aligned, almost none."""
    shifted = f"{aligned_run.path('mcool')}::resolutions/{DYAD_BIN}"
    assert _dyad_fraction(shifted, microc_lib) > 0.7
    raw = microc_run("none", start_stage="pairs", nucleosome_shift="none", zoomify=False)
    assert _dyad_fraction(raw.path("cool"), microc_lib) < 0.05
    assert "Nucleosome shift" not in raw.log_text
    # The same pairs, binned the same: the shift moves contacts, never drops
    assert _pixels(raw.path("cool"))["count"].sum() == len(microc_lib.truth)


def test_auto_shift_of_another_fragment_length(microc_125, run_pipeline, tmp_path_factory):
    pairs = syn.truth_pairs(microc_125, tmp_path_factory.mktemp("truth_125") / "t.pairs")
    run = run_pipeline(
        "microc_125",
        genome=str(microc_125.genome),
        input1=str(pairs),
        start_stage="pairs",
        enzyme="mnase",
        mapping="5spm",
        prefix="mc",
        nucleosome_shift="auto",
    )
    assert "Nucleosome shift: 62 bp (strand cross-correlation peak at 124 bp)." in run.log_text
    assert cooler.Cooler(str(run.path("cool"))).info["metadata"] == {
        "nucleosome_shift_bp": 62,
        "nucleosome_shift_source": "auto",
        "nucleosome_fragment_length_bp": 124,
    }


def test_default_shift_is_73_bp(microc_run):
    """By default, an MNase run in mapping mode 5spm is shifted by 73 bp,
    estimated from nothing: its log and metadata say so, and its matrix is
    that of --nucleosome-shift 73."""
    run = microc_run("default", start_stage="pairs", zoomify=False)
    assert "Nucleosome shift: 73 bp (default for -e mnase -m 5spm)." in run.log_text
    assert "strand cross-correlation" not in run.log_text
    assert cooler.Cooler(str(run.path("cool"))).info["metadata"] == {
        "nucleosome_shift_bp": 73,
        "nucleosome_shift_source": "default",
    }
    given = microc_run("given_73", start_stage="pairs", zoomify=False, nucleosome_shift=73)
    assert "Nucleosome shift: 73 bp (given by --nucleosome-shift)." in given.log_text
    assert _pixels(run.path("cool")).equals(_pixels(given.path("cool")))
    sections, _ = hrep.read_report(run.path("report.txt"))
    assert (
        sections["mnase"]["nucleosome_shift_bp"],
        sections["mnase"]["nucleosome_shift_source"],
    ) == ("73", "default")
    # The report still measures F, whatever the shift
    assert sections["mnase"]["nucleosome_fragment_length_bp"] == "146"


def test_user_shift_with_any_enzyme(microc_run, microc_lib, truth_pairs, tmp_path):
    """A shift given in mapping mode 5spm moves the pairs of any run: its
    matrix is that of the pairs shifted beforehand."""
    run = microc_run(
        "user", start_stage="pairs", enzyme="DpnII", nucleosome_shift=60, zoomify=False
    )
    assert "Nucleosome shift: 60 bp (given by --nucleosome-shift)." in run.log_text
    cool = run.path("cool")
    assert cooler.Cooler(str(cool)).info["metadata"] == {
        "nucleosome_shift_bp": 60,
        "nucleosome_shift_source": "user",
    }
    moved = syn.truth_pairs(microc_lib, tmp_path / "moved.pairs", shift=60)
    contigs = pd.read_csv(run.path("chr.tsv"), sep="\t", usecols=[0, 1])
    contigs.to_csv(tmp_path / "chroms", sep="\t", header=False, index=False)
    hpi._run_cooler_cload_pairs(
        f"{tmp_path / 'chroms'}:{DYAD_BIN}", str(moved), str(tmp_path / "ref.cool")
    )
    assert _pixels(cool).equals(_pixels(tmp_path / "ref.cool"))


def test_fragment_cool_is_shifted(microc_run, microc_lib, tmp_path):
    """Without binning, the contacts are counted between the 100 bp chunks of
    the shifted positions."""
    run = microc_run("fragments", start_stage="pairs", binning=0)
    cool = run.path("cool")
    assert cooler.Cooler(str(cool)).info["metadata"]["nucleosome_shift_bp"] == 73
    moved = syn.truth_pairs(microc_lib, tmp_path / "moved.pairs", shift=73)
    bins = pd.read_csv(run.path("frags.tsv"), sep="\t", usecols=[1, 2, 3])
    bins.to_csv(tmp_path / "bins", sep="\t", header=False, index=False)
    hpi._run_cooler_cload_pairs(str(tmp_path / "bins"), str(moved), str(tmp_path / "ref.cool"))
    assert _pixels(cool).equals(_pixels(tmp_path / "ref.cool"))


@pytest.mark.parametrize(
    "name, kwargs",
    [
        ("none", dict(nucleosome_shift="none")),
        ("zero", dict(nucleosome_shift=0)),
        ("chunks", dict(enzyme="100")),
        ("dpnii", dict(enzyme="DpnII", mapping="normal")),
        ("dpnii_5spm", dict(enzyme="DpnII")),
        ("mnase_normal", dict(mapping="normal")),
    ],
)
def test_unshifted_runs_write_the_cool_of_cooler_cload_pairs(
    name, kwargs, microc_run, monkeypatch, tmp_path
):
    """Runs without a shift, MNase given none or other runs, write their cool
    matrix with `cooler cload pairs`, as before the shift: the same file but
    for its date."""
    monkeypatch.setattr(hpi, "_cload_shifted_pairs", None)
    run = microc_run(f"unshifted_{name}", start_stage="pairs", zoomify=False, **kwargs)
    assert "Nucleosome shift" not in run.log_text
    cool = run.path("cool")
    contigs = pd.read_csv(run.path("chr.tsv"), sep="\t", usecols=[0, 1])
    contigs.to_csv(tmp_path / "chroms", sep="\t", header=False, index=False)
    pairs = run.path("valid_idx.pairs.gz")
    hpi._run_cooler_cload_pairs(
        f"{tmp_path / 'chroms'}:{DYAD_BIN}", str(pairs), str(tmp_path / "ref.cool")
    )
    _assert_same_content(cool, tmp_path / "ref.cool")
    assert cooler.Cooler(str(cool)).info["metadata"] == {}


def test_leftmost_positions_are_not_shifted(microc_run, indexed_genome):
    """An MNase run in another mapping mode records the leftmost base of
    each mate: it is not shifted, and its log says how to centre it."""
    run = microc_run("iterative", genome=indexed_genome, mapping="iterative", aligner="bwa")
    assert "Nucleosome shift:" not in run.log_text
    assert "Map with -m 5spm to centre them on the dyads" in run.log_text
    mcool = run.path("mcool")
    assert cooler.Cooler(f"{mcool}::resolutions/{DYAD_BIN}").info["metadata"] == {}


@pytest.mark.parametrize("fmt", ["graal", "bg2"])
def test_text_matrices_are_not_shifted(fmt, microc_run):
    """A graal or bg2 matrix holds the contacts of the pairs as aligned, and
    the log says that the shift is the cool matrix's alone."""
    shifted = microc_run(f"{fmt}_auto", start_stage="pairs", mat_fmt=fmt, binning=0)
    unshifted = microc_run(
        f"{fmt}_none", start_stage="pairs", mat_fmt=fmt, binning=0, nucleosome_shift="none"
    )
    assert (
        f"The nucleosome shift applies to the cool matrix alone: the {fmt} matrix holds "
        "the contacts of the pairs as aligned." in shifted.log_text
    )
    assert "Nucleosome shift:" not in shifted.log_text
    assert "nucleosome shift" not in unshifted.log_text
    name = "mat.tsv" if fmt == "graal" else fmt
    assert shifted.path(name).read_bytes() == unshifted.path(name).read_bytes()


def test_nucleosome_shift_falls_back_to_the_default(tmp_path, caplog):
    """Without a peak of the strand cross-correlation, the shift is the
    default, with a warning, and the metadata say it was estimated."""
    pd.DataFrame({"contig": ["chr1"], "length": [1000]}).to_csv(
        tmp_path / "contigs", sep="\t", index=False
    )
    empty = _write_pairs(pd.DataFrame(columns=hmn._COLUMNS), tmp_path / "e.pairs", {})
    shift, metadata, estimate = hpi._nucleosome_shift("auto", str(empty), str(tmp_path / "contigs"))
    assert shift == 73 and not estimate.valid
    assert metadata == {"nucleosome_shift_bp": 73, "nucleosome_shift_source": "auto"}
    assert "has no peak between 80 and 220 bp" in caplog.text
    assert "Nucleosome shift: 73 bp (default, as the strand cross-correlation tells none)." in (
        caplog.text
    )


def test_nucleosome_shift_with_a_peak_out_of_range(tmp_path, caplog, monkeypatch):
    monkeypatch.setattr(
        hmn, "estimate_shift", lambda *args: hmn.ShiftEstimate(shift=73, peak=214, pairs=9)
    )
    pd.DataFrame({"contig": ["chr1"], "length": [1000]}).to_csv(
        tmp_path / "contigs", sep="\t", index=False
    )
    shift, metadata, _ = hpi._nucleosome_shift("auto", "pairs", str(tmp_path / "contigs"))
    assert (shift, metadata["nucleosome_fragment_length_bp"]) == (73, 214)
    assert "of the 9 cis pairs peaks at 214 bp, outside 100 to 200 bp" in caplog.text
    # Without a shifted matrix, nothing is logged: the matrix's line alone is
    caplog.clear()
    assert hpi._nucleosome_shift("auto", "pairs", str(tmp_path / "contigs"), matrix=False)[0] == 73
    assert not caplog.text


@pytest.mark.parametrize("shift", [60, "60"])
@pytest.mark.parametrize("mapping", ["normal", "iterative", "cutsite"])
def test_a_shift_needs_5_prime_ends(shift, mapping, truth_pairs, microc_lib, tmp_path):
    out_dir = tmp_path / "out"
    with pytest.raises(ValueError, match="mapping mode 5spm alone"):
        hpi.full_pipeline(
            str(microc_lib.genome),
            str(truth_pairs),
            start_stage="pairs",
            mapping=mapping,
            nucleosome_shift=shift,
            out_dir=str(out_dir),
        )
    assert not out_dir.exists()


def test_full_pipeline_refuses_a_bad_shift(truth_pairs, microc_lib, tmp_path):
    with pytest.raises(ValueError, match="auto, none or a number of bp"):
        hpi.full_pipeline(
            str(microc_lib.genome),
            str(truth_pairs),
            start_stage="pairs",
            mapping="5spm",
            nucleosome_shift=500,
            out_dir=str(tmp_path / "out"),
        )
    assert not (tmp_path / "out").exists()


@pytest.mark.parametrize("enzyme", ["dnase", "DNase", " MNase "])
def test_nucleases_are_named_in_the_log_header(enzyme, microc_run):
    run = microc_run(
        f"nuclease_{enzyme.strip()}", start_stage="pairs", enzyme=enzyme, mat_fmt="none", binning=0
    )
    name = enzyme.strip().lower()
    assert f"## enzyme: {name}\n" in run.log_text
    assert f"Enzyme is '{name}', setting chunk size to 100 bp." in run.log_text


# ---------------------------------------------------------------------------
# The command line
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "options, message",
    [
        (["--nucleosome-shift", "60"], "mapping mode 5spm alone"),
        (["--nucleosome-shift", "60", "-m", "iterative"], "mapping mode 5spm alone"),
        (["--nucleosome-shift", "201", "-m", "5spm"], "a number of bp from 0 to 200"),
        (["--nucleosome-shift", "half", "-m", "5spm"], "a number of bp from 0 to 200"),
    ],
)
def test_pipeline_refuses_a_shift(options, message, tmp_path):
    args = ["pipeline", "-S", "pairs", "-g", "genome.fa", "-o", tmp_path / "out", "in.pairs"]
    result = CliRunner().invoke(cli, [str(arg) for arg in args + options])
    assert result.exit_code == 2, result.output
    assert message in " ".join(result.output.split())
    assert not (tmp_path / "out").exists()


def test_pipeline_command_shifts_the_cool(microc_lib, truth_pairs, tmp_path):
    """--nucleosome-shift reaches the pipeline, which names the nuclease
    in its log as given, in lower case, and turns it into chunks of 100 bp."""
    logs = {}
    for shift in ("none", "42", "default"):
        out_dir = tmp_path / shift
        args = ["pipeline", "-S", "pairs", "-m", "5SPM", "-e", "MNase", "-b", DYAD_BIN]
        args += ["-z", "false", "-g", microc_lib.genome]
        # The default, without the option
        args += [] if shift == "default" else ["--nucleosome-shift", shift]
        args += ["-o", out_dir, truth_pairs]
        result = CliRunner().invoke(cli, [str(arg) for arg in args])
        assert result.exit_code == 0, (result.output, result.exception)
        logs[shift] = next(out_dir.glob("*.log")).read_text()
        assert "## enzyme: mnase\n" in logs[shift]
        assert "Enzyme is 'mnase', setting chunk size to 100 bp." in logs[shift]
    assert "Nucleosome shift" not in logs["none"]
    assert "Nucleosome shift: 42 bp (given by --nucleosome-shift)." in logs["42"]
    assert "Nucleosome shift: 73 bp (default for -e mnase -m 5spm)." in logs["default"]
    info = cooler.Cooler(str(tmp_path / "42" / "abs_fragments_contacts_weighted.cool")).info
    assert json.dumps(info["metadata"]) == json.dumps(
        {"nucleosome_shift_bp": 42, "nucleosome_shift_source": "user"}
    )


# ---------------------------------------------------------------------------
# The report
# ---------------------------------------------------------------------------


def _random_pairs(rng, n, length=100_000):
    """Pairs of 5' ends on one chromosome, of every orientation and of
    distances from 0 to 3 kb, ordered as hicstuff orders their mates."""
    pos1 = rng.integers(1000, length - 4000, n)
    pos2 = pos1 + rng.integers(0, 3000, n)
    return pd.DataFrame(
        {
            "readID": [f"r{i}" for i in range(n)],
            "chr1": "chr1",
            "pos1": pos1,
            "chr2": "chr1",
            "pos2": pos2,
            "strand1": rng.choice(["+", "-"], n),
            "strand2": rng.choice(["+", "-"], n),
        }
    )


@pytest.mark.parametrize("shift", [0, 1, 73, 200])
def test_shifted_counts_are_those_of_the_shifted_pairs(shift):
    """The distance law of each orientation once the mates are shifted,
    derived from that of the pairs as aligned, is that of the pairs
    shifted: +- pairs closer than twice the shift cross into -+ pairs."""
    rng = np.random.default_rng(11)
    pairs = _random_pairs(rng, 20_000)
    # Pairs whose mates cross, or meet, once shifted
    pairs.loc[:200, "pos2"] = pairs.pos1[:201] + rng.integers(0, 2 * shift + 1, 201)
    pairs.loc[:200, ["strand1", "strand2"]] = ["+", "-"]
    raw = hmn.PairsQC()
    raw.add(pairs)
    columns = {"chr1": "chrom1", "chr2": "chrom2"}
    moved = hmn.shift_records(pairs.rename(columns=columns), shift, {"chr1": 100_000})
    shifted = hmn.PairsQC()
    shifted.add(moved.rename(columns={v: k for k, v in columns.items()}))
    expected = hmn.shifted_counts(shifted.counts, 0)
    derived = hmn.shifted_counts(raw.counts, shift)
    for orientation in hmn.ORIENTATIONS:
        assert np.array_equal(derived[orientation], expected[orientation]), orientation
    assert (raw.cis, raw.trans) == (20_000, 0)


def test_qc_measures_tell_nothing_without_pairs():
    empty = {o: np.zeros(hmn.MAX_DISTANCE + 1, dtype=np.int64) for o in hmn.ORIENTATIONS}
    assert hmn.repeat_length(empty) is None
    assert hmn.convergence(empty) is None
    assert hmn.inward_excess(empty, 100, 0) is None
    # Flat counts: no period, and orientations that agree everywhere
    flat = {o: np.full(hmn.MAX_DISTANCE + 1, 50, dtype=np.int64) for o in hmn.ORIENTATIONS}
    assert hmn.repeat_length(flat) is None
    assert hmn.convergence(flat) == 10
    # The farthest bin disagrees: they never agree
    far = dict(flat, **{"+-": flat["+-"] * 2})
    assert hmn.convergence(far) is None


@pytest.fixture(scope="session")
def aligned_report(aligned_run):
    return hrep.read_report(aligned_run.path("report.txt"))


def test_report_of_an_mnase_run(aligned_report, aligned_run, microc_lib):
    """The report of an MNase run of 5' ends measures its nucleosomes: F,
    the shift of its matrix, its repeat length, and the excess of inward
    pairs that its unligated spans leave (a tenth of its pairs)."""
    sections, tables = aligned_report
    mnase = sections["mnase"]
    truth = microc_lib.truth
    cis = int((truth.chr1 == truth.chr2).sum())
    unligated = 100 * (truth.kind == "unligated").sum() / cis
    assert mnase["five_prime"] == "true"
    assert (mnase["nucleosome_shift_bp"], mnase["nucleosome_shift_source"]) == ("73", "auto")
    assert mnase["nucleosome_fragment_length_bp"] == "146"
    assert mnase["curves_shift_bp"] == "73"
    assert mnase["correlation_pairs"] == str(cis) == sections["contacts"]["cis"]
    assert abs(int(mnase["nucleosome_repeat_length_bp"]) - microc_lib.params.nrl) <= 3
    # The unligated spans reach three nucleosomes, about 330 bp
    assert 330 < int(mnase["orientation_convergence_bp"]) < 700
    assert abs(float(mnase["inward_excess_pct"]) - unligated) < 2
    correlation = tables["mnase_cross_correlation"].astype(float)
    assert correlation.lag_bp.tolist() == list(range(0, 401))
    assert correlation.lag_bp[correlation.correlation.idxmax()] == 146
    orientations = tables["mnase_orientation_ps"].astype(int)
    assert orientations.distance_bp.tolist() == list(range(0, 2000, 10))
    # ++ and -- keep their distances; shifted, the +- pairs of the unligated
    # spans are at one or two repeat lengths
    for name in ("plus_plus", "minus_minus"):
        assert orientations[name].equals(orientations[name + "_shifted"])
    first = orientations[orientations.distance_bp.between(150, 179)].sum()
    assert first.plus_minus_shifted > 1.3 * first.plus_plus_shifted
    assert first.plus_minus < 0.1 * first.plus_minus_shifted


def test_report_page_of_an_mnase_run(aligned_run):
    collected = hrep.collect(str(aligned_run.out_dir))
    assert {"plot-mnase-correlation", "plot-mnase-orientations"} <= collected.figures.keys()
    page = aligned_run.path("report.html").read_text()
    assert 'id="nucleosomes"' in page
    assert "plot-mnase-correlation" in page and "plot-mnase-orientations" in page


def test_report_of_an_unshifted_mnase_run(microc_run):
    """Without a shift, the curves are shifted by half of F."""
    run = microc_run("none", start_stage="pairs", nucleosome_shift="none", zoomify=False)
    sections, tables = hrep.read_report(run.path("report.txt"))
    mnase = sections["mnase"]
    assert mnase["nucleosome_shift_bp"] is None and mnase["nucleosome_shift_source"] is None
    assert (mnase["nucleosome_fragment_length_bp"], mnase["curves_shift_bp"]) == ("146", "73")
    assert "mnase_orientation_ps" in tables


def test_report_of_leftmost_pairs(microc_run, indexed_genome):
    """The pairs of another mapping mode are not measured: the page says to
    map with -m 5spm."""
    run = microc_run("iterative", genome=indexed_genome, mapping="iterative", aligner="bwa")
    sections, tables = hrep.read_report(run.path("report.txt"))
    assert sections["mnase"]["five_prime"] == "false"
    assert all(value is None for key, value in sections["mnase"].items() if key != "five_prime")
    assert not any(name.startswith("mnase") for name in tables)
    assert "map with <code>-m 5spm</code>" in run.path("report.html").read_text()


def test_report_of_other_runs_has_no_mnase_section(microc_run):
    run = microc_run("report_dpnii", start_stage="pairs", enzyme="DpnII", mapping="normal")
    sections, tables = hrep.read_report(run.path("report.txt"))
    assert "mnase" not in sections
    assert not any(name.startswith("mnase") for name in tables)


def test_report_reads_the_shift_of_the_cool_matrix(aligned_run):
    """The shift is the log's, or else that of the metadata of the cool
    matrix; none without either."""
    lines = aligned_run.log_text.splitlines()
    mcool = str(aligned_run.path("mcool"))
    assert hrep._run_shift(lines, None) == (73, "auto")
    unlogged = [line for line in lines if "Nucleosome shift" not in line]
    assert hrep._run_shift(unlogged, mcool) == (73, "auto")
    assert hrep._run_shift(unlogged, None) == (None, None)
    lines = {
        "Nucleosome shift: 42 bp (given by --nucleosome-shift).": (42, "user"),
        "Nucleosome shift: 73 bp (default for -e mnase -m 5spm).": (73, "default"),
        "Nucleosome shift: 59 bp (strand cross-correlation peak at 118 bp).": (59, "auto"),
        # auto's fallback, which its metadata record as auto
        "Nucleosome shift: 73 bp (default, as the strand cross-correlation tells none).": (
            73,
            "auto",
        ),
    }
    for line, expected in lines.items():
        assert hrep._run_shift([f"2026-12-13,10:00:00 :: INFO :: {line}"], None) == expected


def test_report_command_writes_the_same_mnase_section(aligned_run, aligned_report, tmp_path):
    """hicstuff report reads the run again, and measures the same."""
    result = CliRunner().invoke(
        cli, ["report", str(aligned_run.out_dir), "--outdir", str(tmp_path), "--prefix", "again"]
    )
    assert result.exit_code == 0, (result.output, result.exception)
    sections, tables = hrep.read_report(tmp_path / "again.report.txt")
    assert sections["mnase"] == aligned_report[0]["mnase"]
    for name in ("mnase_cross_correlation", "mnase_orientation_ps"):
        assert tables[name].equals(aligned_report[1][name])
