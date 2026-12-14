"""The orientation maps of hicstuff pipeline: beside its cool matrix, three
cool matrices of the pairs of each orientation (same strand, inward,
outward), with its bins and resolutions, shifted as it is, unbalanced, of
the pairs before --filter, without their PCR duplicates with -D.

The Micro-C runs start from the pairs of the truth of the synthetic Micro-C
library (tests/synthetic.py), whose orientations are known; the filtered run
is the synthetic Hi-C library's, mapped with bwa (pybwa needs no program).
"""

import gzip
import re

import cooler
import pandas as pd
import pytest
from click.testing import CliRunner

import hicstuff.pipeline as hpi
from hicstuff.cli import cli
from tests import synthetic as syn

NAMES = tuple(hpi.ORIENTATION_MAPS)


@pytest.fixture(scope="session")
def microc(tmp_path_factory):
    """A Micro-C library, and the pairs of its truth (5' ends)."""
    lib = syn.generate_microc(
        tmp_path_factory.mktemp("orientations"), syn.MicroCParams(unligated_fraction=0.1)
    )
    return lib, syn.truth_pairs(lib, lib.root / "truth.pairs")


@pytest.fixture(scope="session")
def microc_run(microc, run_pipeline):
    """Runs from the pairs of the Micro-C library, in mapping mode 5spm,
    given mnase: shifted by 73 bp by default, cached by name."""
    lib, pairs = microc

    def _run(name, **kwargs):
        defaults = dict(
            genome=str(lib.genome),
            input1=str(pairs),
            start_stage="pairs",
            enzyme="mnase",
            mapping="5spm",
            binning=10,
            prefix="mc",
        )
        return run_pipeline(f"orientations_{name}", **dict(defaults, **kwargs))

    return _run


def _pixels(uri):
    return cooler.Cooler(str(uri)).pixels()[:].set_index(["bin1_id", "bin2_id"])["count"]


def _summed(uris):
    """The pixels of cool matrices, summed pixel by pixel, in the order of
    their bins."""
    return pd.concat([_pixels(uri) for uri in uris]).groupby(level=[0, 1]).sum()


def _orientations(pairs):
    """The pairs of a pairs file of each orientation map, as they record
    their strands."""
    table = syn.read_pairs(pairs)
    strands = table.strand1 + table.strand2
    return {name: int(strands.isin(hpi.ORIENTATION_MAPS[name]).sum()) for name in NAMES}


def test_split_pairs_by_orientation(tmp_path):
    """Each pair goes to the map of the strands its file records, the mate
    first in the genome first, whatever its line's end (filter_pcr_dup ends
    lines with \\r\\n); each file has the header."""
    pairs = tmp_path / "p.pairs"
    pairs.write_text(
        "## pairs format v1.0\n#chromsize: a 1000\n"
        "r1\ta\t10\ta\t50\t+\t+\t0\t0\n"
        "r2\ta\t10\ta\t50\t-\t-\t0\t0\n"
        "r3\ta\t10\ta\t50\t+\t-\t0\t0\n"
        "r4\ta\t10\ta\t50\t-\t+\n"
        "r5\ta\t10\tb\t5\t+\t-\t0\t1\n"
        "r6\ta\t20\ta\t60\t-\t+\r\n"
    )
    files = {name: tmp_path / f"{name}.pairs" for name in NAMES}
    assert hpi.split_pairs_by_orientation(pairs, files) == {
        "same_strand": 2,
        "inward": 2,
        "outward": 2,
    }
    for path in files.values():
        lines = path.read_text().splitlines()
        assert lines[:2] == ["## pairs format v1.0", "#chromsize: a 1000"]
    assert [line.split("\t")[0] for line in files["inward"].read_text().splitlines()[2:]] == [
        "r3",
        "r5",
    ]
    # Compressed pairs are read alike
    with gzip.open(tmp_path / "p.pairs.gz", "wt") as handle:
        handle.write(pairs.read_text())
    assert hpi.split_pairs_by_orientation(tmp_path / "p.pairs.gz", files)["outward"] == 2


def test_orientation_maps_add_up_to_the_shifted_map(microc_run, microc):
    """In a Micro-C run, the three maps have the resolutions of the mcool,
    no balancing weights, the shift of the matrix in their metadata, and the
    pairs of their orientation as sequenced: together, the contacts of the
    matrix, pixel by pixel, at every resolution."""
    run = microc_run("zoomified")
    main = run.path("mcool")
    resolutions = cooler.fileops.list_coolers(str(main))
    expected = _orientations(microc[1])
    for name in NAMES:
        path = run.path(f"{name}.mcool")
        assert cooler.fileops.list_coolers(str(path)) == resolutions
        for uri in resolutions:
            clr = cooler.Cooler(f"{path}::{uri}")
            assert "weight" not in clr.bins().columns
            assert clr.info["metadata"] == {
                "nucleosome_shift_bp": 73,
                "nucleosome_shift_source": "default",
                "orientation": ",".join(hpi.ORIENTATION_MAPS[name]),
            }
        assert _pixels(f"{path}::{resolutions[0]}").sum() == expected[name]
    total = _summed(f"{run.path(f'{name}.mcool')}::{resolutions[0]}" for name in NAMES)
    assert total.astype(int).equals(_pixels(f"{main}::{resolutions[0]}").sort_index().astype(int))
    for uri in resolutions[1:]:
        summed = sum(_pixels(f"{run.path(f'{name}.mcool')}::{uri}").sum() for name in NAMES)
        assert summed == _pixels(f"{main}::{uri}").sum()
    # The main matrix is balanced, the maps are not; their pairs and cool
    # files in the temporary directory are gone
    assert "weight" in cooler.Cooler(f"{main}::{resolutions[0]}").bins().columns
    assert not list(run.tmp_dir.glob("*same_strand*"))
    line = next(line for line in run.log_text.splitlines() if "Orientation maps" in line)
    assert line.endswith(
        f"INFO :: Orientation maps, unbalanced, of the final pairs: mc.same_strand.mcool "
        f"({expected['same_strand']} pairs), mc.inward.mcool ({expected['inward']} pairs), "
        f"mc.outward.mcool ({expected['outward']} pairs)."
    )


def test_orientation_maps_of_a_single_cool(microc_run):
    """A matrix not zoomified, or of one bin per fragment, has .cool maps
    with its bins; a run without a shift has their orientation alone in
    their metadata."""
    single = microc_run("single", zoomify=False, nucleosome_shift="none")
    for name in NAMES:
        clr = cooler.Cooler(str(single.path(f"{name}.cool")))
        assert clr.binsize == 10
        assert clr.info["metadata"] == {"orientation": ",".join(hpi.ORIENTATION_MAPS[name])}
        assert not single.path(f"{name}.mcool").exists()
    fragments = microc_run("fragments", binning=0)
    main_bins = cooler.Cooler(str(fragments.path("cool"))).bins()[:]
    for name in NAMES:
        bins = cooler.Cooler(str(fragments.path(f"{name}.cool"))).bins()[:]
        assert bins[["chrom", "start", "end"]].equals(main_bins[["chrom", "start", "end"]])


def test_orientation_maps_are_of_the_pairs_before_the_filter(fastq_run):
    """With --filter and -D, the maps hold the pairs before the filter,
    without their duplicates: every contact of the matrix, and those of the
    uncuts, loops and weirds the filter removed from it. The log keeps one
    line of PCR duplicates, which hicstuff stats reads."""
    run = fastq_run("bwa")
    unfiltered = run.tmp("valid_idx_unfiltered_pcrfree.pairs")
    expected = _orientations(unfiltered)
    stem = run.out_dir / "abs_fragments_contacts_weighted"
    found = {name: int(_pixels(f"{stem}.{name}.cool").sum()) for name in NAMES}
    assert found == expected
    final = len(syn.read_pairs(run.path("valid_idx_pcrfree.pairs.gz")))
    assert int(_pixels(f"{stem}.cool").sum()) == final
    assert sum(found.values()) > final
    # Together, every contact of the matrix, pixel by pixel, and those of the
    # pairs the filter removed
    removed = _summed(f"{stem}.{name}.cool" for name in NAMES).sub(
        _pixels(f"{stem}.cool"), fill_value=0
    )
    assert (removed >= 0).all()
    assert removed.sum() == sum(found.values()) - final
    assert len(re.findall("PCR duplicates have been filtered out", run.log_text)) == 1
    duplicates = len(syn.read_pairs(run.tmp("valid_idx.pairs"))) - len(syn.read_pairs(unfiltered))
    assert (
        f"Orientation maps, unbalanced, of the pairs before --filter, without their "
        f"{duplicates} PCR duplicates: " in run.log_text
    )


@pytest.mark.parametrize(
    "name, kwargs",
    [("off", dict(orientation_maps=False)), ("graal", dict(mat_fmt="graal", binning=0))],
)
def test_no_orientation_maps(name, kwargs, microc_run):
    run = microc_run(f"without_{name}", zoomify=False, **kwargs)
    assert not list(run.out_dir.glob("*same_strand*"))
    assert not list(run.out_dir.glob("*inward*")) and not list(run.out_dir.glob("*outward*"))
    assert "Orientation maps" not in run.log_text


def test_existing_orientation_maps_are_refused(microc, tmp_path):
    """Before the run starts, as the matrix is, unless force is set; without
    a prefix, the maps are named after the matrix."""
    lib, pairs = microc
    out_dir = tmp_path / "out"
    out_dir.mkdir()
    existing = out_dir / "abs_fragments_contacts_weighted.inward.mcool"
    existing.write_text("old")
    kwargs = dict(start_stage="pairs", enzyme="mnase", mapping="5spm", binning=100)
    with pytest.raises(OSError, match="inward.mcool already exists"):
        hpi.full_pipeline(str(lib.genome), str(pairs), out_dir=str(out_dir), **kwargs)
    hpi.full_pipeline(str(lib.genome), str(pairs), out_dir=str(out_dir), force=True, **kwargs)
    assert cooler.fileops.is_multires_file(str(existing))
    names = {path.name for path in out_dir.glob("abs_fragments_contacts_weighted.*.mcool")}
    assert names == {f"abs_fragments_contacts_weighted.{name}.mcool" for name in NAMES}


def test_pipeline_command_without_orientation_maps(microc, tmp_path):
    lib, pairs = microc
    for flag in ("--orientation-maps", "--no-orientation-maps"):
        out_dir = tmp_path / flag
        args = ["pipeline", "-S", "pairs", "-m", "5spm", "-e", "mnase", "-b", "100", flag]
        args += ["-z", "false", "-g", lib.genome, "-o", out_dir, pairs]
        result = CliRunner().invoke(cli, [str(arg) for arg in args])
        assert result.exit_code == 0, (result.output, result.exception)
        maps = sorted(path.name for path in out_dir.glob("*.*.cool"))
        assert maps == (
            sorted(f"abs_fragments_contacts_weighted.{name}.cool" for name in NAMES)
            if flag == "--orientation-maps"
            else []
        )


def test_orientations_of_the_maps():
    """++ and -- face the same way, +- inwards, -+ outwards: every
    orientation in one map, and one only."""
    every = [strands for orientations in hpi.ORIENTATION_MAPS.values() for strands in orientations]
    assert sorted(every) == ["++", "+-", "-+", "--"]
    assert pd.Series(every).is_unique
