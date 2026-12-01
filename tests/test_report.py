"""hicstuff report: the report of a pipeline run (CONVENTIONS.md § 12).

test_data/run/ holds what a run of the pipeline left in its directory: its
log, its final pairs, its matrix, its fragments and its distance law; and its
report.txt, which these tests compare with what the command writes. A change
to it is a change to the report's format, which raises
hicstuff.report.FORMAT_VERSION when a key, a column, a unit or a MultiQC column
changes or goes. To write the run and its report again, after a change made on
purpose (pybwa aligns in-process, the same on every platform):

    rm -r test_data/run
    uv run hicstuff pipeline -a bwa --aligner-backend python -e DpnII \\
        -g test_data/genome/seq.fa -o test_data/run -P sample -D -d \\
        test_data/sample.reads_for.fastq.gz test_data/sample.reads_rev.fastq.gz
    rm -r test_data/run/tmp test_data/run/sample.report.html \\
        test_data/run/sample.report_mqc.yaml
"""

import gzip
import json
import os
import re
import shutil
from pathlib import Path

import pytest
import yaml
from click.testing import CliRunner

import hicstuff.pipeline as hpi
import hicstuff.report as hrep
import hicstuff.stats as hcs
from hicstuff.cli import cli
from tests import synthetic as syn

RUN = Path(__file__).resolve().parents[1] / "test_data" / "run"
REFERENCE = RUN / "sample.report.txt"
#: The keys of the section report whose values change from run to run.
_RUN_KEYS = re.compile(r"^(outdir|written|hicstuff_version)( +).*$", re.MULTILINE)


def _stable(text):
    """report.txt without what changes from one writing to the next."""
    return _RUN_KEYS.sub(r"\1\2-", text)


def _report(args):
    result = CliRunner().invoke(cli, ["report", *args])
    return result


@pytest.fixture
def a_run(tmp_path):
    """A copy of the test data's run, without its report."""
    run = tmp_path / "run"
    shutil.copytree(RUN, run)
    (run / "sample.report.txt").unlink()
    return run


class TestTheCommand:
    def test_three_files_beside_the_run(self, a_run):
        result = _report([str(a_run)])
        assert result.exit_code == 0, result.output
        names = {path.name for path in a_run.iterdir()}
        assert {"sample.report.txt", "sample.report.html", "sample.report_mqc.yaml"} <= names

    def test_report_txt_is_the_reference(self, tmp_path):
        result = _report([str(RUN), "-o", str(tmp_path)])
        assert result.exit_code == 0, result.output
        written = (tmp_path / "sample.report.txt").read_text()
        assert _stable(written) == _stable(REFERENCE.read_text())

    def test_read_report_reads_back_what_was_written(self, tmp_path):
        _report([str(RUN), "-o", str(tmp_path)])
        sections, tables = hrep.read_report(tmp_path / "sample.report.txt")
        assert sections["report"]["sample"] == "sample"
        assert sections["report"]["format_version"] == str(hrep.FORMAT_VERSION)
        assert sections["pairs"]["read_pairs"] == "10000"
        assert sections["pairs"]["filtered_pairs"] is None
        assert sections["contacts"]["trans_ratio"] == "0.0024"
        assert sections["files"]["distance_law"] == "sample.distance_law.txt"
        assert list(tables["distance_law"].columns) == list(hrep.DISTANCE_LAW_COLUMNS)
        assert len(tables["distance_law"]) == 100

    def test_its_multiqc_row(self, tmp_path):
        _report([str(RUN), "-o", str(tmp_path)])
        with open(tmp_path / "sample.report_mqc.yaml") as handle:
            content = yaml.safe_load(handle)
        assert content["id"] == "hicstuff"
        assert content["plot_type"] == "generalstats"
        assert [next(iter(column)) for column in content["pconfig"]] == [
            key for key, _, _ in hrep.MQC_COLUMNS
        ]
        row = content["data"]["sample"]
        assert row["read_pairs"] == 10000
        assert row["mapped_reads_pct"] == pytest.approx(89.38)
        assert row["duplicates_pct"] == pytest.approx(100 * 2115 / 7891)
        assert row["trans_ratio"] == pytest.approx(14 / 5776)

    def test_its_page(self, tmp_path):
        _report([str(RUN), "-o", str(tmp_path)])
        page = (tmp_path / "sample.report.html").read_text()
        assert "<title>hicstuff report · sample</title>" in page
        for place in ("plot-pairs", "plot-fragments", "plot-ps"):
            assert page.count(f'id="{place}"') == 1
        figures = json.loads(
            re.search(
                r'<script id="cx-report-figures" type="application/json">(.*?)</script>',
                page,
                re.S,
            )[1]
        )
        assert set(figures) == {"plot-pairs", "plot-fragments", "plot-ps"}
        # Its links lead to the run's outputs, from the page's directory
        for name in ("sample.cool", "sample.valid_idx_pcrfree.pairs.gz"):
            link = os.path.relpath(RUN / name, tmp_path)
            assert f'href="{link}"' in page
            assert (tmp_path / link).exists()

    def test_an_existing_report_is_refused_without_force(self, a_run):
        assert _report([str(a_run)]).exit_code == 0
        refused = _report([str(a_run)])
        assert refused.exit_code == 1
        assert "--force" in refused.output
        assert _report([str(a_run), "--force"]).exit_code == 0

    def test_prefix_names_the_sample(self, a_run, tmp_path):
        result = _report([str(a_run), "-p", "S9", "-o", str(tmp_path / "reports")])
        assert result.exit_code == 0, result.output
        sections, _ = hrep.read_report(tmp_path / "reports" / "S9.report.txt")
        assert sections["report"]["sample"] == "S9"
        content = yaml.safe_load((tmp_path / "reports" / "S9.report_mqc.yaml").read_text())
        assert list(content["data"]) == ["S9"]

    def test_the_log_picks_the_run(self, a_run, tmp_path):
        # An older log of another run beside it: the newest is the default
        (a_run / "other.hicstuff_20200101000000.log").write_text("## hicstuff: v3.0.0 log file\n")
        (log,) = a_run.glob("sample.hicstuff_*.log")
        assert hrep.find_run(str(a_run)).log == str(log)
        result = _report([str(a_run), "-l", str(log), "-o", str(tmp_path)])
        assert result.exit_code == 0, result.output
        assert (tmp_path / "sample.report.txt").exists()

    def test_a_directory_without_a_log(self, tmp_path):
        result = _report([str(tmp_path)])
        assert result.exit_code == 1
        assert "No hicstuff pipeline log" in result.output
        missing = _report([str(tmp_path), "-l", str(tmp_path / "missing.log")])
        assert missing.exit_code == 1
        assert "No such log" in missing.output


class TestTheRun:
    def test_a_run_without_a_prefix(self, a_run):
        for path in a_run.iterdir():
            name = path.name.removeprefix("sample.")
            renamed = {
                "frags.tsv": "fragments_list.txt",
                "chr.tsv": "info_contigs.txt",
                "cool": "abs_fragments_contacts_weighted.cool",
            }.get(name, name)
            path.rename(a_run / renamed)
        run = hrep.find_run(str(a_run))
        assert run.prefix is None
        assert run.sample == "hicstuff"
        assert run.matrix.endswith("abs_fragments_contacts_weighted.cool")
        assert run.fragments.endswith("fragments_list.txt")
        assert run.pairs.endswith("valid_idx_pcrfree.pairs.gz")
        assert _report([str(a_run)]).exit_code == 0
        assert (a_run / "hicstuff.report.html").exists()

    def test_a_run_that_left_only_its_log(self, tmp_path):
        log = tmp_path / "S1.hicstuff_20260101000000.log"
        shutil.copy(next(RUN.glob("*.log")), log)
        written = hrep.write_report(str(tmp_path))
        sections, tables = hrep.read_report(written[0])
        assert sections["pairs"]["mapped_pairs"] == "7891"
        assert sections["contacts"]["pairs"] is None
        assert sections["matrix"]["format"] == "none"
        assert sections["fragments"]["fragments"] is None
        assert sections["distance_law"]["curves"] == "0"
        assert tables["distance_law"].empty

    def test_the_pairs_named_by_the_log(self, a_run):
        # A stale pairs file, newer: the log names the one the matrix is from
        stale = a_run / "sample.valid_idx.pairs.gz"
        shutil.copy(a_run / "sample.valid_idx_pcrfree.pairs.gz", stale)
        assert hrep.find_run(str(a_run)).pairs.endswith("valid_idx_pcrfree.pairs.gz")

    def test_cis_and_trans(self, tmp_path):
        pairs = tmp_path / "x.pairs.gz"
        with gzip.open(pairs, "wt") as handle:
            handle.write("## pairs format v1.0\n#columns: readID chr1 pos1 chr2 pos2\n")
            # A read name with a #, which is no comment
            handle.write("r#1\tchr1\t10\tchr1\t50\nr2\tchr1\t10\tchr2\t50\nr3\tchr2\t1\tchr2\t9\n")
        assert hrep.cis_trans(str(pairs), chunksize=2) == (2, 1)
        empty = tmp_path / "empty.pairs"
        empty.write_text("## pairs format v1.0\n")
        assert hrep.cis_trans(str(empty)) == (0, 0)


@pytest.fixture(scope="module")
def bwa_run(fastq_run):
    """A run of the synthetic library, aligned by pybwa: no program needed."""
    return fastq_run(aligner="bwa")


class TestThePipeline:
    """The pipeline writes the report at its end, from what it wrote."""

    def test_its_numbers_are_those_of_hicstuff_stats(self, bwa_run):
        sections, _ = hrep.read_report(bwa_run.out_dir / "hicstuff.report.txt")
        stats = hcs.get_pipeline_stats(bwa_run.log)
        pairs = sections["pairs"]
        assert int(pairs["read_pairs"]) == stats["Total read pairs"]
        assert int(pairs["mapped_reads"]) == stats["Mapped reads"]
        assert int(pairs["reads"]) == stats["Mapped reads"] + stats["Unmapped reads"]
        assert int(pairs["mapped_pairs"]) == stats["Recovered contacts"]
        assert int(pairs["filtered_pairs"]) == stats["Filtered out"]
        assert int(pairs["loops"]) == stats["Loops"]
        assert int(pairs["uncuts"]) == stats["Uncuts"]
        assert int(pairs["abnormal"]) == stats["Weirds"]
        assert int(pairs["duplicates"]) == stats["PCR duplicates"]
        assert int(pairs["final_pairs"]) == stats["Final contacts"]
        # The final pairs are those of the pairs file, and of the matrix
        contacts = sections["contacts"]
        assert int(contacts["pairs"]) == stats["Final contacts"]
        assert int(contacts["cis"]) + int(contacts["trans"]) == int(contacts["pairs"])
        assert int(sections["matrix"]["contacts"]) == stats["Final contacts"]
        assert int(sections["distance_law"]["curves"]) > 0

    def test_written_before_the_log_s_last_line(self, bwa_run):
        lines = bwa_run.log_text.splitlines()
        assert "generated after" in lines[-1]
        assert "The report of the run: " in lines[-2]
        sections, _ = hrep.read_report(bwa_run.out_dir / "hicstuff.report.txt")
        assert sections["run"]["duration_s"] is not None

    def test_steps_not_taken_are_na(self, run_pipeline, synthetic_lib, indexed_genome):
        run = run_pipeline(
            "report_no_filter",
            genome=indexed_genome,
            input1=str(synthetic_lib.reads1),
            input2=str(synthetic_lib.reads2),
            aligner="bwa",
            enzyme=syn.LIBRARY_ENZYME,
            prefix="S2",
        )
        sections, _ = hrep.read_report(run.out_dir / "S2.report.txt")
        assert sections["pairs"]["filtered_pairs"] is None
        assert sections["pairs"]["duplicates"] is None
        assert sections["pairs"]["final_pairs"] == sections["pairs"]["mapped_pairs"]
        content = yaml.safe_load((run.out_dir / "S2.report_mqc.yaml").read_text())
        assert "duplicates_pct" not in content["data"]["S2"]
        assert "trans_ratio" in content["data"]["S2"]

    def test_runs_from_pairs(self, matrices):
        found = {}
        for fmt, matrix in matrices.items():
            run = matrix["run"]
            sections, _ = hrep.read_report(run.out_dir / "hicstuff.report.txt")
            found[fmt] = sections["matrix"]
            # A log of a run from pairs holds no alignment
            assert sections["pairs"]["reads"] is None
            assert sections["pairs"]["mapped_pairs"] is not None
        assert found["graal"]["format"] == "graal"
        assert found["bg2"]["format"] == "bg2"
        assert found["cool"]["format"] == "cool"
        for fmt in ("graal", "cool"):
            assert found[fmt]["bins"] == found["cool"]["bins"]
        for fmt in ("graal", "bg2"):
            assert found[fmt]["pixels"] == found["cool"]["pixels"]
            assert found[fmt]["contacts"] == found["cool"]["contacts"]

    @pytest.mark.parametrize(
        ("name", "extra", "fmt"),
        [
            ("report_mcool", {"binning": 2000}, "mcool"),
            ("report_metacool", {"mat_fmt": "metacool", "binning": 2000}, "metacool"),
            ("report_none", {"mat_fmt": "none"}, "none"),
        ],
    )
    def test_matrix_formats(
        self, run_pipeline, final_pairs, synthetic_lib, tmp_path, name, extra, fmt
    ):
        source = tmp_path / "input.pairs"
        source.write_text(final_pairs.read_text())
        run = run_pipeline(
            name,
            genome=str(synthetic_lib.genome),
            input1=str(source),
            start_stage="pairs_idx",
            enzyme=syn.LIBRARY_ENZYME,
            **extra,
        )
        sections, _ = hrep.read_report(run.out_dir / "hicstuff.report.txt")
        matrix = sections["matrix"]
        assert matrix["format"] == fmt
        if fmt == "none":
            assert matrix["bins"] is None
            assert sections["contacts"]["pairs"] is not None
        else:
            assert matrix["bin_size_bp"] == "2000"
            assert int(matrix["contacts"]) == int(sections["contacts"]["pairs"])
        if fmt == "mcool":
            assert matrix["resolutions"].startswith("2000,")

    def test_an_existing_report_is_refused_when_the_run_starts(self, tmp_path):
        data = Path(__file__).resolve().parents[1] / "test_data"
        out = tmp_path / "out"
        out.mkdir()
        (out / "sample.report.txt").write_text("")
        with pytest.raises(OSError, match=r"sample\.report\.txt already exists"):
            hpi.full_pipeline(
                str(data / "genome" / "seq.fa"),
                str(data / "sample.reads_for.fastq.gz"),
                str(data / "sample.reads_rev.fastq.gz"),
                aligner="bwa",
                enzyme="DpnII",
                out_dir=str(out),
                prefix="sample",
            )
        # Refused before the run started its log
        assert not list(out.glob("*.log"))

    def test_a_report_that_fails_leaves_the_run(
        self, run_pipeline, final_pairs, synthetic_lib, tmp_path, monkeypatch
    ):
        def fail(*args, **kwargs):
            raise RuntimeError("no page today")

        monkeypatch.setattr(hrep, "write_report", fail)
        source = tmp_path / "input.pairs"
        source.write_text(final_pairs.read_text())
        run = run_pipeline(
            "report_fails",
            genome=str(synthetic_lib.genome),
            input1=str(source),
            start_stage="pairs_idx",
            enzyme=syn.LIBRARY_ENZYME,
            mat_fmt="graal",
        )
        assert "The report of the run failed: no page today" in run.log_text
        assert "generated after" in run.log_text.splitlines()[-1]
        assert not list(run.out_dir.glob("*.report.*"))

    def test_no_report(self, run_pipeline, final_pairs, synthetic_lib, tmp_path):
        source = tmp_path / "input.pairs"
        source.write_text(final_pairs.read_text())
        run = run_pipeline(
            "report_off",
            genome=str(synthetic_lib.genome),
            input1=str(source),
            start_stage="pairs_idx",
            enzyme=syn.LIBRARY_ENZYME,
            mat_fmt="graal",
            report=False,
        )
        assert not list(run.out_dir.glob("*.report.*"))


class TestTheLog:
    def test_log_numbers_of_a_run_from_pairs(self, tmp_path):
        log = tmp_path / "x.hicstuff_20260101000000.log"
        log.write_text(
            "## hicstuff: v4.1.0 log file\n---\n"
            "2026-01-01,00:00:00 :: INFO :: 100 pairs successfully mapped\n"
        )
        numbers = hcs.log_numbers(str(log))
        assert numbers["mapped_pairs"] == 100
        assert numbers["reads"] is None
        assert numbers["read_pairs"] is None
        with pytest.raises(IndexError, match="No read mapping statistics"):
            hcs.get_pipeline_stats(str(log))

    def test_get_pipeline_stats_without_mapped_pairs(self, tmp_path):
        log = tmp_path / "x.hicstuff_20260101000000.log"
        log.write_text(
            "2026-01-01,00:00:00 :: INFO :: 90.00% reads (single ends) mapped with "
            "Q >= 30 (90/100)\n"
        )
        with pytest.raises(IndexError, match="No mapped pairs"):
            hcs.get_pipeline_stats(str(log))

    def test_the_header(self):
        header = hrep.log_header(next(RUN.glob("*.log")).read_text().splitlines())
        assert header["enzyme"] == "DpnII"
        assert header["hicstuff"].startswith("v")
        assert header["aligner"].startswith("bwa mem in-process")
