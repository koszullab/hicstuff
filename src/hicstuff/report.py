"""The report of a pipeline run: its numbers, its MultiQC row and its page.

The report of one run of ``hicstuff pipeline``, for one sample (CONVENTIONS.md
§ 12), named after the sample, the run's prefix:

- ``<sample>.report.txt``: every number of the report, for scripts, which
  :func:`read_report` reads back;
- ``<sample>.report_mqc.yaml``: the run's row of MultiQC's General Statistics
  table;
- ``<sample>.report.html``: a page to read the run with.

:func:`collect` gathers it from what the run left in its output directory, and
never runs the analysis again: the numbers of its log, those that
``hicstuff stats`` reads; its final pairs, on one contig or on two; its matrix;
its restriction fragments; and its distance law. chromokit's report kit
(``hicstuff._report``) writes it. ``hicstuff pipeline`` writes it at its end,
and ``hicstuff report`` writes it again from the run's directory.

A run given no enzyme infers them from its first reads (``hicstuff.enzyme``),
and writes no file of its own for it: its report holds the inference, in the
section ``enzyme`` and the tables ``enzyme_*``, those of ``hicstuff enzyme``.
``hicstuff report`` takes them again from the run's report, which they are in
alone.

The report's format is :data:`FORMAT_VERSION`: a key, a column, a unit or a
MultiQC column that changes or goes raises it; one that comes does not.
``docs/formats.md`` documents every key.
"""

import csv
import gzip
import math
import os
import re
from dataclasses import dataclass, field
from os.path import basename, isfile, join

import numpy as np
import pandas as pd

import hicstuff.distance_law as hcdl
import hicstuff.enzyme as hce
import hicstuff.stats as hcs
from hicstuff import __version__
from hicstuff.log import logger

#: The version of the format of report.txt and report_mqc.yaml.
FORMAT_VERSION = 1

#: Where the report's keys are documented.
DOCS = "https://koszullab.github.io/hicstuff/formats/#the-report-of-a-run"

#: The page's template, which extends the kit's base.
TEMPLATE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "templates", "report.html.j2")

#: The sample's name of a run without a prefix, as its log is then named
#: hicstuff_<date>.log (CONVENTIONS.md § 11).
UNNAMED = "hicstuff"

#: hicstuff's columns in MultiQC's General Statistics table, which are also the
#: cards of the page's overview: (key, section, pconfig).
MQC_COLUMNS = (
    (
        "read_pairs",
        "pairs",
        {
            "title": "Read pairs",
            "description": "Read pairs sequenced, as counted before the alignment",
            "format": "{:,.0f}",
            "min": 0,
        },
    ),
    (
        "mapped_reads_pct",
        "pairs",
        {
            "title": "Mapped",
            "description": "Share of the reads mapped with the run's minimum quality",
            "suffix": "%",
            "min": 0,
            "max": 100,
            "format": "{:,.2f}",
        },
    ),
    (
        "duplicates_pct",
        "pairs",
        {
            "title": "Duplicates",
            "description": "Share of the mapped pairs that are PCR duplicates (runs with -D)",
            "suffix": "%",
            "min": 0,
            "max": 100,
            "format": "{:,.2f}",
        },
    ),
    (
        "trans_ratio",
        "contacts",
        {
            "title": "Trans",
            "description": "Share of the final pairs that join two contigs",
            "min": 0,
            "max": 1,
            "format": "{:,.4f}",
        },
    ),
)

#: The columns of the distance law's table.
DISTANCE_LAW_COLUMNS = ("distance_bp", "probability")

#: A pipeline's log: <prefix>.hicstuff_<YYYYMMDDHHMMSS>.log, or without a
#: prefix hicstuff_<YYYYMMDDHHMMSS>.log.
_LOG_NAME = re.compile(r"^(?:(?P<prefix>.+)\.)?hicstuff_(?P<date>\d{14})\.log$")

#: The last line of a pipeline's log: what it made, and how long it took.
_DURATION = re.compile(r"generated after (\d+)h (\d+)m (\d+)s")

#: The pairs file a cool or metacool matrix is built from, as the log names it.
_MATRIX_PAIRS = re.compile(r"Generating matrix from pairs file (.+?) \(\d+ pairs in the file\)")

#: What a run given no enzyme, whose log's header has an empty one, cut the
#: genome with, as the lines after the header say it: the enzymes inferred
#: from its reads (hicstuff.enzyme.summary), or chunks of a size in bp.
_RUN_ENZYME = (
    re.compile(r"Enzymes inferred from the first [\d,]+ (?:read pairs|reads): (\S+)\.$"),
    re.compile(r"[Tt]he genome is cut into chunks of (\d+) bp"),
)

#: The final pairs a run may leave, after the removal of PCR duplicates, after
#: filtering, or else as aligned.
_PAIRS_FILES = ("valid_idx_pcrfree.pairs.gz", "valid_idx_filtered.pairs.gz", "valid_idx.pairs.gz")

#: The matrix a run may leave, by preference: a zoomified cool matrix keeps the
#: cool matrix it was made from with --no-cleanup only.
_MATRIX_FORMATS = (
    ("mcool", "mcool"),
    ("cool", "cool"),
    ("metacool", "metacool"),
    ("bg2", "bg2"),
    ("graal", None),
)

#: The plots of a run with --plot, in its plots folder.
_PLOTS = ("frags_hist.pdf", "event_distance.pdf", "event_distribution.pdf", "distance_law.pdf")

#: The pairs of a run that its page breaks down, as the page names them: from
#: the mapped pairs to the final ones.
_PAIRS_LABELS = {
    "final_pairs": "Final pairs",
    "duplicates": "PCR duplicates",
    "loops": "Loops",
    "uncuts": "Uncuts",
    "abnormal": "Abnormal (-- and ++)",
    "short_contig_pairs": "On a short contig",
}

#: What every plot's layout starts from: its margins, its height, and the
#: closest point under the pointer (metaTOR's and metacooler's).
_LAYOUT = {"margin": {"l": 60, "r": 20, "t": 30, "b": 50}, "hovermode": "closest"}
#: A logarithmic axis, ticked at each power of ten.
_LOG = {"type": "log", "dtick": 1, "exponentformat": "power"}
#: The curves of a distance law that the page draws one by one, besides their
#: average; above, it draws the average alone.
_MAX_CURVES = 24


@dataclass(frozen=True)
class Run:
    """What a pipeline run left in its output directory.

    Attributes
    ----------
    outdir : str
        The run's output directory.
    log : str
        Its log.
    prefix : str or None
        Its prefix, from its log's name; None for a run without one.
    pairs, matrix, fragments, contigs, distance_law : str or None
        Its final pairs, its matrix, its fragments and contigs, and its
        distance law; None for those it did not leave.
    plots : tuple of str
        The plots of a run with --plot.
    """

    outdir: str
    log: str
    prefix: str | None
    pairs: str | None = None
    matrix: str | None = None
    fragments: str | None = None
    contigs: str | None = None
    distance_law: str | None = None
    plots: tuple = field(default_factory=tuple)

    @property
    def sample(self):
        """The sample's name: the run's prefix, or hicstuff without one."""
        return self.prefix or UNNAMED


@dataclass
class Collected:
    """The report of a run, and what its page takes besides.

    Attributes
    ----------
    report : hicstuff._report.Report
        The report: its sections and tables.
    figures : dict
        The page's plots, by the id of their place in it.
    inputs : dict
        What the page's header names: the run's directory and its genome.
    links : dict
        The run's outputs that the page links to (links["files"]).
    """

    report: object
    figures: dict
    inputs: dict
    links: dict


def tool():
    """hicstuff, as its reports name it: its version, the report's format, its
    MultiQC columns and its page's template."""
    from hicstuff._report import Tool

    return Tool(
        name="hicstuff",
        version=__version__,
        format_version=FORMAT_VERSION,
        columns=MQC_COLUMNS,
        description="hicstuff runs: the read pairs, the share of the reads mapped, the PCR duplicates and the trans ratio",
        docs=DOCS,
        template=TEMPLATE,
    )


def read_report(path):
    """Read a report.txt back: its sections, by name, each its keys and their
    values as text, and its tables, as pandas.DataFrame of text; None where a
    value is NA."""
    from hicstuff._report import read_txt

    return read_txt(path)


def report_paths(outdir, sample):
    """The files of the report of sample in outdir: its report.txt, its page
    and its report_mqc.yaml, in that order."""
    from hicstuff._report import report_files

    return [join(outdir, name) for name in report_files(sample)]


# ---------------------------------------------------------------------------
# The run
# ---------------------------------------------------------------------------


def find_run(outdir, log=None):
    """The run that left its outputs in outdir: the run of log, or else the
    newest whose log is in outdir, by the date in the log's name.

    Parameters
    ----------
    outdir : str
        The run's output directory.
    log : str
        The run's log, <prefix>.hicstuff_<date>.log, or hicstuff_<date>.log for
        a run without a prefix. By default, the newest such log in outdir.

    Returns
    -------
    Run
        The run's log, its prefix and its outputs.

    Raises
    ------
    FileNotFoundError
        If outdir holds no pipeline log, or log does not exist.
    """
    if log is None:
        logs = []
        for name in os.listdir(outdir):
            match = _LOG_NAME.match(name)
            if match is not None and isfile(join(outdir, name)):
                logs.append((match["date"], name))
        if not logs:
            raise FileNotFoundError(
                f"No hicstuff pipeline log in {outdir}: <prefix>.hicstuff_<date>.log, "
                "or hicstuff_<date>.log for a run without a prefix."
            )
        log = join(outdir, max(logs)[1])
    elif not isfile(log):
        raise FileNotFoundError(f"No such log: {log}")
    match = _LOG_NAME.match(basename(log))
    prefix = match["prefix"] if match is not None else None

    def named(name):
        """The run's file of that name in outdir, prefixed as the pipeline
        prefixes its outputs, or None if it is not there."""
        path = join(outdir, f"{prefix}.{name}" if prefix else name)
        return path if isfile(path) else None

    if prefix:
        fragments, contigs = named("frags.tsv"), named("chr.tsv")
        matrices = [named(ext or "mat.tsv") for _, ext in _MATRIX_FORMATS]
        plots = [join("plots", f"{prefix}_{plot}") for plot in _PLOTS]
    else:
        fragments, contigs = named("fragments_list.txt"), named("info_contigs.txt")
        matrices = [
            named(f"abs_fragments_contacts_weighted.{ext or 'txt'}") for _, ext in _MATRIX_FORMATS
        ]
        plots = [join("plots", plot) for plot in _PLOTS]
    return Run(
        outdir=outdir,
        log=log,
        prefix=prefix,
        pairs=_final_pairs(outdir, log, named),
        matrix=next((path for path in matrices if path is not None), None),
        fragments=fragments,
        contigs=contigs,
        distance_law=named("distance_law.txt"),
        plots=tuple(plot for plot in plots if isfile(join(outdir, plot))),
    )


def _final_pairs(outdir, log, named):
    """The final pairs of the run, gzipped in outdir: the file the log says
    the matrix was built from, or else the newest of the files the pipeline
    may leave (the input itself, for a run from indexed pairs that removes
    none); None if there is none."""
    lines = _lines(log)
    for line in lines:
        match = _MATRIX_PAIRS.search(line)
        if match is not None:
            path = join(outdir, basename(match[1]) + ".gz")
            if isfile(path):
                return path
    candidates = [named(name) for name in _PAIRS_FILES]
    input1 = log_header(lines).get("input1")
    if input1:
        candidates.append(join(outdir, basename(input1) + ".gz"))
    found = [path for path in candidates if path is not None and isfile(path)]
    if not found:
        return None
    return max(found, key=os.path.getmtime)


def _lines(log):
    with open(log, encoding="utf-8", errors="replace") as handle:
        return [line.rstrip("\n") for line in handle]


def log_header(lines):
    """The header of a pipeline's log, its ``## key: value`` lines before
    ``---``, as a dict; hicstuff's version under hicstuff."""
    header = {}
    for line in lines:
        if line.startswith("---"):
            break
        if line.startswith("## ") and ":" in line:
            key, _, value = line[3:].partition(":")
            header[key.strip()] = value.strip()
    return header


# ---------------------------------------------------------------------------
# The numbers
# ---------------------------------------------------------------------------


def _pct(part, whole):
    """part as a percentage of whole, None where either is missing or whole is
    zero."""
    if part is None or not whole:
        return None
    return 100 * part / whole


def _ratio(part, whole):
    if part is None or not whole:
        return None
    return part / whole


def _run_enzyme(lines, header):
    """What the run cut the genome with: the enzyme of its log's header, or,
    for a run given none, what the lines after the header say (_RUN_ENZYME);
    None for a log that says neither."""
    enzyme = header.get("enzyme")
    if enzyme != "":
        return enzyme
    for line in lines:
        for pattern in _RUN_ENZYME:
            match = pattern.search(line)
            if match is not None:
                return match[1]
    return None


def _run_section(lines, duration_s=None):
    """The run's parameters, as its log's header gives them, its enzyme as
    the run cut the genome with (_run_enzyme), and how long it took, from its
    last line (or duration_s, from the pipeline itself)."""
    header = log_header(lines)
    version = re.match(r"v?(\S+)", header.get("hicstuff", ""))
    started = header.get("date")
    if duration_s is None:
        for line in reversed(lines):
            match = _DURATION.search(line)
            if match is not None:
                hours, minutes, seconds = (int(value) for value in match.groups())
                duration_s = 3600 * hours + 60 * minutes + seconds
                break
    return {
        "version": version[1] if version else None,
        "started": started.replace(" ", "T") if started else None,
        "enzyme": _run_enzyme(lines, header),
        "input1": header.get("input1"),
        "input2": header.get("input2"),
        "genome": header.get("ref"),
        "aligner": header.get("aligner"),
        "duration_s": duration_s,
    }


def pairs_section(log):
    """The reads and the pairs of a run, from its log: the numbers that
    hicstuff stats reads (hicstuff.stats.log_numbers), each None for a step
    the run did not take (filtering without -f, the PCR duplicates without
    -D), and their shares."""
    numbers = hcs.log_numbers(log)
    reads, mapped_reads = numbers["reads"], numbers["mapped_reads"]
    read_pairs = numbers["read_pairs"]
    if read_pairs is None and reads is not None:
        # As hicstuff stats counts them without a count of the input reads
        read_pairs = reads // 2
    mapped_pairs = numbers["mapped_pairs"]
    short = numbers["small_contig_pairs"] or 0
    filtered, duplicates = numbers["filtered_pairs"], numbers["pcr_duplicates"]
    final = None
    if mapped_pairs is not None:
        final = mapped_pairs - short - (filtered or 0) - (duplicates or 0)
    return {
        "read_pairs": read_pairs,
        "reads": reads,
        "mapped_reads": mapped_reads,
        "mapped_reads_pct": _pct(mapped_reads, reads),
        "mapped_pairs": mapped_pairs,
        "mapped_pairs_pct": _pct(mapped_pairs, read_pairs),
        "short_contig_pairs": short if mapped_pairs is not None else None,
        "filtered_pairs": filtered,
        "loops": numbers["loops"],
        "uncuts": numbers["uncuts"],
        "abnormal": numbers["weirds"],
        "filtered_pairs_pct": _pct(filtered, mapped_pairs),
        "duplicates": duplicates,
        "duplicates_pct": _pct(duplicates, mapped_pairs),
        "final_pairs": final,
        "final_pairs_pct": _pct(final, mapped_pairs),
    }


def cis_trans(pairs_file, chunksize=1_000_000):
    """The pairs of a pairs file whose mates are on one contig (cis), and on
    two (trans), read chunk by chunk."""
    opener = gzip.open if pairs_file.endswith(".gz") else open
    header = 0
    with opener(pairs_file, "rt") as handle:
        for line in handle:
            if not line.startswith("#"):
                break
            header += 1
    cis = trans = 0
    try:
        chunks = pd.read_csv(
            pairs_file,
            sep="\t",
            header=None,
            skiprows=header,
            usecols=[1, 3],
            dtype=str,
            quoting=csv.QUOTE_NONE,
            chunksize=chunksize,
        )
        for chunk in chunks:
            same = int((chunk[1] == chunk[3]).sum())
            cis += same
            trans += len(chunk) - same
    except pd.errors.EmptyDataError:
        pass
    return cis, trans


def contacts_section(pairs_file):
    """The final pairs, on one contig (cis) and on two (trans)."""
    if pairs_file is None:
        return {"pairs": None, "cis": None, "trans": None, "trans_ratio": None}
    cis, trans = cis_trans(pairs_file)
    return {
        "pairs": cis + trans,
        "cis": cis,
        "trans": trans,
        "trans_ratio": _ratio(trans, cis + trans),
    }


def _matrix_format(path):
    name = basename(path)
    for fmt, ext in _MATRIX_FORMATS:
        if ext is not None and name.endswith("." + ext):
            return fmt
    return "graal"


def _cooler_numbers(clr):
    """The bins, bin size, pixels and contacts of a cooler, and whether it is
    balanced; its contacts from its sum attribute, else from its pixels."""
    info = clr.info
    total = info.get("sum")
    if total is None:
        total = sum(
            int(chunk["count"].sum())
            for chunk in (
                clr.pixels()[start : start + 1_000_000]
                for start in range(0, int(info["nnz"]), 1_000_000)
            )
        )
    return {
        "bins": int(info["nbins"]),
        "bin_size_bp": info.get("bin-size"),
        "pixels": int(info["nnz"]),
        "contacts": _number(total),
        "balanced": "weight" in clr.bins().columns,
    }


def _number(value):
    """value as an int when it is a whole number, a float otherwise."""
    value = float(value)
    return int(value) if value.is_integer() else value


def matrix_section(matrix):
    """The run's matrix: its format, its bins and their size, its pixels (the
    nonzero entries) and contacts, its resolutions (mcool), and whether it is
    balanced. A run with --matrix none has none."""
    section = {
        "format": "none",
        "bins": None,
        "bin_size_bp": None,
        "pixels": None,
        "contacts": None,
        "resolutions": None,
        "balanced": None,
    }
    if matrix is None:
        return section
    fmt = _matrix_format(matrix)
    section["format"] = fmt
    if fmt in ("cool", "mcool"):
        import cooler

        uri = matrix
        if fmt == "mcool":
            resolutions = sorted(
                int(group.rsplit("/", 1)[1]) for group in cooler.fileops.list_coolers(matrix)
            )
            section["resolutions"] = ",".join(str(res) for res in resolutions)
            uri = f"{matrix}::/resolutions/{resolutions[0]}"
        section.update(_cooler_numbers(cooler.Cooler(uri)))
    elif fmt == "metacool":
        # The metacool format is metacooler's: read through metacooler
        # (CONVENTIONS.md § 22).
        import metacooler

        mc = metacooler.MetaCooler(matrix)
        info = mc.info
        total = info.get("sum")
        if total is None:
            total = int(mc.pixels()[:]["count"].sum())
        section.update(
            bins=int(info["nbins"]),
            bin_size_bp=info.get("bin-size"),
            pixels=int(info["nnz"]),
            contacts=_number(total),
            balanced=False,
        )
    elif fmt == "bg2":
        pixels, total = _text_matrix(matrix, column=6)
        section.update(pixels=pixels, contacts=total, balanced=False)
    else:
        with open(matrix) as handle:
            first = handle.readline().split()
        pixels, total = _text_matrix(matrix, column=2, skiprows=1)
        section.update(
            bins=int(first[0]) if first else None,
            pixels=pixels,
            contacts=total,
            balanced=False,
        )
    return section


def _text_matrix(path, column, skiprows=0, chunksize=1_000_000):
    """The pixels of a text matrix, and the sum of their counts (column)."""
    pixels, total = 0, 0
    try:
        for chunk in pd.read_csv(
            path,
            sep="\t",
            header=None,
            skiprows=skiprows,
            usecols=[column],
            chunksize=chunksize,
        ):
            pixels += len(chunk)
            total += chunk[column].sum()
    except pd.errors.EmptyDataError:
        pass
    return pixels, _number(total)


def fragments_section(fragments, contigs, enzyme=None):
    """The restriction fragments of the run, or its chunks of a fixed size,
    and the contigs they are on; and the fragments' lengths, for the page."""
    section = {
        "enzyme": enzyme,
        "fragments": None,
        "median_fragment_bp": None,
        "mean_fragment_bp": None,
        "longest_fragment_bp": None,
        "contigs": None,
        "genome_bp": None,
    }
    lengths = np.array([], dtype=np.int64)
    if fragments is not None:
        lengths = pd.read_csv(fragments, sep="\t", usecols=["size"])["size"].to_numpy()
        if len(lengths):
            section.update(
                fragments=len(lengths),
                median_fragment_bp=_number(np.median(lengths)),
                mean_fragment_bp=round(float(np.mean(lengths)), 1),
                longest_fragment_bp=int(lengths.max()),
            )
        else:
            section["fragments"] = 0
    if contigs is not None:
        table = pd.read_csv(contigs, sep="\t", usecols=["length"])
        section.update(contigs=len(table), genome_bp=int(table["length"].sum()))
    return section, lengths


def distance_law_table(distance_law):
    """The run's distance law, averaged over its chromosomes or arms
    (hicstuff.distance_law.average_distance_law): the table of report.txt,
    and the curves themselves, for the page."""
    columns = list(DISTANCE_LAW_COLUMNS)
    if distance_law is None:
        return pd.DataFrame(columns=columns), []
    xs, ps, names = hcdl.import_distance_law(distance_law)
    curves = [
        (str(name[0]), x.tolist(), p.tolist())
        for x, p, name in zip(xs, ps, names, strict=True)
        if len(x)
    ]
    if not curves:
        return pd.DataFrame(columns=columns), []
    sup = max(max(x) for x in xs if len(x))
    # average_distance_law changes its arguments: give it copies
    avg_x, avg_p = hcdl.average_distance_law(
        [x.copy() for x in xs if len(x)], [p.copy() for p in ps if len(p)], sup
    )
    # Six significant digits: the average of float32 probabilities
    table = pd.DataFrame(
        {
            "distance_bp": np.asarray(avg_x, dtype=np.int64),
            "probability": [float(f"{value:.6g}") for value in avg_p],
        }
    )
    return table, curves


def _inferred(run, started, sample, report_dir):
    """The enzymes the run inferred, as its report holds them: the report of
    sample in report_dir, which is written again, or else the run's own, if
    either is that run's (the run section's started); None for a run whose
    report holds none."""
    from hicstuff._report import read_txt

    paths = [report_paths(report_dir, sample)[0], report_paths(run.outdir, run.sample)[0]]
    for path in dict.fromkeys(paths):
        if started is None or not isfile(path):
            continue
        try:
            sections, tables = read_txt(path)
        except (OSError, ValueError):
            continue
        if sections.get("run", {}).get("started") == started:
            return hce.read_inference(sections, tables)
    return None


def collect(run, *, sample=None, duration_s=None, report_dir=None, enzyme=None):
    """Gather the report of a run, from what it left in its directory.

    Parameters
    ----------
    run : Run or str
        The run (see find_run), or its output directory, whose newest run is
        reported.
    sample : str
        The sample's name, which names the report's files and its MultiQC row;
        by default the run's prefix, or hicstuff for a run without one.
    duration_s : int
        How long the run took, in seconds, for the pipeline's own report,
        written before its log's last line; by default, from that line.
    report_dir : str
        Where the page will be, which its links to the run's outputs start
        from; by default, the run's directory.
    enzyme : hicstuff.enzyme.Inference
        The enzymes the run inferred, given none, for the pipeline's own
        report; by default, those of the run's report, if it holds them.

    Returns
    -------
    Collected
        The report (see the module's docstring), the page's plots, the inputs
        its header names and the outputs it links to.
    """
    from hicstuff._report import Report, report_files, report_section

    if not isinstance(run, Run):
        run = find_run(run)
    sample = sample or run.sample
    report_dir = run.outdir if report_dir is None else report_dir
    lines = _lines(run.log)
    run_section = _run_section(lines, duration_s=duration_s)
    cmd = log_header(lines).get("cmd")

    def name(path):
        return None if path is None else basename(path)

    fragments, lengths = fragments_section(run.fragments, run.contigs, run_section["enzyme"])
    ps_table, curves = distance_law_table(run.distance_law)
    if enzyme is None:
        enzyme = _inferred(run, run_section["started"], sample, report_dir)
    sections = {
        "report": report_section(tool(), sample, {"outdir": run.outdir}),
        "run": run_section,
        "commands": {"pipeline": cmd},
        **({"enzyme": enzyme.section} if enzyme is not None else {}),
        "pairs": pairs_section(run.log),
        "contacts": contacts_section(run.pairs),
        "matrix": matrix_section(run.matrix),
        "fragments": fragments,
        "distance_law": {"curves": len(curves)},
        "files": {
            "log": name(run.log),
            "pairs": name(run.pairs),
            "matrix": name(run.matrix),
            "fragments": name(run.fragments),
            "contigs": name(run.contigs),
            "distance_law": name(run.distance_law),
        },
    }
    tables = {"distance_law": ps_table}
    if enzyme is not None:
        tables.update(enzyme.tables)
    report = Report(sections=sections, tables=tables)
    txt, _, mqc = report_files(sample)
    outputs = [
        path
        for path in (run.log, run.pairs, run.matrix, run.fragments, run.contigs, run.distance_law)
        if path is not None
    ] + [join(run.outdir, plot) for plot in run.plots]
    links = {
        "files": [os.path.relpath(path, report_dir) for path in outputs]
        + [name for name in (txt, mqc) if os.path.exists(join(report_dir, name))]
    }
    inputs = {"Run": run.outdir}
    if run_section["genome"]:
        inputs["Genome"] = run_section["genome"]
    plots = figures(report, lengths, curves)
    if enzyme is not None:
        plots.update(hce.figures(enzyme.section, enzyme.tables))
    return Collected(
        report=report,
        figures=plots,
        inputs=inputs,
        links=links,
    )


# ---------------------------------------------------------------------------
# The page's plots
# ---------------------------------------------------------------------------


def _layout(height, **axes):
    """A plot's layout: _LAYOUT, height, and its axes."""
    return {**_LAYOUT, "height": height, **axes}


def _length_steps(lengths):
    """The fragments' lengths as a histogram over 30 bins, evenly spaced on a
    logarithmic scale from the shortest to the longest: the bins' edges, and
    the number of fragments from each edge on (the last repeated, for a step
    line that ends on the last edge)."""
    lengths = lengths[lengths > 0]
    if not len(lengths):
        return [], []
    low, high = max(float(lengths.min()), 1.0), float(lengths.max())
    if high <= low:
        low, high = low * 0.9, low * 1.1
    edges = np.logspace(math.log10(low), math.log10(high), 31)
    counts, _ = np.histogram(lengths, bins=edges)
    return edges.tolist(), [*counts.tolist(), int(counts[-1])]


def figures(report, lengths, curves):
    """The plots of the page, as Plotly figures (data and layout), by the id of
    their place: where the mapped pairs went (plot-pairs), the fragments'
    lengths (plot-fragments) and the distance law (plot-ps), each left out
    when the run gives nothing to draw. A colour left out follows the page's
    palette."""
    pairs = report.sections["pairs"]
    plots = {}
    mapped = pairs["mapped_pairs"]
    shown = {key: pairs[key] for key in _PAIRS_LABELS if pairs[key] is not None}
    if mapped:
        shares = [100 * value / mapped for value in shown.values()]
        plots["plot-pairs"] = {
            "data": [
                {
                    "type": "bar",
                    "orientation": "h",
                    "x": shares,
                    "y": [_PAIRS_LABELS[key] for key in shown],
                    "customdata": list(shown.values()),
                    "text": [f"{share:.1f}%" for share in shares],
                    # Beside the bars, on the plot's background, in the page's
                    # palette: legible in both themes
                    "textposition": "outside",
                    "cliponaxis": False,
                    "hovertemplate": "%{y}: %{customdata:,} pairs, %{x:.2f}% of the mapped pairs<extra></extra>",
                }
            ],
            "layout": _layout(
                300,
                margin={"l": 160, "r": 20, "t": 30, "b": 50},
                xaxis={"title": {"text": "Share of the mapped pairs (%)"}, "range": [0, 100]},
                yaxis={"autorange": "reversed"},
            ),
        }
    edges, steps = _length_steps(lengths)
    if edges:
        plots["plot-fragments"] = {
            "data": [
                {
                    "type": "scatter",
                    "mode": "lines",
                    "line": {"shape": "hv"},
                    "fill": "tozeroy",
                    "x": edges,
                    "y": steps,
                    "hovertemplate": "%{y:,} fragments from %{x:,.0f} bp<extra></extra>",
                }
            ],
            "layout": _layout(
                300,
                xaxis={"title": {"text": "Length (bp)"}, **_LOG},
                yaxis={"title": {"text": "Fragments"}, "rangemode": "tozero"},
            ),
        }
    ps = report.tables["distance_law"]
    if len(ps):
        data = []
        if len(curves) <= _MAX_CURVES:
            for label, x, p in curves:
                data.append(
                    {
                        "type": "scatter",
                        "mode": "lines",
                        "name": label,
                        "x": [d for d, value in zip(x, p, strict=True) if value > 0],
                        "y": [value for value in p if value > 0],
                        "opacity": 0.45,
                        "line": {"width": 1},
                        "hovertemplate": f"{label}: %{{x:,.0f}} bp, %{{y:.3g}}<extra></extra>",
                    }
                )
        kept = ps[ps["probability"] > 0]
        data.append(
            {
                "type": "scatter",
                "mode": "lines+markers",
                "name": "Average",
                "x": kept["distance_bp"].tolist(),
                "y": kept["probability"].tolist(),
                "line": {"width": 2.5},
                "hovertemplate": "Average: %{x:,.0f} bp, %{y:.3g}<extra></extra>",
            }
        )
        plots["plot-ps"] = {
            "data": data,
            "layout": _layout(
                380,
                showlegend=len(data) > 1,
                xaxis={"title": {"text": "Distance (bp)"}, **_LOG},
                yaxis={"title": {"text": "Contact probability"}, **_LOG},
            ),
        }
    return plots


# ---------------------------------------------------------------------------
# Writing it
# ---------------------------------------------------------------------------


def write_report(
    outdir, *, log=None, sample=None, report_dir=None, force=False, duration_s=None, enzyme=None
):
    """Write the report of a pipeline run, from its output directory.

    Parameters
    ----------
    outdir : str
        The run's output directory. It is only read.
    log : str
        The run's log; by default, the newest pipeline log in outdir.
    sample : str
        The sample's name, which names the report's files and its MultiQC row;
        by default the run's prefix, or hicstuff for a run without one.
    report_dir : str
        The report's directory, made if missing; by default, outdir.
    force : bool
        Replace the report of the same sample in report_dir; without it, an
        existing one is refused before anything is read.
    duration_s : int
        How long the run took, in seconds (see collect).
    enzyme : hicstuff.enzyme.Inference
        The enzymes the run inferred (see collect).

    Returns
    -------
    list of str
        The report's files: its report.txt, its page and its report_mqc.yaml.

    Raises
    ------
    FileNotFoundError
        If outdir holds no pipeline log (see find_run).
    FileExistsError
        If a file of the report exists and force is not set.
    """
    from hicstuff._report import write_report as write_files

    run = find_run(outdir, log)
    sample = sample or run.sample
    report_dir = outdir if report_dir is None else report_dir
    paths = report_paths(report_dir, sample)
    existing = [path for path in paths if os.path.lexists(path)]
    if existing and not force:
        raise FileExistsError(
            f"The report exists already: {', '.join(existing)}. Use --force to overwrite it."
        )
    os.makedirs(report_dir, exist_ok=True)
    collected = collect(
        run, sample=sample, duration_s=duration_s, report_dir=report_dir, enzyme=enzyme
    )
    written = write_files(
        collected.report,
        report_dir,
        tool(),
        figures=collected.figures,
        links=collected.links,
        inputs=collected.inputs,
    )
    logger.info("The report of the run: %s", ", ".join(written))
    return written
