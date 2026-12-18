"""hicstuff command-line interface."""

import copy
import glob
import os
import re
import shlex
import shutil
import subprocess as sp
import tempfile
from os.path import dirname, join

import numpy as np
import pandas as pd
import pysam as ps
import rich_click as click
from Bio import SeqIO
from click.core import ParameterSource
from matplotlib import pyplot as plt

import hicstuff.bwamem as hbm
import hicstuff.cutsite as hcc
import hicstuff.digest as hcd
import hicstuff.distance_law as hcdl
import hicstuff.enzyme as hce
import hicstuff.filter as hcf
import hicstuff.hicstuff as hcs
import hicstuff.io as hio
import hicstuff.iteralign as hci
import hicstuff.mnase as hmn
import hicstuff.nucleosomes as hnu
import hicstuff.pipeline as hpi
import hicstuff.report as hrep
import hicstuff.stats as hcstats
import hicstuff.view as hcv
from hicstuff import __version__
from hicstuff.log import logger

# ---------------------------------------------------------------------------
# rich-click configuration
# ---------------------------------------------------------------------------
click.rich_click.USE_RICH_MARKUP = True
click.rich_click.SHOW_ARGUMENTS = True
click.rich_click.MAX_WIDTH = 100
click.rich_click.ERRORS_SUGGESTION = (
    "Run [bold cyan]hicstuff --help[/bold cyan] for usage information."
)
click.rich_click.COMMAND_GROUPS = {
    "hicstuff": [
        {
            "name": "Alignment",
            "commands": ["iteralign", "cutsite"],
        },
        {
            "name": "Processing",
            "commands": ["enzyme", "digest", "filter", "pipeline"],
        },
        {
            "name": "Matrix operations",
            "commands": ["rebin", "subsample", "convert"],
        },
        {
            "name": "Analysis & Visualization",
            "commands": [
                "view",
                "scalogram",
                "distancelaw",
                "missview",
                "nucleosomes",
                "stats",
                "report",
            ],
        },
    ]
}
# OPTION_GROUPS rather than the option_panel decorator, which needs rich-click 1.9.
click.rich_click.OPTION_GROUPS = {
    "hicstuff pipeline": [
        # Listed first, or rich-click renders it after the option panels.
        {"name": "Arguments", "options": ["inputs"]},
        {
            "name": "Main options",
            "options": [
                "--genome",
                "--mapping",
                "--binning",
                "--distance-law",
                "--duplicates",
                "--umi",
                "--enzyme",
                "--filter",
                "--plot",
                "--prefix",
                "--threads",
                "--zoomify",
            ],
        },
        {
            "name": "Advanced options",
            "options": [
                "--aligner",
                "--aligner-backend",
                "--balancing-args",
                "--centromeres",
                "--circular",
                "--exclude",
                "--force",
                "--matrix",
                "--no-sequences",
                "--no-cleanup",
                "--nucleosome-shift",
                "--nucleosome-tracks",
                "--orientation-maps",
                "--outdir",
                "--quality-min",
                "--remove-centromeres",
                "--read-len",
                "--size",
                "--start-stage",
                "--tmpdir",
                "--skip-count",
                "--sort-buffer",
                "--help",
            ],
        },
    ]
}

DIVERGENT_CMAPS = [
    "PiYG",
    "PRGn",
    "BrBG",
    "PuOr",
    "RdGy",
    "RdBu",
    "RdYlBu",
    "RdYlGn",
    "Spectral",
    "coolwarm",
    "bwr",
    "seismic",
]

# Map Hi-C format to file extension
_FMT2EXT = {"cool": ".cool", "bg2": ".bg2", "graal": ".mat.tsv"}


# ---------------------------------------------------------------------------
# Private helpers
# ---------------------------------------------------------------------------


def _parse_bin_str(bin_str: str) -> int:
    """Convert a basepair binning string to an integer number of basepairs.

    Examples
    --------
    >>> _parse_bin_str("150KB")
    150000
    >>> _parse_bin_str("0.1mb")
    100000
    """
    try:
        return int(bin_str)
    except ValueError:
        bin_str = bin_str.upper().strip("P").strip("B")
    try:
        return int(bin_str)
    except ValueError:
        binsuffix = {"K": 1000, "M": 1e6, "G": 1e9}
        unit_pos = re.search(r"[KMG]?$", bin_str).start()
        bp_unit = bin_str[unit_pos:]
        return int(float(bin_str[:unit_pos]) * binsuffix[bp_unit[0]])


def _parse_ucsc(ucsc_str: str, bins: pd.DataFrame) -> tuple:
    """Convert a UCSC region string to a bin-index range.

    Parameters
    ----------
    ucsc_str : str
        Region in UCSC notation (e.g. ``chr1:1000-2000``).
    bins : pandas.DataFrame
        Two-column DataFrame: chromosome name and start position per bin.

    Returns
    -------
    tuple
        ``(start_bin, end_bin)`` integer bin indices, the end being
        exclusive (as in a slice).

    Examples
    --------
    >>> bins = pd.DataFrame({"chrom": ["a"] * 3 + ["b"] * 2, "start": [0, 10, 20, 0, 10]})
    >>> _parse_ucsc("a", bins)
    (0, 3)
    >>> _parse_ucsc("b:5-15", bins)
    (3, 5)
    """
    if ":" in ucsc_str:
        chrom, bp = ucsc_str.split(":")
        bp = bp.replace(",", "").upper()
        start, end = bp.split("-")
        start, end = _parse_bin_str(start), _parse_bin_str(end)
        bins = bins.copy()
        bins["id"] = bins.index
        chrombins = bins.loc[bins.iloc[:, 0] == chrom, :]
        start = max(start, 1)
        start = max(chrombins.id[chrombins.iloc[:, 1] < start])
        end = max(chrombins.id[chrombins.iloc[:, 1] < end])
    else:
        chrom = ucsc_str
        bins = bins.copy()
        bins["id"] = bins.index
        chrombins = bins.loc[bins.iloc[:, 0] == chrom, :]
        try:
            start = min(chrombins["id"])
            end = max(chrombins["id"])
        except ValueError:
            logger.error("Invalid chromosome: %s", chrom)
            raise
    return (int(start), int(end) + 1)


def _check_output_path(path: str, force: bool = False) -> None:
    """Raise OSError if the output path already exists and force is False."""
    if not force and os.path.exists(path):
        raise OSError("Output file already exists. Use --force to overwrite.")
    if dirname(path):
        os.makedirs(dirname(path), exist_ok=True)


def _data_transform(dense_map, operation: str):
    """Apply a mathematical transformation to a dense Hi-C map.

    Supported operations: ``log2``, ``log10``, ``ln``, ``sqrt``,
    ``exp<float>`` (e.g. ``exp0.2``).
    """
    ops = {
        "log10": np.log10,
        "log2": np.log2,
        "ln": np.log,
        "sqrt": np.sqrt,
    }
    if operation in ops:
        return ops[operation](dense_map)
    if re.match(r"^exp", operation):
        exp_val = float(operation.split("exp")[1])
        return dense_map**exp_val
    if hasattr(np, operation) and callable(getattr(np, operation)):
        logger.warning("Using built-in numpy callable: %s", operation)
        return getattr(np, operation)(dense_map)
    raise TypeError(f"Supplied transform '{operation}' is not supported.")


# ---------------------------------------------------------------------------
# CLI group
# ---------------------------------------------------------------------------


class _HicstuffGroup(click.RichGroup):
    """The hicstuff command group, which keeps the arguments it was given.

    Click clears them before the subcommand runs, and sys.argv holds other
    arguments when hicstuff is called from Python, as by cli([...]).
    """

    def parse_args(self, ctx, args):
        ctx.meta["hicstuff.argv"] = list(args)
        return super().parse_args(ctx, args)


def _command_line():
    """The command line that ran hicstuff, quoted to paste in a shell, or None."""
    ctx = click.get_current_context(silent=True)
    if ctx is None or "hicstuff.argv" not in ctx.meta:
        return None
    return f"{ctx.find_root().info_name} {shlex.join(ctx.meta['hicstuff.argv'])}"


@click.group(cls=_HicstuffGroup, context_settings={"help_option_names": ["-h", "--help"]})
@click.version_option(version=__version__, prog_name="hicstuff")
def cli():
    """Simple Hi-C pipeline for generating and manipulating contact matrices."""


# ---------------------------------------------------------------------------
# iteralign
# ---------------------------------------------------------------------------


@cli.command("iteralign")
@click.argument("reads_fq")
@click.option(
    "-g", "--genome", required=True, metavar="FILE", help="Reference genome or aligner index path."
)
@click.option("-o", "--out-bam", required=True, metavar="FILE", help="Output BAM file path.")
@click.option(
    "-t",
    "--threads",
    default="1",
    show_default=True,
    metavar="INT",
    help="Number of parallel threads.",
)
@click.option(
    "-T",
    "--tempdir",
    default=None,
    metavar="DIR",
    help="Temporary directory (default: current directory).",
)
@click.option(
    "-a",
    "--aligner",
    default="bowtie2",
    show_default=True,
    metavar="STR",
    help="Aligner: bowtie2, minimap2 or bwa.",
)
@click.option(
    "-l",
    "--min-len",
    default=40,
    show_default=True,
    type=int,
    metavar="INT",
    help="Minimum truncated read length.",
)
@click.option(
    "-R",
    "--read-len",
    default=None,
    type=int,
    metavar="INT",
    help="Maximum read length (estimated from first read if omitted).",
)
@click.option(
    "--aligner-backend",
    default=None,
    type=click.Choice(["auto", "binary", "python"], case_sensitive=False),
    help="How bwa runs: the bwa program (binary), or in-process with pybwa "
    "(python). auto runs the bwa program if it is on PATH and pybwa otherwise. "
    "Default: $HICSTUFF_ALIGNER_BACKEND, else auto.",
)
def iteralign(
    reads_fq, genome, out_bam, threads, tempdir, aligner, min_len, read_len, aligner_backend
):
    """Iteratively align reads to a reference genome.

    Truncates reads to 40 bp then iteratively extends them by 20 bp and
    re-aligns unmapped reads to maximise the proportion of uniquely aligned
    reads in a 3C library.
    """
    if tempdir is None:
        tempdir = "."
    temp_directory = hio.generate_temp_dir(tempdir)
    try:
        hci.iterative_align(
            reads_fq,
            temp_directory,
            genome,
            threads,
            out_bam,
            aligner=aligner,
            min_len=min_len,
            read_len=read_len,
            backend=aligner_backend,
        )
    finally:
        shutil.rmtree(temp_directory)


# ---------------------------------------------------------------------------
# digest
# ---------------------------------------------------------------------------


@cli.command("digest")
@click.argument("fasta")
@click.option(
    "-e",
    "--enzyme",
    required=True,
    metavar="ENZ[,ENZ2,...]",
    help="Restriction enzyme name(s) or fixed chunk size in bp.",
)
@click.option(
    "-o",
    "--outdir",
    default=None,
    metavar="DIR",
    help="Output directory (default: current directory).",
)
@click.option(
    "-s",
    "--size",
    default=0,
    show_default=True,
    type=int,
    metavar="INT",
    help="Minimum contig size (bp): shorter contigs are left out.",
)
@click.option("-c", "--circular", is_flag=True, help="Genome is circular.")
@click.option("-p", "--plot", is_flag=True, help="Show fragment length distribution histogram.")
@click.option(
    "-f", "--figdir", default=None, metavar="DIR", help="Directory to save the distribution figure."
)
@click.option("-F", "--force", is_flag=True, help="Overwrite existing output directory.")
def digest(fasta, enzyme, outdir, size, circular, plot, figdir, force):
    """Digest a genome FASTA into restriction fragments.

    Writes ``fragments_list.txt`` and ``info_contigs.txt`` to the output directory.
    """
    if outdir is None:
        outdir = os.getcwd()
    if os.path.exists(outdir):
        if not force:
            raise OSError("Output directory already exists. Use --force to overwrite.")
    else:
        os.makedirs(outdir, exist_ok=True)
    figpath = None
    if figdir:
        os.makedirs(figdir, exist_ok=True)
        figpath = join(figdir, "frags_hist.pdf")
    enzyme_parsed = enzyme.split(",") if "," in enzyme else enzyme
    hcd.write_frag_info(fasta, enzyme_parsed, size, output_dir=outdir, circular=circular)
    hcd.frag_len(output_dir=outdir, plot=plot, fig_path=figpath)


# ---------------------------------------------------------------------------
# enzyme
# ---------------------------------------------------------------------------

#: The end of the name of a FASTQ file: a mate's tag, then its extensions.
_FASTQ_END = re.compile(r"(?:[._-]R?1(?:_001)?)?\.(?:fastq|fq)(?:\.gz|\.bz2)?$", re.IGNORECASE)


def _library_name(path):
    """A library's name, from the name of its FASTQ file of R1: without its
    extensions and its mate's tag (sample_R1.fq.gz: sample)."""
    name = os.path.basename(path)
    return _FASTQ_END.sub("", name) or name


def _fastq_files(value):
    """The files of a FASTQ option: comma-separated, or None."""
    if value is None:
        return None
    return [path for path in value.split(",") if path]


def _infer(forward, reverse, read_pairs=hce.READ_PAIRS, candidates="hic", seed_size=hce.SEED_SIZE):
    """What the first reads of forward and reverse tell of their enzymes (see
    hicstuff.enzyme), its summary logged; a usage error for a file that is
    not FASTQ, or holds no read."""
    try:
        sample = hce.read_sample(_fastq_files(forward), _fastq_files(reverse), n=read_pairs)
    except (OSError, ValueError) as error:
        raise click.ClickException(
            f"The enzymes of the reads cannot be inferred: {error}"
        ) from None
    logger.info(
        "Looking for the restriction enzymes of the library in its first %s %s, among %d enzymes.",
        f"{sample.read_pairs:,}",
        "read pairs" if sample.paired else "reads",
        len(hce.candidates(candidates)),
    )
    inference = hce.infer(sample, candidates, seed_size=seed_size)
    hce.log_summary(inference)
    return inference


@cli.command("enzyme")
@click.option(
    "-F",
    "--forward",
    required=True,
    metavar="FILE",
    help="Forward reads (R1) FASTQ file, plain or gzipped; several, comma-separated, are read "
    "one after the other.",
)
@click.option(
    "-R",
    "--reverse",
    metavar="FILE",
    help="Reverse reads (R2) FASTQ file, or files; leave it out for single-end reads.",
)
@click.option(
    "-p",
    "--prefix",
    metavar="STR",
    help="Prefix of the report's files, <prefix>.enzyme_report.txt, .html and _mqc.yaml "
    "(default: the R1 file's name, without _R1 and its extensions, in the current directory).",
)
@click.option(
    "-n",
    "--reads",
    "read_pairs",
    default=hce.READ_PAIRS,
    show_default=True,
    type=click.IntRange(min=0),
    metavar="INT",
    help="Read pairs to read, from the start of the files; 0 reads them all.",
)
@click.option(
    "-c",
    "--candidates",
    default="hic",
    show_default=True,
    metavar="STR",
    help="The enzymes to test the reads for: hic, those of Hi-C and 3C protocols; all, every "
    "commercial enzyme that leaves a 5' overhang inside its site; or names, comma-separated.",
)
@click.option(
    "-s",
    "--seed-size",
    default=hce.SEED_SIZE,
    show_default=True,
    type=int,
    metavar="INT",
    help="hicstuff cutsite's seed size, for the reads it would cut.",
)
def enzyme(forward, reverse, prefix, read_pairs, candidates, seed_size):
    """Infer the restriction enzymes of a Hi-C library from its first reads.

    An enzyme leaves two marks in the reads of a Hi-C library: its ligation
    junction (GATCGATC for DpnII), and reads that start at its cut site. An
    enzyme whose marks are at least 4 times as frequent as the reads'
    composition expects them is the library's; beside it, so is an enzyme
    whose two marks are both at least 2 times as frequent, as HinfI's are
    beside DpnII's in an Arima library. It writes a report,
    <prefix>.enzyme_report.txt, .html and _mqc.yaml: the marks of each enzyme
    tested, and the junctions of those found in the reads. It prints the
    enzymes found, comma-separated as -e takes them, or nothing when none
    stands out. hicstuff cutsite and hicstuff pipeline infer them so without
    -e.

    \b
    Example — cut the reads at the junctions of the enzymes found:

        hicstuff cutsite -e "$(hicstuff enzyme -F R1.fq.gz -R R2.fq.gz)" \\
            -F R1.fq.gz -R R2.fq.gz -p cut/sample
    """
    try:
        hce.candidates(candidates)
    except ValueError as error:
        raise click.BadParameter(str(error), param_hint="'-c' / '--candidates'") from None
    if prefix is None:
        prefix = _library_name(_fastq_files(forward)[0])
    inference = _infer(forward, reverse, read_pairs, candidates, seed_size)
    hce.write_report(inference, prefix, command=_command_line())
    if inference.enzymes:
        click.echo(inference.found)


# ---------------------------------------------------------------------------
# cutsite
# ---------------------------------------------------------------------------


@cli.command("cutsite")
@click.option("-F", "--forward", required=True, metavar="FILE", help="Forward reads FASTQ file.")
@click.option(
    "-R",
    "--reverse",
    metavar="FILE",
    help="Reverse reads FASTQ file: optional with -m single, which cuts the reads of -F alone.",
)
@click.option(
    "-p",
    "--prefix",
    required=True,
    metavar="STR",
    help="Output prefix (suffixed with _R1.fq.gz / _R2.fq.gz, or .fq.gz with -m single).",
)
@click.option(
    "-e",
    "--enzyme",
    metavar="STR",
    help="Comma-separated names of restriction enzymes: 'DpnII,HinfI'. If not provided, the "
    "enzymes are inferred from the reads (see hicstuff enzyme).",
)
@click.option(
    "-m",
    "--mode",
    default="for_vs_rev",
    show_default=True,
    metavar="STR",
    type=click.Choice(hcc.MODES),
    help="Fragment pairing mode: for_vs_rev, all or pile; single writes each "
    "fragment once, as a single-end read, to one file.",
)
@click.option(
    "-s",
    "--seed-size",
    default=20,
    show_default=True,
    type=int,
    metavar="INT",
    help="Minimum read size after cutting.",
)
@click.option(
    "-t",
    "--threads",
    default=1,
    show_default=True,
    type=int,
    metavar="INT",
    help="Worker processes that cut the reads; 1 cuts them in this process. The new files are the same whatever the number.",
)
def cutsite(forward, reverse, prefix, enzyme, mode, seed_size, threads):
    """Preprocess FASTQ files by cutting reads at religation sites.

    Generates gzipped FASTQ files with reads cut at ligation junctions,
    creating new fragment pairs for mapping, or single-end reads (-m single).
    """
    if reverse is None and mode != "single":
        raise click.UsageError(
            "Missing option '-R' / '--reverse': only -m single cuts the reads of -F alone."
        )
    if dirname(prefix):
        os.makedirs(dirname(prefix), exist_ok=True)
    if enzyme is None:
        inference = _infer(forward, reverse, seed_size=seed_size)
        _, page, _ = hce.write_report(inference, prefix, command=_command_line(), step="cutsite")
        if not inference.enzymes:
            raise click.ClickException(
                "No restriction enzyme stands out in the reads: give them with -e. "
                f"{page} shows the marks of the enzymes tested; hicstuff enzyme -c all tests "
                "every commercial enzyme that leaves a 5' overhang."
            )
        enzyme = inference.found
    logger.info("Digestion of reads with enzyme: %s, mode: %s", enzyme, mode)
    if mode == "single":
        outputs = (prefix + ".fq.gz", None)
    else:
        outputs = (prefix + "_R1.fq.gz", prefix + "_R2.fq.gz")
    hcc.cut_ligation_sites(
        forward,
        reverse,
        *outputs,
        enzyme=enzyme,
        mode=mode,
        seed_size=seed_size,
        n_cpu=threads,
    )


# ---------------------------------------------------------------------------
# filter
# ---------------------------------------------------------------------------


@cli.command("filter")
@click.argument("input_pairs")
@click.argument("output_pairs")
@click.option("-f", "--figdir", default=None, metavar="DIR", help="Directory for output figures.")
@click.option(
    "-i",
    "--interactive",
    is_flag=True,
    help="Ask for thresholds interactively after showing plots.",
)
@click.option(
    "-p", "--plot", is_flag=True, help="Show library composition and 3C event abundance plots."
)
@click.option(
    "-P", "--prefix", default=None, metavar="STR", help="Library name displayed on figures."
)
@click.option(
    "-t",
    "--thresholds",
    default=None,
    metavar="INT-INT",
    help="Manual thresholds as UNCUT-LOOP (e.g. 4-5).",
)
def filter(input_pairs, output_pairs, figdir, interactive, plot, prefix, thresholds):
    """Filter spurious Hi-C events (loops and uncuts) from a pairs file."""
    if thresholds:
        try:
            uncut_thr, loop_thr = (int(x) for x in thresholds.split("-"))
        except ValueError as err:
            raise click.BadParameter(
                "Thresholds must be two integers separated by '-', e.g. 4-5.",
                param_hint="--thresholds",
            ) from err
    else:
        figpath = None
        if figdir:
            os.makedirs(figdir, exist_ok=True)
            figpath = join(figdir, "event_distance.pdf")
        uncut_thr, loop_thr = hcf.get_thresholds(
            input_pairs,
            interactive=interactive,
            plot_events=plot,
            fig_path=figpath,
            prefix=prefix,
        )
    figpath = join(figdir, "event_distribution.pdf") if figdir else None
    hcf.filter_events(
        input_pairs,
        output_pairs,
        uncut_thr,
        loop_thr,
        plot_events=plot,
        fig_path=figpath,
        prefix=prefix,
    )


# ---------------------------------------------------------------------------
# view
# ---------------------------------------------------------------------------


@cli.command("view")
@click.argument("contact_map")
@click.argument("contact_map2", required=False, default=None)
@click.option(
    "-b",
    "--binning",
    default="1",
    show_default=True,
    metavar="INT[bp|kb|Mb]",
    help="Merge bins by factor or generate fixed-size bins.",
)
@click.option(
    "-c",
    "--cmap",
    default="Reds",
    show_default=True,
    metavar="STR",
    help="Matplotlib colormap name.",
)
@click.option("-C", "--circular", is_flag=True, help="Genome is circular.")
@click.option("-d", "--despeckle", is_flag=True, help="Remove speckle artefacts.")
@click.option(
    "-D", "--dpi", default=300, show_default=True, type=int, metavar="INT", help="Output image DPI."
)
@click.option(
    "-f",
    "--frags",
    default=None,
    metavar="FILE",
    help="fragments_list.txt (required for bp binning and --lines).",
)
@click.option(
    "-T",
    "--transform",
    default=None,
    metavar="STR",
    help="Pixel transform: log2, log10, ln, sqrt, exp<val>.",
)
@click.option(
    "-l", "--lines", is_flag=True, help="Draw chromosome separator lines (requires --frags)."
)
@click.option(
    "-M",
    "--max",
    "vmax",
    default="99%",
    show_default=True,
    metavar="NUM[%]",
    help="Colorscale maximum (percentile with %).",
)
@click.option(
    "-m",
    "--min",
    "vmin",
    default="0",
    show_default=True,
    metavar="NUM[%]",
    help="Colorscale minimum.",
)
@click.option(
    "-N",
    "--n-mad",
    default=3.0,
    show_default=True,
    type=float,
    metavar="FLOAT",
    help="MAD threshold for ICE normalization bin filtering.",
)
@click.option("-n", "--normalize", is_flag=True, help="Perform ICE normalization before rendering.")
@click.option(
    "-o",
    "--output",
    default=None,
    metavar="FILE",
    help="Output image path (display interactively if omitted).",
)
@click.option(
    "-r",
    "--region",
    default=None,
    metavar="STR[;STR]",
    help="UCSC region to zoom into (e.g. chr1:1000-12000).",
)
@click.option(
    "-t",
    "--trim",
    default=None,
    type=float,
    metavar="FLOAT",
    help="Trim bins deviating by more than this many MADs.",
)
def view(
    contact_map,
    contact_map2,
    binning,
    cmap,
    circular,
    despeckle,
    dpi,
    frags,
    transform,
    lines,
    vmax,
    vmin,
    n_mad,
    normalize,
    output,
    region,
    trim,
):
    """Visualize a Hi-C matrix as a heatmap."""
    hic_fmt = hio.get_hic_format(contact_map)

    # Switch to divergent colormap for ratio plots
    if contact_map2 is not None and cmap not in DIVERGENT_CMAPS:
        if cmap != "Reds":
            logger.warning(
                "Non-divergent colormap selected for ratio plot. Divergent options: %s",
                " ".join(DIVERGENT_CMAPS),
            )
        logger.info(
            "Defaulting to seismic colormap for ratio. Specify another divergent colormap if desired."
        )
        cmap = "seismic"

    bin_str = binning.upper()
    symmetric = True
    try:
        binning_val = int(bin_str)
        bp_unit = False
    except ValueError as err:
        if re.match(r"^[0-9]+[KMG]?B[P]?$", bin_str):
            if hic_fmt == "graal" and frags is None:
                raise click.UsageError(
                    "A fragment file (--frags) is required for basepair binning of graal matrices."
                ) from err
            binning_val = _parse_bin_str(bin_str)
            bp_unit = True
        else:
            raise click.BadParameter(
                f"Invalid binning value '{binning}'. Use an integer or a basepair string (e.g. 1kb).",
                param_hint="--binning",
            ) from None

    sparse_map, frags_df, _ = hio.flexible_hic_loader(contact_map, fragments_file=frags, quiet=True)

    def _process_matrix(sparse_map_in):
        nonlocal symmetric
        # Binning
        if binning_val > 1:
            if bp_unit:
                pos = frags_df.iloc[:, 2]
                binned_map, binned_pos = hcs.bin_bp_sparse(
                    M=sparse_map_in, positions=pos, bin_len=binning_val
                )
                binned_start = np.append(np.where(binned_pos == 0)[0], len(binned_pos))
                num_binned = binned_start[1:] - binned_start[:-1]
                chr_names_idx = np.unique(frags_df.iloc[:, 1], return_index=True)[1]
                chr_names = [frags_df.iloc[index, 1] for index in sorted(chr_names_idx)]
                binned_chrom = np.repeat(chr_names, num_binned)
                binned_frags = pd.DataFrame({"chrom": binned_chrom, "start_pos": binned_pos[:, 0]})
                binned_frags["end_pos"] = binned_frags.groupby("chrom")["start_pos"].shift(-1)
                chrom_ends = frags_df.groupby("chrom").end_pos.max()
                for cn in chrom_ends.index:
                    binned_frags.loc[
                        np.isnan(binned_frags.end_pos) & (binned_frags.chrom == cn), "end_pos"
                    ] = chrom_ends[cn]
            else:
                binned_map = hcs.bin_sparse(M=sparse_map_in, subsampling_factor=binning_val)
                if frags_df is not None:
                    binned_frags = frags_df.iloc[::binning_val, :].reset_index(drop=True)
                    # The first bin of each chromosome starts at 0, so that
                    # chromosome starts show as a drop in start positions.
                    first = binned_frags.groupby("chrom", sort=False).start_pos.transform("min")
                    binned_frags["start_pos"] = binned_frags.start_pos.where(
                        binned_frags.start_pos != first, 0
                    )
                else:
                    binned_frags = frags_df
        else:
            binned_map = sparse_map_in
            binned_frags = frags_df

        # Chromosome separator lines
        chrom_starts = None
        if lines and binned_frags is not None:
            chrom_starts = np.where(np.diff(binned_frags.start_pos) < 0)[0] + 1

        # Trimming
        if trim is not None:
            binned_map, chrom_starts = hcs.trim_sparse(
                binned_map, n_mad=trim, chrom_start=chrom_starts
            )

        # Normalization
        if normalize:
            binned_map = hcs.normalize_sparse(binned_map, norm="ICE", n_mad=n_mad)

        # Region zoom
        if region:
            if lines:
                raise NotImplementedError("Chromosome lines are incompatible with a region zoom.")
            if frags_df is None:
                raise click.UsageError(
                    "A fragment file (--frags) is required to zoom into a genomic region."
                )
            reg_pos = binned_frags[["chrom", "start_pos"]]
            if ";" in region:
                symmetric = False
                reg1_str, reg2_str = region.split(";")
                reg1 = _parse_ucsc(reg1_str, reg_pos)
                reg2 = _parse_ucsc(reg2_str, reg_pos)
            else:
                reg = _parse_ucsc(region, reg_pos)
                reg1 = reg2 = reg
            binned_map = binned_map.tocsr()[reg1[0] : reg1[1], reg2[0] : reg2[1]].tocoo()

        return binned_map, chrom_starts

    processed_map, chrom_starts = _process_matrix(sparse_map)

    # If a second matrix was provided, compute the log2 ratio
    if contact_map2 is not None:
        sparse_map2, _, _ = hio.flexible_hic_loader(contact_map2, fragments_file=frags, quiet=True)
        processed_map2, _ = _process_matrix(sparse_map2)
        if sparse_map2.shape != sparse_map.shape:
            raise click.UsageError("Cannot compute ratio of matrices with different dimensions.")
        processed_map.data = np.log2(processed_map.data)
        processed_map2.data = np.log2(processed_map2.data)
        processed_map = (processed_map.tocsr() - processed_map2.tocsr()).tocoo()
        processed_map.data[np.isnan(processed_map.data)] = 0.0
        transform = None

    if despeckle:
        processed_map = hcs.despeckle_simple(processed_map)

    try:
        if symmetric:
            dense_map = hcv.sparse_to_dense(processed_map, remove_diag=False)
        else:
            dense_map = processed_map.toarray()

        def _set_v(v, mat):
            if "%" in str(v):
                try:
                    valid_pixels = (mat > 0) & (np.isfinite(mat))
                    return np.percentile(mat[valid_pixels], float(str(v).strip("%")))
                except IndexError:
                    return 0
            return float(v)

        dense_map = dense_map.astype(float)
        vmax_val = _set_v(vmax, dense_map)
        vmin_val = _set_v(vmin, dense_map)
        if contact_map2 is not None:
            vmin_val, vmax_val = -2, 2
        if transform:
            dense_map = _data_transform(dense_map, transform)
            vmax_val = _set_v(vmax, dense_map)
            vmin_val = _set_v(vmin, dense_map)
        else:
            dense_map[dense_map == 0] = np.inf

        hcv.plot_matrix(
            dense_map,
            filename=output,
            vmin=vmin_val,
            vmax=vmax_val,
            dpi=dpi,
            cmap=cmap,
            chrom_starts=chrom_starts,
        )
    except MemoryError:
        logger.error("Contact map is too large to load. Try binning more.")


# ---------------------------------------------------------------------------
# pipeline
# ---------------------------------------------------------------------------

#: The options of the cool matrix, by their names in full_pipeline
_COOL_OPTIONS = {
    "binning": "--binning",
    "zoomify": "--zoomify",
    "balancing_args": "--balancing-args",
    "exclude": "--exclude",
}


class _Binning(click.ParamType):
    """The --binning of the pipeline: 0, a bin size in bp, or the path of a BED
    file of bins, checked as hicstuff.pipeline.parse_binning checks it."""

    name = "binning"

    def convert(self, value, param, ctx):
        try:
            return hpi.parse_binning(value)
        except ValueError as err:
            self.fail(str(err), param, ctx)


class _NucleosomeShift(click.ParamType):
    """The --nucleosome-shift of the pipeline: auto, none or a number of bp,
    or default, its default (see hicstuff.mnase.parse_shift)."""

    name = "nucleosome_shift"

    def convert(self, value, param, ctx):
        try:
            return hmn.parse_shift(value)
        except ValueError as err:
            self.fail(str(err), param, ctx)


class _SortBuffer(click.ParamType):
    """The --sort-buffer of the pipeline: a size as sort -S takes it (see
    hicstuff.io.sort_pairs)."""

    name = "sort_buffer"

    def convert(self, value, param, ctx):
        try:
            hio._sort_buffer_bytes(value)
        except ValueError as err:
            self.fail(str(err), param, ctx)
        return value


@cli.command("pipeline")
@click.argument("inputs", nargs=-1, required=True, metavar="INPUT1... [INPUT2...]")
@click.option(
    "-g", "--genome", required=True, metavar="FILE", help="Reference genome or aligner index."
)
@click.option(
    "-m",
    "--mapping",
    default="normal",
    show_default=True,
    type=click.Choice(["normal", "iterative", "cutsite", "5spm"], case_sensitive=False),
    # Blank lines start new paragraphs: rich-click joins single newlines.
    help="Mapping mode.\n\n"
    "[bold]normal[/bold]: align the reads as they are.\n\n"
    "[bold]iterative[/bold]: truncate the reads, then extend them until they "
    "align unambiguously.\n\n"
    "[bold]cutsite[/bold]: cut the reads at the ligation sites of --enzyme and "
    "pair the fragments; iterative when --enzyme is a chunk size.\n\n"
    "[bold]5spm[/bold]: align the mates with bwa mem -5SPM, which makes the "
    "5'-most alignment of a read cut by a ligation junction its primary one, and "
    "records each mate at its aligned 5' end.",
)
@click.option(
    "-b",
    "--binning",
    default=0,
    show_default=True,
    type=_Binning(),
    metavar="INT|FILE",
    help="Bin the cool or metacool matrix: a bin size in bp, or a BED file of bins (contig, "
    "start, end; no header). 0 keeps one bin per fragment.",
)
@click.option("-d", "--distance-law", is_flag=True, help="Generate a distance law output file.")
@click.option("-D", "--duplicates", is_flag=True, help="Filter PCR duplicates.")
@click.option(
    "--umi",
    is_flag=True,
    help="Filter PCR duplicates by UMI (sets -D): pairs at the same coordinates are duplicates "
    "only if their read names end with the same UMI, @<read>_<UMI> (umi_tools extract, "
    "autobcl2fastq) or @<read>:<UMI>, the 8th field of an Illumina name (BCL Convert). The "
    "first read of each input must carry one.",
)
@click.option(
    "-e",
    "--enzyme",
    default=None,
    metavar="{STR|INT}",
    help="Comma-separated names of restriction enzymes: 'DpnII,HinfI', 'mnase' or 'dnase', or "
    "a chunk size in bp. If not provided, the enzymes are inferred from the reads (see "
    "hicstuff enzyme).",
)
@click.option(
    "-f",
    "--filter",
    "filter_events",
    is_flag=True,
    help="Filter spurious 3C events (loops and uncuts).",
)
@click.option("-p", "--plot", is_flag=True, help="Generate plots at pipeline steps.")
@click.option("-P", "--prefix", default=None, metavar="STR", help="Prefix for all output files.")
@click.option(
    "-t",
    "--threads",
    default=1,
    show_default=True,
    type=int,
    metavar="INT",
    help="Number of parallel threads.",
)
@click.option(
    "-z",
    "--zoomify",
    default=True,
    show_default=True,
    type=bool,
    metavar="BOOL",
    help="Generate multi-resolution .mcool from the cool matrix binned at a bin size. A metacool "
    "matrix and the bins of a BED file are not zoomified: true is refused with them.",
)
@click.option(
    "-a",
    "--aligner",
    default=None,
    metavar="STR",
    help="Aligner: bowtie2 (default), minimap2 or bwa. Mapping mode 5spm aligns with bwa.",
)
@click.option(
    "--aligner-backend",
    default=None,
    type=click.Choice(["auto", "binary", "python"], case_sensitive=False),
    help="How bwa runs: the bwa program (binary), or in-process with pybwa "
    "(python). auto runs the bwa program if it is on PATH and pybwa otherwise, "
    "and pybwa first with -m 5spm. Default: $HICSTUFF_ALIGNER_BACKEND, else auto.",
)
@click.option(
    "-B",
    "--balancing-args",
    default=None,
    metavar="STR",
    help="Extra arguments passed to `cooler balance`, which balances a binned cool matrix, "
    "checked before the run starts. Balancing uses -t processes unless they set --nproc. A "
    "balancing failure is logged as a warning and does not stop the run.",
)
@click.option(
    "-c", "--centromeres", default=None, metavar="FILE", help="Centromere positions file."
)
@click.option("-C", "--circular", is_flag=True, help="Genome is circular.")
@click.option(
    "-E",
    "--exclude",
    default=None,
    metavar="STR",
    help="Comma-separated chromosomes to leave out of the cool and metacool matrices "
    "(e.g. chrM,2u).",
)
@click.option("-F", "--force", is_flag=True, help="Overwrite existing output files.")
@click.option(
    "-M",
    "--matrix",
    default=None,
    show_default=f"cool, or metacool from {hpi.MANY_CONTIGS:,} contigs",
    metavar="STR",
    type=click.Choice(hpi.MATRIX_FORMATS),
    help="Output matrix format: graal, bg2, cool or metacool, metacooler's cool "
    "matrix for metagenomes, binned as the cool one but neither zoomified nor balanced; or "
    "none, to end the run with its pairs file, as metaTOR and metacooler read it. cooler is "
    "slow to write a cool matrix of many contigs: from that many, the default is metacool.",
)
# The former name of --matrix, which still works, and which the help no longer
# shows.
@click.option("--matfmt", default=None, hidden=True, type=click.Choice(hpi.MATRIX_FORMATS))
@click.option(
    "--no-sequences",
    is_flag=True,
    help="Store only the md5s of the contigs in a metacool matrix, not their sequences.",
)
@click.option("-n", "--no-cleanup", is_flag=True, help="Keep intermediary files.")
@click.option(
    "--nucleosome-shift",
    default="default",
    show_default=f"{hmn.DEFAULT_SHIFT} with -e mnase -m 5spm, else none",
    type=_NucleosomeShift(),
    metavar="auto|INT|none",
    help="Move each mate of an MNase library (Micro-C) this many bp towards the dyad of its "
    "nucleosome, by strand, as the cool matrix is built: by default "
    f"{hmn.DEFAULT_SHIFT} bp in a run with -e mnase and -m 5spm, and nothing in other runs; "
    "auto measures it on the pairs of such a run; INT, from 0 to "
    f"{hmn.MAX_SHIFT}, needs -m 5spm, whose pairs record the 5' end of each mate. The pairs "
    "files keep the positions as aligned.",
)
@click.option(
    "--nucleosome-tracks/--no-nucleosome-tracks",
    default=True,
    show_default=True,
    help="In a run with a nucleosome shift, write the tracks and calls of its nucleosomes, at "
    "that shift (see hicstuff nucleosomes): <prefix>.nucleosome_positions.bw, "
    "<prefix>.nucleosome_coverage.bw and <prefix>.nucleosomes.bed.",
)
@click.option(
    "--orientation-maps/--no-orientation-maps",
    default=True,
    show_default=True,
    help="Beside a cool matrix, write three more, unbalanced, with its bins and resolutions, of "
    "the pairs of each orientation before --filter (without their PCR duplicates with -D), "
    "shifted as the matrix is: <prefix>.same_strand.mcool (++ and --), <prefix>.inward.mcool "
    "(+-) and <prefix>.outward.mcool (-+); .cool for a matrix that is not zoomified.",
)
@click.option(
    "-o",
    "--outdir",
    default=None,
    metavar="DIR",
    help="Output directory (default: current directory).",
)
@click.option(
    "-q",
    "--quality-min",
    default=30,
    show_default=True,
    type=int,
    metavar="INT",
    help="Minimum mapping quality.",
)
@click.option(
    "-r",
    "--remove-centromeres",
    default=0,
    show_default=True,
    type=int,
    metavar="INT",
    help="kb to remove around centromere positions.",
)
@click.option(
    "-R",
    "--read-len",
    default=None,
    type=int,
    metavar="INT",
    help="Maximum read length (estimated from first read if omitted).",
)
@click.option(
    "-s",
    "--size",
    default=0,
    show_default=True,
    type=int,
    metavar="INT",
    help="Minimum contig size (bp): shorter contigs, and the pairs on them, are left out.",
)
@click.option(
    "-S",
    "--start-stage",
    default="fastq",
    show_default=True,
    metavar="STR",
    type=click.Choice(["fastq", "bam", "pairs", "pairs_idx"]),
    help="Pipeline start stage.",
)
@click.option("-T", "--tmpdir", default=None, metavar="DIR", help="Temporary directory.")
@click.option(
    "--skip-count",
    is_flag=True,
    default=False,
    help="Skip the read-count check on input FASTQ files.",
)
@click.option(
    "--sort-buffer",
    default="2G",
    show_default=True,
    type=_SortBuffer(),
    metavar="SIZE",
    help="Memory of each sort of the pairs: a number and a unit (K, M, G, T), or a percentage "
    "of the memory (50%), as sort -S takes it. Pairs that do not fit are sorted in parts, in "
    "the temporary directory, then merged.",
)
def pipeline(
    inputs,
    genome,
    aligner,
    balancing_args,
    binning,
    centromeres,
    circular,
    distance_law,
    duplicates,
    enzyme,
    exclude,
    filter_events,
    force,
    mapping,
    matrix,
    matfmt,
    no_sequences,
    no_cleanup,
    outdir,
    plot,
    prefix,
    quality_min,
    remove_centromeres,
    read_len,
    size,
    start_stage,
    threads,
    tmpdir,
    zoomify,
    skip_count,
    aligner_backend,
    nucleosome_shift,
    sort_buffer,
    nucleosome_tracks,
    orientation_maps,
    umi,
):
    """Run the full Hi-C pipeline from FASTQ to contact matrix, or to pairs with -M none.

    INPUT1 and INPUT2 are the R1 and R2 FASTQ files, the two BAM files of
    --start-stage bam, or the pairs file of --start-stage pairs and pairs_idx.

    Several pairs of FASTQ files, such as the lanes of a library, are read as
    one library: give the R1 files, then the R2 files, comma-separated or as
    glob patterns, quoted or not. Each R1 file is paired with the R2 file in
    the same position, sorted by name for a pattern.

    \b
    Example — generate a multi-resolution .mcool for Arima Hi-C:

        hicstuff pipeline --enzyme "DpnII,HinfI" --binning 1000 --threads 8 \\
            --genome ref.fa R1.fq.gz R2.fq.gz

    \b
    Example — infer the enzymes from the reads (without --enzyme):

        hicstuff pipeline --binning 1000 --genome ref.fa R1.fq.gz R2.fq.gz

    \b
    Example — a Micro-C library, its contacts moved to the dyads of their
    nucleosomes, 73 bp from the 5' end of each mate (--nucleosome-shift), and
    the tracks and calls of its nucleosomes:

        hicstuff pipeline -m 5spm -e mnase -b 100 -g ref.fa R1.fq.gz R2.fq.gz

    \b
    Example — read the lanes of a library as one library:

        hicstuff pipeline -e DpnII -g ref.fa lib1_*_R1.fq.gz lib1_*_R2.fq.gz
        hicstuff pipeline -e DpnII -g ref.fa \\
            L1_R1.fq.gz,L2_R1.fq.gz L1_R2.fq.gz,L2_R2.fq.gz
    """
    # MNase, DNase and chunk sizes, which cut at no site, are refused before
    # mnase and dnase are turned into chunks of 100 bp, below
    if filter_events and hpi._cuts_at_no_site(enzyme):
        raise click.UsageError(hpi.FILTER_NEEDS_SITES)
    if matfmt is not None:
        if matrix not in (None, matfmt):
            raise click.UsageError(
                f"--matfmt is the former name of --matrix: give --matrix {matrix} alone."
            )
        matrix = matfmt
    # --zoomify left to its default is ignored where zoomify does not apply: a
    # metacool matrix, and the bins of a BED file. Given true, it is refused
    # there.
    if click.get_current_context().get_parameter_source("zoomify") in (
        ParameterSource.DEFAULT,
        ParameterSource.DEFAULT_MAP,
    ):
        zoomify = None
    # The options that would shape the cool matrix, which -M metacool, neither
    # zoomified nor balanced, and -M none, which writes no matrix, do not take;
    # -M metacool is binned, and leaves the contigs of --exclude out of its
    # matrix.
    cool_only = hpi._cool_only_options(matrix, binning, zoomify, balancing_args, exclude)
    if cool_only:
        raise click.UsageError(
            hpi._refused_options_message(
                matrix, [_COOL_OPTIONS[name] for name in cool_only], subject=f"--matrix {matrix}"
            )
        )
    if matrix in ("cool", None) and isinstance(binning, str) and zoomify:
        raise click.UsageError(hpi._zoomify_refused_message(binning, "--zoomify"))
    # The sequences of the contigs are stored in a metacool matrix alone: the
    # default matrix is one from MANY_CONTIGS contigs, and a cool one, which
    # stores none, below (refused by the pipeline once the genome is read).
    if no_sequences and matrix not in (None, "metacool"):
        raise click.UsageError(
            f"--no-sequences is an option of the metacool matrix, which stores the sequences of "
            f"its contigs: --matrix {matrix} stores none."
        )
    # A nucleosome shift moves the 5' ends of the mates, which the pairs of
    # mapping mode 5spm alone record. mnase and dnase are turned into chunks of
    # 100 bp by the pipeline, which logs it.
    if nucleosome_shift not in ("default", "auto", 0) and mapping != "5spm":
        raise click.UsageError(hmn.shift_needs_five_prime(nucleosome_shift))
    if outdir is None:
        outdir = os.getcwd()
    try:
        input1, input2 = hpi.split_inputs(inputs, start_stage)
    except ValueError as error:
        raise click.UsageError(str(error)) from None
    # Duplicates removed by UMI need reads that carry one: the first read of
    # each input tells it, before the run starts
    if umi:
        try:
            hpi._check_umis(input1 + input2, start_stage)
        except ValueError as error:
            raise click.UsageError(str(error)) from None
    try:
        hpi.full_pipeline(
            genome=genome,
            input1=input1,
            input2=input2 or None,
            aligner=aligner,
            centromeres=centromeres,
            circular=circular,
            exclude=exclude,
            distance_law=distance_law,
            enzyme=enzyme,
            filter_events=filter_events,
            force=force,
            mapping=mapping,
            mat_fmt=matrix,
            binning=binning,
            zoomify=zoomify,
            balancing_args=balancing_args,
            min_qual=quality_min,
            min_size=size,
            no_cleanup=no_cleanup,
            out_dir=outdir,
            pcr_duplicates=duplicates,
            plot=plot,
            prefix=prefix,
            read_len=read_len,
            remove_centros=remove_centromeres,
            start_stage=start_stage,
            threads=threads,
            tmp_dir=tmpdir,
            skip_count=skip_count,
            aligner_backend=aligner_backend,
            cmd=_command_line(),
            sequences=not no_sequences,
            nucleosome_shift=nucleosome_shift,
            sort_buffer=sort_buffer,
            nucleosome_tracks=nucleosome_tracks,
            orientation_maps=orientation_maps,
            umi=umi,
        )
    except hpi.DefaultMatrixError as error:
        # Found once the genome is read: the default matrix, metacool from
        # MANY_CONTIGS contigs, given options of the cool matrix, or cool,
        # below, given --no-sequences, an option of the metacool matrix
        if error.mat_fmt == "cool":
            raise click.UsageError(
                hpi._default_cool_message(error.n_contigs, "--no-sequences", "--matrix metacool")
            ) from None
        options = [_COOL_OPTIONS[name] for name in error.options]
        raise click.UsageError(
            hpi._default_metacool_message(error.n_contigs, options, "--matrix cool")
        ) from None


# ---------------------------------------------------------------------------
# scalogram
# ---------------------------------------------------------------------------


@cli.command("scalogram")
@click.argument("contact_map")
@click.option(
    "-C", "--cmap", default="viridis", show_default=True, metavar="STR", help="Matplotlib colormap."
)
@click.option("-d", "--despeckle", is_flag=True, help="Remove speckle artefacts before plotting.")
@click.option(
    "-f",
    "--frags",
    default=None,
    metavar="FILE",
    help="fragments_list.txt for coordinate conversion.",
)
@click.option(
    "-i",
    "--indices",
    default=None,
    metavar="INT-INT",
    help="Bin range or UCSC coordinates to display.",
)
@click.option(
    "-o",
    "--output",
    default=None,
    metavar="FILE",
    help="Output image path (display interactively if omitted).",
)
@click.option("-n", "--normalize", is_flag=True, help="ICE-normalize the matrix before plotting.")
@click.option(
    "-r",
    "--range",
    "range_str",
    default=None,
    metavar="INT-INT",
    help="Contact distance range to display.",
)
@click.option(
    "-t",
    "--threads",
    default=1,
    show_default=True,
    type=int,
    metavar="INT",
    help="Parallel threads for despeckling.",
)
def scalogram(contact_map, cmap, despeckle, frags, indices, output, normalize, range_str, threads):
    """Generate a scalogram from a Hi-C contact matrix."""
    mat, frags_df, _ = hio.flexible_hic_loader(contact_map, fragments_file=frags)
    if frags_df is not None and frags is not None:
        frags_df = pd.read_csv(frags, delimiter="\t", usecols=(1, 2, 3))

    shortest, longest = 0, None
    if range_str:
        shortest_str, longest_str = range_str.split("-")
        try:
            shortest, longest = int(shortest_str), int(longest_str)
        except ValueError:
            shortest = _parse_bin_str(shortest_str)
            longest = _parse_bin_str(longest_str)
            avg_res = (frags_df.end_pos - frags_df.start_pos).mean()
            shortest = int(shortest // avg_res)
            longest = int(longest // avg_res)

    start, end = None, None
    if indices:
        try:
            start, end = (int(x) for x in indices.split("-"))
        except ValueError:
            start, end = _parse_ucsc(indices, frags_df.loc[:, ["chrom", "start_pos"]])

    S = mat.tocsr()
    if longest is None:
        longest = S.shape[0]
    if normalize:
        S = hcs.normalize_sparse(S, norm="ICE").tocsr()
    if despeckle:
        S = hcs.despeckle_simple(S, threads=threads)

    if start is not None and end is not None:
        crop_inf = max(0, start - longest)
        crop_sup = min(S.shape[0], end + longest)
        crop_later = longest
        S = S[crop_inf:crop_sup, crop_inf:crop_sup]
    else:
        crop_later = 0

    D = hcv.sparse_to_dense(S)
    D = np.fliplr(np.rot90(hcs.scalogram(D), k=-1))
    plt.contourf(D[crop_later : D.shape[1] - crop_later, shortest:longest], cmap=cmap)
    if output:
        plt.savefig(output)
    else:
        plt.show()


# ---------------------------------------------------------------------------
# rebin
# ---------------------------------------------------------------------------


@cli.command("rebin")
@click.argument("contact_map")
@click.argument("out_prefix")
@click.option(
    "-b",
    "--binning",
    default="1",
    show_default=True,
    metavar="INT[bp|kb|Mb]",
    help="Binning factor or basepair bin size.",
)
@click.option("-f", "--frags", default=None, metavar="FILE", help="fragments_list.txt file.")
@click.option("-c", "--chroms", default=None, metavar="FILE", help="info_contigs.txt file.")
@click.option("-F", "--force", is_flag=True, help="Overwrite existing output.")
def rebin(contact_map, out_prefix, binning, frags, chroms, force):
    """Rebin a Hi-C matrix to a coarser resolution.

    Output files use the same format as the input (cool, bg2 or graal).
    """
    hic_fmt = hio.get_hic_format(contact_map)
    out_name = out_prefix + _FMT2EXT[hic_fmt]
    _check_output_path(out_name, force=force)

    hic_map, frags_df, chromlist = hio.flexible_hic_loader(
        contact_map,
        fragments_file=frags,
        chroms_file=chroms,
    )
    if hic_fmt == "graal" and (frags_df is None or chromlist is None):
        raise click.UsageError(
            "Graal format requires --frags (fragments_list.txt) and --chroms (info_contigs.txt)."
        )
    if dirname(out_prefix):
        os.makedirs(dirname(out_prefix), exist_ok=True)

    bin_str = binning.upper()
    try:
        binning_val = int(bin_str)
        bp_unit = False
    except ValueError:
        if re.match(r"^[0-9]+[KMG]?B[P]?$", bin_str):
            binning_val = _parse_bin_str(bin_str)
            bp_unit = True
        else:
            raise click.BadParameter(
                f"Invalid binning '{binning}'.", param_hint="--binning"
            ) from None

    chromnames = np.unique(frags_df.chrom)

    if bp_unit:
        hic_map, _ = hcs.bin_bp_sparse(hic_map, frags_df.start_pos, binning_val)
        for chrom in chromnames:
            chrom_mask = frags_df.chrom == chrom
            bin_id = frags_df.loc[chrom_mask, "start_pos"] // binning_val
            frags_df.loc[chrom_mask, "id"] = bin_id + 1
            frags_df.loc[chrom_mask, "start_pos"] = binning_val * bin_id
            bin_ends = binning_val * bin_id + binning_val
            try:
                chromsize = chromlist.length[chromlist.contig == chrom].values[0]
            except AttributeError:
                chromsize = chromlist["length_kb"][chromlist.contig == chrom].values[0]
            bin_ends[bin_ends > chromsize] = chromsize
            frags_df.loc[frags_df.chrom == chrom, "end_pos"] = bin_ends

        id_diff = np.array(frags_df.loc[:, "id"])[1:] - np.array(frags_df.loc[:, "id"])[:-1]
        jump_frag_idx = np.where(id_diff > 1)[0]
        add_bins = id_diff - 1
        miss_bins = [None] * np.sum(add_bins[jump_frag_idx])
        miss_bin_id = 0
        for idx in jump_frag_idx:
            jump_size = add_bins[idx]
            for j in range(1, jump_size + 1):
                miss_bins[miss_bin_id] = {
                    "id": frags_df.loc[idx, "id"] + j,
                    "chrom": frags_df.loc[idx, "chrom"],
                    "start_pos": frags_df.loc[idx, "start_pos"] + binning_val * j,
                    "end_pos": frags_df.loc[idx, "end_pos"] + binning_val * j,
                    "size": binning_val,
                    "gc_content": np.nan,
                }
                miss_bin_id += 1

        idx_shift = copy.copy(id_diff)
        idx_shift[idx_shift < 1] = 1
        existing_bins_idx = np.cumsum(idx_shift)
        existing_bins_idx = np.insert(existing_bins_idx, 0, 0)
        missing_bins_idx = sorted(
            set(range(existing_bins_idx[0], existing_bins_idx[-1])) - set(existing_bins_idx)
        )
        miss_bins_df = pd.DataFrame(miss_bins, columns=frags_df.columns, index=missing_bins_idx)
        for col in frags_df.columns:
            if frags_df[col].dtype.name != "category":
                try:
                    miss_bins_df[col] = pd.to_numeric(miss_bins_df[col])
                except (ValueError, TypeError):
                    pass
        frags_df["tmp_idx"] = existing_bins_idx
        miss_bins_df["tmp_idx"] = missing_bins_idx
        frags_df = pd.concat([frags_df, miss_bins_df], axis=0, sort=False)
        frags_df.sort_values("tmp_idx", axis=0, inplace=True)
        frags_df.drop("tmp_idx", axis=1, inplace=True)
    else:
        hic_map = hcs.bin_sparse(hic_map, binning_val)
        shift_id = 0 if binning_val == 1 else 1
        frags_df.id = (frags_df.id // binning_val) + shift_id

    col_ordered = list(frags_df.columns)
    frags_df = frags_df.groupby(["chrom", "id"], sort=False, observed=True)
    positions = frags_df.agg({"start_pos": "min", "end_pos": "max"})
    positions.reset_index(inplace=True)
    try:
        features = frags_df.agg("mean")
        features.reset_index(inplace=True)
        frags_df = features
        frags_df["start_pos"] = 0
        frags_df["end_pos"] = 0
        frags_df.loc[:, positions.columns] = positions
    except pd.errors.DataError:
        frags_df = positions
    frags_df["size"] = frags_df.end_pos - frags_df.start_pos
    cumul_bins = 0
    for chrom in chromnames:
        chrom_frags = frags_df.chrom == chrom
        n_bins = frags_df.start_pos[chrom_frags].shape[0]
        chromlist.loc[chromlist.contig == chrom, "n_frags"] = n_bins
        chromlist.loc[chromlist.contig == chrom, "cumul_length"] = cumul_bins
        cumul_bins += n_bins
        last_frag_end = frags_df.loc[chrom_frags, "end_pos"].max()
        chromlen = chromlist.loc[chromlist.contig == chrom, "length"].values[0]
        frags_df.loc[chrom_frags & (frags_df.end_pos == last_frag_end), "end_pos"] = chromlen

    frags_df = frags_df.reindex(columns=col_ordered)
    hio.flexible_hic_saver(hic_map, out_prefix, frags=frags_df, chroms=chromlist, hic_fmt=hic_fmt)


# ---------------------------------------------------------------------------
# subsample
# ---------------------------------------------------------------------------


@cli.command("subsample")
@click.argument("contact_map")
@click.argument("subsampled_prefix")
@click.option(
    "-p",
    "--prop",
    default=0.1,
    show_default=True,
    type=float,
    metavar="FLOAT",
    help="Proportion (0–1) or raw contact count (>1) to keep.",
)
@click.option("-F", "--force", is_flag=True, help="Overwrite existing output.")
def subsample(contact_map, subsampled_prefix, prop, force):
    """Subsample contacts from a Hi-C matrix.

    Sampling probability is proportional to the intensity of each bin.
    """
    hic_fmt = hio.get_hic_format(contact_map)
    out_name = subsampled_prefix + _FMT2EXT[hic_fmt]
    _check_output_path(out_name, force=force)
    mat, frags_df, _ = hio.flexible_hic_loader(contact_map, quiet=True)
    subsampled = hcs.subsample_contacts(mat, prop).tocoo()
    hio.flexible_hic_saver(
        subsampled, subsampled_prefix, frags=frags_df, hic_fmt=hic_fmt, quiet=True
    )


# ---------------------------------------------------------------------------
# convert
# ---------------------------------------------------------------------------


@cli.command("convert")
@click.argument("contact_map")
@click.argument("prefix")
@click.option("-f", "--frags", default=None, metavar="FILE", help="fragments_list.txt file.")
@click.option("-c", "--chroms", default=None, metavar="FILE", help="info_contigs.txt file.")
@click.option("-F", "--force", is_flag=True, help="Overwrite existing output.")
@click.option(
    "-g",
    "--genome",
    default=None,
    metavar="FILE",
    help="Genome FASTA to compute GC content column.",
)
@click.option(
    "-T",
    "--to",
    "out_fmt",
    default="cool",
    show_default=True,
    metavar="STR",
    type=click.Choice(["graal", "bg2", "cool"]),
    help="Output format.",
)
def convert(contact_map, prefix, frags, chroms, force, genome, out_fmt):
    """Convert between Hi-C matrix formats (graal, bg2, cool).

    Input format is automatically inferred.
    """
    out_name = prefix + _FMT2EXT[out_fmt]
    _check_output_path(out_name, force=force)
    mat, frags_df, chroms_df = hio.flexible_hic_loader(
        contact_map,
        fragments_file=frags,
        chroms_file=chroms,
        quiet=True,
    )
    chrom_col, start_col, end_col = hio.get_pos_cols(frags_df)
    size = frags_df[end_col] - frags_df[start_col]
    if "size" not in frags_df.columns:
        frags_df = frags_df.join(pd.DataFrame({"size": size}))
    if genome:
        # Replaces the gc_content column of hicstuff's fragments_list.txt
        frags_df = frags_df.assign(gc_content=hio.gc_bins(genome, frags_df))
    hio.flexible_hic_saver(
        mat=mat.astype(int),
        out_prefix=prefix,
        frags=frags_df,
        chroms=chroms_df,
        hic_fmt=out_fmt,
    )


# ---------------------------------------------------------------------------
# distancelaw
# ---------------------------------------------------------------------------


@cli.command("distancelaw")
@click.option(
    "-p", "--pairs", "pairs_file", default=None, metavar="FILE", help="Input indexed pairs file."
)
@click.option(
    "-d",
    "--dist-tbl",
    default=None,
    metavar="FILE1[,FILE2,...]",
    help="Pre-computed distance law file(s), comma-separated.",
)
@click.option("-f", "--frags", default=None, metavar="FILE", help="fragments_list.txt file.")
@click.option("-a", "--average", is_flag=True, help="Average distance law across chromosomes/arms.")
@click.option(
    "-b",
    "--big-arm-only",
    default=None,
    type=int,
    metavar="INT",
    help="Only use arms larger than this value (bp).",
)
@click.option(
    "-B",
    "--base",
    default=1.1,
    show_default=True,
    type=float,
    metavar="FLOAT",
    help="Log base for genomic bin spacing.",
)
@click.option(
    "-c", "--centromeres", default=None, metavar="FILE", help="Centromere positions file."
)
@click.option("-C", "--circular", is_flag=True, help="Genome is circular.")
@click.option(
    "-i",
    "--inf",
    default=3000,
    show_default=True,
    type=int,
    metavar="INT",
    help="Minimum distance to plot (bp).",
)
@click.option(
    "-l",
    "--labels",
    default=None,
    metavar="STR1,STR2,...",
    help="Comma-separated sample labels for the plot.",
)
@click.option("-o", "--outputfile-img", default=None, metavar="FILE", help="Output image path.")
@click.option("-O", "--outputfile-tabl", default=None, metavar="FILE", help="Output table path.")
@click.option(
    "-r",
    "--remove-centromeres",
    default=0,
    show_default=True,
    type=int,
    metavar="INT",
    help="kb to remove around centromere positions.",
)
@click.option(
    "-s", "--sup", default=None, type=int, metavar="INT", help="Maximum distance to plot (bp)."
)
def distancelaw(
    pairs_file,
    dist_tbl,
    frags,
    average,
    big_arm_only,
    base,
    centromeres,
    circular,
    inf,
    labels,
    outputfile_img,
    outputfile_tabl,
    remove_centromeres,
    sup,
):
    """Analyse and plot the Hi-C distance law (P(s) curve)."""
    if pairs_file and dist_tbl:
        raise click.UsageError("Cannot use --pairs and --dist-tbl simultaneously.")
    if not pairs_file and not dist_tbl:
        raise click.UsageError("Provide either --pairs or --dist-tbl.")

    if pairs_file:
        xs = [None]
        ps_list = [None]
        names = [None]
        xs[0], ps_list[0], names[0] = hcdl.get_distance_law(
            pairs_reads_file=pairs_file,
            fragments_file=frags if frags else None,
            centro_file=centromeres,
            base=base,
            out_file=outputfile_tabl,
            circular=circular if circular else None,
            rm_centro=remove_centromeres,
        )
        length_files = 1
    else:
        distance_law_files = dist_tbl.split(",")
        length_files = len(distance_law_files)
        xs = [None] * length_files
        ps_list = [None] * length_files
        names = [None] * length_files
        for i in range(length_files):
            xs[i], ps_list[i], names[i] = hcdl.import_distance_law(distance_law_files[i])
        names = [name[0] for name in names]

    if sup is None:
        sup = max(max(xs[0], key=len))
    arm_sup = big_arm_only if big_arm_only is not None else sup

    if not average and length_files > 1:
        raise click.UsageError("--average is required when providing more than one file.")

    for i in range(length_files):
        if average:
            xs[i], ps_list[i] = hcdl.average_distance_law(
                xs[i], ps_list[i], arm_sup, big_arm_only is not None
            )

    if not average:
        names = names[0]
        xs = xs[0]
        ps_list = ps_list[0]

    ps_list = hcdl.normalize_distance_law(xs, ps_list, inf, arm_sup)

    if labels:
        plot_labels = labels.split(",")
    elif length_files == 1 and not average:
        plot_labels = list(names) if len(names) > 1 else names
    else:
        plot_labels = [f"Sample {i}" for i in range(length_files)]

    hcdl.plot_ps_slope(xs, ps_list, plot_labels, outputfile_img, inf, sup)
    if outputfile_tabl:
        hcdl.export_distance_law(xs, ps_list, plot_labels, outputfile_tabl)


# ---------------------------------------------------------------------------
# missview
# ---------------------------------------------------------------------------


@cli.command("missview")
@click.argument("genome")
@click.argument("output")
@click.option(
    "-R", "--read-len", required=True, type=int, metavar="INT", help="Simulated read length (bp)."
)
@click.option(
    "-a",
    "--aligner",
    default="bowtie2",
    show_default=True,
    metavar="STR",
    help="Aligner: bowtie2, minimap2 or bwa. Use minimap2 only for reads of 100 bp or more.",
)
@click.option(
    "-b",
    "--binning",
    default="5000",
    show_default=True,
    metavar="INT",
    help="Resolution for the preview map.",
)
@click.option("-F", "--force", is_flag=True, help="Overwrite existing output.")
@click.option(
    "-t",
    "--threads",
    default=1,
    show_default=True,
    type=int,
    metavar="INT",
    help="Number of parallel threads.",
)
@click.option("-T", "--tmpdir", default=None, metavar="DIR", help="Temporary directory.")
@click.option(
    "--aligner-backend",
    default=None,
    type=click.Choice(["auto", "binary", "python"], case_sensitive=False),
    help="How bwa runs: the bwa program (binary), or in-process with pybwa "
    "(python). auto runs the bwa program if it is on PATH and pybwa otherwise. "
    "Default: $HICSTUFF_ALIGNER_BACKEND, else auto.",
)
def missview(genome, output, read_len, aligner, binning, force, threads, tmpdir, aligner_backend):
    """Preview unmappable Hi-C bins for a given read length.

    Simulates short reads across the genome and identifies genomic bins that
    will be systematically missing due to repetitive sequences.
    """
    resolution = _parse_bin_str(str(binning))
    if tmpdir is None:
        with tempfile.TemporaryDirectory() as tmp:
            _missview(
                genome, output, read_len, aligner, resolution, force, threads, tmp, aligner_backend
            )
    else:
        os.makedirs(tmpdir, exist_ok=True)
        _missview(
            genome, output, read_len, aligner, resolution, force, threads, tmpdir, aligner_backend
        )


def _missview(
    genome, output, read_len, aligner, resolution, force, threads, tmpdir, aligner_backend=None
):
    phred = "F" * read_len
    tmp_fq = join(tmpdir, "simulated_reads.fq")
    tmp_bam = join(tmpdir, "simulated_reads.bam")
    _check_output_path(tmp_fq, force=force)
    # bowtie2 and bwa need an index: use the genome's own or build one. bwa
    # in-process builds its own.
    index = hio.check_fasta_index(genome, mode=aligner)
    backend = hbm.resolve_backend(aligner_backend) if aligner == "bwa" else None
    if backend != "python":
        hio.require_tools(hio.alignment_tools(aligner, index), "to align the simulated reads")

    logger.info("Simulating reads by splitting the genome into %i bp chunks", read_len)
    with open(tmp_fq, "w") as fq_handle, hio.read_compressed(genome) as fasta:
        for rec in SeqIO.parse(fasta, "fasta"):
            for i in range(len(rec.seq) - read_len):
                fq_handle.write(
                    f"@NS_SIM_{rec.id}_{i}\n{rec.seq[i : i + read_len]!s}\n+\n{phred}\n"
                )

    if backend == "python":
        index = hbm.load_index(genome, tmpdir)
    elif index is None:
        index = join(tmpdir, "genome")
        logger.info("%s index not found, building one in %s.", aligner, tmpdir)
        if aligner == "bowtie2":
            build = ["bowtie2-build", "-q", genome, index]
        else:
            build = ["bwa", "index", "-p", index, genome]
        sp.run(build, check=True, stdout=sp.DEVNULL, stderr=sp.DEVNULL)
    hpi.align_reads(
        tmp_fq, index, tmp_bam, tmp_dir=tmpdir, threads=threads, aligner=aligner, backend=backend
    )
    ps.sort("-@", str(threads), "-n", "-O", "BAM", "-o", tmp_bam + ".sorted", tmp_bam)
    shutil.move(tmp_bam + ".sorted", tmp_bam)

    # Pair every read with itself: each mapped read adds a contact on the
    # diagonal of the bin where it starts.
    hpi.full_pipeline(
        genome,
        tmp_bam,
        tmp_bam,
        start_stage="bam",
        aligner=aligner,
        enzyme=resolution,
        force=force,
        mat_fmt="graal",
        threads=threads,
        out_dir=tmpdir,
        tmp_dir=tmpdir,
        # A run of missview's own, in its temporary directory
        report=False,
    )

    mat = hio.load_sparse_matrix(join(tmpdir, "abs_fragments_contacts_weighted.txt"))
    # Log file names hold their start time: the last one, and its last
    # mapping line, are this run's.
    log_file = sorted(glob.glob(join(tmpdir, "hicstuff_*.log")))[-1]
    with open(log_file) as handle:
        mapped = re.findall(r"mapped with Q >= \d+ \((\d+)/(\d+)\)", handle.read())[-1]
    prop_mapped = int(mapped[0]) / int(mapped[1])
    logger.info(
        "Bins with less than %.2f%% mapped reads will be considered undetectable.",
        100 * prop_mapped,
    )
    # Reads were simulated at every position but the last read_len of each
    # sequence: bins at the end of a sequence hold fewer of them.
    frags = pd.read_csv(join(tmpdir, "fragments_list.txt"), sep="\t")
    chroms = pd.read_csv(join(tmpdir, "info_contigs.txt"), sep="\t")
    last_start = frags.chrom.map(dict(zip(chroms.contig, chroms.length))) - read_len
    n_reads = (np.minimum(frags.end_pos, last_start) - frags.start_pos).clip(lower=0)
    unmappable = mat.diagonal(0) < prop_mapped * n_reads.to_numpy()
    mappable_mat = np.ones(mat.shape)
    mappable_mat[unmappable, :] = 0
    mappable_mat[:, unmappable] = 0
    hcv.plot_matrix(
        mappable_mat,
        filename=output,
        title=(
            f"{100 * sum(unmappable) / len(unmappable):.3f}% missing bins"
            f" for {os.path.basename(genome)}"
            f" with {read_len} bp reads at resolution {resolution}."
        ),
        dpi=600,
        vmax=2,
        cmap="Greys",
    )
    logger.info("Output image saved at %s.", output)


# ---------------------------------------------------------------------------
# stats
# ---------------------------------------------------------------------------


@cli.command("stats")
@click.argument("log_file")
def stats(log_file):
    """Extract mapping statistics from a hicstuff pipeline log file."""
    try:
        pipeline_stats = hcstats.get_pipeline_stats(log_file)
    except IndexError as err:
        raise click.ClickException(str(err)) from err
    hcstats.print_pipeline_stats(pipeline_stats)


# ---------------------------------------------------------------------------
# nucleosomes
# ---------------------------------------------------------------------------


class _TrackShift(click.ParamType):
    """The --nucleosome-shift of hicstuff nucleosomes: auto, or a number of
    bp from 1 to hicstuff.mnase.MAX_SHIFT."""

    name = "nucleosome_shift"

    def convert(self, value, param, ctx):
        try:
            shift = hmn.parse_shift(value)
        except ValueError:
            shift = None
        if shift == "default":
            return hmn.DEFAULT_SHIFT
        if shift == "auto" or (isinstance(shift, int) and shift >= 1):
            return shift
        self.fail(
            f"The nucleosome shift is auto or a number of bp from 1 to {hmn.MAX_SHIFT}, "
            f"not {value!r}: the dyads of the nucleosomes are the 5' ends moved that far.",
            param,
            ctx,
        )


class _FragmentSizes(click.ParamType):
    """The --fragment-sizes of hicstuff nucleosomes: MIN,MAX, in bp."""

    name = "fragment_sizes"

    def convert(self, value, param, ctx):
        if isinstance(value, tuple):
            return value
        try:
            low, high = (int(part) for part in str(value).split(","))
        except ValueError:
            low = high = None
        if low is None or high is None or not 1 <= low <= high:
            self.fail(
                f"The fragment sizes are MIN,MAX, in bp, with 1 <= MIN <= MAX: not {value!r}.",
                param,
                ctx,
            )
        return low, high


def _estimated_shift(pairs_file):
    """The shift of the 5' ends of a pairs file, estimated
    (hicstuff.mnase.estimate_shift); a ClickException if the strand
    cross-correlation tells none."""
    estimate = hmn.estimate_shift(pairs_file)
    if estimate.valid:
        logger.info(
            "Nucleosome shift: %d bp (strand cross-correlation peak at %d bp).",
            estimate.shift,
            estimate.peak,
        )
        return estimate.shift
    raise click.ClickException(
        f"The strand cross-correlation of the 5' ends of the {estimate.pairs} cis pairs "
        f"{hpi._estimate_told(estimate)}: it tells no nucleosome shift, as a library without "
        "nucleosomes, a bacterium's, leaves it. Leave out --nucleosome-shift for the default, "
        f"{hmn.DEFAULT_SHIFT} bp, or give one."
    )


@cli.command("nucleosomes")
@click.option(
    "--pairs",
    "pairs_file",
    default=None,
    metavar="FILE",
    help="A pairs file of 5' ends, plain or gzipped, as hicstuff pipeline -m 5spm writes it: the "
    "final pairs of a Micro-C run. Each mate, of cis and trans pairs, gives a dyad.",
)
@click.option(
    "--bam",
    default=None,
    metavar="FILE",
    help="A BAM file of paired-end MNase-seq reads: the forward mate of each proper pair gives "
    "its fragment, and its centre a dyad.",
)
@click.option(
    "-o", "--outdir", required=True, metavar="DIR", help="Output directory, made if missing."
)
@click.option("-P", "--prefix", required=True, metavar="STR", help="Prefix of the output files.")
@click.option(
    "--nucleosome-shift",
    default=None,
    type=_TrackShift(),
    metavar="INT|auto",
    show_default=str(hmn.DEFAULT_SHIFT),
    help="With --pairs: how far the 5' end of each mate is moved along its strand to the dyad "
    f"of its nucleosome, in bp, from 1 to {hmn.MAX_SHIFT}, as hicstuff pipeline "
    "--nucleosome-shift; auto measures it on the pairs. To match the map of a run, give the "
    "shift of its log's 'Nucleosome shift:' line, or of its cool's nucleosome_shift_bp.",
)
@click.option(
    "--fragment-sizes",
    default=None,
    type=_FragmentSizes(),
    metavar="MIN,MAX",
    show_default="{},{}".format(*hnu.FRAGMENT_SIZES),
    help="With --bam: the fragments kept, from MIN to MAX bp, both included.",
)
@click.option(
    "--coverage/--no-coverage",
    default=None,
    show_default="on with --pairs, off with --bam",
    help="Write the coverage track, of the DNA the nucleosomes protect.",
)
@click.option(
    "-T",
    "--tmpdir",
    default=None,
    metavar="DIR",
    help="Temporary directory, for the dyads of a large pairs file (default: the system's).",
)
@click.option("-F", "--force", is_flag=True, help="Overwrite existing output files.")
def nucleosomes(
    pairs_file, bam, outdir, prefix, nucleosome_shift, fragment_sizes, coverage, tmpdir, force
):
    """Call nucleosomes, and write their positions and coverage, from Micro-C pairs or MNase-seq fragments.

    From the pairs of a Micro-C library, which must hold the 5' ends of the
    mates (-m 5spm), each mate moved along its strand by the nucleosome shift
    gives a dyad; from the BAM file of a paired-end MNase-seq library, each
    fragment of a nucleosome's size gives one, at its centre. It writes, in
    OUTDIR: <prefix>.nucleosome_positions.bw, each dyad spread over 40 bp;
    <prefix>.nucleosome_coverage.bw, the DNA each nucleosome protects; both in
    counts per million dyads, at 1 bp; and <prefix>.nucleosomes.bed, the
    nucleosomes called, with their scores. hicstuff pipeline writes them for
    a Micro-C run.

    \b
    Example — the nucleosomes of a Micro-C run, at its shift, 73 bp:

        hicstuff nucleosomes --pairs out/sample.valid_idx_pcrfree.pairs.gz \\
            -o out/ -P sample

    \b
    Example — the nucleosomes of an MNase-seq library, of 130 to 200 bp:

        hicstuff nucleosomes --bam sample.bam -o out/ -P sample
    """
    if (pairs_file is None) == (bam is None):
        raise click.UsageError("Give the pairs of a Micro-C library (--pairs), or a BAM (--bam).")
    if bam is not None and nucleosome_shift is not None:
        raise click.UsageError(
            "--nucleosome-shift moves the 5' ends of the mates of --pairs: the fragments of a "
            "BAM give their dyads at their centres."
        )
    if pairs_file is not None and fragment_sizes is not None:
        raise click.UsageError("--fragment-sizes keeps the fragments of a --bam, not of --pairs.")
    for path in (pairs_file, bam):
        if path is not None and not os.path.isfile(path):
            raise click.UsageError(f"No such file: {path}")
    files = hnu.output_paths(outdir, prefix)
    if coverage is None:
        coverage = pairs_file is not None
    written = [files[hnu.POSITIONS], files[hnu.CALLS]] + ([files[hnu.COVERAGE]] if coverage else [])
    existing = [path for path in written if os.path.lexists(path)]
    if existing and not force:
        raise click.ClickException(
            f"Output files exist already: {', '.join(existing)}. Use --force to overwrite them."
        )
    os.makedirs(outdir, exist_ok=True)
    if pairs_file is not None:
        shift = hmn.DEFAULT_SHIFT if nucleosome_shift is None else nucleosome_shift
        if shift == "auto":
            shift = _estimated_shift(pairs_file)
        try:
            dyads = hnu.dyads_from_pairs(pairs_file, shift, tmp_dir=tmpdir)
        except ValueError as err:
            raise click.ClickException(str(err)) from err
    else:
        dyads = hnu.dyads_from_bam(bam, fragment_sizes or hnu.FRAGMENT_SIZES, tmp_dir=tmpdir)
    with dyads:
        summary = hnu.write_nucleosomes(
            dyads,
            files[hnu.POSITIONS],
            files[hnu.CALLS],
            coverage=files[hnu.COVERAGE] if coverage else None,
        )
    logger.info("%s", summary)
    logger.info("Written: %s", ", ".join(written))


# ---------------------------------------------------------------------------
# report
# ---------------------------------------------------------------------------


@cli.command("report")
@click.argument("run_dir", metavar="RUN_DIR")
@click.option(
    "-l",
    "--log",
    default=None,
    metavar="FILE",
    help="The run's log (default: the newest <prefix>.hicstuff_<date>.log, or "
    "hicstuff_<date>.log, in RUN_DIR).",
)
@click.option(
    "-o",
    "--outdir",
    default=None,
    metavar="DIR",
    help="Directory of the report, made if missing (default: RUN_DIR).",
)
@click.option(
    "-p",
    "--prefix",
    default=None,
    metavar="STR",
    help="The sample's name, which names the report's files and its MultiQC row "
    "(default: the run's prefix, or hicstuff for a run without one).",
)
@click.option("-F", "--force", is_flag=True, help="Overwrite an existing report.")
def report(run_dir, log, outdir, prefix, force):
    """Write the report of a pipeline run: its numbers, its MultiQC row and its page.

    It reads what the run left in RUN_DIR, its output directory, and never
    runs it again: its log (the numbers hicstuff stats reads), its final
    pairs, its matrix, its fragments and its distance law. It writes
    <sample>.report.txt, <sample>.report_mqc.yaml, which MultiQC gathers into
    one table over samples, and <sample>.report.html. hicstuff pipeline
    writes it at its end.
    """
    try:
        hrep.write_report(run_dir, log=log, sample=prefix, report_dir=outdir, force=force)
    except (FileNotFoundError, FileExistsError) as err:
        raise click.ClickException(str(err)) from err
