"""Nucleosomes: their positions, their coverage and their calls, from the
pairs of a Micro-C library or the fragments of a paired-end MNase-seq one.

MNase cuts the DNA between nucleosomes. The 5' end of each mate of a Micro-C
pair, as mapping mode 5spm records it, is such a cut, at the border of its
nucleosome (hicstuff.mnase): moved h bp along its strand, downstream for a
mate on the forward strand (``+``), upstream for one on the reverse strand
(``-``), it estimates the dyad of that nucleosome, the centre of the DNA it
wraps, as the 5' end of a single-end MNase-seq read does. Each mate of a
pair, cis or trans, gives a dyad. A fragment of a paired-end MNase-seq
library of a nucleosome's size gives its dyad at its centre.

- :func:`dyads_from_pairs` and :func:`dyads_from_bam` read the dyads of a
  library (:class:`Dyads`), one chromosome at a time.
- :func:`positions_track` spreads each dyad over 40 bp; :func:`coverage_track`
  counts the DNA each nucleosome protects.
- :func:`call_nucleosomes` calls the nucleosomes of a chromosome, or of a
  window of it: the peaks of its counts of dyads, smoothed, and their scores.
- :func:`write_nucleosomes` writes the positions and coverage tracks, in
  bigWig (:func:`write_bigwig`), and the BED file of the calls
  (:func:`write_bed`), each chromosome in windows of WINDOW bp, so that memory
  does not grow with the length of the chromosomes. It returns a
  :class:`NucleosomeSummary`, which the log gives.

``hicstuff nucleosomes`` writes them from a pairs file or a BAM file, and
``hicstuff pipeline`` from the final pairs of a Micro-C run, at the shift of
its cool matrix. docs/formats.md defines the files.

Coordinates are 0-based, intervals half-open, as in the BED file.
"""

import math
import os
import shutil
import tempfile
from dataclasses import dataclass

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks, peak_prominences, peak_widths

import hicstuff.mnase as hmn
from hicstuff.log import logger

#: The files, after their prefix: the positions track, the coverage track and
#: the calls.
POSITIONS = "nucleosome_positions.bw"
COVERAGE = "nucleosome_coverage.bw"
CALLS = "nucleosomes.bed"
#: The bp each dyad covers in the positions track: [dyad - 20, dyad + 20).
POSITION_WIDTH = 40
#: The fragments of a paired-end MNase-seq library kept, in bp, both included:
#: those of a nucleosome, as deepTools' bamCoverage --MNase keeps them.
FRAGMENT_SIZES = (130, 200)
#: The standard deviation of the Gaussian that smooths the counts of dyads
#: before they are called, in bp.
SIGMA = 15
#: The least distance between two calls, in bp: of the peaks closer, the
#: highest is kept.
MIN_DISTANCE = 100
#: How far on each side of a call its prominence is measured, in bp: from the
#: highest point of the smoothed counts to the lowest within that reach,
#: before a higher peak.
PROMINENCE_REACH = 1000
#: The windows a chromosome is called in, in bp, and how far each reads on
#: either side of its own bp, for the smoothing, the prominences and the
#: scores near its ends: a window's calls are those the whole chromosome
#: gives.
WINDOW = 1_000_000
MARGIN = 2_000
#: The bp of the positions track around a call whose mean is the centre of
#: peak_to_flank, and the two whose mean is its flank: the outer 10 bp at
#: each end of the 147 bp a nucleosome wraps.
CENTRE = (-5, 5)
FLANKS = ((-73, -63), (63, 73))
#: The distances between neighbouring calls, in bp, of which the spacing is
#: the most frequent, their counts averaged over 5 bp, weighted 1, 2, 3, 2, 1.
SPACINGS = (120, 220)
#: The dyads a pairs file's are kept in memory up to, before they are spilled
#: to the temporary directory: 4 bytes each.
MAX_IN_MEMORY = 50_000_000
#: The columns of the BED file: BED6, and four scores.
BED_COLUMNS = (
    "chrom",
    "start",
    "end",
    "name",
    "score",
    "strand",
    "signal",
    "prominence",
    "peak_to_flank",
    "fuzziness",
)
#: The bp of BED each call spans, from the base before its dyad.
CALL_SPAN = 3


def output_paths(outdir, prefix):
    """The files of the nucleosomes of a library, named after prefix in
    outdir: positions, coverage and calls."""
    return {
        name: os.path.join(outdir, f"{prefix}.{name}" if prefix else name)
        for name in (POSITIONS, COVERAGE, CALLS)
    }


# ---------------------------------------------------------------------------
# The dyads
# ---------------------------------------------------------------------------


@dataclass
class Chromosome:
    """The dyads of a chromosome, and the DNA they protect.

    Attributes
    ----------
    name : str
    length : int
        Its length, in bp.
    dyads : numpy.ndarray
        The dyads, 0-based, sorted, within [0, length).
    starts, ends : numpy.ndarray
        The DNA each nucleosome protects, [start, end), sorted by start; it
        may reach beyond the chromosome.
    span : int
        The longest of them, in bp.
    """

    name: str
    length: int
    dyads: np.ndarray
    starts: np.ndarray
    ends: np.ndarray
    span: int


class _Store:
    """Records of int32 columns by chromosome, in memory up to max_values
    values, then spilled to a file of tmp_dir, one file per spill, with the
    offsets of each chromosome's records in it."""

    def __init__(self, n_chroms, columns, tmp_dir=None, max_values=MAX_IN_MEMORY):
        self.columns = columns
        self.buffers = [[] for _ in range(n_chroms)]
        self.counts = np.zeros(n_chroms, dtype=np.int64)
        self.in_memory = 0
        self.max_values = max_values
        self.tmp_dir = tmp_dir
        self.directory = None
        self.spills = []

    def add(self, codes, records):
        """Add the records (one row each, int32 columns) of the chromosomes
        codes, an array of their codes."""
        if not len(codes):
            return
        order = np.argsort(codes, kind="stable")
        codes, records = codes[order], records[order]
        present = np.unique(codes)
        bounds = np.searchsorted(codes, np.append(present, present[-1] + 1))
        for code, start, end in zip(present, bounds[:-1], bounds[1:]):
            self.buffers[code].append(records[start:end])
        self.counts += np.bincount(codes, minlength=len(self.counts))
        self.in_memory += records.size
        if self.in_memory > self.max_values:
            self._spill()

    def _spill(self):
        if self.directory is None:
            self.directory = tempfile.mkdtemp(prefix="hicstuff_dyads_", dir=self.tmp_dir)
        path = os.path.join(self.directory, f"spill{len(self.spills)}.bin")
        offsets = [0]
        with open(path, "wb") as handle:
            for code, parts in enumerate(self.buffers):
                if parts:
                    np.concatenate(parts).astype(np.int32).tofile(handle)
                    offsets.append(offsets[-1] + sum(len(part) for part in parts))
                else:
                    offsets.append(offsets[-1])
                self.buffers[code] = []
        self.spills.append((path, np.array(offsets, dtype=np.int64)))
        self.in_memory = 0

    def get(self, code):
        """The records of a chromosome, an (n, columns) int32 array."""
        parts = []
        for path, offsets in self.spills:
            count = int(offsets[code + 1] - offsets[code])
            if count:
                flat = np.fromfile(
                    path,
                    dtype=np.int32,
                    count=count * self.columns,
                    offset=int(offsets[code]) * self.columns * 4,
                )
                parts.append(flat.reshape(count, self.columns))
        parts += self.buffers[code]
        if not parts:
            return np.zeros((0, self.columns), dtype=np.int32)
        return np.concatenate(parts)

    def close(self):
        """Remove the spilled files."""
        if self.directory is not None:
            shutil.rmtree(self.directory, ignore_errors=True)
            self.directory = None
        self.spills = []


class Dyads:
    """The dyads of a library, chromosome by chromosome: read in one pass,
    then loaded and sorted one chromosome at a time (chromosomes), so that
    memory holds the dyads of one chromosome at most, beside those not yet
    spilled to disk. A context manager: closing it removes the spilled files.

    Attributes
    ----------
    lengths : dict
        The length of each chromosome, in the order of the genome.
    total : int
        The dyads, on every chromosome.
    shift : int or None
        The shift of the 5' ends of a pairs file, in bp; None for fragments.
    fragment_sizes : tuple of int or None
        The sizes of the fragments of a BAM file kept, in bp; None for pairs.
    """

    def __init__(self, lengths, store, shift=None, fragment_sizes=None):
        self.lengths = dict(lengths)
        self._store = store
        self.shift = shift
        self.fragment_sizes = fragment_sizes

    @property
    def total(self):
        return int(self._store.counts.sum())

    def chromosomes(self):
        """Each chromosome of lengths, in order, its dyads loaded and sorted
        (Chromosome); one without dyads has empty arrays."""
        for code, (name, length) in enumerate(self.lengths.items()):
            records = self._store.get(code).astype(np.int64)
            if self.shift is not None:
                # The dyad of each mate, before it is clipped to the chromosome:
                # the 2h + 1 bp about it are the DNA its nucleosome protects
                centres = np.sort(records[:, 0])
                starts, ends = centres - self.shift, centres + self.shift + 1
                span = 2 * self.shift + 1
            else:
                order = np.argsort(records[:, 0], kind="stable")
                starts = records[order, 0]
                ends = starts + records[order, 1]
                centres = np.sort(starts + (records[:, 1] - 1) // 2)
                span = int(records[:, 1].max()) if len(records) else 0
            yield Chromosome(
                name=name,
                length=int(length),
                dyads=np.clip(centres, 0, max(int(length) - 1, 0)),
                starts=starts,
                ends=ends,
                span=span,
            )

    def describe(self):
        """What the dyads are, as the BED file's second header line says it
        (key=value) and the log's line about them (h = ... bp)."""
        if self.shift is not None:
            return f"nucleosome_shift_bp={self.shift}", f"h = {self.shift} bp"
        low, high = self.fragment_sizes or FRAGMENT_SIZES
        return f"fragment_sizes_bp={low},{high}", f"fragments of {low} to {high} bp"

    def close(self):
        self._store.close()

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()


def dyads_from_pairs(
    pairs_file, shift, lengths=None, tmp_dir=None, chunksize=1_000_000, max_in_memory=None
):
    """The dyads of the nucleosomes of a Micro-C library: the 5' end of each
    mate of its pairs, moved shift bp along its strand.

    The dyad of a mate whose 1-based 5' end is pos is ``(pos - 1) + shift`` on
    the forward strand and ``(pos - 1) - shift`` on the reverse strand,
    clipped to the chromosome. Every mate counts, of cis and trans pairs
    alike.

    Parameters
    ----------
    pairs_file : str
        A pairs file of 5' ends, as mapping mode 5spm writes them, plain or
        compressed with gzip.
    shift : int
        The shift, in bp: h, the distance from the 5' end of a mate to its
        nucleosome's dyad.
    lengths : dict
        The length of each chromosome, in the order of the genome; by default,
        the file's ``#chromsize`` lines. The mates on a chromosome it does not
        name are left out, with a warning.
    tmp_dir : str
        Where the dyads are spilled once there are more than max_in_memory;
        by default the system's temporary directory.
    chunksize : int
        The pairs read at a time.
    max_in_memory : int
        The dyads kept in memory before they are spilled; MAX_IN_MEMORY by
        default.

    Returns
    -------
    Dyads

    Raises
    ------
    ValueError
        If no chromosome has a length: a pairs file without ``#chromsize``
        lines, and lengths not given.
    """
    lengths = hmn.read_chromsizes(pairs_file) if lengths is None else dict(lengths)
    if not lengths:
        raise ValueError(
            f"{pairs_file} has no #chromsize lines: the length of each chromosome is needed."
        )
    codes = {name: code for code, name in enumerate(lengths)}
    store = _Store(len(lengths), 1, tmp_dir, max_in_memory or MAX_IN_MEMORY)
    unknown = 0
    for chunk in hmn.pairs_chunks(pairs_file, chunksize=chunksize):
        for mate in "12":
            code = chunk["chr" + mate].map(codes).to_numpy(dtype=float, na_value=-1.0)
            known = code >= 0
            unknown += int((~known).sum())
            pos = chunk["pos" + mate].to_numpy(dtype=np.int64)[known] - 1
            forward = chunk["strand" + mate].to_numpy()[known] == "+"
            dyads = np.where(forward, pos + shift, pos - shift)
            store.add(code[known].astype(np.int64), dyads.astype(np.int32).reshape(-1, 1))
    if unknown:
        logger.warning(
            "%d mates on chromosomes without a length are left out of the nucleosomes.", unknown
        )
    return Dyads(lengths, store, shift=int(shift))


#: The flags of the records a BAM's fragments are read from: unmapped,
#: reverse, secondary, QC-failed, duplicate or supplementary.
_LEFT_OUT_FLAGS = 0x4 | 0x10 | 0x100 | 0x200 | 0x400 | 0x800
_PROPER_PAIR = 0x2


def dyads_from_bam(bam, sizes=FRAGMENT_SIZES, tmp_dir=None, max_in_memory=None, batch=1_000_000):
    """The dyads of the nucleosomes of a paired-end MNase-seq library, and
    the fragments they are the centres of, from a BAM file.

    Each fragment counts once, from the forward mate of its proper pair, as
    deepTools' bamCoverage --MNase reads it: a primary record, mapped, in a
    proper pair (0x2), on the forward strand, neither a duplicate (0x400) nor
    QC-failed (0x200), whose template length L is positive. Its fragment is
    ``[start, start + L)``, from its reference start, and its dyad
    ``start + (L - 1) // 2``: the central base of an odd fragment, the left
    one of the two central bases of an even one.

    Parameters
    ----------
    bam : str
        The BAM file (or SAM, or CRAM), sorted or not; it needs no index.
    sizes : tuple of int
        The fragments kept: L from sizes[0] to sizes[1], both included.
    tmp_dir : str
        Where the fragments are spilled (see dyads_from_pairs).
    max_in_memory : int
        The values kept in memory before they are spilled, two per fragment;
        MAX_IN_MEMORY by default.
    batch : int
        The fragments gathered before they are stored.

    Returns
    -------
    Dyads
    """
    import pysam

    low, high = (int(size) for size in sizes)
    with pysam.AlignmentFile(str(bam), "r") as handle:
        lengths = dict(zip(handle.references, handle.lengths))
        store = _Store(len(lengths), 2, tmp_dir, max_in_memory or MAX_IN_MEMORY)
        codes, starts, sizes_ = [], [], []
        for read in handle.fetch(until_eof=True):
            flag = read.flag
            if flag & _LEFT_OUT_FLAGS or not flag & _PROPER_PAIR:
                continue
            size = read.template_length
            if size < low or size > high or size <= 0:
                continue
            codes.append(read.reference_id)
            starts.append(read.reference_start)
            sizes_.append(size)
            if len(codes) >= batch:
                _store_fragments(store, codes, starts, sizes_)
                codes, starts, sizes_ = [], [], []
        _store_fragments(store, codes, starts, sizes_)
    return Dyads(lengths, store, fragment_sizes=(low, high))


def _store_fragments(store, codes, starts, sizes):
    if codes:
        records = np.column_stack([starts, sizes]).astype(np.int32)
        store.add(np.asarray(codes, dtype=np.int64), records)


# ---------------------------------------------------------------------------
# The tracks
# ---------------------------------------------------------------------------


def interval_coverage(starts, ends, length, start=0, end=None):
    """The coverage of half-open intervals [starts, ends), clipped to a
    chromosome of length bp, over [start, end) of it: an int64 array of
    end - start counts, from a difference array."""
    end = length if end is None else end
    starts = np.clip(np.asarray(starts, dtype=np.int64), start, end) - start
    ends = np.clip(np.asarray(ends, dtype=np.int64), start, end) - start
    size = end - start
    diff = np.bincount(starts, minlength=size + 1) - np.bincount(ends, minlength=size + 1)
    return np.cumsum(diff[:size])


def positions_track(dyads, length, start=0, end=None):
    """The positions of the nucleosomes over [start, end) of a chromosome of
    length bp: the dyads whose 40 bp, [dyad - 20, dyad + 20), cover each bp,
    in counts."""
    dyads = np.asarray(dyads, dtype=np.int64)
    half = POSITION_WIDTH // 2
    return interval_coverage(dyads - half, dyads + half, length, start, end)


def coverage_track(starts, ends, length, start=0, end=None):
    """The coverage of the DNA the nucleosomes protect over [start, end) of a
    chromosome of length bp, in counts: for Micro-C mates, the 2h + 1 bp about
    each dyad; for MNase-seq, the fragments."""
    return interval_coverage(starts, ends, length, start, end)


# ---------------------------------------------------------------------------
# The calls
# ---------------------------------------------------------------------------


@dataclass
class Calls:
    """The nucleosomes called on a chromosome, or a window of it.

    Attributes
    ----------
    dyads : numpy.ndarray
        Their dyads, 0-based: the peaks of the smoothed counts.
    signal : numpy.ndarray
        The positions track at each dyad, scaled (in CPM).
    prominence : numpy.ndarray
        The prominence of each peak of the smoothed counts, within
        PROMINENCE_REACH bp on either side.
    peak_to_flank : numpy.ndarray
        The mean of the positions track over CENTRE about each dyad, over
        its mean over FLANKS; NaN when the flanks are 0.
    fuzziness : numpy.ndarray
        The width of each peak of the smoothed counts at half its prominence,
        in bp.
    """

    dyads: np.ndarray
    signal: np.ndarray
    prominence: np.ndarray
    peak_to_flank: np.ndarray
    fuzziness: np.ndarray

    def __len__(self):
        return len(self.dyads)

    def take(self, kept, offset=0):
        """The calls kept (a mask or indices), their dyads moved by offset."""
        return Calls(
            dyads=self.dyads[kept] + offset,
            signal=self.signal[kept],
            prominence=self.prominence[kept],
            peak_to_flank=self.peak_to_flank[kept],
            fuzziness=self.fuzziness[kept],
        )

    @classmethod
    def concatenate(cls, parts):
        """Calls of several windows, in order, as one."""
        if not parts:
            empty = np.zeros(0)
            return cls(np.zeros(0, dtype=np.int64), empty, empty, empty, empty)
        return cls(
            *(
                np.concatenate([getattr(part, name) for part in parts])
                for name in ("dyads", "signal", "prominence", "peak_to_flank", "fuzziness")
            )
        )


def select_by_distance(peaks, heights, distance=MIN_DISTANCE):
    """The peaks no closer than distance to a higher one kept, as
    scipy.signal.find_peaks keeps them: from the highest down, each peak kept
    removes those closer than distance. Of peaks as high, the first is kept,
    whatever other peaks are given, which scipy leaves to the order of a sort.

    Parameters
    ----------
    peaks : numpy.ndarray
        The peaks, sorted.
    heights : numpy.ndarray
        Their heights.
    distance : int
        In bp.

    Returns
    -------
    numpy.ndarray
        The peaks kept, sorted.
    """
    peaks = np.asarray(peaks)
    if len(peaks) < 2:
        return peaks
    positions = peaks.tolist()
    keep = [True] * len(positions)
    for j in np.lexsort((peaks, -np.asarray(heights))).tolist():
        if not keep[j]:
            continue
        k = j - 1
        while k >= 0 and positions[j] - positions[k] < distance:
            keep[k] = False
            k -= 1
        k = j + 1
        while k < len(positions) and positions[k] - positions[j] < distance:
            keep[k] = False
            k += 1
    return peaks[np.array(keep)]


def _means(track, peaks, *spans):
    """The mean of track over the bp of spans about each peak, (lo, hi) for
    [peak + lo, peak + hi), clipped to the track; 0 where none of them is in
    it."""
    cumulated = np.concatenate([[0.0], np.cumsum(track, dtype=np.float64)])
    total = np.zeros(len(peaks))
    size = np.zeros(len(peaks))
    for lo, hi in spans:
        a = np.clip(peaks + lo, 0, len(track))
        b = np.clip(peaks + hi, 0, len(track))
        total += cumulated[b] - cumulated[a]
        size += b - a
    return np.divide(total, size, out=np.zeros(len(peaks)), where=size > 0)


def call_nucleosomes(counts, positions, scale=1.0, sigma=SIGMA, distance=MIN_DISTANCE):
    """Call the nucleosomes of the counts of dyads per bp of a chromosome, or
    of a window of it.

    The counts are smoothed with a Gaussian of sigma bp (zeros beyond them),
    and their peaks called: the local maxima, a plateau at its middle, of
    which the highest of those closer than distance is kept (see
    select_by_distance). Every peak is kept, with its scores.

    Parameters
    ----------
    counts : numpy.ndarray
        The dyads at each bp, raw.
    positions : numpy.ndarray
        The positions track over the same bp, raw (see positions_track).
    scale : float
        What the positions track is multiplied by for the signal: 1e6 over
        the dyads of the library, for counts per million dyads.
    sigma, distance : int
        In bp.

    Returns
    -------
    Calls
        Their dyads, as indices of counts.
    """
    smooth = gaussian_filter1d(np.asarray(counts, dtype=np.float64), sigma, mode="constant")
    peaks, _ = find_peaks(smooth)
    peaks = select_by_distance(peaks, smooth[peaks], distance)
    if not len(peaks):
        return Calls.concatenate([])
    prominences, left, right = peak_prominences(smooth, peaks, wlen=2 * PROMINENCE_REACH + 1)
    widths = peak_widths(smooth, peaks, rel_height=0.5, prominence_data=(prominences, left, right))
    centre = _means(positions, peaks, CENTRE)
    flank = _means(positions, peaks, *FLANKS)
    ratio = np.full(len(peaks), np.nan)
    np.divide(centre, flank, out=ratio, where=flank > 0)
    return Calls(
        dyads=peaks.astype(np.int64),
        signal=positions[peaks] * scale,
        prominence=prominences,
        peak_to_flank=ratio,
        fuzziness=widths[0],
    )


def _windows(length, window, margin):
    """The windows of a chromosome of length bp: their own bp, [start, end),
    and those they read, margin bp further on either side, within it."""
    if window is None or window >= length:
        yield 0, length, 0, length
        return
    for start in range(0, length, window):
        end = min(start + window, length)
        yield start, end, max(start - margin, 0), min(end + margin, length)


def call_chromosome(chrom, scale=1.0, window=WINDOW, margin=MARGIN):
    """The nucleosomes of a chromosome, called window by window (see
    call_nucleosomes): the same as the whole chromosome at once, with less
    memory.

    Parameters
    ----------
    chrom : Chromosome
    scale : float
        See call_nucleosomes.
    window, margin : int
        In bp; window None calls the whole chromosome at once.

    Returns
    -------
    Calls
        Their dyads, on the chromosome.
    """
    return Calls.concatenate(
        [calls for _, _, calls, _ in _chromosome_windows(chrom, scale, window, margin)]
    )


def _chromosome_windows(chrom, scale, window, margin, coverage=False):
    """For each window of a chromosome: its start, its positions track, its
    calls and its coverage track (None without coverage), in raw counts but
    the signal of the calls."""
    half = POSITION_WIDTH // 2
    dyads = chrom.dyads
    for start, end, read_start, read_end in _windows(chrom.length, window, margin):
        near = dyads[
            np.searchsorted(dyads, read_start - half) : np.searchsorted(dyads, read_end + half)
        ]
        positions = positions_track(near, chrom.length, read_start, read_end)
        within = dyads[np.searchsorted(dyads, read_start) : np.searchsorted(dyads, read_end)]
        counts = np.bincount(within - read_start, minlength=read_end - read_start)
        calls = call_nucleosomes(counts, positions, scale)
        own = (calls.dyads >= start - read_start) & (calls.dyads < end - read_start)
        calls = calls.take(own, offset=read_start)
        covered = None
        if coverage:
            first = np.searchsorted(chrom.starts, start - chrom.span + 1)
            last = np.searchsorted(chrom.starts, end)
            covered = coverage_track(
                chrom.starts[first:last], chrom.ends[first:last], chrom.length, start, end
            )
        yield start, positions[start - read_start : end - read_start], calls, covered


# ---------------------------------------------------------------------------
# The files
# ---------------------------------------------------------------------------


def _runs(values):
    """The runs of equal values of an array, but those of 0: their starts,
    ends and values."""
    if not len(values):
        empty = np.zeros(0, dtype=np.int64)
        return empty, empty, values[:0]
    change = np.flatnonzero(np.diff(values)) + 1
    starts = np.concatenate([[0], change])
    ends = np.concatenate([change, [len(values)]])
    run_values = values[starts]
    kept = run_values != 0
    return starts[kept], ends[kept], run_values[kept]


class BigWigWriter:
    """A bigWig track at 1 bp, written chromosome by chromosome, in the
    order of its header, and window by window: runs of equal value, zeros
    left out. A context manager.

    Parameters
    ----------
    path : str
    lengths : dict
        The length of each chromosome, in the order its entries are added.
    """

    def __init__(self, path, lengths):
        import pyBigWig

        self._numpy = bool(getattr(pyBigWig, "numpy", 0))
        self._bw = pyBigWig.open(str(path), "w")
        self._open = True
        header = [(name, int(length)) for name, length in lengths.items() if length > 0]
        self._bw.addHeader(header)

    def add(self, chrom, start, counts, scale=1.0):
        """Add the bp of a chromosome from start: counts, each multiplied by
        scale."""
        starts, ends, values = _runs(np.asarray(counts))
        if not len(starts):
            return
        starts = starts + int(start)
        ends = ends + int(start)
        values = values.astype(np.float64) * scale
        chroms = [chrom] * len(starts)
        if self._numpy:
            self._bw.addEntries(chroms, starts, ends=ends, values=values)
        else:
            self._bw.addEntries(chroms, starts.tolist(), ends=ends.tolist(), values=values.tolist())

    def close(self):
        if self._open:
            self._bw.close()
            self._open = False

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()


def write_bigwig(path, lengths, tracks, scale=1.0):
    """Write a bigWig track at 1 bp from whole-chromosome tracks.

    Parameters
    ----------
    path : str
    lengths : dict
        The length of each chromosome, in order.
    tracks : dict
        The track of each chromosome, in counts; a chromosome without one
        has no entries.
    scale : float
        What the counts are multiplied by: 1e6 over the dyads, for counts per
        million dyads.
    """
    with BigWigWriter(path, lengths) as writer:
        for name in lengths:
            if name in tracks:
                writer.add(name, 0, tracks[name], scale)


def _format(value):
    """A score of the BED file: 4 significant digits, NA for NaN."""
    return "NA" if math.isnan(value) else f"{value:.4g}"


def bed_score(peak_to_flank):
    """The BED score of a call: 100 times its peak_to_flank, rounded, at most
    1000; 0 for NaN."""
    if math.isnan(peak_to_flank):
        return 0
    return min(1000, int(math.floor(100 * peak_to_flank + 0.5)))


def write_bed(path, calls, lengths, description=None):
    """Write the calls of a library to a BED file (BED6+4).

    Its first line, commented, names the columns (BED_COLUMNS); its second, if
    description is given, says what the dyads are, key=value. Then a line per
    call, in the order of the genome, then of its dyad: CALL_SPAN bp from the
    base before the dyad, [dyad - 1, dyad + 2), clipped to the chromosome;
    its name, nuc1, nuc2, …, in that order; its score (bed_score); no strand
    (``.``); and its signal, prominence, peak_to_flank and fuzziness.

    Parameters
    ----------
    path : str
    calls : dict
        The calls of each chromosome (Calls).
    lengths : dict
        The length of each chromosome, in the order of the genome.
    description : str
        The second header line, without its ``#``.

    Returns
    -------
    int
        The calls written.
    """
    number = 0
    with open(path, "w") as handle:
        handle.write("#" + "\t".join(BED_COLUMNS) + "\n")
        if description:
            handle.write(f"#{description}\n")
        for name, length in lengths.items():
            chrom_calls = calls.get(name)
            if chrom_calls is None or not len(chrom_calls):
                continue
            lines = []
            for dyad, signal, prominence, ratio, width in zip(
                chrom_calls.dyads.tolist(),
                chrom_calls.signal.tolist(),
                chrom_calls.prominence.tolist(),
                chrom_calls.peak_to_flank.tolist(),
                chrom_calls.fuzziness.tolist(),
            ):
                number += 1
                start, end = max(dyad - 1, 0), min(dyad - 1 + CALL_SPAN, int(length))
                lines.append(
                    f"{name}\t{start}\t{end}\tnuc{number}\t{bed_score(ratio)}\t.\t"
                    f"{_format(signal)}\t{_format(prominence)}\t{_format(ratio)}\t"
                    f"{int(math.floor(width + 0.5))}\n"
                )
            handle.writelines(lines)
    return number


def spacing_mode(dyads_by_chrom, spacings=SPACINGS):
    """The spacing of the nucleosomes called: the most frequent distance
    between neighbouring calls of a chromosome, within spacings (both
    included), once their counts at each bp are averaged over 5 bp, weighted
    1, 2, 3, 2, 1; None without such distances."""
    low, high = spacings
    counts = np.zeros(high - low + 1)
    for dyads in dyads_by_chrom:
        gaps = np.diff(np.asarray(dyads, dtype=np.int64))
        gaps = gaps[(gaps >= low) & (gaps <= high)]
        counts += np.bincount(gaps - low, minlength=len(counts))
    if not counts.any():
        return None
    averaged = np.convolve(counts, np.array([1, 2, 3, 2, 1]) / 9, mode="same")
    return int(low + np.argmax(averaged))


@dataclass(frozen=True)
class NucleosomeSummary:
    """The nucleosomes of a library, as the log gives them.

    Attributes
    ----------
    dyads : int
        The dyads read: two per pair of a pairs file, one per fragment of a
        BAM file.
    called : int
        The nucleosomes called.
    genome_bp : int
        The length of the chromosomes, in bp.
    spacing_bp : int or None
        The spacing of the calls (spacing_mode).
    shift : int or None
        The shift of the 5' ends of a pairs file, in bp.
    fragment_sizes : tuple of int or None
        The sizes of the fragments of a BAM file kept, in bp.
    """

    dyads: int
    called: int
    genome_bp: int
    spacing_bp: int | None
    shift: int | None = None
    fragment_sizes: tuple[int, int] | None = None

    @property
    def per_kb(self):
        """The calls per kb of the genome."""
        return 1000 * self.called / self.genome_bp if self.genome_bp else 0.0

    def __str__(self):
        spacing = (
            f"spacing {self.spacing_bp} bp"
            if self.spacing_bp is not None
            else "spacing {}-{} bp: none".format(*SPACINGS)
        )
        if self.shift is not None:
            source = f"h = {self.shift} bp"
        else:
            source = "fragments of {} to {} bp".format(*(self.fragment_sizes or FRAGMENT_SIZES))
        return (
            f"Nucleosomes: {self.dyads} dyads, {self.called} called "
            f"({self.per_kb:.1f} per kb, {spacing}), {source}"
        )


def write_nucleosomes(dyads, positions, calls, coverage=None, window=WINDOW, margin=MARGIN):
    """Write the nucleosomes of a library: their positions track, their
    coverage track and their calls.

    The tracks are in counts per million dyads (CPM), at 1 bp, in bigWig:
    runs of equal value, zeros left out. Each chromosome is read in windows
    of window bp (see call_chromosome).

    Parameters
    ----------
    dyads : Dyads
        The library's dyads (dyads_from_pairs or dyads_from_bam).
    positions : str
        The positions track (positions_track).
    calls : str
        The BED file of the calls (write_bed).
    coverage : str or None
        The coverage track (coverage_track); None writes none.
    window, margin : int
        In bp (see call_chromosome).

    Returns
    -------
    NucleosomeSummary
    """
    total = dyads.total
    scale = 1e6 / total if total else 0.0
    lengths = dyads.lengths
    found = {}
    tracks = [BigWigWriter(positions, lengths)]
    if coverage is not None:
        tracks.append(BigWigWriter(coverage, lengths))
    try:
        for chrom in dyads.chromosomes():
            parts = []
            if len(chrom.dyads):
                windows = _chromosome_windows(chrom, scale, window, margin, coverage is not None)
                for start, positions_counts, window_calls, covered in windows:
                    tracks[0].add(chrom.name, start, positions_counts, scale)
                    if covered is not None:
                        tracks[1].add(chrom.name, start, covered, scale)
                    parts.append(window_calls)
            found[chrom.name] = Calls.concatenate(parts)
    finally:
        for track in tracks:
            track.close()
    description, _ = dyads.describe()
    called = write_bed(calls, found, lengths, description)
    return NucleosomeSummary(
        dyads=total,
        called=called,
        genome_bp=int(sum(lengths.values())),
        spacing_bp=spacing_mode(chrom_calls.dyads for chrom_calls in found.values()),
        shift=dyads.shift,
        fragment_sizes=dyads.fragment_sizes,
    )
