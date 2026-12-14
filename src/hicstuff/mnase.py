"""MNase libraries (Micro-C): the nucleosomes their pairs are read from.

MNase digests the DNA between nucleosomes, and a Micro-C molecule is two
nucleosome-sized fragments, ligated end to end. Each read starts at the outer
MNase cut of its nucleosome and points towards the ligation junction, so that
the 5' end of a mate, as mapping mode 5spm records it, is h bp from the dyad
of its nucleosome, the centre of the DNA it protects: downstream of a mate on
the forward strand (``+``), upstream of one on the reverse strand (``-``).

- :func:`parse_shift` reads ``--nucleosome-shift``: ``default``, its
  default (DEFAULT_SHIFT for an MNase run in mapping mode 5spm, none in other
  runs), ``auto``, ``none`` or a number of bp.
- :func:`estimate_shift` measures h from a pairs file of 5' ends: the strand
  cross-correlation (:func:`strand_cross_correlation`) peaks at F, the
  distance between the 5' ends of the reads on either strand of a
  nucleosome, and h is half of it.
- :func:`shift_records` moves the mates of a chunk of pairs by h towards their
  dyads, by strand, as the pipeline does when it builds a cool matrix. The
  pairs files keep the positions as aligned.
- :class:`PairsQC` gathers what the report of an MNase run shows, in one pass
  over its final pairs: the strand cross-correlation, and the distance law of
  each orientation of the pairs (``++``, ``--``, ``+-``, ``-+``), from which
  :func:`repeat_length`, :func:`convergence` and :func:`inward_excess` read
  the nucleosome repeat length and the excess of inward pairs, which
  unligated fragments of several nucleosomes leave.
"""

import csv
import gzip
import math
from dataclasses import dataclass

import numpy as np
import pandas as pd

# pandas.util.hash_pandas_object, where pandas.util finds it
from pandas.core.util.hashing import hash_pandas_object

#: The nucleases that ``--enzyme`` takes, which cut the genome at no site: it
#: is cut into chunks of NUCLEASE_CHUNK bp for them.
NUCLEASES = ("mnase", "dnase")
NUCLEASE_CHUNK = 100

#: The largest shift ``--nucleosome-shift`` takes, in bp.
MAX_SHIFT = 200
#: The shift of an MNase run in mapping mode 5spm by default, and when the
#: strand cross-correlation does not tell one: half of 146 bp, the distance
#: between the 5' ends of the two reads of a nucleosome, which wraps 147 bp:
#: they are its first and last bases.
DEFAULT_SHIFT = 73
#: The lags searched for F, in bp. The lags below hold a spike from the cuts
#: that both strands share, between nucleosomes, which is not theirs.
SEARCH_LAGS = (80, 220)
#: The F, in bp, that a shift is estimated from; outside, DEFAULT_SHIFT.
VALID_PEAK = (100, 200)
#: The lags of the cross-correlation that the report holds, in bp.
REPORT_LAGS = (0, 400)
#: The read pairs the cross-correlation is measured on, at most: twice as many
#: 5' ends. A library of more is sampled by a hash of the names of the reads,
#: the same pairs whatever the order of the file.
MAX_PAIRS = 5_000_000

#: The orientations of the pairs, as the pairs files write them (the mate
#: first in the genome first), and the names of their columns in the report.
ORIENTATIONS = {"++": "plus_plus", "--": "minus_minus", "+-": "plus_minus", "-+": "minus_plus"}
#: The distances, in bp, that the distance law of each orientation is counted
#: to, at 1 bp.
MAX_DISTANCE = 20_000
#: Where the distance law of each orientation stops in the report, in bp, and
#: the size of its bins.
REPORT_DISTANCE = 2_000
REPORT_BIN = 10
#: How far the four orientations may stray from their mean, and still agree.
AGREEMENT = 0.10
#: The nucleosome repeat lengths searched, in bp.
REPEAT_LENGTHS = (140, 220)

#: The columns of a pairs file that this module reads.
_COLUMNS = ["readID", "chr1", "pos1", "chr2", "pos2", "strand1", "strand2"]


def parse_shift(value):
    """The nucleosome shift ``--nucleosome-shift`` and ``full_pipeline`` take.

    Parameters
    ----------
    value : str or int or None
        ``default``, ``auto``, ``none`` (or None), in any case, or a number of
        bp from 0 to MAX_SHIFT: an int, or its digits. ``default`` is the
        default of ``--nucleosome-shift``, which the pipeline resolves run by
        run: DEFAULT_SHIFT for an MNase run in mapping mode 5spm, none in
        other runs.

    Returns
    -------
    str or int
        ``"default"`` or ``"auto"``, or the shift in bp: 0 for ``none``.

    Raises
    ------
    ValueError
        If value is none of those.

    Examples
    --------
    >>> [parse_shift(v) for v in ("auto", "Default", "None", None, "60", 0)]
    ['auto', 'default', 0, 0, 60, 0]
    """
    if value is None:
        return 0
    if isinstance(value, str):
        word = value.strip().lower()
        if word in ("auto", "default"):
            return word
        if word == "none":
            return 0
        if word.isdigit():
            value = int(word)
    if isinstance(value, (int, np.integer)) and not isinstance(value, bool):
        if 0 <= value <= MAX_SHIFT:
            return int(value)
    raise ValueError(
        f"The nucleosome shift is auto, none or a number of bp from 0 to {MAX_SHIFT}, "
        f"not {value!r}."
    )


def shift_needs_five_prime(shift):
    """Why a shift is refused with pairs that do not record the 5' ends of the
    mates (mapping modes other than 5spm)."""
    return (
        f"A nucleosome shift of {shift} bp moves the 5' end of each mate towards its "
        "nucleosome's dyad, but the positions of '-' mates are their 5' ends in mapping "
        "mode 5spm alone (-m 5spm): the other modes record the leftmost base of each "
        "alignment."
    )


def shift_from_peak(peak):
    """The shift that a strand cross-correlation peaking at peak tells: half
    of it, rounded half up; DEFAULT_SHIFT for a peak outside VALID_PEAK, or
    none (None)."""
    if peak is None or not VALID_PEAK[0] <= peak <= VALID_PEAK[1]:
        return DEFAULT_SHIFT
    return int(math.floor(peak / 2 + 0.5))


# ---------------------------------------------------------------------------
# Reading pairs
# ---------------------------------------------------------------------------


def open_pairs(path):
    """A pairs file, gzipped or not, open for reading as text."""
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def read_chromsizes(pairs_file):
    """The chromosome sizes of a pairs file, from its ``#chromsize:`` lines,
    in their order."""
    sizes = {}
    with open_pairs(pairs_file) as handle:
        for line in handle:
            if not line.startswith("#"):
                break
            if line.startswith("#chromsize:"):
                fields = line.split()
                if len(fields) >= 3:
                    sizes[fields[1]] = int(fields[2])
    return sizes


def pairs_chunks(pairs_file, chunksize=1_000_000):
    """The pairs of a pairs file, plain or compressed with gzip, as
    DataFrames of chunksize pairs: readID, chr1, pos1, chr2, pos2, strand1
    and strand2."""
    header = 0
    with open_pairs(pairs_file) as handle:
        for line in handle:
            if not line.startswith("#"):
                break
            header += 1
    try:
        yield from pd.read_csv(
            pairs_file,
            sep="\t",
            header=None,
            skiprows=header,
            usecols=range(len(_COLUMNS)),
            names=_COLUMNS,
            dtype={"readID": str, "chr1": str, "chr2": str, "strand1": str, "strand2": str},
            quoting=csv.QUOTE_NONE,
            chunksize=chunksize,
        )
    except pd.errors.EmptyDataError:
        return


def _hashes(names):
    """A hash of each read's name: the same in every run and on every
    platform."""
    return hash_pandas_object(names, index=False).to_numpy()


# ---------------------------------------------------------------------------
# The shift
# ---------------------------------------------------------------------------


def shift_records(chunk, shift, lengths, columns=("chrom", "pos", "strand"), suffixes="12"):
    """Move each mate of a chunk of pairs by shift bp towards its dyad: a mate
    on the forward strand downstream, one on the reverse strand upstream,
    kept within its chromosome, from 1 to its length.

    The mates are not ordered again: a pair whose mates cross is left for
    cooler to reflect into the upper triangle, as ``cooler cload pairs``
    does.

    Parameters
    ----------
    chunk : pandas.DataFrame
        The pairs, 1-based, with a chromosome, a position and a strand column
        per mate, named by columns and suffixes (chrom1, pos1, strand1, ...).
    shift : int
        The shift, in bp.
    lengths : dict
        The length of each chromosome; a mate on one it does not name is
        only kept from going below 1.
    columns : tuple of str
        The names of the chromosome, position and strand columns.
    suffixes : str
        The suffixes of the two mates.

    Returns
    -------
    pandas.DataFrame
        The chunk, its positions shifted.
    """
    chrom, pos, strand = columns
    chunk = chunk.copy()
    for mate in suffixes:
        positions = chunk[pos + mate].to_numpy(dtype=np.int64)
        forward = chunk[strand + mate].to_numpy() == "+"
        moved = np.where(forward, positions + shift, positions - shift)
        ends = chunk[chrom + mate].map(lengths).to_numpy(dtype=float, na_value=np.inf)
        # A position already out of its chromosome is left out of it, for
        # cooler to refuse
        low, high = np.minimum(positions, 1), np.maximum(positions, ends)
        chunk[pos + mate] = np.clip(moved, low, high).astype(np.int64)
    return chunk


# ---------------------------------------------------------------------------
# The strand cross-correlation
# ---------------------------------------------------------------------------


def _ends_products(plus, minus, length, lags):
    """For lags k (consecutive, from 0 up), the number of pairs of a 5' end
    on the forward strand at x and one on the reverse strand at x + k, on a
    chromosome of length bp; plus and minus are 1-based positions.

    Sparse ends are matched by searching the sorted positions; dense ones,
    as on a small genome, by products of their counts per position, a window
    of the chromosome at a time.
    """
    lo, hi = int(lags[0]), int(lags[-1])
    out = np.zeros(len(lags), dtype=np.float64)
    if not len(plus) or not len(minus) or length <= 0:
        return out
    plus = np.sort(plus.astype(np.int64))
    minus = np.sort(minus.astype(np.int64))
    matches = len(plus) * len(minus) * (hi - lo + 1) / length
    if matches <= length * len(lags) / 8:
        start = np.searchsorted(minus, plus + lo, side="left")
        stop = np.searchsorted(minus, plus + hi, side="right")
        counts = stop - start
        # Batches of plus ends of about 4 M matches each
        bounds = np.searchsorted(
            np.cumsum(counts), np.arange(1, 1 + counts.sum() // 4_000_000) * 4_000_000
        )
        for idx in np.split(np.arange(len(plus)), bounds):
            n = counts[idx]
            total = int(n.sum())
            if not total:
                continue
            offsets = np.arange(total) - np.repeat(np.cumsum(n) - n, n)
            lags_found = minus[np.repeat(start[idx], n) + offsets] - np.repeat(plus[idx], n)
            out += np.bincount(lags_found - lo, minlength=len(lags))
        return out
    window = 1 << 22
    for begin in range(0, length, window):
        end = min(begin + window, length)
        size = end - begin
        p = plus[(plus > begin) & (plus <= end)] - begin - 1
        m = minus[(minus > begin + lo) & (minus <= end + hi)] - begin - lo - 1
        p_counts = np.bincount(p, minlength=size).astype(np.float64)
        m_counts = np.bincount(m, minlength=size + hi - lo).astype(np.float64)
        for i, k in enumerate(range(lo, hi + 1)):
            out[i] += p_counts @ m_counts[k - lo : k - lo + size]
    return out


def _variance(positions, length):
    """The sum of the squared deviations of the counts of 5' ends per
    position of a chromosome from their mean."""
    if not len(positions) or length <= 0:
        return 0.0
    _, counts = np.unique(positions, return_counts=True)
    return float(np.sum(counts.astype(np.float64) ** 2) - len(positions) ** 2 / length)


class FivePrimeEnds:
    """The 5' ends of the cis pairs of a pairs file, for the strand
    cross-correlation: at most max_pairs pairs, those of the smallest hashes
    of the names of their reads, which also split them in two halves."""

    def __init__(self, max_pairs=MAX_PAIRS):
        self.max_pairs = max_pairs
        self.parts = []
        self.size = 0
        self.threshold = None
        self.codes = {}

    def add(self, chunk):
        """Add the cis pairs of a chunk of pairs (see pairs_chunks)."""
        cis = chunk[chunk.chr1.to_numpy() == chunk.chr2.to_numpy()]
        if not len(cis):
            return
        hashes = _hashes(cis.readID)
        if self.threshold is not None:
            kept = hashes <= self.threshold
            cis, hashes = cis[kept], hashes[kept]
        for name in pd.unique(cis.chr1):
            self.codes.setdefault(name, len(self.codes))
        codes = cis.chr1.map(self.codes).to_numpy(dtype=np.int32)
        self.parts.append(
            (
                hashes,
                codes,
                cis.pos1.to_numpy(dtype=np.int64),
                cis.strand1.to_numpy() == "+",
                cis.pos2.to_numpy(dtype=np.int64),
                cis.strand2.to_numpy() == "+",
            )
        )
        self.size += len(hashes)
        if self.size > self.max_pairs * 3 // 2:
            self._keep_smallest()

    def _keep_smallest(self):
        columns = [np.concatenate(column) for column in zip(*self.parts)]
        if len(columns[0]) > self.max_pairs:
            kept = np.argpartition(columns[0], self.max_pairs - 1)[: self.max_pairs]
            columns = [column[kept] for column in columns]
            self.threshold = columns[0].max()
        self.parts = [tuple(columns)]
        self.size = len(columns[0])

    @property
    def pairs(self):
        """The number of pairs kept."""
        if self.size > self.max_pairs:
            self._keep_smallest()
        return self.size

    def cross_correlation(self, lags, lengths=None):
        """The strand cross-correlation at lags k: the correlation of the
        counts of 5' ends per position on the forward strand at x with those
        on the reverse strand at x + k, centred on their means, chromosome by
        chromosome. The forward ends of half the pairs meet the reverse ends
        of the other half, and the other way round, so that no pair meets its
        own mate; the two correlations are averaged.

        Parameters
        ----------
        lags : array of int
            Consecutive lags, from 0 up, in bp.
        lengths : dict
            The length of each chromosome; the last position of a 5' end on
            one it does not name.

        Returns
        -------
        numpy.ndarray
            The correlation at each lag; zeros without ends.
        """
        lags = np.asarray(lags, dtype=np.int64)
        if not self.pairs:
            return np.zeros(len(lags))
        hashes, codes, pos1, plus1, pos2, plus2 = self.parts[0]
        # The pairs of each chromosome, together
        order = np.argsort(codes, kind="stable")
        bounds = np.flatnonzero(np.diff(codes[order])) + 1
        names = {code: name for name, code in self.codes.items()}
        lengths = lengths or {}
        total = np.zeros((2, len(lags)))
        var_plus, var_minus = np.zeros(2), np.zeros(2)
        for on in np.split(order, bounds):
            ends = np.concatenate([pos1[on], pos2[on]])
            forward = np.concatenate([plus1[on], plus2[on]])
            half = np.tile((hashes[on] & 1).astype(bool), 2)
            length = int(lengths.get(names[codes[on[0]]], ends.max()))
            for plus_half in (0, 1):
                plus = ends[forward & (half == plus_half)]
                minus = ends[~forward & (half != plus_half)]
                products = _ends_products(plus, minus, length, lags)
                # Centred on the means of the counts: what the overlap of the
                # two strands, shorter by k, holds of their products by chance
                products -= len(plus) * len(minus) * (length - lags) / length**2
                total[plus_half] += products
                var_plus[plus_half] += _variance(plus, length)
                var_minus[plus_half] += _variance(minus, length)
        norms = np.sqrt(var_plus * var_minus)
        curves = [t / n if n > 0 else np.zeros(len(lags)) for t, n in zip(total, norms)]
        return (curves[0] + curves[1]) / 2


def peak_lag(lags, correlation, search=SEARCH_LAGS):
    """The lag, within search, at which the correlation, smoothed over 5 bp,
    is highest; None if it is nowhere above 0."""
    lags = np.asarray(lags)
    smooth = np.convolve(correlation, np.ones(5) / 5, mode="same")
    within = (lags >= search[0]) & (lags <= search[1])
    if not within.any() or smooth[within].max() <= 0:
        return None
    return int(lags[within][np.argmax(smooth[within])])


def strand_cross_correlation(pairs_file, lags=None, lengths=None, max_pairs=MAX_PAIRS):
    """The strand cross-correlation of the 5' ends of the cis pairs of a
    pairs file (see FivePrimeEnds.cross_correlation).

    Parameters
    ----------
    pairs_file : str
        A pairs file of 5' ends (mapping mode 5spm), plain or compressed.
    lags : array of int
        Consecutive lags from 0 up, in bp; SEARCH_LAGS by default.
    lengths : dict
        The length of each chromosome; by default, those of the file's
        ``#chromsize`` lines.
    max_pairs : int
        The pairs it is measured on, at most.

    Returns
    -------
    tuple of numpy.ndarray
        The lags, and the correlation at each.
    """
    lags = np.arange(SEARCH_LAGS[0], SEARCH_LAGS[1] + 1) if lags is None else np.asarray(lags)
    ends = FivePrimeEnds(max_pairs)
    for chunk in pairs_chunks(pairs_file):
        ends.add(chunk)
    lengths = read_chromsizes(pairs_file) if lengths is None else lengths
    return lags, ends.cross_correlation(lags, lengths)


@dataclass(frozen=True)
class ShiftEstimate:
    """A nucleosome shift estimated from a library.

    Attributes
    ----------
    shift : int
        The shift, in bp: half of peak, or DEFAULT_SHIFT when peak is None or
        outside VALID_PEAK.
    peak : int or None
        F, where the strand cross-correlation peaks within SEARCH_LAGS; None
        when it is nowhere above 0.
    pairs : int
        The cis pairs it was measured on.
    """

    shift: int
    peak: int | None
    pairs: int

    @property
    def valid(self):
        """Whether the shift is half of the peak, rather than DEFAULT_SHIFT."""
        return self.peak is not None and VALID_PEAK[0] <= self.peak <= VALID_PEAK[1]


def estimate_shift(pairs_file, lengths=None, max_pairs=MAX_PAIRS):
    """Estimate the nucleosome shift h of a Micro-C library, from a pairs file
    of 5' ends (mapping mode 5spm): half of F, the lag between 80 and 220 bp
    at which its strand cross-correlation peaks (strand_cross_correlation).

    Parameters
    ----------
    pairs_file : str
        The pairs: the final ones of a run, its duplicates removed.
    lengths : dict
        The length of each chromosome; by default, those of the file's
        ``#chromsize`` lines.
    max_pairs : int
        The pairs it is measured on, at most.

    Returns
    -------
    ShiftEstimate
    """
    ends = FivePrimeEnds(max_pairs)
    for chunk in pairs_chunks(pairs_file):
        ends.add(chunk)
    lengths = read_chromsizes(pairs_file) if lengths is None else lengths
    lags = np.arange(SEARCH_LAGS[0] - 2, SEARCH_LAGS[1] + 3)
    peak = peak_lag(lags, ends.cross_correlation(lags, lengths))
    return ShiftEstimate(shift=shift_from_peak(peak), peak=peak, pairs=ends.pairs)


# ---------------------------------------------------------------------------
# The report: the nucleosomes of an MNase run
# ---------------------------------------------------------------------------

#: The distances counted at 1 bp: to MAX_DISTANCE, and as far again as a
#: shift of MAX_SHIFT moves a ``+-`` pair.
_COUNTED = MAX_DISTANCE + 2 * MAX_SHIFT + 1


class PairsQC:
    """What the report of an MNase run shows of its pairs, in one pass over
    them: their cis and trans pairs, the 5' ends of a sample of the cis pairs
    (FivePrimeEnds), and the number of cis pairs of each orientation at each
    distance, at 1 bp, as the pairs record them.

    The orientation of a pair is the strands of its mates, the first in the
    genome first: ``+-`` points inwards, ``-+`` outwards.
    """

    def __init__(self, max_pairs=MAX_PAIRS):
        self.ends = FivePrimeEnds(max_pairs)
        self.cis = 0
        self.trans = 0
        self.counts = {
            orientation: np.zeros(_COUNTED, dtype=np.int64) for orientation in ORIENTATIONS
        }

    def add(self, chunk):
        """Add a chunk of pairs (see pairs_chunks)."""
        same = chunk.chr1.to_numpy() == chunk.chr2.to_numpy()
        cis = int(same.sum())
        self.cis += cis
        self.trans += len(chunk) - cis
        self.ends.add(chunk)
        pos1 = chunk.pos1.to_numpy(dtype=np.int64)[same]
        pos2 = chunk.pos2.to_numpy(dtype=np.int64)[same]
        strand1 = chunk.strand1.to_numpy()[same]
        strand2 = chunk.strand2.to_numpy()[same]
        swapped = pos1 > pos2
        first = np.where(swapped, strand2, strand1)
        second = np.where(swapped, strand1, strand2)
        distance = np.abs(pos2 - pos1)
        counted = distance < _COUNTED
        for orientation, counts in self.counts.items():
            on = counted & (first == orientation[0]) & (second == orientation[1])
            counts += np.bincount(distance[on], minlength=_COUNTED)


def shifted_counts(counts, shift):
    """The cis pairs of each orientation at each distance, to MAX_DISTANCE,
    once their mates are moved by shift bp towards their dyads (see
    shift_records), from those of PairsQC.counts.

    ``++`` and ``--`` pairs keep their distance; ``+-`` pairs are 2 shift
    closer, and ``-+`` pairs 2 shift further apart. The ``+-`` pairs closer
    than 2 shift cross, and are ``-+`` pairs at 2 shift less their distance.
    """
    size = MAX_DISTANCE + 1
    twice = 2 * shift
    plus_minus, minus_plus = counts["+-"], counts["-+"]
    shifted = {
        "++": counts["++"][:size].copy(),
        "--": counts["--"][:size].copy(),
        "+-": plus_minus[twice : twice + size].copy(),
    }
    outwards = np.zeros(size, dtype=np.int64)
    outwards[twice:] += minus_plus[: size - twice]
    if twice:
        outwards[1 : twice + 1] += plus_minus[twice - 1 :: -1]
    shifted["-+"] = outwards
    return shifted


def repeat_length(counts, lengths=REPEAT_LENGTHS, span=(100, 1500), window=301, min_power=10):
    """The nucleosome repeat length of a library: the period, within lengths,
    of the ``++`` and ``--`` pairs at distances within span, whose 5' ends are
    as far apart as their dyads, beyond their trend (a moving average over
    window bp).

    The power of each period is that of the counts less their trend, over
    the counts the trend expects: about 1 for counts without a period. None
    when no period reaches min_power, or the pairs are too few.
    """
    same = (counts["++"] + counts["--"]).astype(np.float64)
    distances = np.arange(len(same))
    kernel = np.ones(window)
    trend = np.convolve(same, kernel, mode="same") / np.convolve(
        np.ones(len(same)), kernel, mode="same"
    )
    within = (distances >= span[0]) & (distances <= span[1])
    expected = trend[within].sum()
    if expected < 100:
        return None
    periods = np.arange(lengths[0], lengths[1] + 1)
    waves = np.exp(-2j * np.pi * np.outer(1 / periods, distances[within]))
    power = np.abs(waves @ (same[within] - trend[within])) ** 2 / expected
    best = int(np.argmax(power))
    return int(periods[best]) if power[best] >= min_power else None


def convergence(shifted, agreement=AGREEMENT, start=10, per_decade=10, min_mean=20):
    """The distance from which the four orientations of the pairs agree: in
    every bin from there to MAX_DISTANCE, on a logarithmic scale, each is
    within agreement of their mean, or of 3 standard deviations of a count
    of that mean. Bins of fewer than min_mean pairs on average tell nothing.

    Returns
    -------
    int or None
        The distance in bp; None when the farthest bin with pairs disagrees,
        or no bin has pairs enough.
    """
    stop = len(shifted["++"])
    edges = np.unique(
        np.geomspace(start, stop, int(per_decade * math.log10(stop / start)) + 1).astype(int)
    )
    sums = np.array(
        [np.add.reduceat(shifted[o], edges[:-1]) for o in ORIENTATIONS], dtype=np.float64
    )
    mean = sums.mean(axis=0)
    told = mean >= min_mean
    if not told.any():
        return None
    tolerance = np.maximum(agreement, 3 / np.sqrt(np.maximum(mean, 1)))
    agree = np.all(np.abs(sums - mean) <= tolerance * mean, axis=0) | ~told
    if not agree[np.flatnonzero(told)[-1]]:
        return None
    disagree = np.flatnonzero(~agree)
    return int(edges[disagree[-1] + 1]) if len(disagree) else int(edges[0])


def inward_excess(shifted, below, cis):
    """The ``+-`` pairs closer than below bp beyond the mean of the other
    three orientations, as a percentage of the cis pairs: those that
    unligated spans of nucleosomes leave."""
    if not cis:
        return None
    others = sum(shifted[o][:below].sum() for o in ("++", "--", "-+")) / 3
    return 100 * (shifted["+-"][:below].sum() - others) / cis
