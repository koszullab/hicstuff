"""The restriction enzymes of a Hi-C library, inferred from its reads.

``hicstuff enzyme``, and ``hicstuff cutsite`` and ``hicstuff pipeline``
without ``-e``, read the first read pairs of a library (:data:`READ_PAIRS`) and
look in them for the two marks that a restriction enzyme leaves in a Hi-C
library, whose DNA it cuts, and whose ends are filled in and joined:

- its ligation junction, two of its ends joined once filled in: ``GATCGATC``
  for DpnII (``^GATC``), ``GANTANTC`` for HinfI (``G^ANTC``). A read crosses
  one where its fragment was joined to another;
- its cut site at the start of a read, an end filled in (``GATC`` for DpnII,
  ``ANTC`` for HinfI): a read that starts at an end left unjoined (a dangling
  end), or at a junction where the reads were cut already, as
  ``hicstuff cutsite`` cuts them.

Each mark is counted, and compared with the count that the reads' own
composition expects: that of a Markov chain of order 2 over their bases, which
keeps their 3-mers. An enzyme is the library's when either of its marks is at
least :data:`MIN_ENRICHMENT` times as frequent as expected, in at least
:data:`MIN_COUNT` distinct sequences: a junction with the :data:`_FLANK`
bases on each side of it, a read's first :data:`_HEAD` bases. The copies of
one locus, its PCR duplicates or a repeat, are one sequence, and make no
enzyme in a small sample; junctions, whose two sides vary, are each one.
Beside an enzyme that is, an enzyme is the library's too when both its marks
are at least :data:`MIN_BOTH_ENRICHMENT` times as frequent as expected, in as
many distinct sequences: as HinfI is beside DpnII in an Arima library. Its
marks are of fewer definite bases (``GANTANTC`` and ``ANTC``, 6 and 3, against
DpnII's 8 and 4), which chance makes many more of, and a second enzyme leaves
fewer of its own. Of two enzymes whose marks hold one another, as BglII's
junction ``AGATCGATCT`` holds DpnII's ``GATCGATC``, the longer is the
library's only where its marks are most of the shorter's
(:data:`NESTED_SHARE`): otherwise they are the shorter's, which chance
flanked.

The enzymes tested are those of Hi-C and 3C protocols (:data:`PANEL`) by
default, or every commercial enzyme Biopython knows that cuts inside its
site and leaves a 5' overhang, which the fill-in turns into a junction (all):
one per site and cut, with its isoschizomers beside it. An enzyme that leaves
a 3' overhang, or blunt ends, leaves no junction of its own: it is not tested.

:func:`infer` gathers the inference into the sections and tables of a report
of chromokit's kit (:class:`Inference`), which :func:`write_report` writes
for ``hicstuff enzyme`` and ``hicstuff cutsite``, and which the report of a
pipeline run holds when the run inferred its enzymes.
"""

import functools
import itertools
import logging
import math
import os
import re
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from hicstuff import __version__

logger = logging.getLogger("hicstuff")

#: The read pairs read from the start of the files, by default.
READ_PAIRS = 1_000_000

#: The enzymes tested by default: those of Hi-C and 3C protocols, one per site
#: and cut. DpnII stands for MboI and Sau3AI, HpaII for MspI, CviQI for Csp6I.
PANEL = (
    "DpnII",
    "HinfI",
    "DdeI",
    "MseI",
    "MluCI",
    "HpaII",
    "CviQI",
    "BfaI",
    "CviAII",
    "FatI",
    "HindIII",
    "NcoI",
    "BglII",
    "BamHI",
    "EcoRI",
)

#: How many times as frequent as the reads' composition expects a mark of an
#: enzyme must be for the enzyme to be the library's.
MIN_ENRICHMENT = 4.0

#: How many times as frequent as the reads' composition expects both marks of
#: an enzyme must be, each in MIN_COUNT distinct sequences, for the enzyme to
#: be the library's beside an enzyme that is (see _call). In the Arima
#: libraries of 2x35 bp reads it was set on, HinfI's two marks were 2.2 to 2.9
#: times as frequent as expected, beside DpnII; no other enzyme of PANEL had
#: both above 1.05.
MIN_BOTH_ENRICHMENT = 2.0

#: In how many distinct sequences, at least, a mark must be seen for its
#: enzyme to be the library's (see _contexts and _starting).
MIN_COUNT = 20

#: The share of the marks of an enzyme that the marks holding them, those of
#: an enzyme of a longer site, must be for the latter to be the library's.
NESTED_SHARE = 0.5

#: The seed size of hicstuff cutsite, for what it would cut by default.
SEED_SIZE = 20

#: The version of the format of the report of hicstuff enzyme: a key, a
#: column, a unit or a MultiQC column that changes, or goes, raises it.
FORMAT_VERSION = 1

#: Where the report's keys are documented.
DOCS = "https://koszullab.github.io/hicstuff/formats/#the-enzyme-report"

#: The page of the report of hicstuff enzyme, which extends the kit's base.
TEMPLATE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "templates", "enzyme.html.j2")

#: hicstuff enzyme's columns in MultiQC's General Statistics table, which are
#: also the cards of its page: (key, section, pconfig).
MQC_COLUMNS = (
    (
        "junction_reads_pct",
        "enzyme",
        {
            "title": "Junctions",
            "description": "Share of the reads with a ligation junction of the enzymes found",
            "suffix": "%",
            "min": 0,
            "max": 100,
            "format": "{:,.2f}",
        },
    ),
    (
        "site_start_reads_pct",
        "enzyme",
        {
            "title": "Cut-site starts",
            "description": "Share of the reads that start at a cut site of the enzymes found",
            "suffix": "%",
            "min": 0,
            "max": 100,
            "format": "{:,.2f}",
        },
    ),
)

#: The tables of an inference, in a report: the candidates, the junctions
#: between two enzymes found, the reads by their number of junctions, and
#: where the junctions are in the reads.
TABLES = (
    "enzyme_candidates",
    "enzyme_hybrids",
    "enzyme_junctions_per_read",
    "enzyme_junction_positions",
)

#: The bases of IUPAC's codes.
_IUPAC = {
    "A": "A",
    "C": "C",
    "G": "G",
    "T": "T",
    "N": "ACGT",
    "W": "AT",
    "S": "CG",
    "R": "AG",
    "Y": "CT",
    "K": "GT",
    "M": "AC",
    "B": "CGT",
    "D": "AGT",
    "H": "ACT",
    "V": "ACG",
}
_COMPLEMENT = str.maketrans("ACGTNWSRYKMBDHV", "TGCANWSYRMKVHDB")

#: Bases at the start of a read left out of its composition: the reads that
#: start at a cut site would weigh on it.
_SKIP_START = 8

#: The reads, from the first, whose composition is the reads'.
_COMPOSITION_READS = 200_000

#: The bases of a read's start kept to find the cut sites reads start at,
#: and to tell apart the reads that start at one. The page's note on the
#: candidates (templates/enzyme_sections.html.j2) states it, and _FLANK.
_HEAD = 16

#: The bases on each side of a junction that tell it apart from another.
_FLANK = 8

#: The number of bins, at most, of the junctions' positions in the reads.
_POSITION_BINS = 50

#: The reads by their number of junctions: 0 to 3, then 4 or more.
_MOST_JUNCTIONS = 4

#: The base of each byte: A, C, G, T as 0 to 3, any other as 4.
_CODES = np.full(256, 4, dtype=np.uint8)
for _code, _base in enumerate(b"ACGT"):
    _CODES[_base] = _code


def _reverse_complement(seq):
    return seq.translate(_COMPLEMENT)[::-1]


def _regex(seq):
    """A sequence of IUPAC's codes as a regular expression of its bases."""
    return "".join(base if base in "ACGT" else f"[{_IUPAC[base]}]" for base in seq)


def _either(seqs):
    """A regular expression, as bytes, that matches any of seqs."""
    return re.compile("|".join(_regex(seq) for seq in seqs).encode())


def _expand(seq):
    """The sequences of bases a sequence of IUPAC's codes stands for."""
    return ["".join(bases) for bases in itertools.product(*(_IUPAC[base] for base in seq))]


@dataclass(frozen=True)
class Candidate:
    """An enzyme the reads are tested for.

    Attributes
    ----------
    name : str
        Its name, as Biopython and ``-e`` write it.
    site : str
        Its site and cuts, as Biopython writes them: N^GATC_N for DpnII, ^
        the cut of the top strand, _ that of the bottom one.
    left : str
        The end, once filled in, of the DNA left of a cut: the site up to the
        bottom strand's cut (GATC for DpnII, GANT for HinfI).
    right : str
        The end, once filled in, of the DNA right of a cut: the site from the
        top strand's cut (GATC for DpnII, ANTC for HinfI).
    isoschizomers : tuple of str
        The other commercial enzymes of its site and cuts.
    """

    name: str
    site: str
    left: str
    right: str
    isoschizomers: tuple = ()

    @property
    def junctions(self):
        """Its ligation junction, two of its ends joined, on either strand."""
        return _strands([self.left + self.right])

    @property
    def starts(self):
        """Its ends, as a read that starts at one reads them."""
        return tuple(sorted({self.right, _reverse_complement(self.left)}))


def _strands(seqs):
    """seqs and their reverse complements, each once, in order."""
    return tuple(sorted({*seqs, *(_reverse_complement(seq) for seq in seqs)}))


def _cuts_known(enzyme):
    """Whether Biopython knows where a Biopython enzyme cuts: not where its
    cuts are None."""
    return isinstance(enzyme.fst5, int) and isinstance(enzyme.fst3, int)


def _ends(enzyme):
    """The filled-in ends of a Biopython enzyme, (left, right), or None if it
    leaves no 5' overhang inside its site, or its cuts are unknown."""
    if not _cuts_known(enzyme):
        return None
    size, top = enzyme.size, enzyme.fst5
    bottom = size + enzyme.fst3
    if not 0 <= top < bottom <= size:
        return None
    return enzyme.site[:bottom], enzyme.site[top:]


@functools.cache
def _commercial():
    """Biopython's commercial enzymes that leave a 5' overhang inside their
    site, by their site and cuts, as Biopython writes them."""
    from Bio.Restriction import CommOnly

    groups = {}
    for enzyme in CommOnly:
        if _ends(enzyme) is not None:
            groups.setdefault(enzyme.elucidate(), []).append(str(enzyme))
    return {site: tuple(sorted(names)) for site, names in groups.items()}


def candidate(name):
    """The enzyme name, as the reads are tested for it.

    Raises
    ------
    ValueError
        If Biopython knows no enzyme of that name, nor where it cuts, or if
        it leaves no 5' overhang inside its site, which the fill-in would
        turn into a junction.
    """
    from Bio import Restriction

    enzyme = getattr(Restriction, name, None)
    if enzyme is None or not isinstance(enzyme, Restriction.Restriction.RestrictionType):
        raise ValueError(f"{name} is not a restriction enzyme Biopython knows.")
    if not _cuts_known(enzyme):
        raise ValueError(
            f"Biopython does not know where {name} ({enzyme.site}) cuts, which its junction needs."
        )
    ends = _ends(enzyme)
    if ends is None:
        raise ValueError(
            f"{name} ({enzyme.elucidate()}) leaves no 5' overhang inside its site, "
            "which the fill-in of Hi-C would turn into a ligation junction."
        )
    site = enzyme.elucidate()
    others = tuple(other for other in _commercial().get(site, ()) if other != name)
    return Candidate(name, site, *ends, isoschizomers=others)


def candidates(which="hic"):
    """The enzymes to test the reads for.

    Parameters
    ----------
    which : str or list of str
        hic, the enzymes of PANEL; all, every commercial enzyme Biopython
        knows that cuts inside its site and leaves a 5' overhang, one per
        site and cuts, named after the enzyme of PANEL of that site if there
        is one, else after the first by name; or names, as a list or
        separated by commas.

    Returns
    -------
    list of Candidate

    Raises
    ------
    ValueError
        If a name is not an enzyme the reads can be tested for (see
        candidate), or if it names no enzyme.
    """
    if isinstance(which, str) and which.lower() == "hic":
        return [candidate(name) for name in PANEL]
    if isinstance(which, str) and which.lower() == "all":
        found = []
        for names in _commercial().values():
            preferred = [name for name in names if name in PANEL]
            found.append(candidate(preferred[0] if preferred else names[0]))
        return sorted(found, key=lambda enzyme: enzyme.name)
    names = which.split(",") if isinstance(which, str) else list(which)
    names = [name.strip() for name in names if name.strip()]
    if not names:
        raise ValueError("No enzyme to test the reads for.")
    found, sites = [], set()
    for name in names:
        enzyme = candidate(name)
        # Isoschizomers are one candidate: their marks are the same
        if enzyme.site not in sites:
            sites.add(enzyme.site)
            found.append(enzyme)
    return found


# ---------------------------------------------------------------------------
# The reads
# ---------------------------------------------------------------------------


@dataclass
class Sample:
    """The first reads of a library, as the inference reads them.

    Attributes
    ----------
    files : tuple
        The files of R1, then of R2 (an empty tuple for single-end reads).
    buffers : tuple of bytearray
        The sequences of each mate's reads, in capitals, one per line.
    lengths : tuple of numpy.ndarray
        The length of each mate's reads.
    heads : tuple of bytes
        The first bases of each mate's reads, one read per line.
    """

    files: tuple
    buffers: tuple
    lengths: tuple
    heads: tuple

    @property
    def paired(self):
        """Whether the reads are pairs."""
        return len(self.buffers) == 2

    @property
    def read_pairs(self):
        """The number of read pairs, or of reads when they are single-end."""
        return len(self.lengths[0])

    @property
    def reads(self):
        """The number of reads, of both mates."""
        return sum(len(lengths) for lengths in self.lengths)

    @functools.cached_property
    def offsets(self):
        """The offset of each read of each mate in its buffer."""
        return tuple(
            np.concatenate(([0], np.cumsum(lengths[:-1] + 1))).astype(np.int64)
            for lengths in self.lengths
        )


def _files(value):
    if value is None:
        return ()
    if isinstance(value, (str, os.PathLike)):
        return (os.fspath(value),)
    return tuple(os.fspath(path) for path in value)


def _read_mate(paths, n):
    """The sequences of the first n reads (all, for n None) of the FASTQ
    files paths, read one after the other: one per line, in capitals, their
    lengths, and their first bases."""
    import hicstuff.cutsite as hcc

    buffer, heads, lengths = bytearray(), bytearray(), []
    for path in paths:
        if n is not None and len(lengths) >= n:
            break
        with hcc._open_fastq(path) as handle:
            for _, seq, _ in hcc._fastq_records(handle, path):
                seq = seq.upper()
                buffer += seq
                buffer += b"\n"
                heads += seq[:_HEAD]
                heads += b"\n"
                lengths.append(len(seq))
                if n is not None and len(lengths) >= n:
                    break
    return buffer, bytes(heads), np.array(lengths, dtype=np.int64)


def read_sample(forward, reverse=None, n=READ_PAIRS):
    """The first n read pairs of a library, or reads of single-end reads.

    Parameters
    ----------
    forward : str or list of str
        The FASTQ file of R1, plain or gzipped, or its files, read one after
        the other.
    reverse : str or list of str
        The FASTQ file of R2, or its files; None for single-end reads.
    n : int
        The read pairs to read, from the start of the files; 0 or None reads
        them all. Of files of R1 and R2 of different lengths, the pairs of
        the shorter are read.

    Returns
    -------
    Sample

    Raises
    ------
    ValueError
        If a file is not FASTQ, or the files of a mate hold no read.
    """
    n = n or None
    files = (_files(forward), _files(reverse))
    mates = [_read_mate(paths, n) for paths in files if paths]
    for paths, (_, _, lengths) in zip(files, mates, strict=False):
        if not len(lengths):
            raise ValueError(f"No read in {', '.join(paths)}.")
    shortest = min(len(lengths) for _, _, lengths in mates)
    if any(len(lengths) != shortest for _, _, lengths in mates):
        logger.warning(
            "R1 and R2 do not hold as many reads: their first %d read pairs are read.", shortest
        )
        mates = [_shortened(mate, shortest) for mate in mates]
    return Sample(
        files=files if files[1] else files[:1],
        buffers=tuple(buffer for buffer, _, _ in mates),
        lengths=tuple(lengths for _, _, lengths in mates),
        heads=tuple(heads for _, heads, _ in mates),
    )


def _shortened(mate, n):
    """The first n reads of a mate, as _read_mate gives it."""
    buffer, heads, lengths = mate
    lengths = lengths[:n]
    end = int(np.sum(lengths + 1))
    head_end = int(np.sum(np.minimum(lengths, _HEAD) + 1))
    return buffer[:end], heads[:head_end], lengths


# ---------------------------------------------------------------------------
# What the reads' composition expects
# ---------------------------------------------------------------------------


class Composition:
    """The composition of reads: a Markov chain of order 2 over their bases,
    which keeps their 3-mers, as their windows of 3 bases without N count
    them (each once more, so that none is impossible)."""

    def __init__(self, counts):
        counts = np.asarray(counts, dtype=float).reshape(4, 4, 4) + 1
        #: The probability of each 3-mer at a position
        self.joint = counts / counts.sum()
        #: The probability of each base after each two
        self.transition = counts / counts.sum(axis=2, keepdims=True)

    @classmethod
    def of(cls, buffers):
        """The composition of the reads of buffers, each a read per line."""
        counts = np.zeros(64, dtype=np.int64)
        for buffer in buffers:
            codes = _CODES[np.frombuffer(buffer, dtype=np.uint8)]
            if len(codes) < 3:
                continue
            valid = (codes[:-2] < 4) & (codes[1:-1] < 4) & (codes[2:] < 4)
            kmers = (codes[:-2].astype(np.int64) * 16 + codes[1:-1] * 4 + codes[2:])[valid]
            counts += np.bincount(kmers, minlength=64)
        return cls(counts)

    def probability(self, seq):
        """The probability that a read holds seq, of IUPAC's codes, at a
        position: the sum over the sequences of bases it stands for."""
        allowed = [
            np.isin(np.arange(4), ["ACGT".index(base) for base in _IUPAC[code]]) for code in seq
        ]
        if len(seq) == 1:
            return float(self.joint.sum(axis=(1, 2))[allowed[0]].sum())
        if len(seq) == 2:
            return float(self.joint.sum(axis=2)[np.ix_(allowed[0], allowed[1])].sum())
        # The probability of the sequence so far, by its last two bases
        last = (
            self.joint
            * allowed[0][:, None, None]
            * allowed[1][None, :, None]
            * allowed[2][None, None, :]
        ).sum(axis=0)
        for bases in allowed[3:]:
            last = np.einsum("ab,abc->bc", last, self.transition) * bases[None, :]
        return float(last.sum())


def _composition(sample):
    """The composition of the first reads of sample, without their first
    bases."""
    per_mate = max(1, _COMPOSITION_READS // len(sample.buffers))
    buffers = []
    for buffer, lengths in zip(sample.buffers, sample.lengths, strict=True):
        end = int(np.sum(lengths[:per_mate] + 1))
        reads = bytes(buffer[:end]).split(b"\n")
        buffers.append(b"\n".join(read[_SKIP_START:] for read in reads))
    return Composition.of(buffers)


# ---------------------------------------------------------------------------
# Counting the marks
# ---------------------------------------------------------------------------


def _windows(lengths, size):
    """The positions of the reads where a sequence of size fits."""
    return int(np.maximum(lengths - size + 1, 0).sum())


def _expected(sample, composition, seqs):
    """The number of times the reads of sample hold one of seqs, as their
    composition expects it."""
    lengths = np.concatenate(sample.lengths)
    return sum(_windows(lengths, len(seq)) * composition.probability(seq) for seq in seqs)


def _matches(sample, regex):
    """Where regex matches the reads of each mate of sample: for each mate,
    the read of each match and its position in the read."""
    found = []
    for mate, buffer in enumerate(sample.buffers):
        at = np.fromiter((match.start() for match in regex.finditer(buffer)), dtype=np.int64)
        starts = sample.offsets[mate]
        reads = np.searchsorted(starts, at, side="right") - 1
        found.append((reads, at - starts[reads]))
    return found


def _contexts(sample, matches, size):
    """The sequences matches (see _matches) are in, each once: a match of size
    bases and the _FLANK bases on each side of it."""
    seen = set()
    for mate, (reads, at) in enumerate(matches):
        buffer = sample.buffers[mate]
        for start in (sample.offsets[mate][reads] + at).tolist():
            seen.add(bytes(buffer[max(0, start - _FLANK) : start + size + _FLANK]))
    return len(seen)


def _starting(sample, seqs):
    """The reads of each mate of sample that start with one of seqs: their
    number, and that of their starts (their first _HEAD bases), each once."""
    regex = re.compile(b"(?m)^(?:" + b"|".join(_regex(seq).encode() for seq in seqs) + b")")
    counts, seen = [], set()
    for heads in sample.heads:
        n = 0
        for match in regex.finditer(heads):
            n += 1
            seen.add(heads[match.start() : heads.find(b"\n", match.start())])
        counts.append(n)
    return counts, len(seen)


def _ratio(observed, expected):
    if not expected:
        return None
    return round(observed / expected, 2)


def _pct(part, whole):
    if part is None or not whole:
        return None
    return 100 * part / whole


@dataclass
class _Marks:
    """The marks of an enzyme in the reads: its junctions, and the reads that
    start at its cut site, which the enrichments compare with what the reads'
    composition expects; each also counted once per sequence it is in (its
    distinct ones)."""

    junctions: int
    distinct_junctions: int
    expected_junctions: float
    junction_reads: int
    starts: int
    distinct_starts: int
    expected_starts: float

    @property
    def junction_enrichment(self):
        return _ratio(self.junctions, self.expected_junctions)

    @property
    def start_enrichment(self):
        return _ratio(self.starts, self.expected_starts)


def _marks(sample, composition, enzyme):
    """Count the marks of enzyme in the reads of sample."""
    found = _matches(sample, _either(enzyme.junctions))
    starts, distinct_starts = _starting(sample, enzyme.starts)
    return _Marks(
        junctions=sum(len(reads) for reads, _ in found),
        distinct_junctions=_contexts(sample, found, len(enzyme.left + enzyme.right)),
        expected_junctions=_expected(sample, composition, enzyme.junctions),
        junction_reads=sum(len(np.unique(reads)) for reads, _ in found),
        starts=sum(starts),
        distinct_starts=distinct_starts,
        expected_starts=sample.reads * sum(composition.probability(seq) for seq in enzyme.starts),
    )


def _passes(distinct, enrichment, at_least=MIN_ENRICHMENT):
    return enrichment is not None and enrichment >= at_least and distinct >= MIN_COUNT


#: The most sequences of bases a site may stand for to be compared with
#: another: a site of more is held by none.
_MOST_EXPANSIONS = 4096


def _stands_for(seq):
    """How many sequences of bases a sequence of IUPAC's codes stands for."""
    return math.prod(len(_IUPAC[base]) for base in seq)


def _holds(longer, shorter):
    """Whether every one of the sequences longer stands for holds one of
    those of shorter."""
    if sum(_stands_for(pattern) for pattern in longer) > _MOST_EXPANSIONS:
        return False
    regex = re.compile("|".join(_regex(seq) for seq in shorter))
    return all(regex.search(seq) for pattern in longer for seq in _expand(pattern))


def _begins(longer, shorter):
    """Whether every one of the sequences longer stands for begins with one of
    those of shorter."""
    if sum(_stands_for(pattern) for pattern in longer) > _MOST_EXPANSIONS:
        return False
    regex = re.compile("|".join(_regex(seq) for seq in shorter))
    return all(regex.match(seq) for pattern in longer for seq in _expand(pattern))


#: The two marks of an enzyme, as _Marks counts them: their count, their
#: distinct sequences, their enrichment, and whether those of an enzyme hold
#: those of another.
_SIGNALS = (
    (
        "junctions",
        "distinct_junctions",
        "junction_enrichment",
        lambda a, b: _holds(a.junctions, b.junctions),
    ),
    ("starts", "distinct_starts", "start_enrichment", lambda a, b: _begins(a.starts, b.starts)),
)


def _passing(enzymes, marks, distinct, enrichment, at_least=MIN_ENRICHMENT):
    """The names of the enzymes whose mark, its distinct sequences and its
    enrichment, passes (at_least, MIN_COUNT)."""
    return {
        enzyme.name
        for enzyme in enzymes
        if _passes(
            getattr(marks[enzyme.name], distinct), getattr(marks[enzyme.name], enrichment), at_least
        )
    }


def _call(enzymes, marks):
    """The enzymes of the library, and, for each enzyme that is not but whose
    marks pass, the enzyme whose marks they are, which explains them.

    An enzyme is the library's when its junctions, or the reads that start at
    its site, pass (MIN_ENRICHMENT, MIN_COUNT); and, beside an enzyme that is,
    when both pass (MIN_BOTH_ENRICHMENT, MIN_COUNT). Of two enzymes, a longer
    whose marks hold those of a shorter, the longer passes only if its marks
    are at least NESTED_SHARE of the shorter's; then the shorter's are its,
    and the shorter does not pass on them."""
    called, explained_by = _nested(enzymes, marks)
    if called:
        # Beside an enzyme found, those whose two marks pass more weakly
        both = set.intersection(
            *(
                _passing(enzymes, marks, distinct, enrichment, MIN_BOTH_ENRICHMENT)
                for _, distinct, enrichment, _ in _SIGNALS
            )
        )
        called, explained_by = _nested(enzymes, marks, both)
    return called, explained_by


def _nested(enzymes, marks, both=frozenset()):
    """The enzymes of the library, and the enzyme that explains each other
    enzyme that passes (see _call). An enzyme passes on a mark that passes
    (MIN_ENRICHMENT, MIN_COUNT), and on both when it is named in both."""
    called, explained_by = set(), {}
    for count, distinct, enrichment, nested in _SIGNALS:
        passing = _passing(enzymes, marks, distinct, enrichment) | both
        explained = {}
        for longer, shorter in itertools.permutations(enzymes, 2):
            if longer.name not in passing or longer.site == shorter.site:
                continue
            if len(longer.left + longer.right) <= len(shorter.left + shorter.right):
                continue
            if not nested(longer, shorter):
                continue
            mine = getattr(marks[longer.name], count)
            theirs = getattr(marks[shorter.name], count)
            if mine >= NESTED_SHARE * theirs:
                # The shorter's marks are the longer's
                explained.setdefault(shorter.name, longer.name)
            else:
                # The longer's marks are the shorter's, flanked by chance
                explained.setdefault(longer.name, shorter.name)
        for name in passing:
            if name in explained:
                explained_by.setdefault(name, explained[name])
            else:
                called.add(name)
    return called, {name: other for name, other in explained_by.items() if name not in called}


def _strength(marks):
    """The larger enrichment of an enzyme's two marks."""
    return max(
        (
            value
            for value in (marks.junction_enrichment, marks.start_enrichment)
            if value is not None
        ),
        default=0.0,
    )


# ---------------------------------------------------------------------------
# The inference
# ---------------------------------------------------------------------------


@dataclass
class Inference:
    """What the reads tell of the enzymes of their library.

    Attributes
    ----------
    enzymes : list of str
        The enzymes found, the strongest first; none when no enzyme stands out.
    section : dict
        The section enzyme of a report: what was read, what was found, and
        the junctions of the enzymes found.
    tables : dict
        The tables of a report (see TABLES), as pandas.DataFrame.
    files : tuple
        The files read: those of R1, then of R2.
    """

    enzymes: list
    section: dict
    tables: dict = field(default_factory=dict)
    files: tuple = ()

    @property
    def found(self):
        """The enzymes found, separated by commas, as -e takes them; None when
        none stands out."""
        return ",".join(self.enzymes) or None


def infer(sample, which="hic", seed_size=SEED_SIZE):
    """Infer the restriction enzymes of a library from its first reads.

    Parameters
    ----------
    sample : Sample
        The first reads of the library (see read_sample).
    which : str or list of str
        The enzymes to test the reads for (see candidates).
    seed_size : int
        The seed size of hicstuff cutsite, for what it would cut.

    Returns
    -------
    Inference
    """
    tested = candidates(which)
    logger.info(
        "Looking for the restriction enzymes of the library in its first %d %s, among %d enzymes.",
        sample.read_pairs,
        "read pairs" if sample.paired else "reads",
        len(tested),
    )
    composition = _composition(sample)
    marks = {enzyme.name: _marks(sample, composition, enzyme) for enzyme in tested}
    called, explained_by = _call(tested, marks)
    by_name = {enzyme.name: enzyme for enzyme in tested}
    found = [by_name[name] for name in sorted(called, key=lambda name: -_strength(marks[name]))]
    unexplained = [enzyme for enzyme in tested if enzyme.name not in explained_by]
    top = max(unexplained or tested, key=lambda enzyme: _strength(marks[enzyme.name]))
    # The junctions hicstuff cutsite would cut the reads at
    matches = _matches(sample, _cutsite_regex(found)) if found else None
    section = {
        "enzymes": ",".join(enzyme.name for enzyme in found) or None,
        "top_candidate": top.name,
        "top_enrichment": round(_strength(marks[top.name]), 2),
        **_sample_section(sample, which, len(tested)),
        **_found_section(sample, found, matches, seed_size),
    }
    tables = {
        "enzyme_candidates": _candidates_table(sample, tested, marks, called, explained_by),
        "enzyme_hybrids": _hybrids_table(sample, composition, found),
        **_junctions_tables(sample, matches),
    }
    return Inference(
        enzymes=[enzyme.name for enzyme in found],
        section=section,
        tables=tables,
        files=sample.files,
    )


def _cutsite_regex(found):
    """The junctions of the enzymes found, as hicstuff cutsite finds them."""
    import hicstuff.digest as hcd

    names = ",".join(enzyme.name for enzyme in found)
    return re.compile(hcd.gen_enzyme_religation_regex(names).pattern.encode())


def _sample_section(sample, which, tested):
    """What the inference read and tested."""
    lengths = np.concatenate(sample.lengths)
    bases = np.zeros(256, dtype=np.int64)
    for buffer in sample.buffers:
        bases += np.bincount(np.frombuffer(buffer, dtype=np.uint8), minlength=256)
    acgt = int(sum(bases[base] for base in b"ACGT"))
    total = int(lengths.sum())
    return {
        "candidates": which if isinstance(which, str) else ",".join(which),
        "tested": tested,
        "min_enrichment": MIN_ENRICHMENT,
        "min_both_enrichment": MIN_BOTH_ENRICHMENT,
        "min_count": MIN_COUNT,
        "paired": sample.paired,
        "read_pairs": sample.read_pairs if sample.paired else None,
        "reads": sample.reads,
        "bases": total,
        "mean_read_length_bp": round(float(lengths.mean()), 1) if len(lengths) else None,
        "min_read_length_bp": int(lengths.min()) if len(lengths) else None,
        "max_read_length_bp": int(lengths.max()) if len(lengths) else None,
        "gc_pct": _pct(int(bases[ord("G")] + bases[ord("C")]), acgt),
        "n_pct": _pct(total - acgt, total),
    }


def _found_section(sample, found, matches, seed_size):
    """The junctions of the enzymes found (matches, of _cutsite_regex), and
    the reads that start at their cut sites; None for each without an
    enzyme."""
    section = {
        "junction_reads_pct": None,
        "r1_junction_reads_pct": None,
        "r2_junction_reads_pct": None,
        "junction_pairs_pct": None,
        "both_junction_pairs_pct": None,
        "mean_junctions_per_read": None,
        "site_start_reads_pct": None,
        "seed_size_bp": seed_size,
        "cut_reads_pct": None,
        "mean_pieces_per_read": None,
    }
    if not found:
        return section
    per_read = []
    cut = pieces = 0
    for mate, (reads, at) in enumerate(matches):
        lengths = sample.lengths[mate]
        counts = np.bincount(reads, minlength=len(lengths))
        per_read.append(counts)
        n, c = _pieces(lengths, reads, at, seed_size)
        pieces += n
        cut += c
    with_junction = [counts > 0 for counts in per_read]
    starts, _ = _starting(sample, sorted({seq for enzyme in found for seq in enzyme.starts}))
    section.update(
        junction_reads_pct=_pct(sum(int(has.sum()) for has in with_junction), sample.reads),
        r1_junction_reads_pct=_pct(int(with_junction[0].sum()), len(with_junction[0])),
        mean_junctions_per_read=round(sum(int(c.sum()) for c in per_read) / sample.reads, 3)
        if sample.reads
        else None,
        site_start_reads_pct=_pct(sum(starts), sample.reads),
        cut_reads_pct=_pct(cut, sample.reads),
        mean_pieces_per_read=round(pieces / sample.reads, 3) if sample.reads else None,
    )
    if sample.paired:
        r1, r2 = with_junction
        section.update(
            r2_junction_reads_pct=_pct(int(r2.sum()), len(r2)),
            junction_pairs_pct=_pct(int((r1 | r2).sum()), len(r1)),
            both_junction_pairs_pct=_pct(int((r1 & r2).sum()), len(r1)),
        )
    return section


def _pieces(lengths, reads, at, seed_size):
    """The pieces hicstuff cutsite would cut the reads of lengths into, as
    cutsite_read cuts them: 4 bases into each junction (at, in read reads),
    unless a piece would be no longer than seed_size; and the reads it would
    cut, into two pieces or more. A read too short is no piece."""
    kept = lengths + 4 > seed_size
    pieces = int(kept.sum())
    cut = 0
    if not len(reads):
        return pieces, cut
    bounds = np.flatnonzero(np.diff(reads)) + 1
    for read, positions in zip(reads[np.r_[0, bounds]], np.split(at, bounds), strict=True):
        left, n = 0, 0
        for right in [*(int(p) + 4 for p in positions), int(lengths[read]) + 4]:
            if right - left > seed_size:
                n += 1
                left = right
        pieces += n - int(kept[read])
        cut += n > 1
    return pieces, cut


def _candidates_table(sample, tested, marks, called, explained_by):
    """The enzymes tested, those found first, then by the larger enrichment of
    their marks."""
    rows = []
    for enzyme in tested:
        mark = marks[enzyme.name]
        rows.append(
            {
                "enzyme": enzyme.name,
                "site": enzyme.site,
                "junction": ",".join(enzyme.junctions),
                "start": ",".join(enzyme.starts),
                "junctions": mark.junctions,
                "distinct_junctions": mark.distinct_junctions,
                "expected_junctions": round(mark.expected_junctions, 1),
                "junction_enrichment": mark.junction_enrichment,
                "junction_reads_pct": _pct(mark.junction_reads, sample.reads),
                "start_reads": mark.starts,
                "distinct_starts": mark.distinct_starts,
                "expected_start_reads": round(mark.expected_starts, 1),
                "start_enrichment": mark.start_enrichment,
                "start_reads_pct": _pct(mark.starts, sample.reads),
                "called": enzyme.name in called,
                "explained_by": explained_by.get(enzyme.name),
                "isoschizomers": ",".join(enzyme.isoschizomers) or None,
            }
        )
    table = pd.DataFrame(rows, columns=_CANDIDATE_COLUMNS)
    order = sorted(
        range(len(rows)),
        key=lambda i: (
            not rows[i]["called"],
            -_strength(marks[rows[i]["enzyme"]]),
            rows[i]["enzyme"],
        ),
    )
    return table.iloc[order].reset_index(drop=True)


_CANDIDATE_COLUMNS = (
    "enzyme",
    "site",
    "junction",
    "start",
    "junctions",
    "distinct_junctions",
    "expected_junctions",
    "junction_enrichment",
    "junction_reads_pct",
    "start_reads",
    "distinct_starts",
    "expected_start_reads",
    "start_enrichment",
    "start_reads_pct",
    "called",
    "explained_by",
    "isoschizomers",
)
_HYBRID_COLUMNS = (
    "enzymes",
    "junction",
    "junctions",
    "distinct_junctions",
    "expected_junctions",
    "junction_enrichment",
    "junction_reads_pct",
)


def _hybrids_table(sample, composition, found):
    """The junctions between the ends of two enzymes found, which a library
    cut by both holds."""
    rows = []
    for a, b in itertools.combinations(found, 2):
        seqs = _strands([a.left + b.right, b.left + a.right])
        matches = _matches(sample, _either(seqs))
        observed = sum(len(reads) for reads, _ in matches)
        expected = _expected(sample, composition, seqs)
        rows.append(
            {
                "enzymes": f"{a.name}+{b.name}",
                "junction": ",".join(seqs),
                "junctions": observed,
                "distinct_junctions": _contexts(sample, matches, max(len(seq) for seq in seqs)),
                "expected_junctions": round(expected, 1),
                "junction_enrichment": _ratio(observed, expected),
                "junction_reads_pct": _pct(
                    sum(len(np.unique(reads)) for reads, _ in matches), sample.reads
                ),
            }
        )
    return pd.DataFrame(rows, columns=_HYBRID_COLUMNS)


def _junctions_tables(sample, matches):
    """The reads by their number of junctions of the enzymes found (matches,
    of _cutsite_regex; None without an enzyme), and where the junctions are
    in the reads."""
    per_read = pd.DataFrame(columns=["junctions", "reads", "reads_pct"])
    positions = pd.DataFrame(columns=["position_bp", "junctions"])
    if matches is None:
        return {"enzyme_junctions_per_read": per_read, "enzyme_junction_positions": positions}
    counts, at = [], []
    for mate, (reads, where) in enumerate(matches):
        counts.append(np.bincount(reads, minlength=len(sample.lengths[mate])))
        at.append(where)
    counts = np.minimum(np.concatenate(counts), _MOST_JUNCTIONS)
    reads = np.bincount(counts, minlength=_MOST_JUNCTIONS + 1)
    per_read = pd.DataFrame(
        {
            "junctions": [str(n) for n in range(_MOST_JUNCTIONS)] + [f"{_MOST_JUNCTIONS}+"],
            "reads": reads.astype(int),
            "reads_pct": [_pct(int(n), sample.reads) for n in reads],
        }
    )
    longest = int(max((lengths.max() for lengths in sample.lengths if len(lengths)), default=0))
    width = max(1, math.ceil(longest / _POSITION_BINS))
    edges = np.arange(0, longest + width, width)
    histogram = np.bincount(np.concatenate(at) // width, minlength=len(edges))[: len(edges)]
    positions = pd.DataFrame({"position_bp": edges.astype(int), "junctions": histogram.astype(int)})
    return {"enzyme_junctions_per_read": per_read, "enzyme_junction_positions": positions}


# ---------------------------------------------------------------------------
# Its summary, in a log
# ---------------------------------------------------------------------------


def summary(inference):
    """What the inference found, in a few lines for a log: the enzymes found
    and, for each, its marks; or the strongest candidate when none stands
    out."""
    section = inference.section
    read = (
        f"{section['reads']:,} reads"
        if not section["paired"]
        else f"{section['read_pairs']:,} read pairs"
    )
    if not inference.enzymes:
        # Marks frequent enough are of too few sequences: the copies of a few
        few = (
            ", in too few distinct sequences: copies of a few loci, PCR duplicates or a repeat"
            if section["top_enrichment"] >= MIN_ENRICHMENT
            else ""
        )
        return [
            f"No restriction enzyme stands out in the first {read}: none of the "
            f"{section['tested']} tested has a mark at least {MIN_ENRICHMENT:g} times as frequent "
            f"as expected, in at least {MIN_COUNT} distinct sequences. The strongest marks, "
            f"{section['top_candidate']}'s, are {section['top_enrichment']:g} times as frequent{few}."
        ]
    lines = [f"Enzymes inferred from the first {read}: {inference.found}."]
    table = inference.tables["enzyme_candidates"].set_index("enzyme")
    # Those whose marks stand out on their own, and those found beside them
    alone = [name for name in inference.enzymes if _stands_out(table.loc[name])]
    for name in inference.enzymes:
        row = table.loc[name]
        beside = (
            f"; both at least {MIN_BOTH_ENRICHMENT:g} times, beside {', '.join(alone)}"
            if alone and name not in alone
            else ""
        )
        lines.append(
            f"{name} ({row['site']}): its ligation junction in {_shown(row['junction_reads_pct'], '.2f')}% "
            f"of the reads, {_shown(row['junction_enrichment'], 'g')} times as often as expected; reads "
            f"starting at its cut site: {_shown(row['start_reads_pct'], '.2f')}%, "
            f"{_shown(row['start_enrichment'], 'g')} times as often{beside}."
        )
    return lines


def _stands_out(row):
    """Whether the enzyme of a row of the candidates' table has a mark that
    passes on its own (MIN_ENRICHMENT, MIN_COUNT)."""
    return any(_passes(row[distinct], row[enrichment]) for _, distinct, enrichment, _ in _SIGNALS)


def _shown(value, spec):
    """A number of the summary, NA when missing."""
    if value is None or value != value:
        return "NA"
    return format(value, spec)


def log_summary(inference):
    """Log the summary of the inference: a warning when no enzyme stands out."""
    lines = summary(inference)
    for line in lines:
        (logger.info if inference.enzymes else logger.warning)("%s", line)


# ---------------------------------------------------------------------------
# Its report
# ---------------------------------------------------------------------------


def tool():
    """hicstuff enzyme, as its reports name it."""
    from hicstuff._report import Tool

    return Tool(
        name="hicstuff enzyme",
        version=__version__,
        format_version=FORMAT_VERSION,
        columns=MQC_COLUMNS,
        id="hicstuff_enzyme",
        description="The restriction enzymes of the libraries, inferred from their reads: the reads with a junction of the enzymes found, and those that start at their cut sites",
        docs=DOCS,
        template=TEMPLATE,
    )


def report_paths(prefix):
    """The files of the report of hicstuff enzyme for prefix: its report.txt,
    its page and its MultiQC file, <prefix>.enzyme_report.txt,
    <prefix>.enzyme_report.html and <prefix>.enzyme_report_mqc.yaml."""
    return tuple(f"{prefix}.enzyme_report{ending}" for ending in (".txt", ".html", "_mqc.yaml"))


def write_report(inference, prefix, command=None, step="enzyme"):
    """Write the report of an inference at prefix (see report_paths): the
    sample is named after prefix's last part.

    Parameters
    ----------
    inference : Inference
        What infer found.
    prefix : str
        The report's path, without .enzyme_report.txt; its folder is made if
        missing.
    command : str
        The command line that made it, which the report's commands section
        holds under step (enzyme, or cutsite for hicstuff cutsite without
        -e).
    step : str
        What the command ran.

    Returns
    -------
    tuple of str
        Its files: its report.txt, its page and its MultiQC file.
    """
    from hicstuff._report import Report, report_section, write_html, write_mqc, write_txt

    paths = report_paths(prefix)
    for path in paths:
        if os.path.dirname(path):
            os.makedirs(os.path.dirname(path), exist_ok=True)
        if os.path.islink(path):
            os.remove(path)
    sample = os.path.basename(prefix)
    inputs = {mate: ",".join(paths) for mate, paths in zip(("r1", "r2"), inference.files)}
    sections = {"report": report_section(tool(), sample, inputs), "enzyme": inference.section}
    if command:
        sections["commands"] = {step: command}
    report = Report(sections=sections, tables=dict(inference.tables))
    txt, html, mqc = paths
    write_txt(report, txt, tool())
    write_mqc(report, mqc, tool())
    page_inputs = {mate.upper(): paths for mate, paths in inputs.items()}
    write_html(
        report,
        html,
        tool(),
        figures=figures(inference.section, inference.tables),
        links={"files": [os.path.basename(txt), os.path.basename(mqc)]},
        inputs=page_inputs,
    )
    logger.info("The report of the enzymes: %s", ", ".join(paths))
    return paths


def _typed(value):
    """A value of report.txt, read back as text, as the number or the boolean
    it was."""
    if value is None or value in ("true", "false"):
        return None if value is None else value == "true"
    for kind in (int, float):
        try:
            return kind(value)
        except ValueError:
            pass
    return value


def read_inference(sections, tables):
    """An inference as a report holds it, read back by the kit's read_txt
    (sections and tables of text): that of hicstuff enzyme, or the run of a
    pipeline that inferred its enzymes; None for a report that holds none.

    Returns
    -------
    Inference or None
        Its section and tables, their numbers and booleans as such again.
    """
    section = sections.get("enzyme")
    if section is None:
        return None
    section = {key: _typed(value) for key, value in section.items()}
    found = {}
    for name in TABLES:
        if name in tables:
            table = tables[name]
            found[name] = pd.DataFrame(
                [[_typed(value) for value in row] for row in table.itertuples(index=False)],
                columns=table.columns,
            )
    # The files read: those of hicstuff enzyme's report, or of the run's
    report, run = sections.get("report", {}), sections.get("run", {})
    files = tuple(
        tuple(value.split(","))
        for value in (report.get("r1") or run.get("input1"), report.get("r2") or run.get("input2"))
        if value
    )
    enzymes = section.get("enzymes")
    return Inference(
        enzymes=enzymes.split(",") if enzymes else [], section=section, tables=found, files=files
    )


# ---------------------------------------------------------------------------
# Its plots
# ---------------------------------------------------------------------------

_LAYOUT = {"margin": {"l": 60, "r": 20, "t": 30, "b": 50}, "hovermode": "closest"}

#: The candidates the plot of their marks shows, at most: the first of their
#: table.
_PLOTTED = 20


def _numbers(table, columns):
    """table with columns as numbers: a table read back from report.txt holds
    text."""
    table = table.copy()
    for column in columns:
        if column in table:
            table[column] = pd.to_numeric(table[column], errors="coerce")
    return table


def _status(called, explained_by):
    """What a candidate is, in a plot's hover: found, or whose marks its are."""
    if called is True or called == "true":
        return "found"
    if isinstance(explained_by, str) and explained_by:
        return f"the marks of {explained_by}"
    return "not found"


def figures(section, tables):
    """The plots of the inference, as Plotly figures, by the id of their place:
    the marks of the enzymes tested (plot-enzyme-candidates), the reads by
    their number of junctions (plot-enzyme-per-read), and where the junctions
    are in the reads (plot-enzyme-positions); each left out when there is
    nothing to draw. It reads the tables, and the section's
    min_both_enrichment, so that a report read back draws them again."""
    plots = {}
    # The bars of the enrichments: a mark on its own, dashed; both, dotted
    bars = [(MIN_ENRICHMENT, "dash")]
    if section.get("min_both_enrichment") is not None:
        bars.append((section["min_both_enrichment"], "dot"))
    table = tables.get("enzyme_candidates")
    if table is not None and len(table):
        table = _numbers(
            table, ["junction_enrichment", "start_enrichment", "junctions", "start_reads"]
        )
        # In the table's order, the enzymes found first, the first at the top
        table = table.head(_PLOTTED).iloc[::-1]
        statuses = [
            _status(called, explained_by)
            for called, explained_by in zip(table["called"], table["explained_by"], strict=True)
        ]
        # The enzymes found in bold
        names = [
            f"<b>{name}</b>" if status == "found" else name
            for name, status in zip(table["enzyme"], statuses, strict=True)
        ]
        traces = []
        for column, counts, label in (
            ("junction_enrichment", "junctions", "Ligation junctions"),
            ("start_enrichment", "start_reads", "Reads starting at the cut site"),
        ):
            values = [max(value, 0.01) if value == value else None for value in table[column]]
            traces.append(
                {
                    "type": "bar",
                    "orientation": "h",
                    "name": label,
                    "x": values,
                    "y": names,
                    "customdata": [
                        [int(count) if count == count else 0, status]
                        for count, status in zip(table[counts], statuses, strict=True)
                    ],
                    "hovertemplate": f"%{{y}} (%{{customdata[1]}}): {label.lower()}, %{{x:.2f}} times as "
                    "frequent as expected (%{customdata[0]:,})<extra></extra>",
                }
            )
        plots["plot-enzyme-candidates"] = {
            "data": traces,
            "layout": {
                **_LAYOUT,
                "height": max(300, 24 * len(names) + 110),
                "barmode": "group",
                "margin": {"l": 90, "r": 20, "t": 30, "b": 50},
                "legend": {"orientation": "h", "y": 1.08},
                "xaxis": {
                    "title": {"text": "Times as frequent as the reads' composition expects"},
                    "type": "log",
                },
                "shapes": [
                    {
                        "type": "line",
                        "x0": at,
                        "x1": at,
                        "yref": "paper",
                        "y0": 0,
                        "y1": 1,
                        "line": {"dash": dash, "width": 1},
                    }
                    for at, dash in bars
                ],
            },
        }
    per_read = tables.get("enzyme_junctions_per_read")
    if per_read is not None and len(per_read):
        per_read = _numbers(per_read, ["reads", "reads_pct"])
        plots["plot-enzyme-per-read"] = {
            "data": [
                {
                    "type": "bar",
                    "x": per_read["junctions"].astype(str).tolist(),
                    "y": per_read["reads_pct"].tolist(),
                    "customdata": per_read["reads"].fillna(0).astype(int).tolist(),
                    "hovertemplate": "%{x} junctions: %{customdata:,} reads, %{y:.2f}%<extra></extra>",
                }
            ],
            "layout": {
                **_LAYOUT,
                "height": 300,
                "xaxis": {"title": {"text": "Junctions in the read"}, "type": "category"},
                "yaxis": {"title": {"text": "Share of the reads (%)"}, "rangemode": "tozero"},
            },
        }
    positions = tables.get("enzyme_junction_positions")
    if positions is not None and len(positions):
        positions = _numbers(positions, ["position_bp", "junctions"])
        plots["plot-enzyme-positions"] = {
            "data": [
                {
                    "type": "bar",
                    "x": positions["position_bp"].tolist(),
                    "y": positions["junctions"].tolist(),
                    "hovertemplate": "From %{x} bp: %{y:,} junctions<extra></extra>",
                }
            ],
            "layout": {
                **_LAYOUT,
                "height": 300,
                "bargap": 0.05,
                "xaxis": {"title": {"text": "Position of the junction in the read (bp)"}},
                "yaxis": {"title": {"text": "Junctions"}, "rangemode": "tozero"},
            },
        }
    return plots
