#!/usr/bin/env python3

"""Cut the reads at their ligation sites.

A read that spans a ligation junction holds two loci, and may align to
neither. ``cut_ligation_sites`` cuts each read of a pair of FASTQ files at the
ligation sites of the enzymes (``GATCGATC`` for DpnII: the site, filled in and
ligated to itself), 4 bases after the start of each site, and pairs the pieces
again, or not, in one of four modes:

1. "for_vs_rev": each piece of R1 with each piece of R2, the mode of
   ``hicstuff pipeline``.
2. "all": every two pieces of the read pair.
3. "pile": the pieces next to each other in the read pair.
4. "single": none; each piece is written once, as a single-end read, to one
   file. R2 is optional: single-end reads are cut alone.

In modes "all" and "pile", a piece of R1 that a new pair holds as its R2, or a
piece of R2 held as an R1, is reverse complemented, as the other mate would
have read it: each new pair faces as a read pair does.

The reads are read from FASTQ files of 4-line records, plain or gzipped, and
the new reads are written to gzipped FASTQ files. isal decompresses each
file and compresses each new one in a thread of its own, at level 1, while
the reads are cut; most pairs have no ligation site, and are copied whole.

This module contains the following functions:

- cut_ligation_sites
- cutsite_read
- write_pair
"""

import contextlib
import operator
import queue
import re
import sys
import threading

from isal import igzip, igzip_threaded

import hicstuff.digest as hcd
from hicstuff.log import logger

#: The modes of ``cut_ligation_sites``: the pieces it pairs, or "single".
MODES = ("for_vs_rev", "all", "pile", "single")

#: Compression level of the new reads, of isal's 0 to 3: at level 1, isal
#: compresses FASTQ at about 600 MB/s, and better than zlib at its level 1.
_COMPRESS_LEVEL = 1
#: Read pairs cut between two hand-overs of their new reads to the threads
#: that compress them.
_BATCH = 20_000
#: Bytes of a FASTQ file parsed at a time.
_READ_SIZE = 4 << 20
#: The first byte of a line, as an int.
_first_byte = operator.itemgetter(0)
#: The complement of each base, IUPAC's ambiguous ones and lowercase included.
_BASES, _COMPLEMENTS = "ACGTNRYKMSWBDHV", "TGCANYRMKSWVHDB"
_COMPLEMENT = str.maketrans(_BASES + _BASES.lower(), _COMPLEMENTS + _COMPLEMENTS.lower())
_COMPLEMENT_BYTES = bytes.maketrans(
    (_BASES + _BASES.lower()).encode(), (_COMPLEMENTS + _COMPLEMENTS.lower()).encode()
)


def cut_ligation_sites(fq_for, fq_rev, digest_for, digest_rev, enzyme, mode, seed_size, n_cpu=1):
    """Cut the reads of FASTQ files at their ligation sites, and write the
    pieces, paired again or as single-end reads.

    Each new pair keeps the name of its read pair, followed by ``:<i><j>``,
    the numbers of its two pieces, to tell apart the pairs made from one read
    pair. A read pair without a ligation site makes one new pair, of its two
    reads whole. In mode "single", each piece is written once, to digest_for,
    named after its read followed by ``:<mate><k>``, its mate, 1 or 2, and its
    number in it: the pieces of R1, then those of R2, each as sequenced.

    Parameters
    ----------
    fq_for : str
        Path to the R1 FASTQ file, plain or gzipped, of 4-line records.
    fq_rev : str or None
        Path to the R2 FASTQ file, its reads in the same order as those of
        fq_for. In mode "single", None cuts the reads of fq_for alone.
    digest_for : str
        Path to the gzipped FASTQ file of the new pairs' R1 to write, or in
        mode "single" of all the pieces.
    digest_rev : str or None
        Path to the gzipped FASTQ file of the new pairs' R2 to write; unused
        in mode "single".
    enzyme : str
        The restriction enzymes, separated by commas: HpaII,MluCI.
    mode : str
        The pieces paired: "for_vs_rev", "all" or "pile", or "single" (see
        ``MODES``).
    seed_size : int
        A read is cut at a site only when the piece before the site is longer
        than this: the seed size of the aligner, which aligns no shorter read.
        A shorter last piece is dropped.
    n_cpu : int
        Unused: each file is decompressed, or compressed, in a thread of its
        own, whatever its value.

    Raises
    ------
    ValueError
        If mode is not one of ``MODES``, a mode that pairs the pieces lacks
        fq_rev or digest_rev, or a file is not a FASTQ file of 4-line records.
    """
    if mode not in MODES:
        raise ValueError(f"Unknown mode {mode!r}: one of {', '.join(MODES)}.")
    single = mode == "single"
    if not single and (fq_rev is None or digest_rev is None):
        raise ValueError(f"Mode {mode!r} pairs the pieces of read pairs: it needs R2.")
    sites = _bytes_pattern(hcd.gen_enzyme_religation_regex(enzyme))
    paths = [path for path in (fq_for, fq_rev) if path is not None]
    with contextlib.ExitStack() as stack:
        reads = [_fastq_records(stack.enter_context(_open_fastq(path)), path) for path in paths]
        if single:
            out = stack.enter_context(_GzipWriter(digest_for))
            n_reads, n_new = _cut_single(reads, sites, seed_size, out)
        else:
            out_for = stack.enter_context(_GzipWriter(digest_for))
            out_rev = stack.enter_context(_GzipWriter(digest_rev))
            n_reads, n_new = _cut_pairs(*reads, sites, mode, seed_size, out_for, out_rev)

    # Return information on the different pairs created
    logger.info(f"Library used: {' - '.join(paths)}")
    logger.info(f"Number of {'pairs' if fq_rev else 'reads'} before digestion: {n_reads}")
    logger.info(f"Number of {'reads' if single else 'pairs'} after digestion: {n_new}")


def _bytes_pattern(pattern):
    """The regular expression pattern, compiled to search bytes."""
    return re.compile(pattern.pattern.encode())


def _cut_pairs(reads_for, reads_rev, sites, mode, seed_size, out_for, out_rev):
    """Cut the read pairs at their ligation sites, and write the new pairs.

    Parameters
    ----------
    reads_for, reads_rev : iterable of tuple of bytes
        The name, sequence and quality of each read of R1, and of R2.
    sites : re.Pattern
        The ligation sites, as bytes.
    mode : str
        One of ``MODES``.
    seed_size : int
        As cut_ligation_sites's.
    out_for, out_rev : _GzipWriter
        Where to write the new pairs' R1, and R2.

    Returns
    -------
    tuple of int
        The number of read pairs read, and of new pairs written.
    """
    search, finditer = sites.search, sites.finditer
    # A read without a site is one piece, if longer than seed_size - 4
    min_len = seed_size - 4
    # The name of the only pair of a read pair without a site: pieces 0 and 0
    # of R1 and R2, or 0 and 1 of the pair's pieces
    whole = b":00" if mode == "for_vs_rev" else b":01"
    new_for, new_rev = [], []
    add_for, add_rev = new_for.append, new_rev.append
    n_pairs = n_new = 0
    for n_pairs, ((name, seq_for, qual_for), (name_rev, seq_rev, qual_rev)) in enumerate(
        zip(reads_for, reads_rev), 1
    ):
        # Sanity check to be sure all reads are with their mate.
        if name != name_rev:
            _unsorted(name, name_rev)
        site_for = search(seq_for)
        site_rev = search(seq_rev)
        if site_for is None and site_rev is None:
            # Most pairs
            if len(seq_for) > min_len and len(seq_rev) > min_len:
                add_for(b"@%b%b\n%b\n+\n%b\n" % (name, whole, seq_for, qual_for))
                add_rev(b"@%b%b\n%b\n+\n%b\n" % (name, whole, seq_rev, qual_rev))
                n_new += 1
        else:
            n_new += _add_pairs(
                name,
                *_cut(seq_for, qual_for, site_for, finditer, seed_size),
                *_cut(seq_rev, qual_rev, site_rev, finditer, seed_size),
                mode,
                add_for,
                add_rev,
            )
        if n_pairs % _BATCH == 0:
            out_for.write(b"".join(new_for))
            out_rev.write(b"".join(new_rev))
            new_for.clear()
            new_rev.clear()
    out_for.write(b"".join(new_for))
    out_rev.write(b"".join(new_rev))
    return n_pairs, n_new


def _cut_single(reads, sites, seed_size, out):
    """Cut the reads at their ligation sites, and write each piece once, as a
    single-end read named ``<name>:<mate><k>``: the pieces of R1, then those
    of R2, each as sequenced.

    Parameters
    ----------
    reads : list of iterable of tuple of bytes
        The name, sequence and quality of each read of R1, and of R2 if the
        reads are paired.
    sites : re.Pattern
        The ligation sites, as bytes.
    seed_size : int
        As cut_ligation_sites's.
    out : _GzipWriter
        Where to write the new reads.

    Returns
    -------
    tuple of int
        The number of reads, or read pairs, read, and of new reads written.
    """
    search, finditer = sites.search, sites.finditer
    min_len = seed_size - 4
    new = []
    add = new.append
    n_reads = n_new = 0
    for n_reads, mates in enumerate(zip(*reads), 1):
        name = mates[0][0]
        if len(mates) > 1 and mates[1][0] != name:
            _unsorted(name, mates[1][0])
        for mate, (_, seq, qual) in enumerate(mates, 1):
            site = search(seq)
            if site is None:
                # Most reads
                if len(seq) > min_len:
                    add(b"@%b:%d0\n%b\n+\n%b\n" % (name, mate, seq, qual))
                    n_new += 1
                continue
            seqs, quals = _cut(seq, qual, site, finditer, seed_size)
            for k in range(len(seqs)):
                add(b"@%b:%d%d\n%b\n+\n%b\n" % (name, mate, k, seqs[k], quals[k]))
            n_new += len(seqs)
        if n_reads % _BATCH == 0:
            out.write(b"".join(new))
            new.clear()
    out.write(b"".join(new))
    return n_reads, n_new


def _unsorted(name_for, name_rev):
    """Stop: the reads of the two files are not in the same order."""
    logger.error(
        "The fastq files contains reads not sorted :\n"
        f"{name_for.decode(errors='replace')}\n{name_rev.decode(errors='replace')}"
    )
    sys.exit(1)


def cutsite_read(ligation_sites, seq, qual, seed_size=0):
    """Find ligation sites in a given sequence and return list of the fragmented
    sequence and quality.

    Parameters
    ----------
    ligation_sites : re.Pattern
        Regex of all possible ligations according to the given enzymes.
    seq : str
        Sequence where to search for ligation_sites.
    qual : str
        Quality values of the sequence given.
    seed_size : int
        Minimum size of a fragment (i.e. seed size used in mapping as reads
        smaller won't be mapped.)

    Returns
    -------
    list of str
        List of cut sequences. The split is made 4 bases after the start of
        the ligation site.
    list of str
        List of string of the qualities.

    Examples
    --------
    >>> cutsite_read(re.compile(r'GA.TA.TC'), "AAGAGTATTC", "FFF--FAFAF")
    (['AAGAGT', 'ATTC'], ['FFF--F', 'AFAF'])
    """
    return _cut(seq, qual, ligation_sites.search(seq), ligation_sites.finditer, seed_size)


def _cut(seq, qual, site, finditer, seed_size):
    """cutsite_read, from the first site of the read, the match of
    ligation_sites.search, or None."""
    if site is None:
        return ([seq], [qual]) if len(seq) + 4 > seed_size else ([], [])
    seqs, quals = [], []
    left = 0
    for right in [match.start() for match in finditer(seq, site.start())] + [len(seq)]:
        # A site too close to the last cut is not cut
        right += 4
        if right - left > seed_size:
            seqs.append(seq[left:right])
            quals.append(qual[left:right])
            left = right
    return seqs, quals


def write_pair(
    new_reads_for,
    new_reads_rev,
    name,
    for_seq_list,
    for_qual_list,
    rev_seq_list,
    rev_qual_list,
    mode,
    final_number_of_pairs,
):
    """Function to write one pair with the combinations of fragment depending on
    the chosen mode.

    Parameters
    ----------
    new_reads_for : str
        Stack of the new forward reads ready to be written.
    new_reads_rev : str
        Stack of the new reverse reads ready to be written.
    name : str
        Name of the fastq read.
    for_seq_list : list
        List of forward sequences of the fastq read.
    for_qual_list : list
        List of forward qualities of the fastq read.
    rev_seq_list : list
        List of reverse sequencs of the fastq read.
    rev_qual_list : list
        List of reverse qualities of the fastq read.
    mode : str
        Mode to use to make the digestion. Three values possible: "all",
        "for_vs_rev", "pile". In modes "all" and "pile", a piece of the
        forward read written as a reverse read, or of the reverse read written
        as a forward read, is reverse complemented.
    final_number_of_pairs : int
        Count of pairs after cutting.

    Returns
    -------
    str
        Stack of forward reads ready to be written with the last pairs added.
    str
        Stack of reverse reads ready to be written with the last pairs added.
    int
        Count of pairs after cutting.
    """
    records_for, records_rev = [], []
    n_pairs = _add_pairs(
        name,
        for_seq_list,
        for_qual_list,
        rev_seq_list,
        rev_qual_list,
        mode,
        records_for.append,
        records_rev.append,
    )
    return (
        new_reads_for + "".join(records_for),
        new_reads_rev + "".join(records_rev),
        final_number_of_pairs + n_pairs,
    )


def _add_pairs(name, seqs_for, quals_for, seqs_rev, quals_rev, mode, add_for, add_rev):
    """Add the new pairs of the pieces of a read pair, their R1 by add_for and
    their R2 by add_rev, as FASTQ records of str, or of bytes if name is bytes.

    In modes "all" and "pile", the pieces are numbered from the first of R1 to
    the last of R2, and a piece of R2 that is a new R1, or a piece of R1 that
    is a new R2, is reverse complemented.

    Returns
    -------
    int
        The number of new pairs.
    """
    record = b"@%b:%d%d\n%b\n+\n%b\n" if isinstance(name, bytes) else "@%s:%d%d\n%s\n+\n%s\n"
    if mode == "for_vs_rev":
        for i in range(len(seqs_for)):
            for j in range(len(seqs_rev)):
                add_for(record % (name, i, j, seqs_for[i], quals_for[i]))
                add_rev(record % (name, i, j, seqs_rev[j], quals_rev[j]))
        return len(seqs_for) * len(seqs_rev)
    n_for = len(seqs_for)
    seqs, quals = seqs_for + seqs_rev, quals_for + quals_rev
    complement = _COMPLEMENT_BYTES if isinstance(name, bytes) else _COMPLEMENT
    # The pieces as read, and as the other mate would read them
    read = list(zip(seqs, quals))
    turned = [(seq.translate(complement)[::-1], qual[::-1]) for seq, qual in read]
    # The pieces as new R1s, and as new R2s
    as_for = read[:n_for] + turned[n_for:]
    as_rev = turned[:n_for] + read[n_for:]
    if mode == "all":
        numbers = [(i, j) for i in range(len(seqs)) for j in range(i + 1, len(seqs))]
    elif mode == "pile":
        numbers = [(i, i + 1) for i in range(len(seqs) - 1)]
    else:
        numbers = []
    for i, j in numbers:
        add_for(record % (name, i, j, *as_for[i]))
        add_rev(record % (name, i, j, *as_rev[j]))
    return len(numbers)


@contextlib.contextmanager
def _open_fastq(path):
    """Open a FASTQ file, plain or gzipped (BGZF included), to read bytes: a
    gzipped one is decompressed by isal in a thread of its own."""
    with open(path, "rb") as handle:
        if handle.peek(2)[:2] != b"\x1f\x8b":
            yield handle
            return
        with igzip_threaded.open(handle, "rb", threads=1) as gzipped:
            yield gzipped


def _fastq_records(handle, path):
    """Yield the name, sequence and quality, as bytes, of each read of an open
    FASTQ file of 4-line records: its name is its header up to the first
    whitespace, without the @.

    Raises
    ------
    ValueError
        If the file is not a FASTQ file of 4-line records: FASTA, wrapped
        FASTQ, or a truncated file.
    """
    rest = b""
    # The number in the file of the first line of the block
    line = 1
    eof = False
    while not eof:
        data = handle.read(_READ_SIZE)
        eof = not data
        data = rest + data
        if b"\r" in data:
            data = data.replace(b"\r\n", b"\n")
        lines = data.split(b"\n")
        if eof:
            # The last read may lack its newline, and blank lines may follow it
            while len(lines) % 4 and not lines[-1].strip():
                lines.pop()
        else:
            # From the last read whole, the lines are parsed with the next block
            end = (len(lines) - 1) // 4 * 4
            rest = b"\n".join(lines[end:])
            del lines[end:]
        heads, seqs, pluses, quals = lines[0::4], lines[1::4], lines[2::4], lines[3::4]
        if lines and not _is_fastq(heads, seqs, pluses, quals):
            bad, error = _fastq_error(lines, path, line)
            # Only blank lines may follow the reads
            if any(blank.strip() for blank in lines[bad:]) or not _blank(rest, handle):
                raise ValueError(error)
            del heads[bad // 4 :]
            eof = True
        names = [head.split(None, 1)[0][1:] for head in heads]
        yield from zip(names, seqs, quals)
        line += len(lines)


def _is_fastq(heads, seqs, pluses, quals):
    """Whether these are the lines of FASTQ records: there are as many of each,
    each header starts with @, each third line with +, and each quality is as
    long as its sequence."""
    try:
        return (
            len(heads) == len(quals)
            and set(map(_first_byte, heads)) == {ord("@")}
            and set(map(_first_byte, pluses)) == {ord("+")}
            and list(map(len, seqs)) == list(map(len, quals))
        )
    except IndexError:
        # An empty line
        return False


def _fastq_error(lines, path, line):
    """The index in lines of the first record that is not FASTQ, and the error
    that says why; line is the number in the file of lines[0]."""
    for start in range(0, len(lines), 4):
        record = lines[start : start + 4]
        number = line + start
        if record[0][:1] != b"@":
            return start, f"{path} is not a FASTQ file: line {number} does not start a read with @."
        name = record[0].split(None, 1)[0][1:].decode(errors="replace")
        if len(record) < 4:
            return start, (
                f"{path} is truncated: its last read, {name}, line {number}, "
                f"has {len(record)} of its 4 lines."
            )
        if record[2][:1] != b"+":
            return start, (
                f"{path} is not a FASTQ file of 4-line records: line {number + 2}, "
                f"of read {name}, is not a + line."
            )
        if len(record[1]) != len(record[3]):
            return start, (
                f"{path} is not a FASTQ file: read {name}, line {number}, has "
                f"{len(record[1])} bases but {len(record[3])} qualities."
            )
    raise AssertionError("FASTQ records found wrong, and none of them is")


def _blank(rest, handle):
    """Whether rest, and what is left to read of handle, are blank."""
    if rest.strip():
        return False
    return not any(data.strip() for data in iter(lambda: handle.read(_READ_SIZE), b""))


class _GzipWriter:
    """A gzipped file, compressed by isal in a thread of its own: isal releases
    the GIL while it compresses, and the reads are cut meanwhile.

    An error of the thread is raised by the next write, or on exit.
    """

    def __init__(self, path):
        self._handle = igzip.open(path, "wb", compresslevel=_COMPRESS_LEVEL)
        self._queue = queue.Queue(4)
        self._error = None
        self._thread = threading.Thread(target=self._compress, daemon=True)
        self._thread.start()

    def _compress(self):
        # Until None, the end; after an error, the queue is only emptied, so
        # that the thread filling it is never blocked
        while (data := self._queue.get()) is not None:
            if self._error is None:
                try:
                    self._handle.write(data)
                except Exception as error:
                    self._error = error

    def write(self, data):
        """Compress and write data, bytes, in the thread."""
        if self._error is not None:
            raise self._error
        self._queue.put(data)

    def __enter__(self):
        return self

    def __exit__(self, error_type, *_):
        self._queue.put(None)
        self._thread.join()
        try:
            self._handle.close()
        except Exception as error:
            self._error = self._error or error
        if self._error is not None and error_type is None:
            raise self._error
