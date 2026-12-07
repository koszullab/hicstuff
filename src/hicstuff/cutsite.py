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
the new reads are written to gzipped FASTQ files, a gzip member for each batch
of 20,000 reads, or read pairs: most pairs have no ligation site, and are
copied whole. isal decompresses each file in a thread of its own, and
compresses each batch at level 1. The reads are cut in this process, while a
thread of each new file compresses their batches, or in worker processes,
which compress them too: either way, the new files are the same, byte for
byte. A worker process loads this module from its file, without importing
hicstuff, which it does not need: this module imports nothing of hicstuff but
in cut_ligation_sites.

This module contains the following functions:

- cut_ligation_sites
- cutsite_read
- write_pair
"""

import collections
import contextlib
import fcntl
import io
import itertools
import logging
import multiprocessing
import operator
import queue
import re
import sys
import threading
import traceback
import types

from isal import igzip_threaded, isal_zlib

logger = logging.getLogger("hicstuff")

#: The modes of ``cut_ligation_sites``: the pieces it pairs, or "single".
MODES = ("for_vs_rev", "all", "pile", "single")

#: Compression level of the new reads, of isal's 0 to 3: at level 1, isal
#: compresses FASTQ at about 500 MB/s, and better than zlib at its level 1.
_COMPRESS_LEVEL = 1
#: Reads, or read pairs, cut at a time: the reads that a worker process is
#: sent, and those whose new reads make a gzip member.
_BATCH = 20_000
#: Bytes of a FASTQ file read at a time.
_READ_SIZE = 4 << 20
#: The first byte of a line, as an int.
_first_byte = operator.itemgetter(0)
#: The complement of each base, IUPAC's ambiguous ones and lowercase included.
_BASES, _COMPLEMENTS = "ACGTNRYKMSWBDHV", "TGCANYRMKSWVHDB"
_COMPLEMENT = str.maketrans(_BASES + _BASES.lower(), _COMPLEMENTS + _COMPLEMENTS.lower())
_COMPLEMENT_BYTES = bytes.maketrans(
    (_BASES + _BASES.lower()).encode(), (_COMPLEMENTS + _COMPLEMENTS.lower()).encode()
)
#: What a worker process runs, given path, this module's file, and args,
#: _serve's. It leaves SIGINT to the process that started it, which stops it,
#: and loads this module from its file: importing hicstuff would take a worker
#: 2 s and 200 MB.
_WORKER = (
    "import runpy, signal\n"
    "signal.signal(signal.SIGINT, signal.SIG_IGN)\n"
    "runpy.run_path(path, run_name='hicstuff_cutsite_worker')['_serve'](*args)\n"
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
        Worker processes that cut the reads, while this process reads them
        and writes their new reads: 1 cuts them in this process. The new
        files are the same whatever its value.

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
    # Imported here: worker processes load this module without hicstuff
    import hicstuff.digest as hcd

    pattern = hcd.gen_enzyme_religation_regex(enzyme).pattern.encode()
    paths = [path for path in (fq_for, fq_rev) if path is not None]
    try:
        with contextlib.ExitStack() as stack:
            handles = [stack.enter_context(_open_fastq(path)) for path in paths]
            outputs = [digest_for] if single else [digest_for, digest_rev]
            outs = [stack.enter_context(_GzipWriter(path)) for path in outputs]
            if n_cpu > 1:
                n_reads, n_new = _cut_in_workers(
                    handles, paths, (pattern, mode, seed_size), outs, n_cpu
                )
            else:
                reads = [_fastq_records(handle, path) for handle, path in zip(handles, paths)]
                n_reads, n_new = _cut_reads(reads, re.compile(pattern), mode, seed_size, outs)
    except _Unsorted as unsorted:
        name_for, name_rev = (name.decode(errors="replace") for name in unsorted.args)
        logger.error(f"The fastq files contains reads not sorted :\n{name_for}\n{name_rev}")
        sys.exit(1)

    # Return information on the different pairs created
    logger.info(f"Library used: {' - '.join(paths)}")
    logger.info(f"Number of {'pairs' if fq_rev else 'reads'} before digestion: {n_reads}")
    logger.info(f"Number of {'reads' if single else 'pairs'} after digestion: {n_new}")


class _Unsorted(Exception):
    """The reads of the two FASTQ files are not in the same order: the names,
    bytes, of the two reads read together."""


def _cut_reads(reads, sites, mode, seed_size, outs):
    """Cut the reads, or read pairs, and write their new reads to outs: one
    file in mode "single", or two, one for each mate of the new pairs.

    Parameters
    ----------
    reads : list of iterable of tuple of bytes
        The name, sequence and quality of each read of R1, and of R2 if the
        reads are paired.
    sites : re.Pattern
        The ligation sites, as bytes.
    mode : str
        One of ``MODES``.
    seed_size : int
        As cut_ligation_sites's.
    outs : list
        Where to write the new reads: each has a write method, called with a
        batch of new reads, as bytes, every _BATCH reads, or pairs, cut, and
        at the end.

    Returns
    -------
    tuple of int
        The number of reads, or read pairs, read, and of new reads, or pairs,
        written.

    Raises
    ------
    _Unsorted
        If two reads read together do not have the same name.
    """
    if mode == "single":
        return _cut_single(reads, sites, seed_size, *outs)
    return _cut_pairs(*reads, sites, mode, seed_size, *outs)


def _cut_pairs(reads_for, reads_rev, sites, mode, seed_size, out_for, out_rev):
    """Cut the read pairs at their ligation sites, and write the new pairs:
    _cut_reads, in a mode that pairs the pieces."""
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
            raise _Unsorted(name, name_rev)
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
    single-end read named ``<name>:<mate><k>``, the pieces of R1, then those
    of R2, each as sequenced: _cut_reads, in mode "single"."""
    search, finditer = sites.search, sites.finditer
    min_len = seed_size - 4
    new = []
    add = new.append
    n_reads = n_new = 0
    for n_reads, mates in enumerate(zip(*reads), 1):
        name = mates[0][0]
        if len(mates) > 1 and mates[1][0] != name:
            raise _Unsorted(name, mates[1][0])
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
        lines = _lines(rest + data, eof)
        if not eof:
            # From the last read whole, the lines are parsed with the next block
            end = (len(lines) - 1) // 4 * 4
            rest = b"\n".join(lines[end:])
            del lines[end:]
        # _blank, if called, reads the file to its end, which ends the loop
        yield from _records(lines, path, line, lambda rest=rest: _blank(rest, handle))
        line += len(lines)


def _chunk_records(data, path, line, last):
    """The name, sequence and quality of each read of a chunk of a FASTQ file
    that _chunks yields, data, whose first line is the line number line of the
    file, and that only blank lines follow if last: an iterator, as that of
    _fastq_records.

    Raises
    ------
    ValueError
        If the chunk is not of FASTQ records, as _fastq_records.
    """
    lines = _lines(data, last)
    if not last:
        # The chunk ends with a newline, which ends its last line
        lines.pop()
    return _records(lines, path, line, lambda: last)


def _lines(data, eof):
    """The lines of data, bytes of FASTQ lines; at the end of the file (eof),
    without the blank lines after the last read, nor its newline."""
    if b"\r" in data:
        data = data.replace(b"\r\n", b"\n")
    lines = data.split(b"\n")
    if eof:
        # The last read may lack its newline, and blank lines may follow it
        while len(lines) % 4 and not lines[-1].strip():
            lines.pop()
    return lines


def _records(lines, path, line, at_end):
    """The name, sequence and quality of each read of lines, whole FASTQ
    records, the first of them the line number line of the file: an iterator.

    A record that is not FASTQ ends the records only if it, the records after
    it, and the lines after them in the file are blank: at_end tells whether
    the file has only blank lines after these, if asked.

    Raises
    ------
    ValueError
        If a record is not FASTQ, and is not followed by blank lines only.
    """
    heads, seqs, pluses, quals = lines[0::4], lines[1::4], lines[2::4], lines[3::4]
    if lines and not _is_fastq(heads, seqs, pluses, quals):
        bad, error = _fastq_error(lines, path, line)
        # Only blank lines may follow the reads
        if any(blank.strip() for blank in lines[bad:]) or not at_end():
            raise ValueError(error)
        del heads[bad // 4 :]
    names = [head.split(None, 1)[0][1:] for head in heads]
    return zip(names, seqs, quals)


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


def _chunks(handle, n_lines):
    """Yield the lines of an open FASTQ file n_lines at a time, until its end:
    (data, last), data the bytes of the lines, and last whether only blank
    lines, which are not yielded, follow them in the file.

    A worker process is sent a chunk of each file: the file is read, and its
    lines counted, here, in a thread of its own (_Ahead), as fast as
    bytes.count goes.
    """
    blocks, counts = [], []
    eof = False

    def read():
        nonlocal eof
        block = handle.read(_READ_SIZE)
        if block:
            blocks.append(block)
            counts.append(block.count(b"\n"))
        eof = not block

    while True:
        while sum(counts) < n_lines and not eof:
            read()
        if sum(counts) < n_lines:
            # The end of the file
            data = b"".join(blocks)
            if data:
                yield data, True
            return
        # The chunk ends in the last block, after its newline number n
        block, count = blocks.pop(), counts.pop()
        n = n_lines - sum(counts)
        end = _after_newline(block, n)
        data = b"".join([*blocks, block[:end]])
        blocks, counts = [block[end:]], [count - n]
        while not eof and _all_blank(blocks):
            read()
        last = _all_blank(blocks)
        yield data, last
        if last:
            return


def _after_newline(data, n):
    """The index in data after its n-th newline: data has n newlines or more."""
    start, end = 0, len(data)
    # The n-th newline after start is before end: the range is halved down to
    # a few lines, which are searched one by one
    while end - start > 4096:
        middle = (start + end) // 2
        count = data.count(b"\n", start, middle)
        if count < n:
            start, n = middle, n - count
        else:
            end = middle
    for _ in range(n):
        start = data.index(b"\n", start) + 1
    return start


def _all_blank(blocks):
    """Whether blocks, a list of bytes, hold only blank lines, or nothing."""
    return all(not block or block.isspace() for block in blocks)


def _read_chunks(files):
    """Yield the reads of FASTQ files, _BATCH reads of each at a time: (line,
    lasts, chunks), line the number of their first line in the files, and
    for each file whether only blank lines follow, and the chunk, as _chunks
    yields them, 4 * _BATCH lines at a time, in files. They stop with the
    shortest file, as zip does."""
    for k, parts in enumerate(zip(*files)):
        chunks, lasts = zip(*parts)
        yield k * 4 * _BATCH + 1, lasts, chunks


def _cut_chunk(chunks, paths, line, lasts, sites, mode, seed_size):
    """Cut the reads of a chunk of each FASTQ file, as _read_chunks yields
    them, in a worker process.

    Returns
    -------
    tuple
        The number of reads, or read pairs, read, and of new reads, or pairs,
        written, and the new reads of each new file, a gzip member, or b""
        if there are none.
    """
    reads = [
        _chunk_records(chunk, path, line, last) for chunk, path, last in zip(chunks, paths, lasts)
    ]
    outs = [io.BytesIO() for _ in range(1 if mode == "single" else 2)]
    n_reads, n_new = _cut_reads(reads, sites, mode, seed_size, outs)
    return n_reads, n_new, [_member(out.getvalue()) for out in outs]


def _member(data):
    """A gzip member of data, compressed by isal, or b"" if data is: without a
    time, the same for the same data."""
    return isal_zlib.compress(data, _COMPRESS_LEVEL, wbits=31) if data else b""


def _cut_in_workers(handles, paths, args, outs, n_workers):
    """Cut the reads of the open FASTQ files in n_workers worker processes,
    each sent a chunk of _BATCH reads, or read pairs, of each file at a time,
    and write their new reads, compressed, to outs in order. A file that holds
    only one chunk is cut here, as no worker would cut it faster.

    Parameters
    ----------
    handles : list
        The FASTQ files, open, as _open_fastq opens them.
    paths : list of str
        Their paths, which errors name.
    args : tuple
        The ligation sites' pattern, as bytes, the mode and the seed size.
    outs : list of _GzipWriter
        The new files.
    n_workers : int
        The number of worker processes.

    Returns
    -------
    tuple of int
        The number of reads, or read pairs, read, and of new reads, or pairs,
        written.
    """
    with contextlib.ExitStack() as stack:
        files = [stack.enter_context(_Ahead(_chunks(handle, 4 * _BATCH))) for handle in handles]
        chunks = _read_chunks(files)
        first = list(itertools.islice(chunks, 2))
        if len(first) < 2:
            pattern, mode, seed_size = args
            sites = re.compile(pattern)
            results = (
                _cut_chunk(chunk, paths, line, lasts, sites, mode, seed_size)
                for line, lasts, chunk in first
            )
            return _write_results(results, outs)
        workers = stack.enter_context(_Workers(n_workers, (paths, *args), len(outs)))
        return _write_results(workers.map(itertools.chain(first, chunks)), outs)


def _write_results(results, outs):
    """Write the new reads of each chunk of results, as _cut_chunk returns
    them, to outs, and return the number of reads, or read pairs, read, and
    of new reads, or pairs, written."""
    n_reads = n_new = 0
    for n_chunk_reads, n_chunk_new, members in results:
        n_reads += n_chunk_reads
        n_new += n_chunk_new
        for out, member in zip(outs, members):
            out.write(member, compressed=True)
    return n_reads, n_new


class _Workers:
    """Worker processes that cut chunks of reads, as _read_chunks yields them,
    and send back their new reads, compressed: spawned, they load this module
    from its file (_WORKER), and run _serve.

    Parameters
    ----------
    n : int
        The number of processes.
    args : tuple
        The paths of the FASTQ files, the ligation sites' pattern, as bytes,
        the mode and the seed size.
    n_outs : int
        The number of new files.
    """

    def __init__(self, n, args, n_outs):
        context = multiprocessing.get_context("spawn")
        self._n_outs = n_outs
        self._processes, self._tasks, self._results = [], [], []
        try:
            with _hidden_main():
                for _ in range(n):
                    task_end, tasks = context.Pipe(duplex=False)
                    results, result_end = context.Pipe(duplex=False)
                    self._tasks.append(_widened(tasks))
                    self._results.append(_widened(results))
                    with task_end, result_end:
                        process = context.Process(
                            target=exec,
                            args=(
                                _WORKER,
                                {"path": __file__, "args": (task_end, result_end, *args)},
                            ),
                            daemon=True,
                        )
                        process.start()
                    self._processes.append(process)
        except BaseException:
            self.__exit__(*sys.exc_info())
            raise

    def map(self, chunks):
        """Yield what _cut_chunk returns for each of chunks, in order: chunk k
        is sent to worker k modulo their number, once it has sent back its
        last chunk's new reads, so that no pipe is ever full both ways."""
        busy = collections.deque()
        for k, (line, lasts, data) in enumerate(chunks):
            if len(busy) == len(self._processes):
                yield self._receive(busy.popleft())
            worker = k % len(self._processes)
            tasks = self._tasks[worker]
            try:
                tasks.send((line, lasts))
                for chunk in data:
                    tasks.send_bytes(chunk)
            except OSError:
                raise self._stopped(worker) from None
            busy.append(worker)
        while busy:
            yield self._receive(busy.popleft())

    def _receive(self, worker):
        """What _cut_chunk returned for the last chunk sent to worker, or the
        error it sent back, raised."""
        results = self._results[worker]
        try:
            kind, *details = results.recv()
            if kind == "cut":
                return (*details, [results.recv_bytes() for _ in range(self._n_outs)])
        except EOFError:
            raise self._stopped(worker) from None
        if kind == "unsorted":
            raise _Unsorted(*details)
        if kind == "invalid":
            raise ValueError(details[0])
        raise RuntimeError(f"A worker process of hicstuff cutsite failed:\n{details[0]}")

    def _stopped(self, worker):
        """The error of a worker process that stopped."""
        process = self._processes[worker]
        process.join(1)
        return RuntimeError(
            f"A worker process of hicstuff cutsite stopped, with exit code {process.exitcode}."
        )

    def __enter__(self):
        return self

    def __exit__(self, error_type, *_):
        # A worker that has nothing more to read stops; after an error, a
        # worker still cutting is stopped
        for tasks in self._tasks:
            tasks.close()
        for process in self._processes:
            if error_type is not None:
                process.terminate()
            process.join()
        for results in self._results:
            results.close()


def _widened(connection):
    """connection, its pipe widened to 1 MB where the system allows it
    (Linux): a chunk is sent in fewer, larger writes, nearly twice as fast."""
    with contextlib.suppress(AttributeError, OSError):
        fcntl.fcntl(connection.fileno(), fcntl.F_SETPIPE_SZ, 1 << 20)
    return connection


@contextlib.contextmanager
def _hidden_main():
    """Hide the __main__ module from the processes spawned meanwhile, which
    would run it again: a script that cuts reads need not guard its code with
    ``if __name__ == "__main__":``."""
    main = sys.modules.get("__main__")
    sys.modules["__main__"] = types.ModuleType("__main__")
    try:
        yield
    finally:
        if main is None:
            del sys.modules["__main__"]
        else:
            sys.modules["__main__"] = main


def _serve(tasks, results, paths, pattern, mode, seed_size):
    """The loop of a worker process: cut each chunk of reads that tasks
    receives, until the pipe is closed, and send by results what _cut_chunk
    returns, ("cut", n_reads, n_new) followed by the bytes of each member.

    An error is sent rather than raised: ("unsorted", name, name_rev),
    ("invalid", message) for a file that is not FASTQ, or ("failed",
    traceback) for any other.
    """
    sites = re.compile(pattern)
    with tasks, results, contextlib.suppress(EOFError, BrokenPipeError):
        while True:
            line, lasts = tasks.recv()
            chunks = [tasks.recv_bytes() for _ in lasts]
            try:
                n_reads, n_new, members = _cut_chunk(
                    chunks, paths, line, lasts, sites, mode, seed_size
                )
            except _Unsorted as unsorted:
                results.send(("unsorted", *unsorted.args))
            except ValueError as error:
                results.send(("invalid", str(error)))
            except Exception:
                results.send(("failed", traceback.format_exc()))
            else:
                results.send(("cut", n_reads, n_new))
                for member in members:
                    results.send_bytes(member)


class _Ahead:
    """The items of an iterable, made in a thread of their own, up to size of
    them ahead of the one that reads them: the chunks of a FASTQ file, read,
    decompressed and counted while those before them are sent to the worker
    processes.

    An error of the thread is raised when its reader reaches it; on exit, the
    thread is stopped.
    """

    def __init__(self, iterable, size=4):
        self._queue = queue.Queue(size)
        self._stop = threading.Event()
        self._thread = threading.Thread(target=self._fill, args=(iterable,), daemon=True)
        self._thread.start()

    def _fill(self, iterable):
        # Each item, then (None, None) at the end, or (None, error); an item
        # is never None
        try:
            for item in iterable:
                if not self._put((item, None)):
                    return
            end = (None, None)
        except Exception as error:
            end = (None, error)
        self._put(end)

    def _put(self, entry):
        """Put entry in the queue, unless the thread is stopped meanwhile:
        whether it was put."""
        while not self._stop.is_set():
            with contextlib.suppress(queue.Full):
                self._queue.put(entry, timeout=0.05)
                return True
        return False

    def __iter__(self):
        while True:
            item, error = self._queue.get()
            if error is not None:
                raise error
            if item is None:
                return
            yield item

    def __enter__(self):
        return self

    def __exit__(self, *_):
        self._stop.set()
        self._thread.join()


class _GzipWriter:
    """A gzipped file written in a thread of its own, a gzip member for each
    batch of reads: isal compresses it there, and releases the GIL while the
    reads are cut meanwhile, unless a worker process compressed it.

    An error of the thread is raised by the next write, or on exit.
    """

    def __init__(self, path):
        self._handle = open(path, "wb")
        self._queue = queue.Queue(4)
        self._error = None
        self._empty = True
        self._thread = threading.Thread(target=self._write, daemon=True)
        self._thread.start()

    def _write(self):
        # Until None, the end; after an error, the queue is only emptied, so
        # that the thread filling it is never blocked
        while (batch := self._queue.get()) is not None:
            if self._error is None:
                data, compressed = batch
                try:
                    self._handle.write(data if compressed else _member(data))
                    self._empty = False
                except Exception as error:
                    self._error = error

    def write(self, data, compressed=False):
        """Write a batch of reads, data, bytes, as a gzip member: compressed in
        the thread, unless compressed is True. An empty batch writes nothing."""
        if self._error is not None:
            raise self._error
        if data:
            self._queue.put((data, compressed))

    def __enter__(self):
        return self

    def __exit__(self, error_type, *_):
        self._queue.put(None)
        self._thread.join()
        try:
            if self._empty and self._error is None:
                # A gzip file without reads, rather than an empty file
                self._handle.write(isal_zlib.compress(b"", _COMPRESS_LEVEL, wbits=31))
            self._handle.close()
        except Exception as error:
            self._error = self._error or error
        if self._error is not None and error_type is None:
            raise self._error
