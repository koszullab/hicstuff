"""Cutting reads at ligation sites: reading the reads, the threads that compress
the new ones and their errors, and the pairs written."""

import gzip
import subprocess as sp
import sys
import threading
import time

import pysam
import pytest

import hicstuff.cutsite as hcc
import hicstuff.digest as hcd

FOR = "test_data/sample.reads_for.fastq.gz"
REV = "test_data/sample.reads_rev.fastq.gz"

UNGUARDED_SCRIPT = """\
import multiprocessing
import sys

multiprocessing.set_start_method("spawn", force=True)
import hicstuff.cutsite as hcc

print("script body runs", flush=True)
hcc.cut_ligation_sites(*sys.argv[1:5], "DpnII", "for_vs_rev", 20, 4)
"""


def test_cutsite_needs_no_main_guard(tmp_path):
    """A script without `if __name__ == "__main__":` can cut reads where
    processes are spawned (macOS, and forkserver from Python 3.14)."""
    script = tmp_path / "unguarded.py"
    script.write_text(UNGUARDED_SCRIPT)
    out_for, out_rev = tmp_path / "for.fq.gz", tmp_path / "rev.fq.gz"
    proc = sp.run(
        [sys.executable, str(script), *map(str, [FOR, REV, out_for, out_rev])],
        capture_output=True,
        text=True,
        timeout=300,
    )
    assert proc.returncode == 0, proc.stderr
    assert proc.stdout.count("script body runs") == 1
    with gzip.open(out_for, "rt") as f_for, gzip.open(out_rev, "rt") as f_rev:
        assert sum(1 for _ in f_for) == sum(1 for _ in f_rev) > 40000


def test_cutsite_raises_writer_error(tmp_path):
    """A file that cannot be written stops the run, and the threads reading the
    reads with it."""
    missing = tmp_path / "missing" / "dir"
    threads = threading.active_count()
    with pytest.raises(FileNotFoundError):
        hcc.cut_ligation_sites(
            FOR,
            REV,
            str(missing / "for.fq.gz"),
            str(missing / "rev.fq.gz"),
            "DpnII",
            "for_vs_rev",
            20,
            2,
        )
    assert threading.active_count() == threads


def test_cutsite_stops_writer_on_unsorted_reads(tmp_path):
    """Reads that are not in the same order stop the run, and the writer
    thread with it."""
    shuffled = tmp_path / "shuffled.fq.gz"
    with gzip.open(REV, "rt") as f:
        lines = f.read().splitlines(keepends=True)
    records = [lines[i : i + 4] for i in range(0, len(lines), 4)]
    with gzip.open(shuffled, "wt") as f:
        f.writelines(line for record in records[::-1] for line in record)
    threads = threading.active_count()
    with pytest.raises(SystemExit):
        hcc.cut_ligation_sites(
            FOR,
            str(shuffled),
            str(tmp_path / "f.fq.gz"),
            str(tmp_path / "r.fq.gz"),
            "DpnII",
            "for_vs_rev",
            20,
            2,
        )
    assert threading.active_count() == threads


def test_cutsite_refuses_unknown_mode(tmp_path):
    with pytest.raises(ValueError, match="Unknown mode 'shuffle'"):
        hcc.cut_ligation_sites(
            FOR, REV, str(tmp_path / "f.fq.gz"), str(tmp_path / "r.fq.gz"), "DpnII", "shuffle", 20
        )


class _FullDisk:
    """A gzipped file that cannot be written, nor closed."""

    def write(self, data):
        raise OSError(28, "No space left on device")

    def close(self):
        raise OSError(28, "No space left on device")


@pytest.mark.parametrize("raised_by", ["write", "exit"])
def test_gzip_writer_raises_errors_of_its_thread(raised_by, tmp_path, monkeypatch):
    """An error of the thread that compresses is raised by the next write, or on
    exit, and the thread ends."""
    monkeypatch.setattr(hcc.igzip, "open", lambda *args, **kwargs: _FullDisk())
    threads = threading.active_count()
    with pytest.raises(OSError, match="No space left"), hcc._GzipWriter("full.fq.gz") as writer:
        writer.write(b"@r1\nACGT\n+\nIIII\n")
        if raised_by == "write":
            while writer._error is None:
                time.sleep(0.001)
            writer.write(b"@r2\nACGT\n+\nIIII\n")
    assert threading.active_count() == threads


def test_cutsite_raises_errors_of_compression(tmp_path, monkeypatch):
    monkeypatch.setattr(hcc.igzip, "open", lambda *args, **kwargs: _FullDisk())
    monkeypatch.setattr(hcc, "_BATCH", 10)
    threads = threading.active_count()
    with pytest.raises(OSError, match="No space left"):
        hcc.cut_ligation_sites(FOR, REV, "for.fq.gz", "rev.fq.gz", "DpnII", "for_vs_rev", 20)
    assert threading.active_count() == threads


#: Reads with an Illumina comment, a tab, a mate suffix, no bases, lowercase
#: bases, and a + line that repeats the name, with the (name, sequence,
#: quality) expected of each.
ODD_READS = (
    "@r1 1:N:0:ATCACG\nACGTAC\n+\nIIIIII\n"
    "@r2\tBC:Z:AAA\nGGCC\n+r2\nJJJJ\n"
    "@r3/1\nAC\n+\n@I\n"
    "@r4\n\n+\n\n"
    "@r5\nacgtn\n+\nIIIII\n"
)
ODD_RECORDS = [
    (b"r1", b"ACGTAC", b"IIIIII"),
    (b"r2", b"GGCC", b"JJJJ"),
    (b"r3/1", b"AC", b"@I"),
    (b"r4", b"", b""),
    (b"r5", b"acgtn", b"IIIII"),
]


def _records(path):
    """The (name, sequence, quality) of each read of a FASTQ file."""
    with hcc._open_fastq(str(path)) as handle:
        return list(hcc._fastq_records(handle, str(path)))


@pytest.mark.parametrize("compression", ["plain", "gzip", "bgzf"])
def test_read_fastq(compression, tmp_path):
    """Reads are read from FASTQ files, gzipped or not, and an empty read has an
    empty quality."""
    path = tmp_path / "reads.fq"
    if compression == "plain":
        path.write_text(ODD_READS)
    elif compression == "gzip":
        path.write_bytes(gzip.compress(ODD_READS.encode()))
    else:
        with pysam.BGZFile(str(path), "wb") as handle:
            handle.write(ODD_READS.encode())
    assert _records(path) == ODD_RECORDS


@pytest.mark.parametrize(
    "text",
    [
        ODD_READS.replace("\n", "\r\n"),
        ODD_READS.rstrip("\n"),
        ODD_READS + "\n",
        ODD_READS + "\n \n\n\n\n\n",
        ODD_READS + "@r6\n\n+\n",
    ],
    ids=["crlf", "no-last-newline", "blank-line", "blank-lines", "last-read-empty"],
)
@pytest.mark.parametrize("read_size", [1, 2, 3, 7, 64, 1 << 22])
def test_read_fastq_in_blocks(text, read_size, tmp_path, monkeypatch):
    """Reads are read whole wherever the blocks read end, from files with
    Windows newlines, no newline at their end, or blank lines after their last
    read."""
    monkeypatch.setattr(hcc, "_READ_SIZE", read_size)
    path = tmp_path / "reads.fq"
    path.write_bytes(text.encode())
    expected = ODD_RECORDS + ([(b"r6", b"", b"")] if "@r6" in text else [])
    assert _records(path) == expected


@pytest.mark.parametrize(
    "text, error",
    [
        (">r1\nACGT\n>r2\nGG\n", "is not a FASTQ file: line 1 does not start a read with @"),
        (
            "@r1\nACGT\n+\nIIII\n@r2\nAC\n",
            "is truncated: its last read, r2, line 5, has 2 of its 4",
        ),
        ("@r1\nACGT\nAC\n+\nIIII\nII\n", "line 3, of read r1, is not a \\+ line"),
        ("@r1\nACGT\n+\nIIII\n@r2 2\nAC\n+\nI\n", "read r2, line 5, has 2 bases but 1 qualities"),
        ("@r1\nACGT\n+\nIIII\n\n@r2\nAC\n+\nII\n", "line 5 does not start a read with @"),
        ("@r1\nACGT\n+\nIIII\n\n\n\n\n@r2\nAC\n+\nII\n", "line 5 does not start a read with @"),
    ],
    ids=["fasta", "truncated", "wrapped", "lengths", "blank-line", "blank-lines"],
)
@pytest.mark.parametrize("read_size", [3, 1 << 22])
def test_read_fastq_refuses_other_files(text, error, read_size, tmp_path, monkeypatch):
    """A file that is not FASTQ of 4-line records is refused, its line named."""
    monkeypatch.setattr(hcc, "_READ_SIZE", read_size)
    path = tmp_path / "reads.fq"
    path.write_text(text)
    with pytest.raises(ValueError, match=error):
        _records(path)


def _cut_reads(tmp_path, reads_for, reads_rev, enzyme, mode, seed_size=20):
    """The new pairs of cut_ligation_sites: the text of their R1, and of their
    R2."""
    paths = []
    for name, reads in (("for", reads_for), ("rev", reads_rev)):
        paths.append(tmp_path / f"{name}.fq")
        paths[-1].write_text(reads)
    out_for, out_rev = tmp_path / "for.fq.gz", tmp_path / "rev.fq.gz"
    hcc.cut_ligation_sites(*map(str, paths + [out_for, out_rev]), enzyme, mode, seed_size)
    with gzip.open(out_for, "rt") as f_for, gzip.open(out_rev, "rt") as f_rev:
        return f_for.read(), f_rev.read()


#: Qualities, a different one at each base.
QUALITY = "".join(map(chr, range(ord("!"), ord("~"))))


def _fastq(*records):
    """FASTQ text of (name, sequence) records, the qualities QUALITY's."""
    return "".join(f"@{name}\n{seq}\n+\n{QUALITY[: len(seq)]}\n" for name, seq in records)


def test_cutsite_for_vs_rev(tmp_path):
    """Each piece of R1 is paired with each piece of R2, named after them."""
    reads_for = _fastq(("r1", "ACCAACCAACGATCGATCGGTTGGTTGG"), ("r2", "ACGTACGTACGTACGTACGTACGT"))
    reads_rev = _fastq(("r1", "TTTCCCTTTCCCTTTCCC"), ("r2", "GGGAAAGGGAAAGGGAAA"))
    got = _cut_reads(tmp_path, reads_for, reads_rev, "DpnII", "for_vs_rev", seed_size=4)
    assert got == (
        f"@r1:00\nACCAACCAACGATC\n+\n{QUALITY[:14]}\n"
        f"@r1:10\nGATCGGTTGGTTGG\n+\n{QUALITY[14:28]}\n"
        f"@r2:00\nACGTACGTACGTACGTACGTACGT\n+\n{QUALITY[:24]}\n",
        f"@r1:00\nTTTCCCTTTCCCTTTCCC\n+\n{QUALITY[:18]}\n"
        f"@r1:10\nTTTCCCTTTCCCTTTCCC\n+\n{QUALITY[:18]}\n"
        f"@r2:00\nGGGAAAGGGAAAGGGAAA\n+\n{QUALITY[:18]}\n",
    )


#: A read pair cut in two pieces each, and its pieces.
CHIMERA_FOR, CHIMERA_REV = "ACCAACCAACGATCGATCGGTTGGTTGG", "TTTCCCTTTCGATCGATCAAGGAAGGAAG"
PIECES = {
    "0": ("ACCAACCAACGATC", QUALITY[:14]),
    "1": ("GATCGGTTGGTTGG", QUALITY[14:28]),
    "2": ("TTTCCCTTTCGATC", QUALITY[:14]),
    "3": ("GATCAAGGAAGGAAG", QUALITY[14:29]),
    # Pieces 1 and 2, as the other mate would have read them
    "1'": ("CCAACCAACCGATC", QUALITY[14:28][::-1]),
    "2'": ("GATCGAAAGGGAAA", QUALITY[:14][::-1]),
}


@pytest.mark.parametrize(
    "mode, pairs",
    [
        ("for_vs_rev", ["0 2", "0 3", "1 2", "1 3"]),
        ("all", ["0 1'", "0 2", "0 3", "1 2", "1 3", "2' 3"]),
        ("pile", ["0 1'", "1 2", "2' 3"]),
    ],
)
def test_cutsite_pairs_pieces(mode, pairs, tmp_path):
    """The pieces paired in each mode; in modes all and pile, a piece of R1 in
    R2's place, or of R2 in R1's, is reverse complemented, its qualities
    reversed."""
    got = _cut_reads(
        tmp_path, _fastq(("r1", CHIMERA_FOR)), _fastq(("r1", CHIMERA_REV)), "DpnII", mode, 4
    )
    expected = ["", ""]
    for pair in pairs:
        pieces = pair.split()
        # Numbered among the pieces of R1, and of R2, or of the read pair
        numbers = [int(piece[0]) for piece in pieces]
        if mode == "for_vs_rev":
            numbers[1] -= 2
        for side, piece in enumerate(pieces):
            seq, qual = PIECES[piece]
            expected[side] += f"@r1:{numbers[0]}{numbers[1]}\n{seq}\n+\n{qual}\n"
    assert got == tuple(expected)


@pytest.mark.parametrize("paired", [True, False], ids=["paired", "R1-only"])
def test_cutsite_single(paired, tmp_path):
    """Mode single writes each piece once, the pieces of R1 then those of R2, as
    sequenced, named after their read, their mate and their number."""
    reads_for = _fastq(("r1", CHIMERA_FOR), ("r2", "ACGTACGTACGTACGTACGTACGT"), ("r3", "ACGT"))
    reads_rev = _fastq(("r1", CHIMERA_REV), ("r2", "GGGAAAGGGAAAGGGAAA"), ("r3", "ACGTACGTAC"))
    paths = [tmp_path / "for.fq", tmp_path / "rev.fq"]
    paths[0].write_text(reads_for)
    paths[1].write_text(reads_rev)
    out = tmp_path / "single.fq.gz"
    hcc.cut_ligation_sites(
        str(paths[0]), str(paths[1]) if paired else None, str(out), None, "DpnII", "single", 10
    )
    expected = [
        ("r1:10", *PIECES["0"]),
        ("r1:11", *PIECES["1"]),
        ("r1:20", *PIECES["2"]),
        ("r1:21", *PIECES["3"]),
        ("r2:10", "ACGTACGTACGTACGTACGTACGT", QUALITY[:24]),
        ("r2:20", "GGGAAAGGGAAAGGGAAA", QUALITY[:18]),
        # r3's R1 is too short, its R2 is not
        ("r3:20", "ACGTACGTAC", QUALITY[:10]),
    ]
    if not paired:
        expected = [record for record in expected if record[0][3] == "1"]
    with gzip.open(out, "rt") as handle:
        assert handle.read() == "".join(f"@{n}\n{seq}\n+\n{qual}\n" for n, seq, qual in expected)


def test_cutsite_single_stops_on_unsorted_reads(tmp_path):
    reads = [tmp_path / "for.fq", tmp_path / "rev.fq"]
    reads[0].write_text(_fastq(("r1", "ACGT"), ("r2", "ACGT")))
    reads[1].write_text(_fastq(("r2", "ACGT"), ("r1", "ACGT")))
    with pytest.raises(SystemExit):
        hcc.cut_ligation_sites(
            *map(str, reads), str(tmp_path / "out.fq.gz"), None, "DpnII", "single", 0
        )


@pytest.mark.parametrize("missing", ["fq_rev", "digest_rev"])
def test_cutsite_pairs_need_r2(missing, tmp_path):
    """The modes that pair the pieces need R2, and a file for it."""
    paths = {"fq_rev": REV, "digest_rev": str(tmp_path / "rev.fq.gz"), missing: None}
    with pytest.raises(ValueError, match="'all' pairs the pieces of read pairs: it needs R2"):
        hcc.cut_ligation_sites(
            FOR,
            paths["fq_rev"],
            str(tmp_path / "for.fq.gz"),
            paths["digest_rev"],
            "DpnII",
            "all",
            20,
        )


@pytest.mark.parametrize("paired", [True, False], ids=["paired", "R1-only"])
def test_cutsite_single_logs(paired, tmp_path, caplog):
    """The log counts the reads, or pairs, read and the reads written."""
    with caplog.at_level("INFO", logger="hicstuff"):
        hcc.cut_ligation_sites(
            FOR, REV if paired else None, str(tmp_path / "out.fq.gz"), None, "DpnII", "single", 20
        )
    library = f"{FOR} - {REV}" if paired else FOR
    assert f"Library used: {library}" in caplog.messages
    before = "pairs" if paired else "reads"
    assert f"Number of {before} before digestion: {len(_plain_fastq(FOR))}" in caplog.messages
    assert any(
        message.startswith("Number of reads after digestion: ") for message in caplog.messages
    )


def _plain_fastq(path):
    """(name, sequence, quality) of each read of a 4-line fastq file."""
    with gzip.open(path, "rt") as handle:
        lines = handle.read().splitlines()
    return [(lines[i][1:].split()[0], lines[i + 1], lines[i + 3]) for i in range(0, len(lines), 4)]


@pytest.mark.parametrize("enzyme", ["DpnII", "DpnII,HinfI"])
def test_cutsite_single_writes_what_cutsite_read_cuts(enzyme, tmp_path, monkeypatch):
    """In mode single, the new reads are the pieces cutsite_read cuts each read
    into, whichever batch of reads they are compressed with."""
    monkeypatch.setattr(hcc, "_BATCH", 1000)
    out = tmp_path / "single.fq.gz"
    hcc.cut_ligation_sites(FOR, REV, str(out), None, enzyme, "single", 20)
    sites = hcd.gen_enzyme_religation_regex(enzyme)
    expected = []
    reads = list(zip(_plain_fastq(FOR), _plain_fastq(REV)))
    for (name, *read_for), (_, *read_rev) in reads:
        for mate, (seq, qual) in enumerate([read_for, read_rev], 1):
            seqs, quals = hcc.cutsite_read(sites, seq, qual, 20)
            expected += [
                f"@{name}:{mate}{k}\n{s}\n+\n{q}\n" for k, (s, q) in enumerate(zip(seqs, quals))
            ]
    with gzip.open(out, "rt") as handle:
        assert handle.read() == "".join(expected)
    # Some reads were cut into several pieces
    assert len(expected) > 2 * len(reads)


@pytest.mark.parametrize("mode", ["for_vs_rev", "all", "pile"])
@pytest.mark.parametrize("enzyme", ["DpnII", "DpnII,HinfI"])
def test_cutsite_writes_what_write_pair_writes(mode, enzyme, tmp_path, monkeypatch):
    """The new pairs are those cutsite_read and write_pair make of each read
    pair, whichever batch of pairs they are compressed with."""
    monkeypatch.setattr(hcc, "_BATCH", 1000)
    out_for, out_rev = tmp_path / "for.fq.gz", tmp_path / "rev.fq.gz"
    hcc.cut_ligation_sites(FOR, REV, str(out_for), str(out_rev), enzyme, mode, 20)

    sites = hcd.gen_enzyme_religation_regex(enzyme)
    reads = list(zip(_plain_fastq(FOR), _plain_fastq(REV)))
    expected_for, expected_rev, n_pairs = "", "", 0
    for (name, seq_for, qual_for), (_, seq_rev, qual_rev) in reads:
        cut_for = hcc.cutsite_read(sites, seq_for, qual_for, 20)
        cut_rev = hcc.cutsite_read(sites, seq_rev, qual_rev, 20)
        expected_for, expected_rev, n_pairs = hcc.write_pair(
            expected_for, expected_rev, name, *cut_for, *cut_rev, mode, n_pairs
        )
    with gzip.open(out_for, "rt") as f_for, gzip.open(out_rev, "rt") as f_rev:
        assert (f_for.read(), f_rev.read()) == (expected_for, expected_rev)
    # Some reads were cut into several pairs
    assert n_pairs > len(reads)


def test_cutsite_read():
    """A read is cut 4 bases into each site, where the piece before the site is
    longer than the seed size; a shorter last piece is dropped."""
    sites = hcd.gen_enzyme_religation_regex("DpnII")
    seq = "AAAAAGATCGATC" + "C" * 25 + "GATCGATC" + "TTT"
    assert hcc.cutsite_read(sites, seq, seq.lower()) == (
        ["AAAAAGATC", "GATC" + "C" * 25 + "GATC", "GATCTTT"],
        ["aaaaagatc", "gatc" + "c" * 25 + "gatc", "gatcttt"],
    )
    assert hcc.cutsite_read(sites, seq, seq.lower(), seed_size=11) == (
        ["AAAAAGATCGATC" + "C" * 25 + "GATC"],
        ["aaaaagatcgatc" + "c" * 25 + "gatc"],
    )
    assert hcc.cutsite_read(sites, "ACGT", "IIII", seed_size=10) == ([], [])
    assert hcc.write_pair("", "", "r", ["A"], ["I"], ["C"], ["J"], "shuffle", 0) == ("", "", 0)
