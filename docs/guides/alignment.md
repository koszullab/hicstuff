# Aligning reads

hicstuff aligns the two mates of each read pair separately, as single-end
reads, then pairs them again by read name. This page covers the four mapping
modes of `hicstuff pipeline`, starting with `5spm`, the recommended one; the
aligners; and the two commands that run an alignment step on its own:
`iteralign` and `cutsite`.

## Mapping modes

`--mapping` (`-m`) chooses how the pipeline aligns the reads. **`5spm` is the
recommended mode** to process a library. It is not the default, `normal`:
give it on the command line.

### `5spm`

The mates are aligned with `bwa mem -5SPM`, as the 4DN, Juicer and Arima
pipelines align them: of a read cut into two parts by a ligation junction,
the 5'-most part is the primary alignment. Each mate is then recorded at its
aligned 5' end, the end of the sequenced molecule, as pairtools records it;
the other modes record the leftmost base of the alignment, which is the 3' end
of a mate on the reverse strand.

`5spm` aligns with bwa only: `--aligner` may be left out, or set to `bwa`. bwa
runs in-process, through [pybwa](https://github.com/fulcrumgenomics/pybwa),
which pip installs with hicstuff, so the mode needs no other program.
`--aligner-backend binary` runs the `bwa` program instead; in this mode, both
give the same alignments (see [bwa in-process](#bwa-in-process)).

The pairs are written as bwa aligns the reads, with the fragments of their
mates: the alignments are neither written to BAM files nor sorted by read
name. `--no-cleanup` (`-n`) writes them all the same, to `for.bam` and
`rev.bam`, in the order of the reads. Both backends stop on mates named
differently (but for a final `/1` or `/2`), and stop at the end of the shorter
FASTQ file, with a warning, as the bwa program does.

```bash
hicstuff pipeline --mapping 5spm --enzyme DpnII,HinfI --threads 8 \
    --genome genome.fa --outdir out/ R1.fq.gz R2.fq.gz
```

### `normal`

Each mate is aligned in full, with the aligner `--aligner` chooses. This is the
default.

### `iterative`

A mate that spans a ligation junction is made of two loci, and may align to
neither. In iterative mode, each mate is first truncated to its first 40
bases and aligned; those that do not align with a mapping quality of at least
`--quality-min` are extended by 20 bases and aligned again, and so on up to
their full length. The length of the reads is that of the first read, unless
`--read-len` (`-R`) gives it, for files of reads of several lengths.

The first round is at 40 bases because none of the aligners aligns a read of
20: bowtie2 `--very-sensitive-local` needs a score of 20 + 8 ln 20 ≈ 44
(`--score-min G,20,8`), which 20 matching bases, at 2 each, do not reach (40);
bwa mem keeps the alignments that score 30 (`-T 30`), and 20 matching bases
score 20; minimap2's `sr` preset seeds its alignments with 21-mers. Reads
shorter than 40 bases are aligned at their length, then at full length.

### `cutsite`

Each read is cut at the ligation sites of the enzyme (`GATCGATC` for DpnII:
the site, filled in and ligated to itself), and the pieces of the two mates are
paired again, each piece of R1 with each piece of R2. A read is only cut at a
site where the piece before it is longer than 20 bases, and a shorter last
piece is dropped. The new pairs are then aligned in `normal` mode.
`cutsite` needs a restriction enzyme: with a fragment size, the pipeline
warns and aligns in `iterative` mode instead.

## The aligners

Mode `5spm` aligns with bwa. The other modes align with the aligner
`--aligner` (`-a`) chooses:

| Aligner | Command run | Genome |
|---|---|---|
| `bowtie2` (default) | `bowtie2 --very-sensitive-local -p <threads> -x <index> -U <reads>` | A FASTA, or the prefix of a bowtie2 index |
| `bwa` | `bwa mem -t <threads> -v 1 <index> <reads>`, or the same in-process | A FASTA, or the prefix of a bwa index |
| `minimap2` | `minimap2 -2 -t <threads> -ax sr <genome> <reads>` | A FASTA |

From each alignment, the supplementary records are dropped and the reads are
sorted by name; a pair is kept when both mates aligned with a mapping quality
of at least `--quality-min` (30 by default).

bowtie2 and bwa need an index of the genome. The pipeline uses one named after
the FASTA, with or without its extensions, when it finds it, and otherwise
builds one in a directory of its own in the temporary directory, at every run,
which the cleanup removes. On a large genome, build it once:

```bash
bowtie2-build genome.fa genome.fa   # genome.fa.1.bt2, …
bwa index genome.fa                 # genome.fa.bwt, …
```

For `--genome genome.fa.gz`, the index is looked for at `genome.fa.gz`, then
`genome.fa`, then `genome`: `bowtie2-build genome.fa genome` and
`bwa index -p genome genome.fa` are found as well. The log names the index the
run aligns to.

minimap2 indexes the genome as it aligns.

## bwa in-process

bwa runs either as the `bwa` program or in-process, through pybwa.
`--aligner-backend` chooses, on `pipeline`, `iteralign` and `missview`:

| `--aligner-backend` | bwa runs |
|---|---|
| `auto` (default) | As the `bwa` program if it is on `PATH`, through pybwa otherwise. In mapping mode `5spm`, through pybwa first |
| `binary` | As the `bwa` program |
| `python` | Through pybwa |

Without the option, the `HICSTUFF_ALIGNER_BACKEND` environment variable
chooses, and `auto` applies when it is not set either. The log says which ran:

```console
## aligner: bwa mem -5SPM in-process, pybwa 2.3.2 (bwa 0.7.18)
```

In mapping mode `5spm`, the two give the same alignments: the 5'-most part of
a read is primary, and no tie between alignments of equal score arises. In the
other modes, a read with several alignments of equal score can get a different
primary one: pybwa aligns the reads of a file in batches, and bwa breaks ties
with a hash of each read's position in its batch. Beyond the first 10,000 reads
of a file, the choice can differ from the bwa program's. In our tests this
moved 0.17% of the alignments, none with a mapping quality of 30 or more.

## `hicstuff iteralign`

Runs the iterative alignment on one FASTQ file, and writes a BAM file of the
reads it aligned:

```bash
hicstuff iteralign --genome genome.fa --out-bam R1.bam --threads 8 R1.fq.gz
```

Unlike the pipeline, `iteralign` builds no index: for bowtie2 and bwa,
`--genome` must name an index built beforehand, as above (`genome.fa` once
`bowtie2-build genome.fa genome.fa` or `bowtie2-build genome.fa genome` has
run). `--min-len` (`-l`) sets the
length reads are first truncated to (40 bases), and `--tempdir` (`-T`) where
the truncated reads are written.

## `hicstuff cutsite`

Cuts the reads of a pair of FASTQ files at the ligation sites of one or more
enzymes, and writes the new pairs to `<prefix>_R1.fq.gz` and
`<prefix>_R2.fq.gz`, or single-end reads to `<prefix>.fq.gz`, for any aligner:

```bash
hicstuff cutsite --forward R1.fq.gz --reverse R2.fq.gz --prefix cut/sample \
    --enzyme DpnII,HinfI --threads 4
```

`--mode` (`-m`) chooses which pieces are paired:

| `--mode` | Pairs made from the pieces of a read pair |
|---|---|
| `for_vs_rev` (default) | Each piece of R1 with each piece of R2: the mode of the pipeline |
| `all` | Every two pieces, whichever mate they come from |
| `pile` | The pieces next to each other in the read pair |
| `single` | None: each piece once, as a single-end read, to `<prefix>.fq.gz` |

In modes `all` and `pile`, a new pair can hold two pieces of the same mate: the
one in the other mate's place is reverse complemented, as that mate would
have read it, so that the new pair faces as a read pair does.

The two files must list the reads in the same order. Each new pair keeps the
name of its read pair, with a number appended to tell them apart (`:00`,
`:01`, …). `--seed-size` (`-s`, 20) is the length a piece must exceed: a read
is only cut where the piece before the site is longer, and a shorter last piece
is dropped.

With `--mode single`, the pieces of R1, then those of R2, are written as
sequenced (R2's are not reverse complemented), each named after its read,
followed by its mate and its number in it: `:10` and `:11` for the two pieces
of R1, `:20` for R2 whole. `--reverse` is then optional: without it, the reads
of `--forward` are cut alone, as single-end reads.

The FASTQ files, plain or gzipped, must hold reads of 4 lines, as sequencers
write them. Each file is read in a thread of its own, and the new files are
compressed at level 1, a gzip member for each 20,000 reads or read pairs, as
a BGZF file holds blocks: every gzip reader reads them. 1M read pairs take
about 5 s. With `--threads` (`-t`) N, N worker processes cut the reads while
hicstuff reads them and writes theirs: about 3 s with `--threads 4` on 4
cores. The new files are the same, byte for byte, whatever `--threads`, and
from one run to the next.
