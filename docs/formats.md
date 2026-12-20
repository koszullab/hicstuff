# File formats

The files hicstuff reads and writes, column by column. [Concepts](concepts.md)
explains what fragments, bins and pairs are, and
[Running the pipeline](guides/pipeline.md#outputs) which file each step
writes.

## Pairs

Every intermediate set of contacts, and the final `valid_idx*.pairs.gz` of a
run, is a pairs file, in the
[format of the 4D Nucleome consortium](https://github.com/4dn-dcic/pairix/blob/master/pairs_format_specification.md):
a header of lines starting with `#`, then one tab-separated line per contact.

```text
## pairs format v1.0
#sorted: chr1-chr2-pos1-pos2
#columns: readID chr1 pos1 chr2 pos2 strand1 strand2 frag1 frag2
#chromsize: seq1 60000
#chromsize: seq2 20000
NS500199:33:H3LCGBGXX:2:13208:10265:1714	seq1	22	seq1	280	+	-	1	2
NS500199:33:H3LCGBGXX:1:12309:24210:14793	seq1	26	seq1	104	+	-	1	2
```

| Column | Content |
|---|---|
| `readID` | The name of the read pair |
| `chr1`, `pos1`, `strand1` | The chromosome, position and strand of the mate that comes first in the genome, whether R1 or R2 |
| `chr2`, `pos2`, `strand2` | The same for the other mate |
| `frag1`, `frag2` | The fragment of each mate: its row in `fragments_list.txt`, counted from 0 |

Pairs have 7 columns until each mate is assigned to a fragment, and 9 after.
Positions are 1-based: the aligned 5' end of each mate in mapping mode `5spm`,
the leftmost base of its alignment otherwise (its 3' end on the reverse
strand). The `#chromsize` lines give the length of each chromosome.

The final pairs file of a run is sorted by `chr1`, `chr2`, `pos1`, `pos2`
(then by `strand1` and `strand2`), and compressed in the BGZF format, which
pairix can index. hicstuff's commands read
uncompressed pairs files, except `distancelaw --pairs`, which reads them
gzipped or not.

## `fragments_list.txt`

The fragments of the genome, one row each, contig after contig in the order of
the FASTA file. A run with `--prefix sample` names it `sample.frags.tsv`.

```text
id	chrom	start_pos	end_pos	size	gc_content
1	seq1	0	21	21	0.5238095238095238
2	seq1	21	80	59	0.576271186440678
3	seq1	80	328	248	0.5201612903225806
```

| Column | Content |
|---|---|
| `id` | The number of the fragment on its contig, from 1 |
| `chrom` | The contig |
| `start_pos` | The start of the fragment, 0-based |
| `end_pos` | The end of the fragment, excluded: the fragment above from 0 to 21 holds bases 1 to 21 |
| `size` | `end_pos - start_pos`, in bp |
| `gc_content` | The fraction of G and C bases in the fragment |

## `info_contigs.txt`

The contigs, one row each. A run with `--prefix sample` names it
`sample.chr.tsv`.

```text
contig	length	n_frags	cumul_length
seq1	60000	409	0
seq2	20000	155	409
```

| Column | Content |
|---|---|
| `contig` | The contig, as in the FASTA file |
| `length` | Its length, in bp |
| `n_frags` | Its number of fragments |
| `cumul_length` | The number of fragments on the contigs before it: the row of its first fragment in `fragments_list.txt`, counted from 0 |

## cool and mcool

The default contact map is a [cooler](https://github.com/open2c/cooler): an
HDF5 file of its bins, its chromosomes and its non-zero pixels, which cooler,
cooltools, HiGlass and most Hi-C tools read.

- Without `--binning`, the pipeline writes a `.cool` with one bin per fragment
  (`bin-type: variable`), whose bins table has the `chrom`, `start` and `end`
  columns.
- With `--binning N`, it writes a `.mcool` holding the map at N, 2N, 5N, 10N,
  20N, 50N and 100N bp, under `/resolutions/<size>`, each with the `weight`
  column of `cooler balance`. With `--zoomify false`, it writes the map at N bp
  alone, as a balanced `.cool`.
- With `--binning bins.bed`, a BED file of bins, it writes the map of those
  bins as a balanced `.cool`, which is not zoomified.

Both store the upper triangle of the map, and raw counts. `convert`, `rebin`
and `subsample` write cool files with the `size` and `gc_content` columns as
well, when they know them, and record hicstuff's version in the metadata.

The cool map of a run whose mates were moved to the dyads of their
nucleosomes (`--nucleosome-shift`, see
[Micro-C libraries](guides/micro-c.md)) holds the shift in its metadata, at
every resolution of a `.mcool` (`cooler info --metadata`):

| Key | Value |
|---|---|
| `nucleosome_shift_bp` | The shift, in bp: each mate on the forward strand was moved this much downstream, each on the reverse strand upstream |
| `nucleosome_shift_source` | `default`, the default of a run with `-e mnase` and `-m 5spm`, 73 bp; `auto`, estimated from the run's pairs (`--nucleosome-shift auto`); or `user`, given by `--nucleosome-shift` |
| `nucleosome_fragment_length_bp` | With `auto`: F, the lag in bp at which the strand cross-correlation of the 5' ends peaks, of which the shift is half; the shift is 73 bp when F is outside 100 to 200 bp. Left out without a peak |

The cool map of a run without a shift has none of these keys.

### Orientation maps { #orientation-maps }

Beside its cool map, a run writes three more, unless
`--no-orientation-maps`: the maps of the pairs of each orientation, as the
pairs file records the strands of their mates, the mate first in the genome
first.

| File | Its pairs |
|---|---|
| `<prefix>.same_strand.mcool` | `++` and `--`: the two mates face the same way |
| `<prefix>.inward.mcool` | `+-`: the mates face each other |
| `<prefix>.outward.mcool` | `-+`: the mates face away from each other |

- They have the bins of the cool map, and its resolutions: a `.mcool` for a
  zoomified map, a `.cool` otherwise, one bin per fragment or the bins of
  `--binning`. Without `--prefix`, they are named after the map:
  `abs_fragments_contacts_weighted.same_strand.mcool`, …
- They are not balanced: they hold raw counts, without a `weight` column.
- They hold the pairs before `--filter`, without their PCR duplicates with
  `-D` (by UMI with `--umi`): the three together hold every pair of the map,
  and those that `--filter` removed from it, the uncuts (`+-` pairs closer
  than its threshold), the loops (`-+` pairs, likewise) and the weirds (`++`
  and `--` pairs within one fragment).
- A run shifted to the dyads of its nucleosomes (`--nucleosome-shift`, see
  [Micro-C libraries](guides/micro-c.md)) shifts them as its map. A pair stays
  in the map of its orientation as sequenced, even where its mates cross once
  shifted.
- Their metadata hold their orientation, `orientation`: `++,--`, `+-` or
  `-+`, beside the nucleosome shift of the run's map.

graal, bg2, metacool and `--matrix none` runs write none. The log gives them in
one line, here of a Hi-C run with `--filter -D`: `Orientation maps, unbalanced,
of the pairs before --filter, without their 743 PCR duplicates:
sample.same_strand.mcool (28781 pairs), sample.inward.mcool (21606 pairs),
sample.outward.mcool (13751 pairs).`, or `of the final pairs` without
`--filter`; with `--umi`, `without their 743 PCR duplicates by UMI`.

## metacool

From 50,000 contigs in the map, as a metagenome assembly may have, or with
`--matrix metacool`, the pipeline writes a `.metacool` file, made by
[metacooler](https://pypi.org/project/metacooler/)'s `create pairs`. It is a
cool file with one bin per fragment, as the default cool file without
`--binning`, or the bins of `--binning` (a bin size or a BED file of bins),
which cooler reads, with metacooler's tables of genomes and contigs on top of
it. It is neither zoomified nor balanced.

- Its contigs are not yet assigned to genomes: they are all in metacooler's
  `__unbinned__` genome, longest first, until `metacooler reassign` assigns
  them, from a binning such as metaTOR's.
- The contig of each bin is stored as an integer, where cooler tries an HDF5
  enum first, which is slow to write with many contigs (see
  [The contact map](guides/pipeline.md#the-contact-map)).
- Its metadata hold the command line of the run (`commands`), the restriction
  enzymes of `--enzyme` (`enzymes`), a list of their names, for the tools that
  read the file, such as metaTOR, to take when not given theirs (none for a
  fragment size, `mnase` or `dnase`, which cut at no site), and metacooler's
  counts of the contacts within and between contigs (`qc`), which
  `metacooler metadata get -k qc` prints. They are counted on the pairs, read
  by read, and split the contacts within a contig at 1001 bp: those whose
  reads are more than 1 kb apart are long-range (`intra_contig_long`, and per
  contig the `qc_intra_contig_long` column of the contigs table), the contacts
  metaTOR's `mge` reads from the map. hicstuff sets no threshold: it is
  metacooler's default for counts on the pairs, 1001 bp from metacooler 0.4.0.
  `metacooler qc` does not read these counts: it counts the contacts again,
  from the map's pixels, between the midpoints of the fragments, and
  `metacooler qc --store` would replace the counts on the pairs with those.
- It stores the sequences of its contigs, read from the genome (metacooler's
  `/sequences` group): the bases of each contig of the map, as the genome has
  them (case, N and other symbols too), packed four to a byte, and the md5 of
  each; not those of the contigs that `--size` and `--exclude` leave out. From
  an aligner's index without its FASTA file (`--genome` the prefix of a bwa or
  bowtie2 index), they are the bases that the index gives, in upper case. The
  tools that read the file, such as metaTOR (`metator pipeline MAP.metacool`,
  without `--assembly`) and metacooler, read them without the genome:
  `metacooler sequences export` writes them as FASTA or `.2bit`.
  With `--no-sequences`, it stores the md5 of each contig alone, which names
  the genome without holding it.

## Graal matrices

The format of [instaGRAAL](https://github.com/koszullab/instaGRAAL): a sparse
matrix of fragments, written as `abs_fragments_contacts_weighted.txt` (or
`<prefix>.mat.tsv`), next to `fragments_list.txt` and `info_contigs.txt`.

```text
564	564	1030
1	2	2
2	2	17
2	3	18
```

The first line holds the number of rows, of columns and of non-zero entries.
Each other line holds two fragments, as rows of `fragments_list.txt` counted
from 0, and the number of contacts between them. The matrix carries no
coordinates: commands that read one need its `fragments_list.txt` (`--frags`),
and for some its `info_contigs.txt` (`--chroms`).

## 2D bedgraph

One line per pair of bins with contacts, tab-separated, without a header:

```text
seq1	21	80	seq1	80	328	2
seq1	80	328	seq1	80	328	17
seq1	80	328	seq1	328	473	18
```

The columns are `chrom1`, `start1`, `end1`, `chrom2`, `start2`, `end2` and the
number of contacts. cooler reads it, given its bins. Those of the pipeline's
2D bedgraph are the fragments, which `fragments_list.txt` lists:

```bash
tail -n +2 fragments_list.txt | cut -f 2-4 > fragments.bed
cooler load -f bg2 fragments.bed abs_fragments_contacts_weighted.bg2 map.cool
```

## Distance law

The table of `pipeline --distance-law` and `distancelaw --outputfile-tabl`:

```text
## hicstuff v3.3.0
## distance_law
## columns: start_bp	p(s)	chrom
1	1e-09	seq1
2	1e-09	seq1
```

One line per distance bin, of each chromosome, arm or sample: the distance at
which the bin starts, in bp, the value of the distance law, and the name of
the chromosome, arm or sample. The pipeline writes the values before they are
normalised; `distancelaw` writes them normalised, and averaged with
`--average`.

## Centromeres

The file of `--centromeres`: one line, with the position of the centromere of
each chromosome, in bp, separated by spaces, in the order of the chromosomes
of the genome.

```text
150000 238000 114000
```

## Nucleosomes

The nucleosomes of a library, which `hicstuff nucleosomes` writes, and
`hicstuff pipeline` for a run with a nucleosome shift (a Micro-C library, `-e
mnase -m 5spm`), in its output directory: two bigWig tracks and a BED file,
named after the prefix (`<prefix>.nucleosome_positions.bw`, …), or without
one, in a run without a prefix (`nucleosome_positions.bw`, …). See
[Micro-C libraries](guides/micro-c.md#nucleosome-tracks-and-calls).
Coordinates are 0-based, intervals half-open, as in the BED file.

### The dyads

Each nucleosome is read where its dyad, the centre of the DNA it wraps, is
estimated:

- **from the pairs of a Micro-C library** (5' ends, `-m 5spm`): every mate of
  every pair, cis or trans, of the final pairs (without their PCR duplicates,
  if the run removed them). The dyad of a mate whose 1-based 5' end is `pos`
  is `(pos - 1) + h` on the forward strand and `(pos - 1) - h` on the
  reverse strand, clipped to `[0, length - 1]`, h being the nucleosome
  shift: 73 bp by default, the shift of the run's map;
- **from the BAM file of a paired-end MNase-seq library:** each fragment
  once, from the forward mate of its proper pair (flag 0x2), primary, mapped,
  neither a duplicate (0x400) nor QC-failed (0x200), whose template length
  `L` is positive and within `--fragment-sizes` (130 to 200 bp, both
  included), as deepTools' `bamCoverage --MNase` reads it. Its fragment is
  `[start, start + L)`, from its reference start, and its dyad
  `start + (L - 1) // 2`: the central base of an odd fragment, the left one of
  the two central bases of an even one.

### `nucleosome_positions.bw` and `nucleosome_coverage.bw`

Two tracks at 1 bp, in counts per million dyads (CPM): each dyad adds 10^6 /
N, N being the dyads of the library, to each bp it covers. They are written
in runs of equal value, zeros left out, and hold every chromosome of the
pairs file's `#chromsize` lines (of the run's contigs, for the pipeline), or of
the BAM's header, whatever `--exclude`.

| Track | Each dyad covers | Sums to |
|---|---|---|
| `nucleosome_positions.bw` | `[d - 20, d + 20)`: 40 bp centred on it, the "fragments shrunk to 40 bp" of MNase-seq | 40 × 10^6 |
| `nucleosome_coverage.bw` | The DNA its nucleosome protects. For a Micro-C mate whose 5' end, 0-based, is p: `[p, p + 2h + 1)` on the forward strand, `[p - 2h, p + 1)` on the reverse strand, the 2h + 1 bp about its dyad, 147 bp at the default shift. For an MNase-seq fragment, the fragment | (2h + 1) × 10^6 for Micro-C |

Each interval is clipped to its chromosome, so that a track sums to a little
less when dyads lie near the ends of the chromosomes. `hicstuff nucleosomes
--bam` writes no coverage track by default.

### `nucleosomes.bed`

The nucleosomes called, BED6+4: a first line, commented, naming the columns,
a second saying what the dyads are, `#nucleosome_shift_bp=73` for pairs, or
`#fragment_sizes_bp=130,200` for a BAM, then a line per call, in the order of
the chromosomes (of the pairs file's `#chromsize` lines, or of the BAM's
header), then of the dyad.

```text
#chrom	start	end	name	score	strand	signal	prominence	peak_to_flank	fuzziness
#nucleosome_shift_bp=73
IV	866041	866044	nuc1234	187	.	21.4	8.73	1.87	62
```

| Column | Content |
|---|---|
| `chrom` | The chromosome |
| `start`, `end` | 3 bp centred on the dyad p, `[p - 1, p + 2)`, clipped to the chromosome |
| `name` | `nuc1`, `nuc2`, … in the order of the file |
| `score` | `min(1000, round(100 × peak_to_flank))`, 0 when it is `NA` |
| `strand` | `.` |
| `signal` | The positions track at the dyad, in CPM |
| `prominence` | The prominence of the peak of the smoothed counts at the dyad (below), in dyads: its height over the higher of the lowest points on either side before a higher peak, within 1 kb |
| `peak_to_flank` | The mean of the positions track over `[p - 5, p + 5)`, over its mean over `[p - 73, p - 63)` and `[p + 63, p + 73)`, the outer 10 bp at each end of the 147 bp a nucleosome wraps; `NA` when the flanks are 0. It is the `nuc_score` of the R scripts the calls replace |
| `fuzziness` | The width of the peak of the smoothed counts at half its prominence, in bp: a well-positioned nucleosome has a narrow peak |

The calls are the peaks of the counts of dyads at each bp of a chromosome,
raw, smoothed with a Gaussian of 15 bp (standard deviation; zeros beyond the
chromosome): its local maxima, a plateau at its middle, of which the highest
of those closer than 100 bp is kept, the first of peaks as high. Every peak is
kept, whatever its scores: filter on them. A chromosome is called in windows
of 1 Mb that read 2 kb on either side, so that memory does not grow with its
length; the calls are those of the whole chromosome at once.

To read it in R, `read.table(f, comment.char = "#", col.names = c("chrom",
"start", "end", "name", "score", "strand", "signal", "prominence",
"peak_to_flank", "fuzziness"))`, or with rtracklayer, as a BED file with
`extraCols = c(signal = "numeric", prominence = "numeric", peak_to_flank =
"numeric", fuzziness = "numeric")`; the footprint of each nucleosome is then
`resize(x, 147, fix = "center")`. In Python, `pandas.read_csv(f, sep="\t",
comment="#", header=None)`.

## Log

`hicstuff_<date>.log`, in the output directory of a run: a header, then one
line per message, with its time and level.

```text
## hicstuff: v3.3.0 log file
## date: 2026-11-17 23:22:37
## cmd: hicstuff pipeline --mapping 5spm --enzyme DpnII --genome genome.fa --outdir out/ R1.fq.gz R2.fq.gz
## enzyme: DpnII
## input1: R1.fq.gz
## input2: R2.fq.gz
## ref: genome.fa
## aligner: bwa mem -5SPM in-process, pybwa 2.3.2 (bwa 0.7.18)
---
2026-11-17,23:22:37 :: INFO :: Checking content of fastq files.
2026-11-17,23:22:37 :: INFO :: 10000 reads found in each fastq file.
```

The `cmd` line is the command that ran the pipeline, quoted to paste in a
shell. A run started from Python, by `full_pipeline`, has none unless its
`cmd` argument gives one. With several pairs of FASTQ files, `input1` and
`input2` list the R1 and R2 files, comma-separated. The `aligner` line is written when bwa runs
in-process, or in mapping mode `5spm`. `hicstuff stats` reads the statistics
of the run from the log.

The header holds what the run was given: the `enzyme` line of a run given no
`--enzyme` is empty, and that of a run given `mnase` or `dnase`, in any case,
names the nuclease in lower case, the line after the header the 100 bp chunks
it cuts the genome into (`Enzyme is 'mnase', setting chunk size to 100 bp.`).
A run whose cool map is shifted to the dyads of its nucleosomes logs the
shift, and where it comes from, before it builds the map:
`Nucleosome shift: 73 bp (default for -e mnase -m 5spm).`, by default; or
`(given by --nucleosome-shift)`; or, with `--nucleosome-shift auto`,
`(strand cross-correlation peak at 146 bp)`, or, without a peak between 100
and 200 bp, `(default, as the strand cross-correlation tells none)`. A run
with a nucleosome shift writes the tracks and calls of its nucleosomes
([below](#nucleosomes)), and gives them in one line, whatever its map:
`Nucleosomes: 46010954 dyads, 70621 called (5.8 per kb, spacing 162 bp), h = 73 bp`:
the dyads, two per final pair; the nucleosomes called, and their number per kb
of the genome; their spacing; and the shift. With `--nucleosome-shift auto`
and no peak, it writes none, and says why in the line that starts with
`No nucleosome tracks nor calls:`. The run's first lines, after the header, say that it
infers its enzymes from its first reads, then what the reads told: the
enzymes, and for each the reads with its ligation junction and those that
start at its cut site; or the strongest of the enzymes tested, with a warning,
and that the genome is cut into chunks of 5000 bp. A run that starts from BAM
or pairs files, which do not tell the enzymes, says that it cuts these chunks.
Its report holds the whole inference ([below](#the-report-of-a-run)).

```text
## hicstuff: v4.1.0 log file
## date: 2026-12-08 01:46:20
## cmd: hicstuff pipeline --genome genome.fa --outdir out/ R1.fq.gz R2.fq.gz
## enzyme:
## input1: R1.fq.gz
## input2: R2.fq.gz
## ref: genome.fa
---
2026-12-08,01:46:20 :: INFO :: --enzyme not specified: inferring the restriction enzymes from the reads (see hicstuff enzyme).
2026-12-08,01:46:28 :: INFO :: Enzymes inferred from the first 1,000,000 read pairs: DpnII,HinfI.
2026-12-08,01:46:28 :: INFO :: DpnII (N^GATC_N): its ligation junction in 1.63% of the reads, 19.04 times as often as expected; reads starting at its cut site: 8.58%, 16.76 times as often.
2026-12-08,01:46:28 :: INFO :: HinfI (G^ANT_C): its ligation junction in 1.07% of the reads, 2.25 times as often as expected; reads starting at its cut site: 4.37%, 2.92 times as often; both at least 2 times, beside DpnII.
```

## The report of a run

The report of a run of `hicstuff pipeline`, for one sample, which the
pipeline writes at its end, and `hicstuff report` again from the run's
directory. It reads what the run wrote, and never runs it again. Its three
files are named after the sample: the run's prefix, or `hicstuff` for a run
without one (as its log is then `hicstuff_<date>.log`), unless
`hicstuff report --prefix` names it.

| File | What it holds |
|---|---|
| `<sample>.report.txt` | Every number of the report, for scripts: below. `hicstuff.report.read_report` reads it back. |
| `<sample>.report_mqc.yaml` | The run's row of [MultiQC](https://multiqc.info)'s General Statistics table: `multiqc <directory>` finds the files of several runs and gathers them into one table. |
| `<sample>.report.html` | A page to read the run with: its numbers, plots drawn by plotly.js (loaded from its CDN: offline, the page keeps its numbers and tables), its parameters and links to its outputs. |

### report.txt

`[section]`, then a key and its value per line; `[table: name]`, then a
header and a row per line, the fields separated by spaces. `NA` is a value
the run did not give: a step it did not take, or a file it did not write.
Integers are written as integers, a `_pct` with 2 decimals, a `_ratio` with
4, and lengths are in bp (`_bp`). The report's format is its first number,
`format_version`, which a key, a column, a unit or a MultiQC column that
changes or goes raises; one that comes does not.

```text
[pairs]
read_pairs          10000
reads               20000
mapped_reads        17876
mapped_reads_pct    89.38
…
```

| Section | Key | Unit | What it is | MultiQC |
|---|---|---|---|---|
| `report` | `format_version` | | The report's format: 1 | |
| | `sample` | | The sample's name | the row |
| | `outdir` | | The run's directory, as given | |
| | `hicstuff_version` | | The version of hicstuff that wrote the report | |
| | `written` | | When it was written, in local time | |
| `run` | `version` | | The version of hicstuff that ran the pipeline, from the log's header | |
| | `started` | | When the run started | |
| | `enzyme` | | `--enzyme`, `mnase` and `dnase` in lower case; for a run given none, what its log says it cut the genome with: the enzymes it inferred from its reads, or the size of its chunks (`5000`) | |
| | `input1`, `input2` | | The run's inputs | |
| | `genome` | | Its reference (the header's `ref`) | |
| | `aligner` | | The header's `aligner` line: bwa in-process, or mapping mode `5spm` | |
| | `duration_s` | s | How long the run took | |
| `commands` | `pipeline` | | The command line of the run, from the header's `cmd` | |
| `enzyme` | | | For a run given no `--enzyme` that started from reads: the enzymes it inferred from them, the section of [the enzyme report](#the-enzyme-report) | |
| `pairs` | `read_pairs` | pairs | The read pairs sequenced, as counted before the alignment; with `--skip-count`, half the reads aligned | Read pairs |
| | `reads` | reads | The reads aligned, single ends: twice the read pairs, or more in mapping mode `cutsite` | |
| | `mapped_reads` | reads | Those mapped with a quality of at least `--quality-min` | |
| | `mapped_reads_pct` | % | `mapped_reads` of `reads` | Mapped |
| | `mapped_pairs` | pairs | The pairs with both reads mapped | |
| | `mapped_pairs_pct` | % | `mapped_pairs` of `read_pairs`: more than 100 in mode `cutsite` | |
| | `short_contig_pairs` | pairs | Left out by `--size`, with a mate on a shorter contig | |
| | `filtered_pairs` | pairs | Removed by `--filter`; `NA` without it | |
| | `loops`, `uncuts`, `abnormal` | pairs | Of them, the loops, the uncuts, and the pairs on the same strand (`--` and `++`) | |
| | `filtered_pairs_pct` | % | `filtered_pairs` of `mapped_pairs` | |
| | `duplicates` | pairs | The PCR duplicates removed by `--duplicates`, or by `--umi`; `NA` without them | |
| | `duplicates_pct` | % | `duplicates` of `mapped_pairs` | Duplicates |
| | `final_pairs` | pairs | What is left: the pairs the matrix is built from | |
| | `final_pairs_pct` | % | `final_pairs` of `mapped_pairs` | |
| `contacts` | `pairs` | pairs | The pairs of the run's final pairs file | |
| | `cis` | pairs | Of them, those on one contig | |
| | `trans` | pairs | Those on two contigs | |
| | `trans_ratio` | ratio | `trans` of `pairs` | Trans |
| `mnase` | | | For a run given `--enzyme mnase`: the nucleosomes of its final pairs, measured on their 5' ends (mapping mode `5spm`), in the pass that counts them; with the other modes, `five_prime` alone, the others `NA`. See [Micro-C libraries](guides/micro-c.md#the-report) | |
| | `five_prime` | | `true` when the pairs record the 5' end of each mate: the header's `aligner` is `bwa mem -5SPM` | |
| | `nucleosome_shift_bp` | bp | The shift of the run's cool matrix, from its log (`Nucleosome shift: …`), or else from its metadata; `NA` for a matrix not shifted | |
| | `nucleosome_shift_source` | | `default`, the default of `-e mnase -m 5spm` (73 bp); `auto`, estimated (`--nucleosome-shift auto`), or the 73 bp it falls back on without a peak; or `user`, given by `--nucleosome-shift` | |
| | `correlation_pairs` | pairs | The cis pairs the strand cross-correlation is measured on: all of them, up to 5 million, drawn from a hash of the names of their reads | |
| | `nucleosome_fragment_length_bp` | bp | F, the lag from 80 to 220 bp at which the strand cross-correlation of the 5' ends peaks: the length of DNA a nucleosome protects, less one | |
| | `curves_shift_bp` | bp | The shift of the curves `_shifted` of `mnase_orientation_ps`: `nucleosome_shift_bp`, or else half of F (73 bp for an F outside 100 to 200 bp) | |
| | `nucleosome_repeat_length_bp` | bp | The period, from 140 to 220 bp, of the `++` and `--` pairs from 100 to 1500 bp, beyond their trend: the distance from one dyad to the next; `NA` without one | |
| | `orientation_convergence_bp` | bp | The distance from which the four orientations of the pairs, shifted, agree to 20 kb: each within 10 % of their mean in every bin of a logarithmic scale, or within 3 standard deviations of a count of that mean; `NA` if they still differ at 20 kb | |
| | `inward_excess_pct` | % | The `+-` pairs, shifted, closer than `orientation_convergence_bp`, beyond the mean of the other three orientations, of the cis pairs: the pairs of unligated spans of nucleosomes | |
| `matrix` | `format` | | `cool`, `mcool`, `metacool`, `bg2` or `graal`; `none` with `--matrix none` | |
| | `bins` | bins | Its bins; an mcool's at its finest resolution | |
| | `bin_size_bp` | bp | Their size; `NA` for one bin per fragment, or the bins of a BED file | |
| | `pixels` | | The pairs of bins with contacts | |
| | `contacts` | pairs | The sum of its pixels | |
| | `resolutions` | bp | An mcool's resolutions, comma-separated | |
| | `balanced` | | `true` when the cool matrix holds balancing weights | |
| `fragments` | `enzyme` | | The run's `enzyme`, above | |
| | `fragments` | | The restriction fragments, or chunks of a fixed size | |
| | `median_fragment_bp`, `mean_fragment_bp`, `longest_fragment_bp` | bp | Their lengths | |
| | `contigs` | | The contigs of the fragments | |
| | `genome_bp` | bp | Their length | |
| `distance_law` | `curves` | | The chromosomes or arms of the run's distance law (`--distance-law`); 0 without one | |
| `files` | `log`, `pairs`, `matrix`, `fragments`, `contigs`, `distance_law` | | The run's files that the report read, in its directory; `NA` for one it did not write | |

| Table | Column | Unit | What it is |
|---|---|---|---|
| `distance_law` | `distance_bp` | bp | The distances of the run's distance law, on its logarithmic scale |
| | `probability` | | The probability of a contact at that distance, averaged over the chromosomes or arms, with 6 significant digits |
| `enzyme_candidates`, `enzyme_hybrids`, `enzyme_junctions_per_read`, `enzyme_junction_positions` | | | With the section `enzyme`: the tables of [the enzyme report](#the-enzyme-report) |
| `mnase_cross_correlation` | `lag_bp` | bp | With the section `mnase`, for pairs of 5' ends: the lags from 0 to 400 bp |
| | `correlation` | | The strand cross-correlation of the 5' ends at that lag: of the counts of the `+` ends at each position with those of the `-` ends that lag further, centred on their means, with 6 significant digits |
| `mnase_orientation_ps` | `distance_bp` | bp | With the section `mnase`, for pairs of 5' ends: the start of each bin of 10 bp, from 0 to 1990 |
| | `plus_plus`, `minus_minus`, `plus_minus`, `minus_plus` | pairs | The cis pairs of each orientation (`++`, `--`, `+-`, `-+`, the mate first in the genome first) at a distance in the bin, as aligned |
| | `plus_plus_shifted`, `minus_minus_shifted`, `plus_minus_shifted`, `minus_plus_shifted` | pairs | The same, once each mate is moved by `curves_shift_bp` towards its dyad: `++` and `--` pairs keep their distance, `+-` pairs come closer, crossing into `-+` pairs below twice the shift |

The run writes no file of its own for the enzymes it inferred: its report
holds them, and `hicstuff report` takes them again from the run's report, that
in the directory of the report it writes, or else the run's own, when its
section `run` is of the same run (`started`).

### report_mqc.yaml

MultiQC's custom content, one section: `id: hicstuff`, `plot_type:
generalstats`, and the sample's row of the four columns above (read pairs,
mapped, duplicates, trans), each with its title, description and format. A
value that is `NA` leaves its column out of the row. Every sample's file
carries the same `id`, and MultiQC merges them into one table: with metaTOR's
report of the same sample, under the same name, the sample has one row.

## The enzyme report

The restriction enzymes of a library, inferred from its first reads by
`hicstuff enzyme`, and by `hicstuff cutsite` without `-e`; the report of a
pipeline run given no `--enzyme` holds its sections and tables. Its three
files are named after the prefix of the command (`-p`):

| File | What it holds |
|---|---|
| `<prefix>.enzyme_report.txt` | Every number of the inference, for scripts: below. `hicstuff.enzyme.read_inference` reads it back, from the kit's `read_txt`. |
| `<prefix>.enzyme_report_mqc.yaml` | The library's row of MultiQC's General Statistics table: `id: hicstuff_enzyme`, and the two columns below (junctions, cut-site starts). |
| `<prefix>.enzyme_report.html` | A page to read the inference with: the enzymes found, the marks of each enzyme tested, as a plot and a table, the junctions of the enzymes found, and the reads read. |

### How the enzymes are inferred

An enzyme leaves two marks in the reads of a Hi-C library, whose DNA it cuts,
and whose ends are filled in and joined:

- its ligation junction: two of its ends joined once filled in, from the
  site's start to its bottom strand's cut, then from its top strand's cut to
  its end (`GATCGATC` for DpnII, `^GATC`; `GANTANTC` for HinfI, `G^ANTC`). A
  read crosses one where its fragment was joined to another;
- its end, filled in, at the start of a read (`GATC`, `ANTC`): a read that
  starts at an end left unjoined (a dangling end), or at a junction where the
  reads were cut already, as `hicstuff cutsite` cuts them.

Each is counted in the first reads (1,000,000 read pairs by default), and
compared with the count that the reads' own composition expects: that of a
Markov chain of order 2 over their bases, which keeps their 3-mers, learnt on
the first 200,000 reads without their first 8 bases. An enzyme is the
library's when either of its marks is at least 4 times as frequent as expected
(`min_enrichment`), in at least 20 distinct sequences (`min_count`): a
junction with the 8 bases on each side of it, a read's first 16 bases. The
copies of one locus, its PCR duplicates or a repeat, are one sequence. Of two
enzymes whose marks hold one another, as BglII's junction `AGATCGATCT` holds
DpnII's `GATCGATC`, the longer is the library's only where its marks are at
least half the shorter's: otherwise they are the shorter's, which chance
flanked; and where they are, the shorter's marks are the longer's.

Beside an enzyme that is the library's, an enzyme whose two marks are both at
least 2 times as frequent as expected (`min_both_enrichment`), in as many
distinct sequences, is the library's too: as HinfI is beside DpnII in an Arima
library. Its marks are of fewer definite bases (`GANTANTC` and `ANTC`, 6 and 3,
against DpnII's 8 and 4), which chance makes many more of, and a second enzyme
leaves fewer of its own: in Arima libraries of 2x35 bp reads, HinfI's were 2.2
to 2.9 times as frequent as expected, and no other enzyme tested had both
above 1.05.

The enzymes tested are those of Hi-C and 3C protocols by default: DpnII
(MboI, Sau3AI), HinfI, DdeI, MseI, MluCI, HpaII (MspI), CviQI (Csp6I), BfaI,
CviAII, FatI, HindIII, NcoI, BglII, BamHI and EcoRI. `-c all` tests every
commercial enzyme Biopython knows that cuts inside its site and leaves a 5'
overhang, one per site and cuts. An enzyme that leaves a 3' overhang, as
NlaIII, or blunt ends, leaves no junction of its own, and is not tested.

### enzyme_report.txt

As [report.txt](#reporttxt): `[section]`, then a key and its value per line;
`[table: name]`, then a header and a row per line. Its format is its first
number, `format_version`: 1.

| Section | Key | Unit | What it is | MultiQC |
|---|---|---|---|---|
| `report` | `format_version` | | The report's format: 1 | |
| | `sample` | | The prefix's last part | the row |
| | `r1`, `r2` | | The FASTQ files read, comma-separated; no `r2` for single-end reads | |
| | `hicstuff_enzyme_version` | | The version of hicstuff that wrote the report | |
| | `written` | | When it was written, in local time | |
| `enzyme` | `enzymes` | | The enzymes found, the strongest first, comma-separated as `-e` takes them; `NA` when none stands out | |
| | `top_candidate` | | The enzyme tested whose marks are the strongest, of those whose marks are their own | |
| | `top_enrichment` | | How many times as frequent as expected its stronger mark is | |
| | `candidates` | | The enzymes tested: `hic`, `all`, or their names | |
| | `tested` | | How many | |
| | `min_enrichment` | | The enrichment a mark needs: 4 | |
| | `min_both_enrichment` | | The enrichment both marks of an enzyme need, beside an enzyme whose marks pass `min_enrichment`: 2 | |
| | `min_count` | | The distinct sequences a mark needs: 20 | |
| | `paired` | | `true` for read pairs, `false` for single-end reads | |
| | `read_pairs` | pairs | The read pairs read; `NA` for single-end reads | |
| | `reads` | reads | The reads read, of both mates | |
| | `bases` | bp | Their bases | |
| | `mean_read_length_bp`, `min_read_length_bp`, `max_read_length_bp` | bp | Their lengths | |
| | `gc_pct` | % | G and C of their A, C, G and T | |
| | `n_pct` | % | Their bases other than A, C, G and T | |
| | `junction_reads_pct` | % | The reads with a ligation junction of the enzymes found, of one or between two, as `hicstuff cutsite` finds them; `NA` without an enzyme | Junctions |
| | `r1_junction_reads_pct`, `r2_junction_reads_pct` | % | Of R1, of R2 | |
| | `junction_pairs_pct` | % | The read pairs with a junction in either read | |
| | `both_junction_pairs_pct` | % | The read pairs with a junction in each read | |
| | `mean_junctions_per_read` | | The junctions per read | |
| | `site_start_reads_pct` | % | The reads that start at a cut site of the enzymes found | Cut-site starts |
| | `seed_size_bp` | bp | The seed size of `hicstuff cutsite` (`-s`) | |
| | `cut_reads_pct` | % | The reads `hicstuff cutsite` would cut into two pieces or more, at the junctions, with that seed size | |
| | `mean_pieces_per_read` | | The pieces it would cut a read into: a read no longer than the seed size is none | |
| `commands` | `enzyme`, or `cutsite` | | The command line that wrote the report | |

| Table | Column | Unit | What it is |
|---|---|---|---|
| `enzyme_candidates` | `enzyme` | | An enzyme tested: those found first, then by the stronger of their marks |
| | `site` | | Its site and cuts, as Biopython writes them: `N^GATC_N`, `^` the top strand's cut, `_` the bottom one's |
| | `junction` | | Its ligation junction, and its reverse complement when it is another, comma-separated |
| | `start` | | Its ends, as a read that starts at one reads them |
| | `junctions` | | Its junctions in the reads |
| | `distinct_junctions` | | In how many sequences: a junction and the 8 bases on each side of it |
| | `expected_junctions` | | How many the reads' composition expects |
| | `junction_enrichment` | | `junctions` of `expected_junctions` |
| | `junction_reads_pct` | % | The reads with its junction |
| | `start_reads` | reads | The reads that start with its end |
| | `distinct_starts` | | In how many sequences: their first 16 bases |
| | `expected_start_reads` | reads | How many the reads' composition expects |
| | `start_enrichment` | | `start_reads` of `expected_start_reads` |
| | `start_reads_pct` | % | `start_reads` of the reads |
| | `called` | | `true` for an enzyme found |
| | `explained_by` | | For an enzyme whose marks would make it the library's, the enzyme whose marks they are, of a site that holds its own or that its own holds |
| | `isoschizomers` | | The other commercial enzymes of its site and cuts, comma-separated |
| `enzyme_hybrids` | `enzymes` | | Two enzymes found, `A+B` |
| | `junction`, `junctions`, `distinct_junctions`, `expected_junctions`, `junction_enrichment`, `junction_reads_pct` | | As above, for the junctions of an end of one joined to an end of the other, which a library cut by both holds |
| `enzyme_junctions_per_read` | `junctions` | | `0` to `3`, then `4+`: the junctions of the enzymes found in a read |
| | `reads`, `reads_pct` | reads, % | The reads with that many |
| `enzyme_junction_positions` | `position_bp` | bp | The start of a bin of positions in the reads, at most 50 bins |
| | `junctions` | | The junctions that start in it |
