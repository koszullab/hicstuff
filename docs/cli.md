# CLI reference

The `hicstuff` command has one subcommand per task. This page documents every
command and option; `-h/--help` prints the same in a terminal.

```console
hicstuff --help
hicstuff <command> --help
hicstuff --version
```

## Conventions

| Convention | Meaning |
|---|---|
| Contact maps | Every command that reads a map takes a cool file, a resolution of a `.mcool` (`file.mcool::/resolutions/<N>`), a 2D bedgraph or a graal matrix, recognised from the file. A graal matrix needs its `fragments_list.txt` with `--frags` for whatever uses coordinates. |
| Sizes | The bin sizes of `view`, `rebin` and `missview`, and the regions and distances of `view` and `scalogram`, take a unit: `500bp`, `10kb`, `2Mb`, in any case. Other sizes are whole numbers of bp. |
| Regions | `chr1`, or `chr1:1,000,000-2,000,000`, or `chr1:1Mb-2Mb`. |
| Output prefixes | `rebin`, `subsample` and `convert` take an output *prefix*, and add the extension of the format. |
| `-F, --force` | Replace an output that exists. In `cutsite`, `-F` is `--forward`. |
| `HICSTUFF_ALIGNER_BACKEND` | How bwa runs when `--aligner-backend` is not given: `auto`, `binary` or `python`. |
| `HICSTUFF_SORT=python` | Sort the pairs in Python even when a `sort` program is installed. |

New to the tool? Start with the [Quickstart](quickstart.md); for fragments,
bins, pairs and 3C events, see [Concepts](concepts.md).

## Run the pipeline

### `pipeline` { #pipeline }

Run the whole pipeline, from the reads (or BAM or pairs files) to a contact
map, or to its pairs file with `--matrix none`. **API:**
`hicstuff.pipeline.full_pipeline`. **Guide:**
[Running the pipeline](guides/pipeline.md).

```console
hicstuff pipeline [OPTIONS] INPUT1... [INPUT2...]
```

`INPUT1` and `INPUT2` are the R1 and R2 FASTQ files, or the two BAM files of
`--start-stage bam`. `--start-stage pairs` and `pairs_idx` take one pairs file.
Several pairs of FASTQ files, such as the lanes of a library, are read as one
library: give the R1 files, then the R2 files, comma-separated or as glob
patterns. See [Several pairs of FASTQ files](guides/pipeline.md#several-pairs-of-fastq-files).

**Recommended:** `--mapping 5spm`, which aligns the mates with
`bwa mem -5SPM`, in-process, and records each mate at its aligned 5' end. See
[Mapping modes](guides/alignment.md#mapping-modes).

| Option | Default | Description |
|---|---|---|
| `-g, --genome` | *required* | The reference: a FASTA file, or for bowtie2 and bwa the prefix of its index, with or without the FASTA. |
| `-S, --start-stage` | `fastq` | What the inputs are: `fastq`, `bam`, `pairs` (7 columns, uncompressed) or `pairs_idx` (9 columns, with fragments, plain or compressed: read, and sorted into the run's own file, never written). |
| `-e, --enzyme` | inferred | Comma-separated names of restriction enzymes (`DpnII,HinfI`); `mnase` or `dnase`, in any case, for 100 bp fragments, the log's header naming the nuclease in lower case; or a chunk size in bp. If not provided, the enzymes are inferred from the first million read pairs, as [`enzyme`](#enzyme) infers them: the log's header has an empty `enzyme`, the lines after it say what the reads tell, and the run's report holds the whole inference. Chunks of 5000 bp when no enzyme stands out, with a warning, or when the run starts from BAM or pairs files. |
| `-a, --aligner` | `bowtie2` | `bowtie2`, `bwa` or `minimap2`, for the mapping modes other than `5spm`, which aligns with `bwa`. |
| `--aligner-backend` | `auto` | How bwa runs: `binary` (the bwa program), `python` (in-process, through pybwa) or `auto` (the program if it is on `PATH`, pybwa otherwise, and pybwa first in mode `5spm`). Default: `$HICSTUFF_ALIGNER_BACKEND`, else `auto`. |
| `-m, --mapping` | `normal` | Mapping mode: `5spm`, the recommended one, `normal`, `iterative` or `cutsite`. See [Mapping modes](guides/alignment.md#mapping-modes). |
| `-q, --quality-min` | `30` | Minimum mapping quality of both mates of a pair. |
| `-R, --read-len` | the first read's | Length of the longest reads, for mapping mode `iterative`. |
| `--skip-count` | off | Do not count the reads of the FASTQ files before aligning them. |
| `-C, --circular` | off | The chromosomes are circular, for the distance law. |
| `-s, --size` | `0` | Minimum contig size in bp: shorter contigs, and the pairs with a mate on them, are left out. |
| `-f, --filter` | off | Remove the uncuts, loops and impossible pairs. Needs a restriction enzyme: given, or inferred from the reads. Refused with a chunk size, `mnase` or `dnase` (in any case), which cut at no site, and when no enzyme stands out in the reads. |
| `-D, --duplicates` | off | Remove the PCR duplicates. |
| `--umi` | off | Remove the PCR duplicates by UMI (sets `-D`): pairs at the same coordinates are duplicates only if their read names end with the same UMI, `@<read>_<UMI>` as umi_tools extract and autobcl2fastq write it, or `@<read>:<UMI>`, the 8th field of an Illumina name, as BCL Convert writes it (dual UMIs joined by `+`). The UMIs are compared whole, without a mismatch. The first read of each input must carry one: the run refuses to start otherwise. See [PCR duplicates by UMI](guides/filter.md#by-umi). |
| `-M, --matrix` | `cool`, or `metacool` from 50,000 contigs | Format of the contact map: `cool`, `metacool`, `bg2` or `graal`; or `none`, for no map: the run ends with its pairs file. `metacool` is [metacooler](https://pypi.org/project/metacooler/)'s cool file for metagenomes, made by `metacooler create pairs`: one bin per fragment, or the bins of `--binning`, but neither zoomified nor balanced. It is the default from 50,000 contigs in the map (those that `--size` and `--exclude` keep), with or without `--binning`, and the run warns of it: cooler is slow to write a cool file of that many contigs. `-M cool` writes the cool file all the same, and warns that it is slow. `-z true` and `--balancing-args`, options of the cool map, are refused with `metacool`, given or by default; `--binning`, `--balancing-args` and `--exclude` with `none`; all but for `--binning 0` and blank values. |
| `--no-sequences` | off | Store the md5 of each contig of a metacool map alone, not its bases. By default, a metacool map stores the sequences of its contigs (those of the map alone), read from the genome, a quarter of a byte per base, as `metacooler create pairs --fasta` stores them: metaTOR and metacooler then read them without the genome (`metator pipeline MAP.metacool`, with no `--assembly`). Refused with the other formats, which store none, given or by default: with fewer than 50,000 contigs in the map, the default format is `cool`, and `--no-sequences` is refused once the genome is read, before the reads are aligned. |
| `-b, --binning` | `0` | Bin the cool or metacool map: a bin size in bp (`1000`), or a BED file of bins (`bins.bed`: contig, start and end, tab-separated, no header line), whose bins on the contigs of the map are its bins; `0` keeps one bin per fragment. The pairs are binned from their positions. A BED file is checked before the run starts, and against the genome before the reads are aligned: its bins must be on contigs of the genome and end within them. |
| `-z, --zoomify` | `true` | With `--binning` at a bin size, write a multi-resolution `.mcool`; `-z false` writes one `.cool`. A metacool map, and the bins of a BED file, are not zoomified: the default is ignored there, and `-z true` refused. |
| `-B, --balancing-args` | none | More options for `cooler balance`, which balances a binned cool map (`-B "--max-iters 500"`), checked before the run starts. Balancing runs on `--threads` processes unless they set `--nproc`. A resolution that fails to balance is logged as a warning. |
| `-E, --exclude` | none | Chromosomes to leave out of the cool and metacool maps, separated by commas (`chrM,2u`). |
| `-d, --distance-law` | off | Write the table of the distance law. |
| `-c, --centromeres` | none | File of the centromeres' positions, to compute the distance law per arm. |
| `-r, --remove-centromeres` | `0` | bp to leave out on each side of each centromere, for the distance law (`--help` says kb, but the value is read in bp). |
| `-o, --outdir` | the current directory | Output directory. |
| `-P, --prefix` | none | Name of the output files: `sample.cool`, `sample.frags.tsv`, … |
| `-T, --tmpdir` | `<outdir>/tmp` | Directory of the temporary files. |
| `-n, --no-cleanup` | off | Keep the temporary files. In mapping mode `5spm`, also write the alignments (`for.bam`, `rev.bam`) and the pairs before fragments are assigned (`valid.pairs`), which the run otherwise does not write. |
| `--sort-buffer` | `2G` | Memory of each sort of the pairs: a number and a unit (`b`, `K`, `M`, `G` or `T`, kibibytes without one), or a percentage of the physical memory (`50%`), as `sort -S` takes it; checked before the run starts. Pairs that do not fit are sorted in parts, written to `--tmpdir`, then merged. |
| `--nucleosome-shift` | `73` with `-e mnase -m 5spm`, else none | Move each mate of an MNase library (Micro-C) towards the dyad of its nucleosome, by strand, as the cool map is built: `auto`, `none`, or a number of bp from 0 to 200 (`0` is `none`). By default, a run with `-e mnase` and `-m 5spm` is shifted by 73 bp, and other runs are not. `auto` estimates the shift from the final pairs of such a run instead, and shifts nothing in other runs. The run logs the shift and stores it in the map's metadata. A number shifts the pairs of any run in mapping mode `5spm`, whose pairs record the 5' end of each mate, and is refused in the other modes. The pairs files keep the positions as aligned; graal, bg2 and metacool maps are not shifted. See [Micro-C libraries](guides/micro-c.md). |
| `--nucleosome-tracks/--no-nucleosome-tracks` | on | In a run with a nucleosome shift, write the tracks and calls of its nucleosomes, from its final pairs, at that shift, whatever its map: `<prefix>.nucleosome_positions.bw`, `<prefix>.nucleosome_coverage.bw` and `<prefix>.nucleosomes.bed`, as [`nucleosomes`](#nucleosomes) writes them, and the log's line `Nucleosomes: …`. A run without a shift writes none, and neither does one whose `--nucleosome-shift auto` finds no peak, as a library without nucleosomes leaves it: its log says so. See [Micro-C libraries](guides/micro-c.md#nucleosome-tracks-and-calls). |
| `--orientation-maps/--no-orientation-maps` | on | Beside a cool map, write three more, its orientation maps: `<prefix>.same_strand.mcool`, of the `++` and `--` pairs, `<prefix>.inward.mcool`, of the `+-` pairs, and `<prefix>.outward.mcool`, of the `-+` pairs, as the pairs record their strands, the mate first in the genome first. They have the bins and resolutions of the map (`.cool` for a map that is not zoomified), are shifted as it is (`--nucleosome-shift`), but are not balanced, and hold the pairs before `--filter`, without their PCR duplicates with `-D`. Not written for graal, bg2, metacool and `--matrix none` runs. See [File formats](formats.md#orientation-maps). |
| `-p, --plot` | off | Save a plot of each step that has one, in `<outdir>/plots/`. |
| `-t, --threads` | `1` | Threads, and processes for balancing. |
| `-F, --force` | off | Replace the outputs and temporary files that exist. |

At its end, the run writes its report beside its outputs, as
[`report`](#report) does: `<prefix>.report.txt`, `<prefix>.report_mqc.yaml`
and `<prefix>.report.html`, or `hicstuff.report.*` without `--prefix`.

```bash
# Reads to a fragment-level cool, in the recommended mapping mode
hicstuff pipeline -m 5spm -e DpnII -g genome.fa -o out/ R1.fq.gz R2.fq.gz

# The same, its enzymes inferred from the reads
hicstuff pipeline -m 5spm -g genome.fa -o out/ R1.fq.gz R2.fq.gz

# An Arima library, filtered, binned at 1 kb and up, balanced
hicstuff pipeline -m 5spm -e DpnII,HinfI -b 1000 -t 8 -f -D -P sample -g genome.fa \
    -o out/ R1.fq.gz R2.fq.gz

# Reads aligned elsewhere with bwa mem -5SPM, one BAM file per mate
hicstuff pipeline -S bam -m 5spm -e DpnII -g genome.fa -o out/ R1.bam R2.bam

# The lanes of a library, read as one library
hicstuff pipeline -m 5spm -e DpnII -g genome.fa -o out/ lib1_*_R1.fq.gz lib1_*_R2.fq.gz

# A Micro-C library, binned at 100 bp and up, its contacts moved to the dyads
hicstuff pipeline -m 5spm -e mnase -b 100 -t 8 -D -g genome.fa -o out/ R1.fq.gz R2.fq.gz

# A library with UMIs in its read names (@<read>_<UMI>): duplicates by UMI
hicstuff pipeline -m 5spm -e DpnII -f --umi -g genome.fa -o out/ R1.fq.gz R2.fq.gz
```

## Processing

### `enzyme` { #enzyme }

Infer the restriction enzymes of a Hi-C library from its first reads, and
write their report. **API:** `hicstuff.enzyme.read_sample`,
`hicstuff.enzyme.infer`, `hicstuff.enzyme.write_report`. **Format:**
[The enzyme report](formats.md#the-enzyme-report).

```console
hicstuff enzyme [OPTIONS]
```

An enzyme leaves two marks in the reads of a Hi-C library: its ligation
junction, two of its ends filled in and joined (`GATCGATC` for DpnII,
`GANTANTC` for HinfI), which a read crosses where its fragment was joined to
another; and its end at the start of reads (`GATC`, `ANTC`), those that start
at an end left unjoined, or where the reads were cut already. An enzyme tested
whose marks are at least 4 times as frequent as the reads' composition expects
them, in at least 20 distinct sequences, is the library's; beside it, so is an
enzyme whose two marks are both at least 2 times as frequent, as HinfI's are
beside DpnII's in an Arima library: its marks, of fewer definite bases, are
many more by chance. `enzyme` prints
those it finds, comma-separated as `-e` takes them, or nothing when none
stands out, and writes their report: the marks of each enzyme tested, and the
junctions of those found. [`cutsite`](#cutsite) and [`pipeline`](#pipeline)
infer the enzymes so when not given `-e`.

| Option | Default | Description |
|---|---|---|
| `-F, --forward` | *required* | The R1 FASTQ file, plain or gzipped; several, comma-separated, are read one after the other. |
| `-R, --reverse` | none | The R2 FASTQ file, or files; without it, the reads are single-end. |
| `-p, --prefix` | the R1 file's name | The report's files: `<prefix>.enzyme_report.txt`, `<prefix>.enzyme_report.html` and `<prefix>.enzyme_report_mqc.yaml`. By default, the R1 file's name without its extensions and its mate's tag (`sample` for `sample_R1.fq.gz`), in the current directory. |
| `-n, --reads` | `1000000` | The read pairs read, from the start of the files; `0` reads them all. |
| `-c, --candidates` | `hic` | The enzymes tested: `hic`, those of Hi-C and 3C protocols (DpnII, HinfI, DdeI, MseI, MluCI, HpaII, CviQI, BfaI, CviAII, FatI, HindIII, NcoI, BglII, BamHI and EcoRI, and their isoschizomers: MboI is DpnII's); `all`, every commercial enzyme that cuts inside its site and leaves a 5' overhang; or names, comma-separated. An enzyme that leaves a 3' overhang or blunt ends, as NlaIII, leaves no junction of its own, and is not tested. |
| `-s, --seed-size` | `20` | The seed size of [`cutsite`](#cutsite), for the reads it would cut. |

```bash
hicstuff enzyme -F R1.fq.gz -R R2.fq.gz -p qc/sample
# Cut the reads at the junctions of the enzymes found
hicstuff cutsite -e "$(hicstuff enzyme -F R1.fq.gz -R R2.fq.gz)" \
    -F R1.fq.gz -R R2.fq.gz -p cut/sample
```

### `digest` { #digest }

Cut a genome into restriction fragments, and write `fragments_list.txt` and
`info_contigs.txt`. **API:** `hicstuff.digest.write_frag_info`. **Guide:**
[Digesting a genome](guides/digest.md).

```console
hicstuff digest [OPTIONS] FASTA
```

| Option | Default | Description |
|---|---|---|
| `-e, --enzyme` | *required* | Restriction enzyme, or several separated by commas; or a fragment size in bp, at least 50. |
| `-o, --outdir` | the current directory | Output directory. It must not exist, unless `--force` is given: name one. |
| `-s, --size` | `0` | Minimum contig size in bp: shorter contigs are left out. |
| `-c, --circular` | off | The genome is circular. Changes nothing in the fragments. |
| `-p, --plot` | off | Show a histogram of the fragments' lengths. |
| `-f, --figdir` | none | With `--plot`, save the histogram as `frags_hist.pdf` in this directory. |
| `-F, --force` | off | Write into an output directory that exists. |

```bash
hicstuff digest -e DpnII,HinfI -o digest/ genome.fa
```

### `filter` { #filter }

Remove the uncuts, loops and impossible pairs from a pairs file with
fragments. **API:** `hicstuff.filter.get_thresholds`,
`hicstuff.filter.filter_events`. **Guide:**
[Filtering 3C events](guides/filter.md).

```console
hicstuff filter [OPTIONS] INPUT_PAIRS OUTPUT_PAIRS
```

`INPUT_PAIRS` is an uncompressed pairs file of 9 columns, `OUTPUT_PAIRS` the
pairs kept, in the same format.

| Option | Default | Description |
|---|---|---|
| `-t, --thresholds` | estimated | The thresholds, in restriction sites, as `UNCUT-LOOP` (`4-5`). |
| `-i, --interactive` | off | Show the events by distance, and ask for the thresholds. |
| `-p, --plot` | off | Show the events by distance and by kind, or save them with `--figdir`. |
| `-f, --figdir` | none | With `--plot`, save the plots in this directory: `event_distribution.pdf`, and `event_distance.pdf` when the thresholds are estimated. With `--thresholds`, the directory must exist already. |
| `-P, --prefix` | none | The library's name, in the plots' titles. |

```bash
hicstuff filter --plot --figdir figures/ valid_idx.pairs valid_idx_filtered.pairs
hicstuff filter --thresholds 4-5 valid_idx.pairs valid_idx_filtered.pairs
```

## Alignment

### `iteralign` { #iteralign }

Align the reads of one FASTQ file iteratively: truncated to 40 bases first,
then extended by 20 bases at a time while they do not align. **API:**
`hicstuff.iteralign.iterative_align`. **Guide:**
[Aligning reads](guides/alignment.md#hicstuff-iteralign).

```console
hicstuff iteralign [OPTIONS] READS_FQ
```

| Option | Default | Description |
|---|---|---|
| `-g, --genome` | *required* | The genome's bowtie2 or bwa index, built beforehand, or its FASTA for minimap2. |
| `-o, --out-bam` | *required* | The BAM file to write. |
| `-a, --aligner` | `bowtie2` | `bowtie2`, `bwa` or `minimap2`. |
| `--aligner-backend` | `auto` | How bwa runs, as in [`pipeline`](#pipeline). |
| `-l, --min-len` | `40` | Length the reads are first truncated to: no aligner aligns a read of 20 bases (see [Aligning reads](guides/alignment.md#iterative)). |
| `-R, --read-len` | the first read's | Length of the longest reads. |
| `-t, --threads` | `1` | Threads of the aligner. |
| `-T, --tempdir` | the current directory | Directory of the temporary files. |

```bash
hicstuff iteralign -g genome.fa -o R1.bam -t 8 R1.fq.gz
```

### `cutsite` { #cutsite }

Cut the reads of a pair of FASTQ files at the ligation sites of the enzymes,
and pair the pieces again, or write them as single-end reads (`-m single`).
**API:** `hicstuff.cutsite.cut_ligation_sites`.
**Guide:** [Aligning reads](guides/alignment.md#hicstuff-cutsite).

```console
hicstuff cutsite [OPTIONS]
```

| Option | Default | Description |
|---|---|---|
| `-F, --forward` | *required* | The R1 FASTQ file. |
| `-R, --reverse` | *required*, except with `-m single` | The R2 FASTQ file, its reads in the same order. With `-m single` and without it, the reads of `-F` are cut alone. |
| `-p, --prefix` | *required* | Output prefix: writes `<prefix>_R1.fq.gz` and `<prefix>_R2.fq.gz`, or `<prefix>.fq.gz` with `-m single`. |
| `-e, --enzyme` | inferred | Comma-separated names of restriction enzymes (`DpnII,HinfI`). If not provided, the enzymes are inferred from the first million read pairs, as [`enzyme`](#enzyme) infers them: `cutsite` writes their report, `<prefix>.enzyme_report.txt`, `.html` and `_mqc.yaml`, and stops when none stands out. |
| `-m, --mode` | `for_vs_rev` | The pieces paired: each of R1 with each of R2 (`for_vs_rev`), every two (`all`), or those next to each other (`pile`); or none, each piece written once as a single-end read (`single`). |
| `-s, --seed-size` | `20` | A read is cut at a site only when the piece before it is longer than this; a shorter last piece is dropped. |
| `-t, --threads` | `1` | Worker processes that cut the reads; `1` cuts them in hicstuff's own. The new files are the same, byte for byte, whatever the number. |

```bash
hicstuff cutsite -F R1.fq.gz -R R2.fq.gz -p cut/sample -e DpnII -t 4
```

## Matrix operations

### `rebin` { #rebin }

Write a contact map at a coarser resolution, in its format. **API:**
`hicstuff.hicstuff.bin_sparse`, `hicstuff.hicstuff.bin_bp_sparse`. **Guide:**
[Working with matrices](guides/matrices.md#hicstuff-rebin).

```console
hicstuff rebin [OPTIONS] CONTACT_MAP OUT_PREFIX
```

| Option | Default | Description |
|---|---|---|
| `-b, --binning` | `1` | Number of bins to merge (`10`), or a bin size in bp (`10kb`). |
| `-f, --frags` | none | The `fragments_list.txt` of a graal matrix, which needs it. |
| `-c, --chroms` | none | The `info_contigs.txt` of a graal matrix, which needs it. |
| `-F, --force` | off | Replace an output that exists. |

```bash
# Writes out/map_10kb.cool
hicstuff rebin -b 10kb out/abs_fragments_contacts_weighted.cool out/map_10kb
```

### `subsample` { #subsample }

Draw contacts at random from a contact map, every contact with the same
chance. **API:** `hicstuff.hicstuff.subsample_contacts`. **Guide:**
[Working with matrices](guides/matrices.md#hicstuff-subsample).

```console
hicstuff subsample [OPTIONS] CONTACT_MAP SUBSAMPLED_PREFIX
```

| Option | Default | Description |
|---|---|---|
| `-p, --prop` | `0.1` | The proportion of contacts to draw, between 0 and 1, or their number, above 1. |
| `-F, --force` | off | Replace an output that exists. |

```bash
hicstuff subsample -p 20000000 deep.cool deep_20M   # deep_20M.cool
```

### `convert` { #convert }

Write a contact map in another format. **API:**
`hicstuff.io.flexible_hic_loader`, `hicstuff.io.flexible_hic_saver`.
**Guide:** [Working with matrices](guides/matrices.md#hicstuff-convert).

```console
hicstuff convert [OPTIONS] CONTACT_MAP PREFIX
```

| Option | Default | Description |
|---|---|---|
| `-T, --to` | `cool` | The output format: `cool`, `bg2` or `graal`. |
| `-f, --frags` | none | The `fragments_list.txt` of a graal input, which needs it. |
| `-c, --chroms` | none | The `info_contigs.txt` of a graal input, for a graal output. |
| `-g, --genome` | none | The genome's FASTA, to compute the GC content of the bins of a cool or graal output. |
| `-F, --force` | off | Replace an output that exists. |

```bash
hicstuff convert -T graal out/abs_fragments_contacts_weighted.cool graal/sample
hicstuff convert -f fragments_list.txt -c info_contigs.txt \
    abs_fragments_contacts_weighted.txt sample
```

## Analysis and visualisation

### `view` { #view }

Draw a contact map, or the log2 ratio of two, as a heatmap. **API:**
`hicstuff.view.plot_matrix`. **Guide:**
[Working with matrices](guides/matrices.md#hicstuff-view).

```console
hicstuff view [OPTIONS] CONTACT_MAP [CONTACT_MAP2]
```

| Option | Default | Description |
|---|---|---|
| `-o, --output` | a window | The image to write, in the format of its extension. |
| `-b, --binning` | `1` | Number of bins to merge (`10`), or a bin size in bp (`10kb`). |
| `-f, --frags` | none | The `fragments_list.txt` of a graal matrix, for binning in bp, `--lines` and `--region`. |
| `-r, --region` | the whole map | The region to draw (`chr1:1Mb-2Mb`), or two separated by `;` to draw the contacts between them. |
| `-t, --trim` | none | Remove the bins whose number of contacts, in log scale, lies more than this many robust standard deviations (1.4826 times the median absolute deviation) below the median. |
| `-n, --normalize` | off | Balance the map (ICE) before drawing it. |
| `-N, --n-mad` | `3.0` | With `--normalize`, leave out of the balancing the bins more than this many robust standard deviations below the median, as `--trim` measures them. |
| `-d, --despeckle` | off | Replace the outlier pixels by the median of their diagonal. |
| `-T, --transform` | none | Draw `log2`, `log10`, `ln`, `sqrt` or `exp<x>` (`exp0.2`) of the contacts. |
| `-M, --max` | `99%` | Top of the colour scale: a value, or a percentile of the non-zero pixels (`99%`). |
| `-m, --min` | `0` | Bottom of the colour scale, the same way. |
| `-c, --cmap` | `Reds` | Matplotlib colour map. For a ratio, `seismic` unless a diverging one is given. |
| `-l, --lines` | off | Draw lines between chromosomes. Not with `--region`. |
| `-D, --dpi` | `300` | Resolution of the image, in dots per inch. |
| `-C, --circular` | off | The genome is circular. Changes nothing in the drawing. |

```bash
hicstuff view -b 10kb -n -r chr3:1Mb-2Mb -o chr3.png \
    out/sample.mcool::/resolutions/1000
hicstuff view -b 10kb -n -o ratio.png mutant.cool wild_type.cool
```

### `scalogram` { #scalogram }

Draw the contacts of each bin within growing distances of it. **API:**
`hicstuff.hicstuff.scalogram`. **Guide:**
[Working with matrices](guides/matrices.md#hicstuff-scalogram).

```console
hicstuff scalogram [OPTIONS] CONTACT_MAP
```

| Option | Default | Description |
|---|---|---|
| `-o, --output` | a window | The image to write. |
| `-n, --normalize` | off | Balance the map (ICE) first. |
| `-d, --despeckle` | off | Replace the outlier pixels first. |
| `-t, --threads` | `1` | Accepted, but changes nothing: despeckling runs on one thread. |
| `-i, --indices` | the whole map | The bins drawn: bin numbers (`100-200`) or a region (`chr1:1Mb-3Mb`). [Fails without `--range`](guides/matrices.md#hicstuff-scalogram) in 3.3.0. |
| `-r, --range` | every distance | The distances drawn, in bins (`0-50`) or bp (`10kb-500kb`). [Selects the wrong axis](guides/matrices.md#hicstuff-scalogram) in 3.3.0. |
| `-f, --frags` | none | The `fragments_list.txt` of a graal matrix, for regions and distances in bp. |
| `-C, --cmap` | `viridis` | Matplotlib colour map. |

```bash
hicstuff scalogram -n -o scalogram.png out/sample.mcool::/resolutions/5000
```

### `distancelaw` { #distancelaw }

Compute, normalise, average and plot the distance law. **API:**
`hicstuff.distance_law`. **Guide:** [The distance law](guides/distance-law.md).

```console
hicstuff distancelaw [OPTIONS]
```

One of `--pairs` and `--dist-tbl` is required.

| Option | Default | Description |
|---|---|---|
| `-p, --pairs` | none | A pairs file to compute the distance law from. |
| `-d, --dist-tbl` | none | Distance law tables, separated by commas, instead of `--pairs`. |
| `-f, --frags` | none | The `fragments_list.txt` of the pairs: distances are then measured between fragments, and the pairs need the `frag1` and `frag2` columns. |
| `-a, --average` | off | Average the curves of the chromosomes or arms. Needed for several tables. |
| `-b, --big-arm-only` | none | Average only the arms or chromosomes longer than this many bp. |
| `-c, --centromeres` | none | File of the centromeres' positions: one curve per arm. Needs `--pairs` and `--frags`. |
| `-r, --remove-centromeres` | `0` | bp to leave out on each side of each centromere (`--help` says kb, but the value is read in bp). |
| `-C, --circular` | off | Measure distances around circular chromosomes. |
| `-B, --base` | `1.1` | Each distance bin is this many times as wide as the one before it. |
| `-i, --inf` | `3000` | The shortest distance plotted and normalised over, in bp. |
| `-s, --sup` | the longest | The longest distance plotted and normalised over, in bp. |
| `-l, --labels` | the chromosomes, or `Sample <n>` | Names of the curves, separated by commas. |
| `-o, --outputfile-img` | a window | The image to write. |
| `-O, --outputfile-tabl` | none | Write the curves plotted as a table. |

```bash
hicstuff distancelaw -p valid_idx.pairs -f fragments_list.txt -o ps.pdf
hicstuff distancelaw -d wt/distance_law.txt,ko/distance_law.txt -a -l WT,KO -o ps.pdf
```

### `missview` { #missview }

Show which bins of a genome reads of a given length cannot reach. **Guide:**
[Working with matrices](guides/matrices.md#hicstuff-missview).

```console
hicstuff missview [OPTIONS] GENOME OUTPUT
```

`GENOME` is a FASTA file, `OUTPUT` the image to write.

| Option | Default | Description |
|---|---|---|
| `-R, --read-len` | *required* | Length of the simulated reads, in bp. |
| `-b, --binning` | `5000` | Resolution of the map, in bp (`5000` or `5kb`). |
| `-a, --aligner` | `bowtie2` | `bowtie2`, `bwa` (as mapping mode `5spm` aligns) or `minimap2`, for reads of 100 bp or more only. |
| `--aligner-backend` | `auto` | How bwa runs, as in [`pipeline`](#pipeline). |
| `-t, --threads` | `1` | Threads. |
| `-T, --tmpdir` | a new temporary directory | Directory of the temporary files, kept after the run. |
| `-F, --force` | off | Replace the temporary files that exist in `--tmpdir`. |

```bash
hicstuff missview -a bwa -R 75 -b 5kb genome.fa missing.png
```

### `nucleosomes` { #nucleosomes }

Call the nucleosomes of a library, and write their positions and their
coverage: from the pairs of a Micro-C library, each mate of which gives the
dyad of its nucleosome, or from the BAM file of a paired-end MNase-seq
library, each fragment of which gives one, at its centre. `pipeline` writes
them for a Micro-C run. **Guide:** [Micro-C
libraries](guides/micro-c.md#nucleosome-tracks-and-calls). **API:**
`hicstuff.nucleosomes`. **Format:** [Nucleosomes](formats.md#nucleosomes).

```console
hicstuff nucleosomes (--pairs FILE | --bam FILE) -o OUTDIR -P PREFIX [OPTIONS]
```

It writes, in `OUTDIR`: `<prefix>.nucleosome_positions.bw`, each dyad spread
over 40 bp; `<prefix>.nucleosome_coverage.bw`, the DNA each nucleosome
protects; both in counts per million dyads, at 1 bp; and
`<prefix>.nucleosomes.bed`, the nucleosomes called, with their scores. It logs
what it found, as the pipeline's log does:
`Nucleosomes: 46010954 dyads, 70621 called (5.8 per kb, spacing 162 bp), h = 73 bp`.

| Option | Default | Description |
|---|---|---|
| `--pairs` | | A pairs file of 5' ends, plain or gzipped, as `pipeline -m 5spm` writes it: the final pairs of a Micro-C run. Each mate, of cis and trans pairs, moved along its strand by the nucleosome shift, gives a dyad. Its `#chromsize` lines give the length of each chromosome. |
| `--bam` | | A BAM file of paired-end MNase-seq reads, sorted or not. The forward mate of each proper pair, neither a duplicate, nor QC-failed, nor secondary or supplementary, gives its fragment, from its start to its template length, and its dyad, its centre. |
| `-o, --outdir` | *required* | Output directory, made if missing. |
| `-P, --prefix` | *required* | Prefix of the output files. |
| `--nucleosome-shift` | `73` | With `--pairs`: how far the 5' end of each mate is moved along its strand to the dyad of its nucleosome, in bp, from 1 to 200, as `pipeline --nucleosome-shift`. To match the map of a run, give its shift: its log's `Nucleosome shift:` line, or its cool's `nucleosome_shift_bp`. `auto` measures it on the pairs, from the strand cross-correlation of their 5' ends, and stops with an error when that has no peak from 100 to 200 bp. |
| `--fragment-sizes` | `130,200` | With `--bam`: the fragments kept, from `MIN` to `MAX` bp, both included, as deepTools' `bamCoverage --MNase` keeps them. |
| `--coverage/--no-coverage` | on with `--pairs`, off with `--bam` | Write the coverage track. Off with `--bam`, whose fragments a coverage track of their own shows already (tinymapper's `….130-200.CPM.bw`). |
| `-T, --tmpdir` | the system's temporary directory | Where the dyads of a large pairs file are kept while they are sorted, beyond 50 million. |
| `-F, --force` | off | Replace the output files that exist. Without it, the command stops before it reads anything. |

```bash
# The nucleosomes of a Micro-C run, at its shift, 73 bp by default
hicstuff nucleosomes --pairs out/sample.valid_idx_pcrfree.pairs.gz -o out/ -P sample

# At the shift the run estimated (--nucleosome-shift auto), 59 bp
hicstuff nucleosomes --pairs out/sample.valid_idx_pcrfree.pairs.gz --nucleosome-shift 59 \
    -o out/ -P sample_59

# The nucleosomes of a paired-end MNase-seq library
hicstuff nucleosomes --bam sample.bam --fragment-sizes 130,200 -o tracks/ -P sample
```

### `stats` { #stats }

Summarise the log of a pipeline run: reads aligned, contacts kept, pairs
removed by each filter. **API:** `hicstuff.stats.get_pipeline_stats`.

```console
hicstuff stats LOG_FILE
```

```console
$ hicstuff stats out/hicstuff_20261117221914.log
Sample:             hicstuff_20261117221914.log
Total read pairs:   10,000
Mapped reads:       17,876 (89.38%  of all reads)
Unmapped reads:     2,124 (10.62%  of all reads)
Recovered contacts: 7,891 (78.91%  of all read pairs)
Removed contacts:   0 (0.0% of all contacts)
  Small contigs:    0 (0.0% of all contacts)
  Filtered out:     0 (0.0% of all contacts)
    Loops:          0 (0.0% of all contacts)
    Uncuts:         0 (0.0% of all contacts)
    Weirds:         0 (0.0% of all contacts)
  PCR duplicates:   0 (0.0% of all contacts)
Final contacts:     7,891 (100.0% of all contacts)
```

A log of a run started from pairs holds no alignment statistics, and `stats`
stops with an error. [Running the pipeline](guides/pipeline.md#reading-the-log)
explains each line.

### `report` { #report }

Write the report of a pipeline run: its numbers, its row of MultiQC's General
Statistics table, and a page to read it with. It reads what the run left in
its directory, and never runs it again: its log (the numbers `stats` reads),
its final pairs, its matrix, its fragments and its distance law. `pipeline`
writes it at its end. **API:** `hicstuff.report.write_report`. **Format:**
[The report of a run](formats.md#the-report-of-a-run).

```console
hicstuff report [OPTIONS] RUN_DIR
```

`RUN_DIR` is the run's output directory, the `--outdir` of `pipeline`. The
report's files are `<sample>.report.txt`, `<sample>.report_mqc.yaml` and
`<sample>.report.html`, `<sample>` being the run's prefix, or `hicstuff` for a
run without one.

| Option | Default | Description |
|---|---|---|
| `-l, --log` | the newest log in `RUN_DIR` | The run's log, `<prefix>.hicstuff_<date>.log` or `hicstuff_<date>.log`: the run to report, when several are in one directory. |
| `-p, --prefix` | the run's prefix, or `hicstuff` | The sample's name, which names the report's files and its MultiQC row. |
| `-o, --outdir` | `RUN_DIR` | Directory of the report, made if missing. Its page links to the run's outputs from there. |

```bash
# The report of a run, again
hicstuff report out/

# The reports of several runs, then one MultiQC table of their numbers
hicstuff report runs/S1/ -o reports/
hicstuff report runs/S2/ -o reports/
multiqc reports/
```
