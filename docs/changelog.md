# Changelog

Every change a user can notice, by version, in
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/)'s format. Versions
follow [semantic versioning](https://semver.org).

## Unreleased

## [4.4.0] - 2026-12-20

### Added

- `hicstuff pipeline --umi` removes the PCR duplicates by UMI, and sets
  `--duplicates`: pairs at the same coordinates are duplicates only if their
  read names end with the same UMI, `@<read>_<UMI>` as umi_tools extract and
  autobcl2fastq write it, or `@<read>:<UMI>`, the 8th field of an Illumina
  name, as BCL Convert writes it, dual UMIs joined by `+`. The first pair of
  each UMI at given coordinates is kept; UMIs are compared whole. The run
  refuses to start when the first read of an input carries no UMI. Its log has
  two more lines, `Removing PCR duplicates by UMI: …` and `<n> pairs kept for
  their UMI: …`, and a warning when pairs carry no UMI; the line that
  `hicstuff stats` and the report read is the same. The orientation maps lose
  the same duplicates, and their line ends `PCR duplicates by UMI`. In the
  API, `full_pipeline(umi=True)`, `filter_pcr_dup(umi=True)` and
  `hicstuff.io.read_umi`. See [PCR duplicates](guides/filter.md#by-umi).

## [4.3.0] - 2026-12-14

### Added

- `hicstuff pipeline --nucleosome-shift auto|INT|none` moves each mate of an
  MNase library (Micro-C) towards the dyad of its nucleosome, by strand, as the
  cool map is built: by default, 73 bp in a run with `-e mnase` and `-m 5spm`,
  and nothing in other runs; `auto` estimates the shift from the strand
  cross-correlation of the 5' ends of the final pairs of such a run (half the
  lag at which it peaks, 73 bp when that is outside 100 to 200 bp), and shifts
  nothing in other runs either; a number of bp, up to 200, shifts the pairs of
  any run in mapping mode `5spm`, and is refused in the other modes, whose
  pairs do not record the 5' ends of the mates. The log gives the shift
  (`Nucleosome shift: 73 bp (default for -e mnase -m 5spm).`), and the cool
  map, at every resolution, stores it in its metadata: `nucleosome_shift_bp`,
  `nucleosome_shift_source` (`default`, `auto` or `user`) and, estimated,
  `nucleosome_fragment_length_bp`. The pairs files keep the positions as
  aligned; graal, bg2 and metacool maps are not shifted, and a run without a
  shift writes its cool map as before, with `cooler cload pairs`. In the API,
  `full_pipeline(nucleosome_shift="default")`, and the module
  `hicstuff.mnase`. See [Micro-C libraries](guides/micro-c.md).
  ([#154](https://github.com/koszullab/hicstuff/pull/154), [#156](https://github.com/koszullab/hicstuff/pull/156))
- The report of an MNase run (`-e mnase`) measures its nucleosomes on the 5'
  ends of its final pairs (`-m 5spm`), in the pass that counts its cis and
  trans pairs: the section `mnase` of `report.txt` (the fragment length F at
  which the strand cross-correlation peaks, the shift of the matrix, the
  nucleosome repeat length, the distance from which the four orientations of
  the pairs agree, and the excess of inward pairs that unligated spans of
  nucleosomes leave), the tables `mnase_cross_correlation` and
  `mnase_orientation_ps` (the pairs of each orientation from 0 to 2 kb, as
  aligned and shifted), and the section Nucleosomes of its page. The report of
  an MNase run in another mapping mode says to map with `-m 5spm`.
  ([#154](https://github.com/koszullab/hicstuff/pull/154))
- `hicstuff nucleosomes` calls the nucleosomes of a library, and writes their
  positions and coverage: from the pairs of a Micro-C library (`--pairs`),
  each mate of which, moved along its strand by the nucleosome shift (73 bp
  by default, or `--nucleosome-shift INT|auto`), gives the dyad of its
  nucleosome, or from the BAM file of a paired-end MNase-seq library
  (`--bam`), each fragment of which, within `--fragment-sizes` (130 to 200
  bp, both included), gives one, at its centre. It writes
  `<prefix>.nucleosome_positions.bw`, each dyad spread over 40 bp, and
  `<prefix>.nucleosome_coverage.bw`, the DNA each nucleosome protects
  (`--coverage/--no-coverage`, on with `--pairs` and off with `--bam` by
  default), both in counts per million dyads at 1 bp, and
  `<prefix>.nucleosomes.bed`, the nucleosomes called, BED6+4, with their
  signal, prominence, peak-to-flank ratio and fuzziness: the peaks of the
  counts of dyads smoothed with a Gaussian of 15 bp, at least 100 bp apart.
  It replaces the lab's R scripts, which called the nucleosomes of one
  chromosome. In the API, the module `hicstuff.nucleosomes`. See
  [File formats](formats.md#nucleosomes).
  ([#156](https://github.com/koszullab/hicstuff/pull/156))
- `hicstuff pipeline` writes the tracks and calls of the nucleosomes of a run
  with a nucleosome shift, by default every run with `-e mnase -m 5spm`, from
  its final pairs, at the shift of its map, whatever its matrix:
  `<prefix>.nucleosome_positions.bw`, `<prefix>.nucleosome_coverage.bw` and
  `<prefix>.nucleosomes.bed`, as `hicstuff nucleosomes` writes them. The log
  gives them in a new line, `Nucleosomes: 46010954 dyads, 70621 called (5.8
  per kb, spacing 162 bp), h = 73 bp`. `--no-nucleosome-tracks` writes none,
  and neither does a run without a shift, nor one whose `--nucleosome-shift
  auto` finds no peak, as a library without nucleosomes leaves it: its log
  says so, in a line that starts with `No nucleosome tracks nor calls:`. In
  the API, `full_pipeline(nucleosome_tracks=True)`. See
  [Micro-C libraries](guides/micro-c.md#nucleosome-tracks-and-calls).
  ([#156](https://github.com/koszullab/hicstuff/pull/156))
- `hicstuff pipeline` writes three orientation maps beside its cool map:
  `<prefix>.same_strand.mcool` (`++` and `--` pairs), `<prefix>.inward.mcool`
  (`+-`) and `<prefix>.outward.mcool` (`-+`), as the pairs record their
  strands. They have the bins and resolutions of the map (`.cool` for a map
  that is not zoomified), are shifted as it is, but are not balanced, and
  hold the pairs before `--filter`, without their PCR duplicates with `-D`;
  their metadata say their orientation. `--no-orientation-maps` writes none,
  and so do graal, bg2, metacool and `--matrix none` runs. The log gives them
  in a new line, `Orientation maps, unbalanced, of …`. In the API,
  `full_pipeline(orientation_maps=True)`, and `split_pairs_by_orientation`.
  See [File formats](formats.md#orientation-maps).
  ([#156](https://github.com/koszullab/hicstuff/pull/156))
- `hicstuff pipeline --sort-buffer SIZE` sets the memory of each sort of the
  pairs, 2 GB by default as before: a number and a unit (`8G`), or a
  percentage of the memory (`50%`), as `sort -S` takes it, checked before the
  run starts. Pairs that do not fit are sorted in parts, in the temporary
  directory, then merged. In the API, `full_pipeline(sort_buffer=)`, and
  `buffer` of `pairs2matrix` and `sort_and_compress_pairs`.
  ([#157](https://github.com/koszullab/hicstuff/pull/157))
- `hicstuff.bwamem.paired_alignments` aligns read pairs with `bwa mem -5SPM`,
  with the bwa program or pybwa, for a block that reads the primary alignment
  of each mate, pair by pair, in the order of the FASTQ files.
  `hicstuff.pipeline.compress_pairs` compresses a pairs file in the BGZF
  format, as it is. `hicstuff.io.sort_pairs`, `hicstuff.pipeline.filter_pcr_dup`
  and `hicstuff.filter.filter_events` return the number of pairs they write,
  and `sort_pairs` takes `sorted_by`, the keys its `#sorted` line names.
  ([#157](https://github.com/koszullab/hicstuff/pull/157))

### Changed

- hicstuff depends on pyBigWig, 0.3.23 or newer, which writes the
  nucleosome tracks in bigWig. PyPI has wheels of it for Linux on x86-64
  alone, with Python 3.10 to 3.13: elsewhere, `pip install hicstuff` builds
  it, with a C compiler and the zlib headers (see
  [Installation](installation.md#platforms-that-need-a-compiler)). Conda
  installs it from bioconda, and the Docker image holds bioconda's.
  ([#156](https://github.com/koszullab/hicstuff/pull/156))
- `hicstuff pipeline -e mnase` (or `dnase`), in any case, names the nuclease in
  the log's header, `enzyme: mnase`, rather than `100`, and so does the
  `enzyme` of the run's report; the line that says it cuts the genome into
  chunks of 100 bp is in the log file, after the header. `full_pipeline` takes
  `mnase` and `dnase` as the command does, rather than only `enzyme=100`.
  ([#154](https://github.com/koszullab/hicstuff/pull/154))
- `hicstuff pipeline -e mnase -m 5spm` writes its cool map shifted, by 73 bp
  (the default of `--nucleosome-shift`, see Added); `--nucleosome-shift none`
  writes it as before.
  ([#154](https://github.com/koszullab/hicstuff/pull/154), [#156](https://github.com/koszullab/hicstuff/pull/156))
- Iterative mapping (`hicstuff pipeline -m iterative`, `hicstuff iteralign`,
  `iterative_align` in `hicstuff.iteralign` and `hicstuff.bwamem`) truncates
  the reads to 40 bp in its first round, rather than 20, then extends them by
  20 bp as before (40, 60, …). It is a round faster, and writes the same pairs:
  the round at 20 bp aligned no read. bowtie2 `--very-sensitive-local` needs a
  score of 20 + 8 ln 20 ≈ 44 (`--score-min G,20,8`), and a 20 bp read scores 40
  at most (2 per base); bwa mem outputs from a score of 30 (`-T 30`), and a
  20 bp read scores 20 at most; minimap2's `sr` preset seeds with 21-mers. On a
  simulated library of 200,000 pairs, all of them were left after that round
  with bowtie2 and bwa. `--min-len` (`-l`) of `hicstuff iteralign`, and
  `min_len`, still set it.
  ([#153](https://github.com/koszullab/hicstuff/pull/153))
- `hicstuff pipeline -m 5spm` writes the indexed pairs as bwa aligns the
  reads, with the fragments of their mates: it writes no BAM files, sorts
  none by read name, and writes no `valid.pairs`, but with `--no-cleanup`,
  which writes them in the order of the reads (`valid.pairs` says `#sorted:
  none`). Its outputs, log and report are those of the run before (see
  Performance).
  ([#157](https://github.com/koszullab/hicstuff/pull/157))
- In mapping mode 5spm, pybwa (`--aligner-backend python`) stops on mates
  named differently, and at the end of the shorter FASTQ file, as the bwa
  program does: it aligned every read of each file, and left the reads
  without a mate out of the pairs. Both backends warn of a shorter file:
  "R1.fq.gz has fewer reads than R2.fq.gz: bwa mem leaves out the reads of
  R2.fq.gz after the last of R1.fq.gz." `hicstuff.bwamem.align_pairs` writes
  its BAM files in the order of the reads, rather than sorted by read name.
  ([#157](https://github.com/koszullab/hicstuff/pull/157))
- `hicstuff pipeline` sorts its pairs once, by `chr1`, `chr2`, `pos1`, `pos2`,
  `strand1`, `strand2`, before it filters them, and compresses its last pairs
  file as it is into the output directory: it sorted them by `chr1`, `pos1`,
  `chr2`, `pos2` and strands, then sorted the final pairs again. The final
  pairs file holds the same pairs, in the same order but for pairs at the same
  positions, which now come by strands, `+` first; the intermediate pairs
  files say `#sorted: chr1-chr2-pos1-pos2` too (`COORD_SORT_KEYS`, and
  `FINAL_SORT_KEYS` the keys of the final pairs). With
  `--no-cleanup`, the last pairs file stays in the temporary directory, as the
  others do. `sort_pairs` compares strands byte by byte, rather than in
  dictionary order first, which orders `+` and `-` alike.
  ([#157](https://github.com/koszullab/hicstuff/pull/157))

### Fixed

- `hicstuff pipeline -f` refuses `-e mnase` and `-e dnase`, in any case, as it
  refused a chunk size: they cut the genome into chunks of 100 bp, at no
  restriction site, which it filtered as restriction fragments, the uncuts and
  loops of chunks. `full_pipeline` refuses them too, and a chunk size, with
  `filter_events=True`, raising `ValueError` before the run writes anything;
  the command line exits with the same message: "Filtering 3C events (-f)
  needs restriction enzymes: MNase, DNase and chunk sizes cut at no site."
  ([#153](https://github.com/koszullab/hicstuff/pull/153))
- `hicstuff pipeline -S pairs_idx` from indexed pairs in the output
  directory, named as the run's final pairs (`out/valid_idx.pairs`), keeps
  them: the run replaced them with its own pairs, then deleted them.
  ([#157](https://github.com/koszullab/hicstuff/pull/157))

### Performance

- `hicstuff pipeline -m 5spm` goes from the reads to the deduplicated pairs
  in about 40 % less time, bwa included: 89 s rather than 143 s for 2M
  simulated Micro-C read pairs, on 4 threads, with the bwa program (`-e mnase
  -D -b 10`; 152 s rather than 209 s for the whole run, with the cool map,
  zoomified and balanced), and 119 s rather than 184 s with pybwa, for the
  same pairs (see Changed for their order). The indexed pairs, with their
  fragments, are written as bwa aligns the reads, by a pass that handles
  about 300,000 pairs a second on one core, so that bwa sets the pace (bwa
  alone took 67 s, about 7,500 pairs a second a thread). The fragments of
  the pairs are found many pairs at a time with numpy, about 4 times faster;
  PCR duplicates are found by comparing lines, about 6 times faster (lines
  with fields in quotes are still read with the csv module); `bam2pairs`
  decompresses the BAM files on `--threads` threads; the pairs are sorted
  once rather than twice; and the steps count the pairs they write, rather
  than the run reading the files again.
  ([#157](https://github.com/koszullab/hicstuff/pull/157))

## [4.2.0] - 2026-12-11

### Breaking changes

- `hicstuff pipeline` without `--enzyme` infers the restriction enzymes of the
  library from its first million read pairs, as `hicstuff enzyme` does (see
  Added), and cuts the genome at their sites, rather than into chunks of
  5000 bp: it cuts those when no enzyme stands out, with a warning, or when the
  run starts from BAM or pairs files. The log's header holds what the run was
  given, an empty `enzyme`; the lines after it say that the enzymes are
  inferred, then what the reads told, and the run's report holds the whole
  inference, its `enzyme` those the run cut the genome with. `-f` without
  `--enzyme` stops when the reads tell none.
  In the API, `full_pipeline`'s `enzyme` is `None` by default, which infers
  them, rather than `5000`. ([#148](https://github.com/koszullab/hicstuff/pull/148), [#149](https://github.com/koszullab/hicstuff/pull/149))
- `hicstuff cutsite` without `-e` infers the enzymes as well, writes their
  report, `<prefix>.enzyme_report.txt`, `.html` and `_mqc.yaml`, and stops when
  none stands out: `-e` was required. ([#148](https://github.com/koszullab/hicstuff/pull/148))

### Added

- `hicstuff enzyme` infers the restriction enzymes of a Hi-C library from its
  first reads (1M read pairs, `-n`): those whose ligation junctions
  (`GATCGATC` for DpnII), or whose ends at the start of reads (`GATC`), are at
  least 4 times as frequent as the reads' composition expects them, in at least
  20 distinct sequences; and, beside one of those, an enzyme whose two marks
  are both at least 2 times as frequent, as HinfI's are beside DpnII's in an
  Arima library (`min_both_enrichment` in the report). It tests the enzymes of
  Hi-C and 3C protocols, every commercial enzyme that leaves a 5' overhang
  (`-c all`), or those named; prints those it finds, comma-separated as `-e`
  takes them; and writes their report, `<prefix>.enzyme_report.txt`, `.html`
  and `_mqc.yaml`: the marks of each enzyme tested, the junctions of those
  found, by read and along the reads, those between two enzymes, the reads
  `hicstuff cutsite` would cut, and the reads' lengths and GC. In the API,
  `hicstuff.enzyme`. ([#148](https://github.com/koszullab/hicstuff/pull/148), [#149](https://github.com/koszullab/hicstuff/pull/149))
- The report of a pipeline run that inferred its enzymes holds the inference:
  the section `enzyme` and the tables `enzyme_candidates`, `enzyme_hybrids`,
  `enzyme_junctions_per_read` and `enzyme_junction_positions`, and its page a
  section Enzyme. `hicstuff report` takes them again from the run's report.
  The report's format stays 1: a section that comes does not raise it. ([#148](https://github.com/koszullab/hicstuff/pull/148))
- `hicstuff cutsite -m single` writes the pieces of the reads once each, as
  single-end reads, to one file, `<prefix>.fq.gz`: those of R1, then those of
  R2, as sequenced, each named after its read, followed by its mate and its
  number in it (`<read>:10`, `<read>:11`, `<read>:20`). `-R` is optional with
  it, to cut single-end reads. In the API, `cut_ligation_sites` takes
  `mode="single"`, and then `fq_rev=None` and `digest_rev=None`. ([#148](https://github.com/koszullab/hicstuff/pull/148))
- A metacool map stores the restriction enzymes of `--enzyme` in its metadata,
  as `enzymes`, a list of their names (`["DpnII", "HinfI"]` for
  `-e DpnII,HinfI`), so that the tools that read the map, such as metaTOR, can
  take them when not given theirs. A fragment size, `mnase` or `dnase`, which
  cut at no site, store none. `pairs2metacool` takes `enzyme`. ([#148](https://github.com/koszullab/hicstuff/pull/148))
- `hicstuff pipeline -M metacool` (and the default metacool map, from 50,000
  contigs) stores the sequences of the contigs of the map, read from the
  genome, as metacooler stores them: their bases as the genome has them, a
  quarter of a byte per base (44 MB for a metagenome of 174 Mbp), and the md5
  of each; the contigs of the map alone, not those `--size` and `--exclude`
  leave out. metaTOR and metacooler then read them without the genome:
  `metator pipeline MAP.metacool` needs no `--assembly`. `--no-sequences`
  stores the md5 of each contig alone, which names the genome without
  holding it; it is refused with the other formats, which store none, given
  or by default (the cool map, below 50,000 contigs). A genome whose contigs
  have other lengths than in the map leaves the map without them, with a
  warning. In the API, `full_pipeline` takes
  `sequences` and `pairs2metacool` takes `fasta`, `sequences` and `tmp_dir`.
  hicstuff requires metacooler 0.7.0, the first release that stores them.
  ([#150](https://github.com/koszullab/hicstuff/pull/150))
- Release candidates: a version can come first as `X.Y.ZrcN`
  (`bump-my-version bump --new-version X.Y.Zrc1`), on PyPI, where pip and uv
  install it only when asked (`pip install --pre hicstuff`), and as an image
  tagged with its version, never `latest`.
  ([#151](https://github.com/koszullab/hicstuff/pull/151))

### Changed

- `hicstuff cutsite` compresses its new files at level 1 rather than 9: they
  are about 20 % larger. It needs isal, a new dependency with wheels for every
  platform. The new files hold a gzip member for each 20,000 reads, or read
  pairs, as BGZF files hold blocks: they are the same, byte for byte, whatever
  `-t`, and from one run to the next. ([#148](https://github.com/koszullab/hicstuff/pull/148))
- `hicstuff cutsite` reads FASTQ files of 4-line records, as sequencers write
  them: a file whose reads span more lines (wrapped FASTQ) is refused, with an
  error that names the line, as are a truncated file and a read with more
  bases than qualities. `cut_ligation_sites` refuses an unknown mode with a
  `ValueError`; it wrote no reads. ([#148](https://github.com/koszullab/hicstuff/pull/148))

### Fixed

- `hicstuff cutsite`, and `hicstuff pipeline --mapping cutsite`, find the
  ligation junctions of an enzyme whose site holds an IUPAC code other than N,
  such as StyI's `CCWWGG`: they searched the code as a letter, and found none.
  ([#148](https://github.com/koszullab/hicstuff/pull/148))
- `hicstuff cutsite -m all` and `-m pile`, and `write_pair`, reverse
  complement a piece of R1 that a new pair holds as its R2, or a piece of R2
  held as its R1, as the other mate would have read it. They reversed its bases
  without complementing them: it matched neither strand of the genome, and did
  not align. ([#148](https://github.com/koszullab/hicstuff/pull/148))
- `hicstuff pipeline -S pairs_idx` reads the pairs file it is given, plain or
  compressed, and never writes it: it sorted the file in place, which replaced
  a compressed one with plain text under its name, and the run then failed
  (with `-M metacool`, it wrote its pairs as `<name>.gz.gz`). It sorts it into
  its own `valid_idx.pairs`, so that its final pairs are `valid_idx.pairs.gz`,
  as from any other start stage, rather than named after the file given.
  ([#150](https://github.com/koszullab/hicstuff/pull/150))

### Performance

- `hicstuff cutsite`, and `hicstuff pipeline --mapping cutsite`, cut the reads
  about 60 times faster, and write the same reads: 1M read pairs in about 5 s,
  rather than 6 min. isal decompresses each FASTQ file in a thread of its own,
  and compresses the new reads in another. With `-t N` (`n_cpu`), N worker
  processes cut the reads, while hicstuff reads them and writes theirs: 1M read
  pairs in about 3 s with `-t 4` on 4 cores. ([#148](https://github.com/koszullab/hicstuff/pull/148))

## [4.1.0] - 2026-12-01

### Breaking changes

- From 50,000 contigs in the map, `hicstuff pipeline --binning` without
  `--matrix` writes a binned metacool file,
  `abs_fragments_contacts_weighted.metacool`, rather than a zoomified and
  balanced `.mcool`, and warns of it: the default metacool map no longer stops
  at `--binning`, as metacool now takes it (see Added). `-z true` and
  `--balancing-args`, options of the cool map, given then, stop the run once
  the genome is read, before the reads are aligned, with an error that says to
  give `--matrix cool`; `full_pipeline` raises `DefaultMatrixError`, a
  `ValueError`, there.
- `-z true` is refused with `--matrix metacool`, as `--balancing-args` is: a
  metacool map is neither zoomified nor balanced. `--zoomify` left to its
  default is ignored there. `full_pipeline`'s `zoomify` defaults to `None`,
  which zoomifies a cool map binned at a bin size, as `True` did; `True` is
  refused with `metacool`.

### Added

- `hicstuff pipeline --matrix metacool` takes `--binning`. The pairs are
  binned from their positions, as for the cool map: the metacool file holds
  the contacts that the cool file of the same bins holds, with metacooler's
  contact statistics counted on the pairs, which metaTOR's `mge` reads, but is
  neither zoomified nor balanced. `pairs2metacool` takes `binning` and
  `info_contigs`.
- `--binning` takes a BED file of bins as well as a bin size in bp, for the
  cool and metacool maps: the contig, start and end of each bin, tab-separated,
  without a header line, as `cooler makebins` and `cooler digest` write them,
  or one bin per contig, for the map of the contigs. The bins of each contig
  it names must tile it, from 0 to its end, without gap or overlap; the
  contigs it does not name, and those that `--size` and `--exclude` leave out,
  are left out of the map. The file is read before the run starts, and checked
  against the genome before the reads are aligned. The cool map of a BED file
  is balanced, but not zoomified: `-z true` is refused with it. In Python,
  `full_pipeline`'s `binning` and `pairs2binnedcool`'s take its path, and
  `parse_binning`, `read_bins` and `matrix_bins` read it.

- `hicstuff pipeline` writes the report of the run at its end, beside its
  outputs, and `hicstuff report` writes it again from a run's directory, which
  it only reads: `<prefix>.report.txt`, every number of the run, for scripts
  (`hicstuff.report.read_report` reads it back); `<prefix>.report_mqc.yaml`,
  its row of MultiQC's General Statistics table (read pairs, the share of the
  reads mapped, PCR duplicates, and the trans ratio); and
  `<prefix>.report.html`, a page with the run's pairs, from the reads to the
  final pairs, its cis and trans contacts, its matrix, its fragments and its
  distance law. Its numbers are those `hicstuff stats` reads off the log; a
  run without `--prefix` names its report `hicstuff.report.*`.
  [The report of a run](formats.md#the-report-of-a-run) documents it. jinja2
  (3.1 or newer) and pyyaml (6.0 or newer) are new dependencies.
  `full_pipeline` takes `report=False` to write none. ([#141](https://github.com/koszullab/hicstuff/pull/141))
- Each release comes with a GitHub release, whose notes are its section of
  this changelog, with the sdist and the wheel. The image,
  `ghcr.io/koszullab/hicstuff`, is published for linux/arm64 as well as
  linux/amd64. ([#141](https://github.com/koszullab/hicstuff/pull/141))
- CI runs hicstuff's tests every week against metacooler's default branch, an
  early warning of a change there that would break hicstuff, before
  metacooler releases it. ([#141](https://github.com/koszullab/hicstuff/pull/141))
- `CITATION.cff`: GitHub's *Cite this repository* gives hicstuff's citation,
  and Zenodo reads it at each release. ([#141](https://github.com/koszullab/hicstuff/pull/141))

### Changed

- The bowtie2 or bwa index of a FASTA file is also found named after it
  without its extensions, as `bowtie2-build genome.fa genome` and
  `bwa index -p genome genome.fa` write it: for `--genome genome.fa.gz`,
  hicstuff looks for the index at `genome.fa.gz`, then `genome.fa`, then
  `genome`, and the log names the one it found. It used to build a temporary
  index at every run. This applies to `pipeline`, `iteralign` and `missview`,
  and to `check_fasta_index`, which returns the prefix it found.
- `--binning` is checked before the run starts, whatever the matrix format: a
  negative number, or text that is neither digits nor a file, is a usage error.
  A negative binning with `--matrix cool` used to fail in cooler, once the
  pairs were made.
- The dependencies' floors are the oldest versions the tests pass with,
  checked every week by CI on Python 3.10: numpy 1.24, scipy 1.10, pandas 2.0,
  matplotlib 3.7, cooler 0.10, click 8.1 and rich-click 1.9, metacooler
  0.4.0's own floors, which no older version installs beside; biopython 1.80,
  whose `gc_fraction` hicstuff calls; python-dateutil 2.8.2, pandas 2.0's
  floor; and pysam 0.23.2, as pybwa 2.3.2 fails to import with pysam 0.23.0
  and 0.23.1. An environment with older versions did not run hicstuff
  either. ([#141](https://github.com/koszullab/hicstuff/pull/141))
- hicstuff is built with hatchling. The wheel holds the same package; the
  sdist now holds the tests and their data, `test_data/`, `CITATION.cff` and
  the changelog, so that packagers can run the tests from it. ([#141](https://github.com/koszullab/hicstuff/pull/141))
- The image is built from the released wheel, on a pinned
  `mambaorg/micromamba` (2.10.0), with the tags it had: `X.Y.Z` and
  `latest`. Its entrypoint is micromamba's, which activates its environment:
  `docker run ghcr.io/koszullab/hicstuff hicstuff pipeline …` runs hicstuff,
  and without a command the image opens bash, as before; a command line that
  relied on bash as the entrypoint (`docker run … -c '…'`) now gives
  `bash -c '…'`. ([#141](https://github.com/koszullab/hicstuff/pull/141))

### Removed

- The `dev` and `docs` extras: `pip install hicstuff[dev]` warns that they do
  not exist, and installs hicstuff alone. They are dependency groups, which
  PyPI never shows: `uv sync` installs the development tools, and
  `uv run --only-group docs zensical serve` the documentation's. ([#141](https://github.com/koszullab/hicstuff/pull/141))

## [4.0.0] - 2026-11-23

`pip install hicstuff` alone now runs the whole pipeline, from FASTQ files to
matrices, on Linux and macOS: with `-a bwa`, no other program is needed.

### Breaking changes

- hicstuff needs Python 3.10 or later (#122).
- With 50,000 contigs or more in the map (those that `--size` and `--exclude`
  keep), as a metagenome assembly may have, `hicstuff pipeline` writes its
  contact map as a metacool file, `abs_fragments_contacts_weighted.metacool`,
  rather than a cool file, unless given `--binning` or `--matrix cool`, and
  warns of it. See `--matrix metacool` below.

### Added

- bwa runs in-process through [pybwa](https://github.com/fulcrumgenomics/pybwa),
  which is now a dependency of hicstuff (#125). `-a bwa` runs the `bwa`
  program when it is on PATH, and pybwa otherwise.
  `--aligner-backend {auto,binary,python}` on `pipeline`, `iteralign` and
  `missview`, or `HICSTUFF_ALIGNER_BACKEND`, chooses.
- Mapping mode `5spm` (`-m 5spm`) aligns the mates with `bwa mem -5SPM`: the
  5'-most alignment of a read cut by a ligation junction is its primary one,
  as in the 4DN, Juicer and Arima pipelines (#125). It aligns with bwa only,
  through pybwa unless `--aligner-backend binary`, and is not the default.
  Its pairs record each mate at its aligned 5' end, the end of the sequenced
  molecule, as pairtools does; the other modes record the leftmost base of
  each mate's alignment (#129).
- Pairs are sorted in Python when no usable `sort` program is installed (none
  on PATH, or busybox's) (#124). `HICSTUFF_SORT=python` always sorts them in
  Python.
- The log of `hicstuff pipeline` records the command that ran it, quoted to
  paste in a shell, on a `## cmd:` line after the date.
- `hicstuff pipeline` reads several pairs of FASTQ files, such as the lanes of
  a library, as one library: the R1 files, then the R2 files, comma-separated
  or as glob patterns, quoted or not (`hicstuff pipeline ... lib1_*_R1.fq.gz
  lib1_*_R2.fq.gz`). The R1 and R2 files of each pair must start with the same
  read. They are concatenated in the temporary directory, and give the outputs
  of the library in one pair of files. `full_pipeline` takes lists of files
  for `input1` and `input2`.
- The `--genome` of `hicstuff pipeline` can be the prefix of a bwa index
  without its FASTA, as it could be of a bowtie2 index: hicstuff reads the
  sequence from the index's `.pac` and `.amb` files, with no program.
- `hicstuff pipeline --matrix metacool` (`-M metacool`) writes the contact map
  as a [metacooler](https://pypi.org/project/metacooler/) file, made by
  `metacooler create pairs`: a cool file with one bin per fragment, which
  cooler reads, with metacooler's tables of genomes and contigs, its contigs
  not yet assigned to genomes. Unlike cooler, metacooler does not store the
  contig of each bin as an HDF5 enum, whose cost grows with the square of the
  number of contigs. metacooler, 0.4.0 or later, is now a dependency of
  hicstuff: the contact statistics it counts on the pairs (`qc`, which
  hicstuff leaves to metacooler's defaults) split the contacts within a contig
  at 1001 bp, so that those whose reads are more than 1 kb apart are
  long-range, as metaTOR's `mge` reads them from the map. It is the
  default map from 50,000 contigs (see Breaking changes), but with
  `--binning`, which it does not take: `--binning` and `--balancing-args`,
  options of the cool map, are refused with it, but for `--binning 0` and blank
  values. `full_pipeline` takes `mat_fmt="metacool"`, and its default
  `mat_fmt=None` chooses between cool and metacool as the command does.
- `hicstuff pipeline --matrix none` (`-M none`) writes no contact map: the run
  ends with its pairs file, for the tools that build their own maps from pairs
  (metaTOR, metacooler). `--binning`, `--balancing-args` and `--exclude`,
  options of the cool map, are refused with it, but for `--binning 0` and blank
  values; so are `binning`, `balancing_args` and `exclude` with
  `mat_fmt="none"` in `full_pipeline`.
- With 50,000 contigs or more in a cool map (`--matrix cool`, or with
  `--binning`), `hicstuff pipeline` warns, before it aligns reads or builds an
  index, that the map will be slow to write: cooler takes a time that grows
  with the square of the number of contigs for every cooler it writes (about
  30 s at 117,000 contigs). The warning names the formats that do not pay it.

### Changed

- `--matfmt` of `hicstuff pipeline` is now `--matrix`, still `-M`. `--matfmt`
  still works, but the help no longer shows it.
- `hicstuff pipeline --help` lists its main options in a panel of their own,
  before the advanced ones, and describes each mapping mode.
- FASTQ reads are counted, and the genome extracted from a bowtie2 index is
  compressed, in Python: gzip, zcat, pigz and wc are no longer needed (#123).
- Cutsite mode reads FASTQ files with pysam: pyfastx is no longer a
  dependency (#123).
- When the aligner is missing, the error also suggests `-a bwa`, which needs
  no program (#125).
- With `-a bwa`, the log warns of a bwa-mem2 index of the genome, which bwa
  and pybwa cannot read, before building a bwa index.
- An installation of hicstuff now contains GPLv3 code: every pybwa wheel
  compiles in bwa (#125). See [Licence](installation.md#licence).
- The Docker image no longer ships samtools, which hicstuff has not needed
  since it runs the samtools that pysam bundles (#127).
- The package declares its licence as an SPDX expression (PEP 639) (#127).
- The documentation has moved from Read the Docs to
  <https://koszullab.github.io/hicstuff/>, rewritten in Markdown and built
  with Zensical: guides to the pipeline, the aligners, digestion, the 3C event
  filter, the distance law and the commands on matrices, a reference of every
  command and option, the file formats, and the Python API from the
  docstrings. It recommends mapping mode `5spm`, which its examples use. The
  Sphinx sources (`doc/`) and the demo notebooks are gone, the README is
  shorter, and the `docs` extra (`uv sync --extra docs`) installs what builds
  the site instead of the `dev` extra's Sphinx.

### Fixed

- Iterative mapping with `-a mm2`, `-a minimap` or `-a bt2` aligned with
  bowtie2 in its final round (#125).
- The pipeline indexes a FASTA without index where it is, plain or
  compressed, in a directory of its own in the temporary directory, which the
  cleanup removes. It copied the FASTA to the temporary directory first,
  compressed, also in runs that align no reads, and left there the index
  files it built.
- A `--genome` that is neither a FASTA file nor the prefix of an index the
  aligner reads stops the pipeline before it writes anything. The error was
  logged, and the run went on until a later step failed.
- `full_pipeline` refuses a `mat_fmt` other than `graal`, `bg2`, `cool`,
  `metacool` and `none` before the run starts, logged as an error. Another
  name wrote an empty matrix file under its extension.

### Outputs

Runs with the same programs installed write the same pairs, matrices and logs
as hicstuff 3.3.0, but for the `## cmd:` line of the pipeline's log, and
for a map of 50,000 contigs or more: a metacool file by default, and a warning
with a cool file. Without the bwa program, `-a bwa` aligns through pybwa,
and the log says so. Its alignments then equal the bwa program's, except for
reads with several alignments of equal score beyond the first 10,000 reads of
a file, which pybwa can place on another of them. In our tests this moved
0.17% of the alignments, none with a mapping quality of 30 or more.
