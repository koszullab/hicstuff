# Micro-C libraries

Micro-C digests the chromatin with micrococcal nuclease (MNase), which cuts
the DNA between nucleosomes and leaves the 147 bp wrapped around each of them.
Two nucleosomes close in space are ligated end to end, and each mate of a read
pair is one of them: it starts at the outer MNase cut of its nucleosome and
reads towards the ligation junction. A contact of a Micro-C library is a
contact between two nucleosomes, which a contact map at nucleosome
resolution places at their dyads, the centres of the DNA they wrap.

```bash
hicstuff pipeline -m 5spm -e mnase -b 100 -t 8 -D -g genome.fa -o out/ R1.fq.gz R2.fq.gz
```

`-e mnase` (or `MNase`, in any case) cuts the genome into chunks of 100 bp,
which MNase, cutting at no site, leaves no fragments to replace; the log's
header names it, `enzyme: mnase`. `-m 5spm` records each mate at its 5' end,
which the run then moves onto the dyad of its nucleosome as it builds the cool
map: by 73 bp, unless `--nucleosome-shift` says otherwise.

## 5' ends

The 5' end of a mate is the MNase cut that its nucleosome's DNA starts at: h
bp from the dyad, downstream of a mate on the forward strand (`+`), upstream
of one on the reverse strand (`-`). Mapping mode `5spm` alone records it. The
other modes record the leftmost base of each alignment: the 5' end of a `+`
mate, but the 3' end of a `-` mate, whose distance from the dyad is that of
the read's aligned length, not h. An MNase run in another mapping mode is not
shifted, and its log says so:

```text
INFO :: The pairs record the leftmost base of each mate, not its 5' end: the contacts are not moved to the dyads of their nucleosomes. Map with -m 5spm to centre them on the dyads (--nucleosome-shift).
```

A run that starts from a pairs file (`-S pairs`) with `-m 5spm` takes its
positions for 5' ends.

## By strand, not by mate

Each mate moves towards its dyad, the way it reads: a `+` mate by +h, a `-`
mate by -h, whether it is R1 or R2, first or second in the pair. A shift by
mate, the first one up and the second one down as for the fragments of
paired-end ChIP-seq, is right for the `+-` pairs alone: a Micro-C pair is as
often `++`, `--` or `-+`, two nucleosomes ligated in either orientation. A
pair whose two mates cross as they move (a `-+` pair closer than 2h) is
counted in the upper triangle, as `cooler cload pairs` counts the pairs whose
first mate is the second in the genome; a mate is kept within its chromosome.

## The shift, h

By default, a run with `-e mnase` and `-m 5spm` moves each mate by 73 bp:
half of 146 bp, the distance between the 5' ends of the two reads of a
nucleosome, which wraps 147 bp; they are its first and last bases. The
default estimates nothing, and the log says so:

```text
INFO :: Nucleosome shift: 73 bp (default for -e mnase -m 5spm).
```

The metadata of the cool map, at every resolution of a `.mcool`, hold it:
`nucleosome_shift_bp` and `nucleosome_shift_source` (`default`) (see
[File formats](../formats.md#cool-and-mcool)).

73 bp is the shift that agrees best with MNase-seq, even where the library
tells another. On a yeast Micro-C library of 23 million pairs, whose strand
cross-correlation peaks at 118 bp (h = 59 bp), the 5' ends moved by 73 bp
correlate better with an MNase-seq track (r = 0.73 at 1 bp, against 0.70 at
59 bp), and more of the nucleosomes called from them lie within 20 bp of
MNase-seq's (61.5 %, against 54.2 %).

### Measuring h

`--nucleosome-shift auto` measures h on the run's final pairs, once the PCR
duplicates are removed, from the strand cross-correlation of their 5' ends:
the correlation of the counts of `+` ends at each position x with those of
`-` ends at x + k. The two ends of the reads of one nucleosome are F bp
apart, the length of its DNA less one, and the correlation peaks there. h is
half of F, rounded: 73 bp for 147 bp of DNA.

- The `+` ends of half of the pairs meet the `-` ends of the other half, and
  the other way round, so that the two mates of a pair, as an unligated span
  of two or three nucleosomes leaves them, add nothing to the peak. The
  halves, and the 5 million cis pairs it is measured on at most, are drawn
  from a hash of the names of the reads: the same pairs in every run.
- F is searched from 80 to 220 bp. Outside 100 to 200 bp, the run warns, and
  shifts by 73 bp.

The log gives h, and the peak it was measured from:

```text
INFO :: Nucleosome shift: 73 bp (strand cross-correlation peak at 146 bp).
```

and the metadata of the cool map hold it: `nucleosome_shift_bp`,
`nucleosome_shift_source` (`auto`) and `nucleosome_fragment_length_bp`, F.
The report measures F in every MNase run of 5' ends, whatever its shift
([below](#the-report)).

### Another shift, or none

`--nucleosome-shift 60` shifts by 60 bp, from 0 to 200, in any run in mapping
mode `5spm`, whatever its enzyme (source `user`); it is refused in the other
modes. `--nucleosome-shift none` (or `0`) shifts nothing.

## When it matters

The shift moves each mate by about 73 bp. In bins of 1 kb and more, it moves
few contacts across a bin's edge, and the map hardly changes. Below about
500 bp, it moves many: at 100 bp, most; at 10 to 50 bp, it puts the contacts
of a pair of nucleosomes in the pixel of their dyads, rather than spread over
pixels up to 2h apart by the orientation of the pair: the 5' ends of a `+-`
pair are 2h further apart than its dyads, those of a `-+` pair 2h closer.

## The report

The report of an MNase run measures its nucleosomes, on the 5' ends of its
final pairs (`-m 5spm`), as it counts its cis and trans pairs: the section
`mnase` of `report.txt`, and the section Nucleosomes of its page (see
[File formats](../formats.md#reporttxt)). The report of a run in another
mapping mode says to map with `-m 5spm`.

- **The strand cross-correlation**, and F, where it peaks: the length of DNA a
  nucleosome protects, less one. `nucleosome_shift_bp` is the shift of the
  run's matrix, as its log gives it.
- **The pairs by orientation**, from 0 to 2 kb, at 10 bp, as aligned and once
  each mate is moved towards its dyad, by the run's shift, or half of F for
  a matrix not shifted. `++` and `--` pairs keep their distance, from one
  dyad to the other, and their period is the **nucleosome repeat length**.
- **Where the four orientations agree**: apart, a pair of nucleosomes ligated
  in any orientation is as likely; closer, the `+-` pairs are in excess,
  those that both ends of an unligated span of two or three nucleosomes
  leave, which MNase left whole and size selection kept. Their **inward
  excess** is the share of the cis pairs they are, beyond the other
  orientations.

## Nucleosome tracks and calls

Every mate of a Micro-C library is an MNase cut at the border of its
nucleosome, as the 5' end of a single-end MNase-seq read is: moved h bp along
its strand, it estimates the dyad of that nucleosome. A run with a nucleosome
shift, by default every run with `-e mnase -m 5spm`, writes the nucleosomes
these dyads show, from its final pairs, at the shift of its map, whatever the
map's format: `<prefix>.nucleosome_positions.bw`, each dyad spread over 40 bp,
`<prefix>.nucleosome_coverage.bw`, the 147 bp each nucleosome protects, both
in counts per million dyads, and `<prefix>.nucleosomes.bed`, the nucleosomes
called, with their scores ([File formats](../formats.md#nucleosomes)). Every
mate counts, of cis and trans pairs alike, and of every orientation: the `+-`
pairs of unligated spans of nucleosomes too, whose mates are MNase cuts at the
borders of nucleosomes all the same. On a yeast library of 23 million pairs,
the positions track correlates with MNase-seq's at r = 0.73, at 1 bp, and 61 %
of the 5.8 calls per kb lie within 20 bp of a peak of MNase-seq, against 25 %
by chance, spaced 162 bp apart, as the library's repeat length, 160 bp, says.
The log gives them in one line:

```text
INFO :: Nucleosomes: 46010954 dyads, 70621 called (5.8 per kb, spacing 162 bp), h = 73 bp
```

`--no-nucleosome-tracks` writes none, and so does a run without a shift. With
`--nucleosome-shift auto`, a strand cross-correlation without a peak, as a
library without nucleosomes, a bacterium's, leaves it, shifts the map by 73 bp
but writes no tracks: their calls would be noise, and the log says so. The
default estimates nothing, and writes them for any MNase library: the
report's F and repeat length tell whether it has nucleosomes.
[`hicstuff nucleosomes`](../cli.md#nucleosomes) writes them again, at another
shift, from the run's pairs, and from the BAM file of a paired-end MNase-seq
library.

## Orientation maps

Beside its map, a run writes the maps of the pairs of each orientation:
`<prefix>.same_strand.mcool` (`++` and `--`), `<prefix>.inward.mcool` (`+-`)
and `<prefix>.outward.mcool` (`-+`), unbalanced, of the pairs before
`--filter` ([File formats](../formats.md#orientation-maps)). They are shifted
as the map is, so that together they add up to it, pixel by pixel. A pair
keeps the orientation of its reads: a `+-` pair whose 5' ends are closer than
2h, whose mates cross once shifted, stays in the inward map, at the two dyads
the map counts it at.

## What is not shifted

- The pairs files keep the positions as aligned: their 5' ends.
- The graal, bg2 and metacool maps hold the contacts of the pairs as aligned;
  with a shift to apply, the log says that it applies to the cool map alone.
- `--filter` removes the uncuts and loops of restriction fragments, which a
  Micro-C library does not have.
