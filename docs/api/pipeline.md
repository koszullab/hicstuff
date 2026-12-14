# Pipeline

`hicstuff.pipeline.full_pipeline` is `hicstuff pipeline`: its arguments are
the command's options (see [Using the Python API](../guides/python.md#running-the-pipeline)).
Each step is a function of its own: `align_reads`, `bam2pairs`,
`filter_pcr_dup`, `compress_pairs`, `pairs2cool`, `pairs2binnedcool`,
`pairs2metacool`, `cool2mcool`, `balance`, `pairs2matrix`. `parse_binning`,
`read_bins` and `matrix_bins` read the bins of `--binning`: a bin size, or a
BED file of bins.

`hicstuff.mnase` holds the nucleosome shift of MNase libraries (Micro-C):
`parse_shift` reads `--nucleosome-shift`, `estimate_shift` measures it on a
pairs file of 5' ends, and `shift_records` moves the mates of a chunk of pairs,
as the pipeline does when it builds a cool matrix (see
[Micro-C libraries](../guides/micro-c.md)).

`hicstuff.nucleosomes` holds the nucleosomes of a library, as
`hicstuff nucleosomes` and the pipeline of a Micro-C run write them:
`dyads_from_pairs` and `dyads_from_bam` read their dyads, `write_nucleosomes`
writes their positions and coverage tracks and the BED file of their calls
(see [Micro-C libraries](../guides/micro-c.md#nucleosome-tracks-and-calls)).

`hicstuff.stats` reads the statistics of a run from its log, as
`hicstuff stats` does, and `hicstuff.log` holds the logger every module writes
to.

::: hicstuff.pipeline

::: hicstuff.mnase

::: hicstuff.nucleosomes

::: hicstuff.stats

::: hicstuff.log
