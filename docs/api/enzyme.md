# Enzymes

`hicstuff.enzyme` infers the restriction enzymes of a library from its first
reads: `read_sample` reads them, `infer` counts the marks of each enzyme
tested, and `write_report` writes the report of `hicstuff enzyme`, which
`read_inference` reads back. [How the enzymes are
inferred](../formats.md#how-the-enzymes-are-inferred) explains the counts, and
[The enzyme report](../formats.md#the-enzyme-report) documents its files.

::: hicstuff.enzyme
