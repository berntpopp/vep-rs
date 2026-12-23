kind: Fixed
area: Caches, reference FASTA and the cache tools

`vep-cache-converter` refuses an `--output-dir` that reaches the `--json-dir` through a directory that does not exist yet, such as `<source>/new/..`, and leaves the source's files as they are.
