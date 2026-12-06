kind: Changed
area: Caches, reference FASTA and the cache tools

`--check_existing` prefetches raw variation-cache lines lazily and skips structural variants: 1.9x less whole-genome wall time on 48 threads and no structural-variant out-of-memory crash.
