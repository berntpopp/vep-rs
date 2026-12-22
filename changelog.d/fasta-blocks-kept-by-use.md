kind: Changed
area: Caches, reference FASTA and the cache tools

A bgzipped `--fasta` is inflated through libdeflate, and its most recently used blocks stay in memory.
