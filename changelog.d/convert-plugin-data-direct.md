kind: Changed
area: Caches, reference FASTA and the cache tools

`vep-cache-converter convert-plugin-data` writes a sorted table's rows straight into the store, reading and hashing on worker threads: whole-genome CADD in 27 minutes, Broadwell.
