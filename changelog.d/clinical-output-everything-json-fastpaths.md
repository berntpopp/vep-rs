kind: Changed
area: Output formats, columns and headers

`--everything` frequency fields and `--json` flat plugin rows use cached and streaming fast paths: 1.7x less wall time on whole-genome VCF, JSON, and Parquet, 48 threads.
