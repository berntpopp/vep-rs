kind: Changed
area: Output formats, columns and headers

`--everything`, `--custom` bigWig, `--json` with plugins, `LoFTEE`, and `dbNSFP` use zero-copy, cached, and parallel fast paths, cutting wall time 1.6–5.0x and preventing structural-variant OOM.
