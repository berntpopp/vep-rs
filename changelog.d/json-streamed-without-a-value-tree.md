kind: Changed
area: Output formats, columns and headers

`--json` writes each record straight to the output buffer: 7.0 s instead of 11.2 s for 152,080 ClinVar records with `--hgvs`, 4 threads.
