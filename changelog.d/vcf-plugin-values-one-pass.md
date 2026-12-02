kind: Changed
area: Output formats, columns and headers

The `--vcf` writer reads each row's plugin values in one pass and builds the line in place: 6 percent less wall time on genome-wide ClinVar with 30 plugins.
