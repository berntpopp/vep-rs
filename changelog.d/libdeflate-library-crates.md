kind: Changed
area: Dependencies and tooling

`vep-builtins`, `vep-fasta` and `vep-cache-converter` inflate BGZF blocks with libdeflate when built on their own, as the `vep` binary does.
