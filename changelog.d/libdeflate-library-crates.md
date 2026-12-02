kind: Changed
area: Dependencies and tooling

`vep-builtins` and `vep-fasta` inflate BGZF blocks with libdeflate when built on their own, as the `vep` binary does.
