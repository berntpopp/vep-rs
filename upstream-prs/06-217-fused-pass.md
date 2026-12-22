## Summary

When every plugin of a run is a built-in that can work on a chunk, annotation, plugins and rendering share one pass over the batch; any other plugin keeps the route it has. Output is unchanged. Part of #217.

This is number 6 of 14 pull requests that replace #227. It stands on number 5, so the diff against `main` also shows the changes below it; [this change alone](https://github.com/berntpopp/vep-rs/compare/split/220-json...split/217-fused-pass) is one commit.

## Verification

Compared `74a8bbd2` (the branch below) with `3c9811f3` (this change), both release builds on Rust 1.97.1.

- Byte identity: every golden corpus flagless and with every flag set of its `manifest.json`, in the default, tab, VCF, JSON and Parquet formats: 2,825 runs, 0 differ in output, warnings or exit status (2,804 succeed; 21 are refused alike by both).
- Against Ensembl VEP 116.3 (`ensemblorg/ensembl-vep:release_116.3`): `--everything` on 5,000 ClinVar records of chromosomes 21 and 22, default, tab, VCF and JSON, passes `tools/vep-formats-compare` with the documented divergences masked. This is a script of our own; `just concordance-smoke` itself was not run, for want of the full cache on this machine.
- `cargo test` for vep-core, vep-io, vep-effects, vep-builtins and vep-fasta: 3175 passed 0 failed. For vep-cli, the library, `golden`, `format_parity`, `pipeline_parity`, `library_embedding` and `plugins_builtin` tests: 1290 passed 0 failed.
- fmt and clippy with `-D warnings` pass.
- Run at the top of the stack (number 14) and not for each number: `cargo test --workspace --locked --no-fail-fast` (6,732 passed, 0 failed), the `bench_plugins` tests, the Rust 1.89 build, `check_parity_matrix.py`, `check_module_docs.sh`, `check_api_docs.sh workspace`, `check_public_interface.py --offline` and `site_metrics.py --gate`; all pass.

Five interleaved runs each, median (range) and peak memory, `--offline --fork 4 --no_stats`, output identical:

| Run | `74a8bbd2` | `3c9811f3` |
|---|---|---|
| `--fasta g.fa --hgvs --symbol --canonical --numbers --biotype --plugin Blosum62 --plugin TSSDistance --plugin NMD --plugin Downstream --plugin HGVSIntronOffset --plugin pLI,dl/pLI_values.txt --plugin LoFtool,dl/LoFtool_scores.txt --vcf` on 152,080 ClinVar records | 10.87 s (10.48 to 11.19), 1.59 GiB | 8.34 s (7.47 to 8.59), 0.74 GiB |

Machine: Xeon 2.1 GHz, 4 cores, 15 GB of memory, Linux 6.18, virtual disk; Ensembl 116 GRCh38 cache cut to chromosomes 21 and 22; ClinVar 2026 records of those chromosomes.

## Upgrade impact

None.

- [x] Every commit is signed off (`git commit -s`); the DCO check fails without it.
- [x] One commit declares the model that wrote the change, in a trailer in the form CONTRIBUTING.md's Sign your commits gives, or declares that none did.
- [x] The branch contains `main`'s tip, brought in by a merge (never a rebase once pushed), and `python3 scripts/ci/admission.py --local --body-file <this description, saved to a file>` passes.
- [x] Verification names each check of the CI gate that ran on this head, on the toolchain `ci.yml` pins, with its output, and names each one that did not run, with the reason; or no code changed.
- [x] A file of its own under `changelog.d/` carries the changelog entry in the shape and the grammar `changelog.d/README.md` gives, and `CHANGELOG.md` is left as `main` has it, or no crate code or manifest under `crates/` changed.
- [x] Tests cover the change, added or updated in this PR, or it changes no code.
- [x] A test file under `scripts/` that gained or lost tests has its new collected count named under Verification, or no such file changed.
- [x] The affected page under `docs/` is updated and `python3 scripts/docs/site_metrics.py --gate` passes, or no page and no `README.md` is affected.
- [x] Consequence or plugin change: concordance smoke passes (summary under Verification), or Verification says it was not run and why, or this PR does not touch consequences or plugins.

## Intended divergences

- [ ] This change touches none of the intended divergences.
- [x] This change touches these existing entries, one line each (this change's own; the pull requests below it list theirs):
  - `dosage_sensitivity_regulatory_row_warnings`: keeps it; the change lands in an item that implements the entry and its output stays the same.
  - `hgvs_intron_offset_abutting_insertion`: keeps it; the change lands in an item that implements the entry and its output stays the same.
  - `loftee_incomplete_cds_every_row`: keeps it; the change lands in an item that implements the entry and its output stays the same.
  - `loftee_use_gerp_end_trunc_false`: keeps it; the change lands in an item that implements the entry and its output stays the same.
  - `minimal_check_frequency_no_row_split_record`: keeps it; the change lands in an item that implements the entry and its output stays the same.
  - `nearest_exon_jb_id_less_exon_fold`: keeps it; the change lands in an item that implements the entry and its output stays the same.
  - `nearest_exon_jb_item_order`: keeps it; the change lands in an item that implements the entry and its output stays the same.
  - `nearest_exon_jb_len_key_collision`: keeps it; the change lands in an item that implements the entry and its output stays the same.
  - `nearest_exon_jb_shared_span_cache`: keeps it; the change lands in an item that implements the entry and its output stays the same.
  - `nearest_exon_jb_shifted_span`: keeps it; the change lands in an item that implements the entry and its output stays the same.
  - `nearest_exon_jb_stretch_priming`: keeps it; the change lands in an item that implements the entry and its output stays the same.
  - `nmd_minimal_rejoined_end`: keeps it; the change lands in an item that implements the entry and its output stays the same.
  - `utrannotator_structural_allele_text`: keeps it; the change lands in an item that implements the entry and its output stays the same.
- [ ] This change proposes a new intended divergence, described below in a line or two.

🤖 Generated with [Claude Code](https://claude.com/claude-code)

https://claude.ai/code/session_01TWrhs6YM675uvM6vza4HJ2
