## Summary

On Unix the data file of a `.vpd` store is read with positioned reads in place of faulting its mapping in page by page, and its index, still mapped, is stepped forward from the last hit. Output is unchanged. Part of #217.

This is number 7 of 14 pull requests that replace #227. It stands on number 6, so the diff against `main` also shows the changes below it; [this change alone](https://github.com/berntpopp/vep-rs/compare/split/217-fused-pass...split/217-vpd-reads) is one commit.

## Verification

Compared `3c9811f3` (the branch below) with `e102b546` (this change), both release builds on Rust 1.97.1.

- Byte identity: every golden corpus flagless and with every flag set of its `manifest.json`, in the default, tab, VCF, JSON and Parquet formats: 2,825 runs, 0 differ in output, warnings or exit status (2,804 succeed; 21 are refused alike by both).
- Against Ensembl VEP 116.3 (`ensemblorg/ensembl-vep:release_116.3`): `--everything` on 5,000 ClinVar records of chromosomes 21 and 22, default, tab, VCF and JSON, passes `tools/vep-formats-compare` with the documented divergences masked. This is a script of our own; `just concordance-smoke` itself was not run, for want of the full cache on this machine.
- `cargo test` for vep-core, vep-io, vep-effects, vep-builtins and vep-fasta: 3177 passed 0 failed. For vep-cli, the library, `golden`, `format_parity`, `pipeline_parity`, `library_embedding` and `plugins_builtin` tests: 1290 passed 0 failed.
- fmt and clippy with `-D warnings` pass.
- Run at the top of the stack (number 14) and not for each number: `cargo test --workspace --locked --no-fail-fast` (6,732 passed, 0 failed), the `bench_plugins` tests, the Rust 1.89 build, `check_parity_matrix.py`, `check_module_docs.sh`, `check_api_docs.sh workspace`, `check_public_interface.py --offline` and `site_metrics.py --gate`; all pass.

Five interleaved runs each, median (range) and peak memory, `--offline --fork 4 --no_stats`, output identical:

| Run | `3c9811f3` | `e102b546` |
|---|---|---|
| `--plugin AlphaMissense,file=vpd/AM_21_22.tsv.gz --vcf` on 152,080 ClinVar records | 3.78 s (3.63 to 3.98), 0.98 GiB | 2.99 s (2.70 to 3.21), 0.65 GiB |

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
- [x] This change touches these existing entries, one line each:
  - `dosage_sensitivity_regulatory_row_warnings`: keeps it; touched by number 6 below, not by this change itself.
  - `hgvs_intron_offset_abutting_insertion`: keeps it; touched by number 6 below, not by this change itself.
  - `loftee_incomplete_cds_every_row`: keeps it; touched by number 6 below, not by this change itself.
  - `loftee_use_gerp_end_trunc_false`: keeps it; touched by number 6 below, not by this change itself.
  - `minimal_check_frequency_no_row_split_record`: keeps it; touched by number 6 below, not by this change itself.
  - `nearest_exon_jb_id_less_exon_fold`: keeps it; touched by number 6 below, not by this change itself.
  - `nearest_exon_jb_item_order`: keeps it; touched by number 6 below, not by this change itself.
  - `nearest_exon_jb_len_key_collision`: keeps it; touched by number 6 below, not by this change itself.
  - `nearest_exon_jb_shared_span_cache`: keeps it; touched by number 6 below, not by this change itself.
  - `nearest_exon_jb_shifted_span`: keeps it; touched by number 6 below, not by this change itself.
  - `nearest_exon_jb_stretch_priming`: keeps it; touched by number 6 below, not by this change itself.
  - `nmd_minimal_rejoined_end`: keeps it; touched by number 6 below, not by this change itself.
  - `utrannotator_structural_allele_text`: keeps it; touched by number 6 below, not by this change itself.
- [ ] This change proposes a new intended divergence, described below in a line or two.

🤖 Generated with [Claude Code](https://claude.com/claude-code)

https://claude.ai/code/session_01TWrhs6YM675uvM6vza4HJ2
