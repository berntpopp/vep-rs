## Summary

A structural variant takes no co-located known variant (`VariationTabix.pm:118`), so a run no longer reads the variation cache across its whole span ahead of the batch. Output is unchanged. Part of #225.

This is number 1 of 14 pull requests that replace #227. It stands on #215, so the diff against `main` also shows the changes below it; [this change alone](https://github.com/berntpopp/vep-rs/compare/next/2026-12...split/225-sv-skip) is one commit.

## Verification

Compared `08de09ff` (the branch below) with `a6e11fd3` (this change), both release builds on Rust 1.97.1.

- Byte identity: every golden corpus flagless and with every flag set of its `manifest.json`, in the default, tab, VCF, JSON and Parquet formats: 2,825 runs, 0 differ in output, warnings or exit status (2,804 succeed; 21 are refused alike by both).
- Against Ensembl VEP 116.3 (`ensemblorg/ensembl-vep:release_116.3`): `--everything` on 5,000 ClinVar records of chromosomes 21 and 22, default, tab, VCF and JSON, passes `tools/vep-formats-compare` with the documented divergences masked. This is a script of our own; `just concordance-smoke` itself was not run, for want of the full cache on this machine.
- `cargo test` for the vep-cli library, `golden`, `format_parity`, `pipeline_parity` and `library_embedding`: 1249 passed 0 failed.
- fmt and clippy with `-D warnings` pass.
- Run at the top of the stack (number 14) and not for each number: `cargo test --workspace --locked --no-fail-fast` (6,732 passed, 0 failed), the `bench_plugins` tests, the Rust 1.89 build, `check_parity_matrix.py`, `check_module_docs.sh`, `check_api_docs.sh workspace`, `check_public_interface.py --offline` and `site_metrics.py --gate`; all pass.

Five interleaved runs each, median (range) and peak memory, `--offline --fork 4 --no_stats`, output identical:

| Run | `08de09ff` | `a6e11fd3` |
|---|---|---|
| `--check_existing --vcf` on dbVar nstd186, 3,626 records | 8.45 s (8.08 to 10.27), 10.07 GiB | 0.28 s (0.25 to 0.36), 0.42 GiB |
| `--check_existing --vcf` on 30,416 ClinVar records | 2.53 s (2.33 to 4.80), 0.60 GiB | 2.50 s (2.40 to 2.52), 0.60 GiB |

Machine: Xeon 2.1 GHz, 4 cores, 15 GB of memory, Linux 6.18, virtual disk; Ensembl 116 GRCh38 cache cut to chromosomes 21 and 22; ClinVar 2026 records of those chromosomes. The dbVar records are nstd186 on the same two chromosomes. On nstd102 `08de09ff` ran out of memory under a 14 GiB limit where this change finished in 1.97 s with 0.91 GiB (one run).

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
  - `cache_variation_line_without_a_start`: keeps it; touched by #215 below, not by this change itself.
  - `cell_type_empty_value_key`: keeps it; touched by #215 below, not by this change itself.
  - `custom_key_named_ensp_under_protein_version`: keeps it; touched by #215 below, not by this change itself.
  - `damaged_cache_shard`: keeps it; touched by #215 below, not by this change itself.
  - `damaged_cache_shard_regulatory`: keeps it; touched by #215 below, not by this change itself.
  - `dosage_sensitivity_regulatory_row_warnings`: keeps it; touched by #215 below, not by this change itself.
  - `empty_csq_entry_removal`: keeps it; touched by #215 below, not by this change itself.
  - `hgvsp_frameshift_count_at_the_first_residue`: keeps it; touched by #215 below, not by this change itself.
  - `hgvsp_frameshift_count_past_a_stop_read_as_a_residue`: keeps it; touched by #215 below, not by this change itself.
  - `hgvsp_frameshift_with_no_changed_residue`: keeps it; touched by #215 below, not by this change itself.
  - `hgvsp_stop_codon_protein_comparison`: keeps it; touched by #215 below, not by this change itself.
  - `json_hgvsp_equals_unescaped`: keeps it; touched by #215 below, not by this change itself.
  - `loftee_gerp_read_error_counted_as_zero`: keeps it; touched by #215 below, not by this change itself.
  - `loftee_gerp_walk_without_conservation_database`: keeps it; touched by #215 below, not by this change itself.
  - `loftee_gerp_zoom_level_summary`: keeps it; touched by #215 below, not by this change itself.
  - `organelle_peptide_paths_translation_table`: keeps it; touched by #215 below, not by this change itself.
  - `output_format_vcf_fields_left_empty`: keeps it; touched by #215 below, not by this change itself.
  - `vcf_hash_line_after_chrom`: keeps it; touched by #215 below, not by this change itself.
  - `vcf_info_column_of_zero`: keeps it; touched by #215 below, not by this change itself.
- [ ] This change proposes a new intended divergence, described below in a line or two.

🤖 Generated with [Claude Code](https://claude.com/claude-code)

https://claude.ai/code/session_01TWrhs6YM675uvM6vza4HJ2
