# Where each number comes from

The record behind each number of vep-rs v1.1.0's results, what each record holds, and how to reproduce the figures.

## Records

Every value of the results pages is recorded in these files.

| Record | Holds | File |
| --- | --- | --- |
| Release record | the ClinVar and structural-variant cells, the per-column field agreement, the compiler and build inputs of the measured binaries, the reference sets, the same-day comparison against v1.0.0, and the whole-genome concordance per chromosome. | [`2026-12-01-release-v1.1.0.json`](../concordance-provenance/2026-12-01-release-v1.1.0.json) |
| Population record | every chromosome's wall-time median, P5 and P95 for all three engines, with the 5 wall times behind vep-rs's and fastVEP's, and fastVEP's concordance per chromosome; fastVEP ran with `--exclude-readthrough --exclude-artifact`. | [`2026-12-01-population-v1.1.0.json`](../concordance-provenance/2026-12-01-population-v1.1.0.json) |
| Comparator record | fastVEP v0.6.2's ClinVar and structural-variant figures with `--exclude-readthrough --exclude-artifact`, scored on the same Ensembl VEP output with the same comparator, cache and reference, the same classes set aside. | [`2026-11-24-comparator-fastvep-v0.6.2.json`](../concordance-provenance/2026-11-24-comparator-fastvep-v0.6.2.json) |
| Comparator record without `--exclude-readthrough --exclude-artifact` | fastVEP v0.6.2's ClinVar and structural-variant figures without `--exclude-readthrough --exclude-artifact`, scored on the same Ensembl VEP output with the same comparator, cache and reference, the same classes set aside. | [`2026-11-24-comparator-fastvep-v0.6.2-no-extra-args.json`](../concordance-provenance/2026-11-24-comparator-fastvep-v0.6.2-no-extra-args.json) |
| Comparators' wall-time record | the comparators' ClinVar wall times, measured on the same classes as vep-rs under the same protocol; fastVEP ran with `--exclude-readthrough --exclude-artifact`. | [`2026-12-01-comparator-walltime-v1.1.0.json`](../concordance-provenance/2026-12-01-comparator-walltime-v1.1.0.json) |
| Comparators' wall-time record without `--exclude-readthrough --exclude-artifact` | fastVEP v0.6.2's ClinVar wall times without `--exclude-readthrough --exclude-artifact`, on the same classes and number of machines per cell as its times with them. | [`2026-12-01-comparator-walltime-v1.1.0-no-extra-args.json`](../concordance-provenance/2026-12-01-comparator-walltime-v1.1.0-no-extra-args.json) |
| Plugin record | every plugin's tuple counts per engine, assembly and dataset or fixture reference set, the Ensembl VEP references they were scored against, each tool's version, binaries and arguments, the plugins each tool reads and the plugins not ported, by reason. | [`2026-12-01-plugins-v1.1.0.json`](../concordance-provenance/2026-12-01-plugins-v1.1.0.json) |
| Release record of vep-rs v1.0.0 | vep-rs v1.0.0's own record, with the figures it published. | [`2026-11-24-release-v1.0.0.json`](../concordance-provenance/2026-11-24-release-v1.0.0.json) |
| Population record of vep-rs v1.0.0 | vep-rs v1.0.0's whole-genome measurement. | [`2026-11-24-population-v1.0.0.json`](../concordance-provenance/2026-11-24-population-v1.0.0.json) |

## Reproducing the figures

1. `scripts/concordance/run_clone_measurement.sh` re-measures the ClinVar and structural-variant cells on your own machines.
2. `scripts/concordance/run_concordance.sh` times both engines on a directory of your own VCFs.
3. [scripts/README.md](../../scripts/README.md#reproducing-the-published-concordance) is the runbook for reproducing the concordance numbers.
