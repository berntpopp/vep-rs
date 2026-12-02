# How the results were measured

The machines, datasets, timing and scoring behind the results of vep-rs v1.1.0, and what the adjusted F1 sets aside.

## Machines

- vep-rs and fastVEP ran the population datasets on `c9gd.8xlarge` (ARM Graviton5) and `c8id.8xlarge` (x86 Intel), the newest available class per architecture (Graviton5 against 8th-generation Intel), 32 vCPU with local NVMe.
- Ensembl VEP 116.3's figures are its single reference run per chromosome of the same inputs under the same protocol.
- Ensembl VEP 116.3 ran on `c9gd.8xlarge` and `c8id.8xlarge` (the same processors with 64 GiB), the newest available class per architecture (Graviton5 against 8th-generation Intel).
- Ensembl VEP 116.3 ran gnomAD v4.1 chromosomes 1, 2 and 3 on `c9gd.12xlarge` (ARM, 48 vCPU / 96 GiB; peak memory 85.7, 86.0 and 86.7 GiB), over the standard class's 64 GiB.
- Ensembl VEP 116.3 ran gnomAD v4.1 chromosomes 1, 2 and 3 on `c8id.12xlarge` (x86, 48 vCPU / 96 GiB; peak memory 88.3, 86.8 and 87.8 GiB), over the standard class's 64 GiB.
- The concordance tables compare against this run's output.
- The ClinVar rows are the released version's whole-file medians on `c9gd.8xlarge` and `c8id.8xlarge`, the newest available class per architecture (Graviton5 against 8th-generation Intel). The comparators' times on them were measured on the same classes under the same protocol, fastVEP v0.6.2 as the median over 5 machines and Ensembl VEP 116.3 as one machine's timed run.

## Datasets

- A variant is one VCF record.
- A population dataset is scored per chromosome and its shards pooled; each ClinVar release is one genome-wide file.
- The structural-variant per-VCF sets hold 16 files per assembly, the files' counts pooled.
- The per-chromosome tables are in the [provenance records](provenance.md#records).

## Timing

- For vep-rs and fastVEP, the median of 5 independent machine measurements per cell on both architectures, with `--fork 16` on sites-only inputs.
- For Ensembl VEP, its reference run per chromosome on the population datasets and, on ClinVar, a timed run on the same classes.
- Each measurement runs on a fresh instance after a discarded warmup, whose output is flushed and deleted before the timed run.
- Seconds: a population dataset as the sum of its per-chromosome medians, each ClinVar release as its whole-file median.
- With 5 measurements per cell the P5 and P95 are the cell's minimum and maximum.
- Without `--exclude-readthrough --exclude-artifact`, fastVEP v0.6.2's ClinVar whole-file medians are 6.81 s (GRCh37) and 12.98 s (GRCh38) on ARM and 9.69 s (GRCh37) and 17.74 s (GRCh38) on x86.
- The headline speed figure is the compressed-output run of gnomAD v4.1, like for like: vep-rs v1.1.0 and Ensembl VEP 116.3 both ran with `--compress_output bgzip`, and Ensembl VEP was timed as for its plain-output figures with that one option added.

## Scoring

- A tuple is one output row reduced to its Location, Allele, Feature, Feature_type and Consequence set.
- F1 pools a dataset's chromosomes by summed counts.
- One run per dataset of a build of the released version, against Ensembl VEP 116.3's output on the same inputs, with the same comparator, cache and reference FASTA. F1 is deterministic per binary and independent of architecture.
- fastVEP v0.6.2 was scored on the same Ensembl VEP output, with the same comparator, cache and reference and the same classes set aside. It was run with `--exclude-readthrough --exclude-artifact`, the two flags its documentation gives for a run comparable with a run on Ensembl VEP's cache. Its rows state its own tuple counts.

## Adjusted F1

The adjusted F1 sets aside only the documented cases where Ensembl VEP's own output is wrong, or where the two engines represent a record differently. Each case is traced to the mechanism in Ensembl VEP's source and reproducible from the record ([docs/intended-divergences.md](../intended-divergences.md)). Outside those cases every tuple matches, so vep-rs's remaining disagreements with Ensembl VEP are deliberate, documented corrections rather than defects.

- The tuples it sets aside are the documented classes of [docs/intended-divergences.md](../intended-divergences.md). Every tuple outside those classes is matched.
- fastVEP v0.6.2's adjusted figure differs from its raw one where the documented classes reach its whole-genome rows:
  - gnomAD v4.1 on GRCh38
  - gnomAD v2.1.1 on GRCh37
  - 1000 Genomes Phase 3 on GRCh37
  - 1000 Genomes high-coverage on GRCh38
  - ClinVar on GRCh37
  - ClinVar on GRCh38
  - All six on both assemblies
  - ClinVar on GRCh37 without `--exclude-readthrough --exclude-artifact`
  - ClinVar on GRCh38 without `--exclude-readthrough --exclude-artifact`

## HGVS scope

HGVS notation is outside every F1 above.

## Plugins

- A plugin tuple is one populated plugin field of one output row: its Location, Allele, Feature, field name and value.
- Raw F1 compares a plugin's tuples as the two engines wrote them; adjusted F1 sets aside the tuples of the documented classes of [docs/intended-divergences.md](../intended-divergences.md) and nothing else.
- The 31 plugins vep-rs supports are scored:
  - a plugin verified on real data on the genome-wide ClinVar dataset of each assembly it supports and on the whole-genome population datasets of that assembly its row names, the row's counts summed over those datasets, with the publishers' files.
  - a plugin whose data cannot be redistributed on the synthetic fixtures under `tests/golden/116/`, each such row marked synthetic and scored on every reference set of its fixture.
  - TranscriptAnnotator, which reads a table of the user's own, on the committed table of the documented layout.
- The tuple counts stand beside each F1.
- The Ensembl VEP reference for LoFTEE ran LoFTEE's module with stand-ins for the MaxEntScan files it bundles, splice predictions off, on the Ensembl VEP image with samtools added.
- Plugins that vep-rs does not port are not counted; [Plugins not ported, by reason](plugins.md#plugins-not-ported-by-reason) lists them.
- fastVEP v0.6.2 ran as:
  - `run plugins: --output-format tab --exclude-readthrough --exclude-artifact --sa-dir <databases>/plugins`
  - `run pli: --output-format tab --exclude-readthrough --exclude-artifact --sa-dir <databases>/pli`
- fastVEP built its databases from the data Ensembl VEP read:
  - for its rows not marked synthetic the publishers' files (REVEL from the publisher's comma-separated archive, LOEUF and pLI from the constraint tables the plugins read).
  - for its rows marked synthetic the same synthetic fixtures.
- A plugin for which fastVEP has no counterpart is marked "no such source".
- fastVEP attaches a value to an allele and writes it on every feature of that allele, so its rows state a per-feature figure, on the tuple above, and a per-allele figure, on the tuple without the Feature.
- Where a documented class that is not applied would set a tuple of one of fastVEP's rows aside, the row states no adjusted F1 and names the class in its place.
- Two numbers are equal when they differ by at most 0.000001 of the larger of the two and by at most 0.000001 outright, both conditions; the record also counts the values that are equal under that rule and differ as text.

## vep-rs releases compared

- vep-rs v1.0.0 was re-scored against the same Ensembl VEP 116.3 reference (`previous_release_concordance`).
- vep-rs v1.1.0's raw F1 and every tuple count equal v1.0.0's re-scoring on ClinVar GRCh37, ClinVar GRCh38, SV per-VCF (16 files) GRCh37 and SV per-VCF (16 files) GRCh38 because the two versions emit the same tuples on these cells.
- vep-rs v1.0.0's archived binaries were timed on the four population datasets on the same day as vep-rs v1.1.0, on the same instance classes and with the same number of machines per cell (`previous_release_wall_time`).
- The ratios are on the [results page](current-release.md#wall-time).
