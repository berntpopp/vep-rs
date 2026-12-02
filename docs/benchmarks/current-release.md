# Results for vep-rs 1.1.0

Agreement with Ensembl VEP 116.3, wall time and structural-variant results of vep-rs v1.1.0, with fastVEP v0.6.2 as the comparator.

## At a glance

- **Agreement:** adjusted F1 1.000000000 against Ensembl VEP 116.3 on all six whole-genome datasets ([tables](current-release.md#agreement-with-ensembl-vep)).
- **Speed:** up to 637 times faster than Ensembl VEP 116.3 on gnomAD v4.1 with compressed output on ARM ([tables](current-release.md#wall-time)).
- **Against fastVEP v0.6.2:** 5.6 to 21.4 times faster per population dataset ([tables](current-release.md#wall-time)).
- **Plugins:** adjusted F1 1.000000000 on each of the 31 supported plugins ([plugin results](plugins.md)).
- **How it was measured:** machines, datasets and protocol ([method](method.md)); the record behind each number ([provenance](provenance.md)).

## The figure

![Five panels comparing vep-rs v1.1.0 and fastVEP v0.6.2 against Ensembl VEP 116.3: raw F1 per dataset, wall time per dataset and architecture, raw F1 per plugin, the plugins each tool reads and the ready-made Ensembl VEP caches checked.](../assets/comparison.png)

- (a) Raw F1 per dataset on a log(1 - F1) axis. A marker is its tool's adjusted F1, joined to the end of its bar by a line where the two differ. All six is the pool of the six whole-genome datasets, the ClinVar and the population datasets. On an F1 axis a value is a place, not a length: every bar starts at the left edge of its plot, left of where an F1 of 0 stands, and ends at the place of its F1. An F1 of exactly 1 is drawn where the axis reads 1, past a break in the axis line, and 67 of the 67 adjusted markers of vep-rs stand there.
- (b) Wall time per dataset and architecture. Circles are filled for ARM and open for x86. From left to right, the circles of every dataset and architecture are those of vep-rs, fastVEP and Ensembl VEP. A ClinVar line is the median of its runs, any other the sum of the medians of its dataset's separately timed parts (the record's methodology note: "a dataset's figure is the sum of its per-chromosome medians"). Each dataset, or each separately timed part of one, is timed in 1 run for Ensembl VEP, against 5 for vep-rs and fastVEP.
- (c) Raw F1 per plugin: plugins verified on real data; TranscriptAnnotator on its committed table; plugins whose data cannot be redistributed on synthetic fixtures, marked synthetic. The bar is each tool's per-feature raw F1 and the marker its tool's adjusted F1, as in (a). A cross marks a plugin for which the comparator has no counterpart ("no such source"). fastVEP has a figure on 14 of the 58 rows, its marker on 12 of them, and a cross (no such source) on 44. vep-rs's adjusted F1 is exactly 1 on 58 of the 58 rows. LoFTEE's reference ran with stand-ins for the MaxEntScan files its module bundles, on the Ensembl VEP image with samtools added.
- (c) On a row of a plugin verified on real data, vep-rs's counts are summed over the genome-wide ClinVar dataset of the row's genome build and whole-genome population datasets of that build, except on gnomADMt GRCh38 (ClinVar alone). fastVEP's counts are summed over the genome-wide ClinVar dataset of the row's genome build and whole-genome population datasets of that build. For vep-rs and fastVEP, the population datasets of a build are GRCh37: gnomAD v2.1.1 and 1000 Genomes Phase 3; GRCh38: gnomAD v4.1 and 1000 Genomes high-coverage.
- (c) The plugin panel's 58 rows carry 33 row names for 31 plugins: CADD is scored under CADD and CADD (structural variants) and LoFTEE is scored under LoFTEE (synthetic conservation data) and LoFTEE. A row's figure sums the per-feature entries that the record holds for the tool on the row's own dataset or corpus, each scored by itself. The tools differ in the number of those entries on 4 rows: dbNSFP GRCh37 synthetic (vep-rs 5, fastVEP 1), dbNSFP GRCh38 synthetic (vep-rs 9, fastVEP 1), SpliceAI GRCh37 synthetic (vep-rs 4, fastVEP 1) and SpliceAI GRCh38 synthetic (vep-rs 4, fastVEP 1).
- (c) fastVEP's adjusted F1 is not stated on AlphaMissense GRCh37 and AlphaMissense GRCh38, where its bar has no marker: for those rows the record names the class alphamissense_two_digit_transcript_version as not applied, in place of adjusted counts.
- (d) The plugins each tool reads: vep-rs 31 and fastVEP 7. Counts are of the 31 plugins vep-rs supports, of Ensembl VEP's 87. Plugins vep-rs does not port are not counted; the plugin results page lists them by reason.
- (e) The ready-made Ensembl VEP caches that are exact, of those checked: 34,289 of 34,289. The bar counts the caches on which vep-rs's output reads exact on the genome check's generated input, of those checked against the stored output of Ensembl VEP 116.3. By set, exact of checked: species caches 1,286 of 1,286, bacterial and archaeal genomes 31,289 of 31,289, fungal and protist collection genomes 1,625 of 1,625 and human pangenome assemblies 89 of 89. fastVEP v0.6.2's documentation says that its gene models come from a GFF3 file and that it reads no Ensembl VEP transcript cache, so it has no counterpart in this panel, where a cross stands in its row.

## Agreement with Ensembl VEP

Against Ensembl VEP 116.3. Compared is the count of Ensembl VEP's tuples, Engine tuples the count a tool wrote and Matched the count both wrote alike ([method](method.md#scoring)).

**Adjusted F1**

| Dataset | vep-rs v1.1.0 | fastVEP v0.6.2 |
| --- | --- | --- |
| gnomAD v4.1 (GRCh38) | 1.000000000 | 0.999998155 |
| gnomAD v2.1.1 (GRCh37) | 1.000000000 | 0.992171814 |
| 1000 Genomes Phase 3 (GRCh37) | 1.000000000 | 0.992739048 |
| 1000 Genomes high-coverage (GRCh38) | 1.000000000 | 0.999998351 |
| ClinVar (GRCh37) | 1.000000000 | 0.994842832 |
| ClinVar (GRCh38) | 1.000000000 | 0.999990961 |
| All six | 1.000000000 | 0.999220767 |

**Raw F1**

| Dataset | vep-rs v1.1.0 | fastVEP v0.6.2 |
| --- | --- | --- |
| gnomAD v4.1 (GRCh38) | 0.999998742 | 0.999997730 |
| gnomAD v2.1.1 (GRCh37) | 0.999998870 | 0.992171351 |
| 1000 Genomes Phase 3 (GRCh37) | 0.999996784 | 0.992738862 |
| 1000 Genomes high-coverage (GRCh38) | 0.999990580 | 0.999998124 |
| ClinVar (GRCh37) | 0.999911749 | 0.994836380 |
| ClinVar (GRCh38) | 0.999885970 | 0.999982066 |
| All six | 0.999996637 | 0.999220253 |

**Tuples, vep-rs v1.1.0**

| Dataset | Compared | Matched |
| --- | --- | --- |
| gnomAD v4.1 (GRCh38) | 9,601,562,823 | 9,601,550,744 |
| gnomAD v2.1.1 (GRCh37) | 885,664,902 | 885,663,901 |
| 1000 Genomes Phase 3 (GRCh37) | 286,649,478 | 286,648,556 |
| 1000 Genomes high-coverage (GRCh38) | 905,822,094 | 905,820,986 |
| ClinVar (GRCh37) | 33,483,881 | 33,480,926 |
| ClinVar (GRCh38) | 125,572,619 | 125,558,300 |
| All six | 11,838,755,797 | 11,838,723,413 |

**Tuples, fastVEP v0.6.2**

| Dataset | Compared | Matched |
| --- | --- | --- |
| gnomAD v4.1 (GRCh38) | 9,601,562,823 | 9,601,541,024 |
| gnomAD v2.1.1 (GRCh37) | 885,664,902 | 880,554,964 |
| 1000 Genomes Phase 3 (GRCh37) | 286,649,478 | 285,196,507 |
| 1000 Genomes high-coverage (GRCh38) | 905,822,094 | 905,820,395 |
| ClinVar (GRCh37) | 33,483,881 | 33,439,866 |
| ClinVar (GRCh38) | 125,572,619 | 125,570,367 |
| All six | 11,838,755,797 | 11,832,123,123 |

**Engine tuples**

| Dataset | vep-rs v1.1.0 | fastVEP v0.6.2 |
| --- | --- | --- |
| gnomAD v4.1 (GRCh38) | 9,601,562,823 | 9,601,562,823 |
| gnomAD v2.1.1 (GRCh37) | 885,664,902 | 889,340,923 |
| 1000 Genomes Phase 3 (GRCh37) | 286,649,478 | 287,915,532 |
| 1000 Genomes high-coverage (GRCh38) | 905,836,944 | 905,822,094 |
| ClinVar (GRCh37) | 33,483,881 | 33,742,985 |
| ClinVar (GRCh38) | 125,572,619 | 125,572,619 |
| All six | 11,838,770,647 | 11,843,956,976 |

**Variants and shards**

| Dataset | Variants | Shards |
| --- | --- | --- |
| gnomAD v4.1 (GRCh38) | 759,336,320 | 24 |
| gnomAD v2.1.1 (GRCh37) | 261,942,336 | 23 |
| 1000 Genomes Phase 3 (GRCh37) | 84,805,772 | 25 |
| 1000 Genomes high-coverage (GRCh38) | 73,554,796 | 23 |
| ClinVar (GRCh37) | 4,388,172 | 1 |
| ClinVar (GRCh38) | 4,398,127 | 1 |
| All six | 1,188,425,523 | 97 |

**fastVEP v0.6.2 without `--exclude-readthrough --exclude-artifact`**

| Dataset | Raw F1 | Adjusted F1 |
| --- | --- | --- |
| ClinVar (GRCh37) | 0.994836380 | 0.994842832 |
| ClinVar (GRCh38) | 0.997611376 | 0.997620229 |

**Tuples, fastVEP v0.6.2 without `--exclude-readthrough --exclude-artifact`**

| Dataset | Compared | Engine tuples | Matched |
| --- | --- | --- | --- |
| ClinVar (GRCh37) | 33,483,881 | 33,742,985 | 33,439,866 |
| ClinVar (GRCh38) | 125,572,619 | 126,169,408 | 125,570,355 |

F1 is deterministic per binary and independent of architecture.

## Wall time

Seconds: a population dataset as the sum of its per-chromosome medians, each ClinVar release as its whole-file median. Times faster is the other tool's time divided by vep-rs's, taken only where both were measured under this protocol. With 5 measurements per cell the P5 and P95 are the cell's minimum and maximum.

The population datasets hold 1,179,639,224 variants in all. The machines are under [method](method.md#machines).

### ARM (c9gd.8xlarge)

**Against Ensembl VEP 116.3**

| Dataset | vep-rs v1.1.0 (s) | Ensembl VEP 116.3 (s) | Times faster |
| --- | --- | --- | --- |
| gnomAD v4.1 (GRCh38) | 537 | 259,587 | 483 |
| gnomAD v2.1.1 (GRCh37) | 187 | 91,554 | 490 |
| 1000 Genomes Phase 3 (GRCh37) | 12 | 7,824 | 630 |
| 1000 Genomes high-coverage (GRCh38) | 35 | 17,451 | 501 |
| ClinVar (GRCh37) | 2.20 | 742.43 | 337 |
| ClinVar (GRCh38) | 8.25 | 2,564.80 | 311 |
| All four population datasets | 771 | 376,416 | 488 |

**Against fastVEP v0.6.2**

| Dataset | vep-rs v1.1.0 (s) | fastVEP v0.6.2 (s) | Times faster |
| --- | --- | --- | --- |
| gnomAD v4.1 (GRCh38) | 537 | 4,981 | 9.3 |
| gnomAD v2.1.1 (GRCh37) | 187 | 3,995 | 21.4 |
| 1000 Genomes Phase 3 (GRCh37) | 12 | 112 | 9.0 |
| 1000 Genomes high-coverage (GRCh38) | 35 | 194 | 5.6 |
| ClinVar (GRCh37) | 2.20 | 6.89 | 3.1 |
| ClinVar (GRCh38) | 8.25 | 12.99 | 1.6 |
| All four population datasets | 771 | 9,281 | 12.0 |

**vep-rs v1.1.0 on its largest chromosome, or on the whole file for ClinVar**

| Dataset | Largest part | Median (s) | P5 to P95 (s) |
| --- | --- | --- | --- |
| gnomAD v4.1 (GRCh38) | chromosome 2 | 57.78 | 48.10 to 62.31 |
| gnomAD v2.1.1 (GRCh37) | chromosome 2 | 15.42 | 15.13 to 16.37 |
| 1000 Genomes Phase 3 (GRCh37) | chromosome 2 | 0.98 | 0.98 to 0.99 |
| 1000 Genomes high-coverage (GRCh38) | chromosome 1 | 3.04 | 2.99 to 3.40 |
| ClinVar (GRCh37) | whole file | 2.20 | 2.19 to 2.54 |
| ClinVar (GRCh38) | whole file | 8.25 | 7.54 to 8.51 |

### x86 (c8id.8xlarge)

**Against Ensembl VEP 116.3**

| Dataset | vep-rs v1.1.0 (s) | Ensembl VEP 116.3 (s) | Times faster |
| --- | --- | --- | --- |
| gnomAD v4.1 (GRCh38) | 691 | 267,231 | 387 |
| gnomAD v2.1.1 (GRCh37) | 345 | 103,710 | 300 |
| 1000 Genomes Phase 3 (GRCh37) | 16 | 6,954 | 436 |
| 1000 Genomes high-coverage (GRCh38) | 46 | 17,857 | 390 |
| ClinVar (GRCh37) | 3.06 | 841.96 | 275 |
| ClinVar (GRCh38) | 9.48 | 3,161.54 | 333 |
| All four population datasets | 1,098 | 395,753 | 361 |

**Against fastVEP v0.6.2**

| Dataset | vep-rs v1.1.0 (s) | fastVEP v0.6.2 (s) | Times faster |
| --- | --- | --- | --- |
| gnomAD v4.1 (GRCh38) | 691 | 6,038 | 8.7 |
| gnomAD v2.1.1 (GRCh37) | 345 | 4,340 | 12.6 |
| 1000 Genomes Phase 3 (GRCh37) | 16 | 142 | 8.9 |
| 1000 Genomes high-coverage (GRCh38) | 46 | 263 | 5.7 |
| ClinVar (GRCh37) | 3.06 | 9.71 | 3.2 |
| ClinVar (GRCh38) | 9.48 | 17.92 | 1.9 |
| All four population datasets | 1,098 | 10,783 | 9.8 |

**vep-rs v1.1.0 on its largest chromosome, or on the whole file for ClinVar**

| Dataset | Largest part | Median (s) | P5 to P95 (s) |
| --- | --- | --- | --- |
| gnomAD v4.1 (GRCh38) | chromosome 2 | 63.25 | 57.34 to 70.97 |
| gnomAD v2.1.1 (GRCh37) | chromosome 2 | 28.48 | 28.20 to 28.71 |
| 1000 Genomes Phase 3 (GRCh37) | chromosome 2 | 1.26 | 1.22 to 1.28 |
| 1000 Genomes high-coverage (GRCh38) | chromosome 1 | 4.02 | 3.75 to 4.09 |
| ClinVar (GRCh37) | whole file | 3.06 | 2.46 to 3.13 |
| ClinVar (GRCh38) | whole file | 9.48 | 8.61 to 10.07 |

**Both architectures**

- **All of gnomAD v4.1:** 759,336,320 variants, 24 chromosomes: 537 s on one ARM machine, 691 s on x86.
- **Speed against vep-rs v1.0.0:** vep-rs v1.1.0's summed per-chromosome medians divided by vep-rs v1.0.0's ([how both were timed](method.md#vep-rs-releases-compared)). A figure below 1 is a shorter wall time for vep-rs v1.1.0.
  - gnomAD v4.1: 0.93x on ARM and 0.84x on x86
  - gnomAD v2.1.1: 0.90x on ARM and 0.92x on x86
  - 1000 Genomes Phase 3: 0.69x on ARM and 0.72x on x86
  - 1000 Genomes high-coverage: 0.90x on ARM and 0.85x on x86
- **Compressed output:** gnomAD v4.1 timed with `--compress_output bgzip`, in seconds as the sum of its per-chromosome medians. vep-rs was timed on 5 machines per chromosome and Ensembl VEP in one run per chromosome. A figure in parentheses is that time divided by vep-rs's.
  - vep-rs v1.1.0: 420 on ARM and 677 on x86
  - vep-rs v1.0.0, timed the same day: 513 on ARM and 806 on x86
  - Ensembl VEP 116.3: 267,213 (637x) on ARM and 268,459 (396x) on x86
  - fastVEP v0.6.2's documentation says that its annotate command writes to an output file or to standard output. It says that the output format is VCF, tab-delimited or JSON. It says that the options listed for that command include none that compresses the output. So it has no figure here.

## Structural variants

The structural-variant per-VCF sets (16 files per assembly, the files' counts pooled), against Ensembl VEP 116.3. fastVEP v0.6.2's rows are its scoring against the same reference, its adjusted figure differing from its raw one where the documented classes reach its rows (GRCh37 and GRCh38; GRCh37 and GRCh38 without `--exclude-readthrough --exclude-artifact`).

**Adjusted F1**

| File set | vep-rs v1.1.0 | fastVEP v0.6.2 |
| --- | --- | --- |
| SV per-VCF (16 files) GRCh37 | 1.000000000 | 0.991030253 |
| SV per-VCF (16 files) GRCh38 | 1.000000000 | 0.993078943 |

**Raw F1**

| File set | vep-rs v1.1.0 | fastVEP v0.6.2 |
| --- | --- | --- |
| SV per-VCF (16 files) GRCh37 | 0.962209462 | 0.990714674 |
| SV per-VCF (16 files) GRCh38 | 0.904240533 | 0.992731811 |

**Tuples, vep-rs v1.1.0**

| File set | Compared | Matched |
| --- | --- | --- |
| SV per-VCF (16 files) GRCh37 | 317,047 | 315,037 |
| SV per-VCF (16 files) GRCh38 | 1,455,318 | 1,442,317 |

**Tuples, fastVEP v0.6.2**

| File set | Compared | Matched |
| --- | --- | --- |
| SV per-VCF (16 files) GRCh37 | 317,047 | 312,675 |
| SV per-VCF (16 files) GRCh38 | 1,455,318 | 1,439,888 |

**Engine tuples**

| File set | vep-rs v1.1.0 | fastVEP v0.6.2 |
| --- | --- | --- |
| SV per-VCF (16 files) GRCh37 | 337,773 | 314,164 |
| SV per-VCF (16 files) GRCh38 | 1,734,800 | 1,445,542 |

**fastVEP v0.6.2 without `--exclude-readthrough --exclude-artifact`**

| File set | Raw F1 | Adjusted F1 |
| --- | --- | --- |
| SV per-VCF (16 files) GRCh37 | 0.990714674 | 0.991030253 |
| SV per-VCF (16 files) GRCh38 | 0.991225274 | 0.991571366 |

**Tuples, fastVEP v0.6.2 without `--exclude-readthrough --exclude-artifact`**

| File set | Compared | Engine tuples | Matched |
| --- | --- | --- | --- |
| SV per-VCF (16 files) GRCh37 | 317,047 | 314,164 | 312,675 |
| SV per-VCF (16 files) GRCh38 | 1,455,318 | 1,449,844 | 1,439,835 |

The released version on `c9gd.8xlarge` and `c8id.8xlarge`, the newest available class per architecture (Graviton5 against 8th-generation Intel), 16 files per assembly run as 16 processes: a start-up-bound regime, excluded from every speed-up above. With 5 measurements per cell the P5 and P95 are the cell's minimum and maximum.

**Wall time, ARM**

| File set | vep-rs v1.1.0 (s) | P5 to P95 (s) |
| --- | --- | --- |
| SV per-VCF (16 files) GRCh37 | 0.55 | 0.49 to 0.79 |
| SV per-VCF (16 files) GRCh38 | 2.94 | 2.01 to 3.18 |

**Wall time, x86**

| File set | vep-rs v1.1.0 (s) | P5 to P95 (s) |
| --- | --- | --- |
| SV per-VCF (16 files) GRCh37 | 0.81 | 0.78 to 0.94 |
| SV per-VCF (16 files) GRCh38 | 2.04 | 1.95 to 2.16 |

<!-- readme-section: Why vep-rs | fragments: benchmarks/current-release.md -->
