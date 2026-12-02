# Concordance Testing

These scripts are the concordance harness: they compare vep-rs output against the reference
Ensembl VEP implementation to verify correctness.

They are **optional**: you do not need Ensembl VEP to use vep-rs.

## Prerequisites

- **Docker** (for running Ensembl VEP via `ensemblorg/ensembl-vep` image)
- **Ensembl VEP cache** (downloaded via the Ensembl VEP installer or Docker)
- **JSON cache** (built via `vep-cache-builder`, or provide pre-existing with `--json-cache-dir`)
- **Benchmark VCF** (e.g., ClinVar)
- **Python 3.10+** (for the helper scripts the launchers run)
- **A release build of `tools/vep-formats-compare`**, the format comparator `feature_oracle.sh`
  starts (`cargo build --release --locked --manifest-path tools/vep-formats-compare/Cargo.toml`)

## Quick Start

```bash
# Smoke test (5,000 variants)
scripts/concordance/run_concordance.sh --mode smoke --smoke-variants 5000 \
  --perl-cache-dir <perl-cache> --json-cache-dir <json-cache> \
  --fasta <genome.fa>

# Full concordance (all variants)
scripts/concordance/run_concordance.sh --mode full \
  --perl-cache-dir <perl-cache> --json-cache-dir <json-cache> \
  --fasta <genome.fa>
```

Both commands read `--benchmark-dir`, a flat directory of `.vcf`/`.vcf.gz` inputs:

- The default is `./.vep/benchmark/`.
- After `scripts/data/download_real_world_vcfs.sh`, pass
  `--benchmark-dir .vep/vcf/grch37/all_variants`.

## How It Works

A `run_concordance.sh` run has five steps:

1. **Input preparation**: `tools/vep-prepare-benchmark-vcfs`, which the run builds through cargo
   before any engine runs, normalizes and optionally truncates the input VCF
2. **Ensembl VEP**: Runs via Docker with matching flags (offline, cache, same plugins)
3. **vep-rs**: Runs the locally-built `target/release/vep` binary with equivalent flags
4. **Comparison**: the tuple comparator extracts semantic tuples,
   `(Location, Allele, Feature, Feature_type, Consequence)`, from both outputs and computes
   set-based metrics. It is `tools/vep-outputs-compare`, which the run builds through cargo before
   any engine runs
5. **Reporting**: Results written to `<work-dir>/reports/`

## Output

After a concordance run, results are in `<work-dir>/reports/` (default
`tmp/concordance/reports/`):

- `summary.json`: machine-readable metrics (precision, recall, F1, tuple counts)
- `summary.md`: human-readable report
- `discordant.tsv`: every tuple that the output of Ensembl VEP or of vep-rs holds and the other
  lacks, one row each
- `discordant_open.tsv`: the rows of `discordant.tsv` that no excluding rule removes, in the same
  order and layout; its row count is the adjusted one-sided total
- `discordant.tsv.partial`: written where the tuple comparison stops while it compares the output
  files. The rows written before the stop stand under this name in place of `discordant.tsv`, and
  the error line names it. Where the comparison stops on a key file that does not ascend, the
  directory holding the two key files is kept and named in that line as well.
- `provenance.json`: exact versions, flags, plugin argument strings, and cache checksums used

## Launchers

Each launcher runs one or more of the engines; its header comment or usage text documents its
options. Three terms recur below:

- The **ground truth** is the stored Ensembl VEP output a measurement scores against.
- A **measurement cell**, or cell, is one row of the dataset table of `run_clone_measurement.sh`,
  its cell table: a dataset on one assembly, under the id that table gives it.
- A **golden corpus** is a directory under `tests/golden/` that holds a `variants.vcf` and the
  Ensembl VEP outputs committed beside it.

| Script | Purpose |
| --- | --- |
| [`run_concordance.sh`](run_concordance.sh) | Development-time single-VCF orchestrator: runs Ensembl VEP (Docker) + vep-rs on one input, with plugin testing and perf telemetry |
| [`run_clone_measurement.sh`](run_clone_measurement.sh) | Measurement entrypoint: annotates every benchmark dataset for one engine (`--engine {vep-rs,fastvep,perl}`), emitting `wall_times.csv` and per-dataset concordance reports |
| [`feature_oracle.sh`](feature_oracle.sh) | The comparison oracle: the harness that runs Ensembl VEP and vep-rs on the same inputs and compares every column of every row in every output format |
| [`generate_reference_output.sh`](generate_reference_output.sh) | Writes the ground truth, a flag family's reference outputs and a golden corpus's expected outputs: [Generating the Ensembl VEP ground truth](#generating-the-ensembl-vep-ground-truth) |
| [`reproduce_plugin_concordance.py`](reproduce_plugin_concordance.py) | The driver of `plugin_gate_runs.toml`: runs and scores a run, a corpus or a derived row; [Reproducing the plugin concordance](../../docs/plugins/reproducing-concordance.md) is its runbook |

Notes:

- `run_concordance.sh` does not wrap `run_clone_measurement.sh`.
- `run_clone_measurement.sh` reads a populated data tree. It runs a discarded cold warmup, whose
  output is flushed and deleted before the timed run, plus one timed run.
- The wall times and F1 values under `manuscript/data/` are outputs of `run_clone_measurement.sh`.
- `run_clone_measurement.sh --engine fastvep` takes extra fastVEP arguments: see
  [fastVEP with its annotation databases](#fastvep-with-its-annotation-databases).
- `run_clone_measurement.sh` refuses a fastVEP cell whose transcript cache is not a file with
  bytes, before fastVEP starts. It prints one `ERROR` line and writes a row of run kind
  `fastvep_cache_missing` and exit code 1.
- The reason for that refusal: at a `--transcript-cache` path that names no file, fastVEP parses
  the `--gff3` file, saves a cache of its own there and exits 0. The cell would then be timed and
  scored on the GFF3's gene models. Beside a cache file that loads, fastVEP does not parse the
  GFF3.
- `feature_oracle.sh` documents the columns of its case table in the header of the script.
- An `unordered` case of `feature_oracle.sh` compares the rows as a multiset.
- A discovery pass, `feature_oracle.sh --discover`, reports which classes apply to each case and
  gives no verdict. It asks the comparator for five built-in classes, those that change what is
  compared, only where the case's masks cell, its manifest or `--discover-classes` names them.

## Helper scripts and data files

| Script or file | Purpose |
| --- | --- |
| [`reference_release.py`](reference_release.py) | Derives a comparator's `--reference-release` from a reference set's provenance, an image reference or a checkout's `Constants.pm`; fails loudly when none names a release |
| [`harness_genomes.sh`](harness_genomes.sh) | The harness's genomes as data: a file to source whose one function prints one field of a genome's row of `harness_genomes.tsv` |
| [`harness_genomes.tsv`](harness_genomes.tsv) | The genome table: species, assembly, cache version, FASTA and JSON cache of each genome; [Genome checks](../../docs/genome-checks.md) states its columns |
| [`plugin_class_table.tsv`](plugin_class_table.tsv) | The class table `vep-plugin-pairs score` reads unless `--class-table` names another: one row per documented class of plugin fields |
| [`plugin_gate_runs.toml`](plugin_gate_runs.toml) | The runs a release scores its supported plugins on, as data |
| [`finalize_sv_gt_set.py`](finalize_sv_gt_set.py) | Finalizes a per-VCF SV ground-truth set directory after a file is regenerated, from the per-file sidecars `generate_reference_output.sh` writes |
| [`count_warnings.py`](count_warnings.py) | Aggregates per-dataset ERROR/WARN/INFO counts from both engines' stderr logs into `reports/warning_counts.json` and a Markdown section (`--out-md`) |
| [`analyze_all_discordants.py`](analyze_all_discordants.py) | Classifies the `discordant.tsv` of several datasets and builds a cross-dataset pattern map; see [Dataset severity](#dataset-severity) |

Notes:

- `harness_genomes.tsv`: `run_clone_measurement.sh` reads each genome's FASTA, vep-rs JSON cache
  and cache version from it, and `generate_reference_output.sh` its FASTA and cache version.
  `VEP_HARNESS_GENOMES` names another table.
- `plugin_class_table.tsv`: the tests of `tools/vep-plugin-pairs` hold every row to its class rules
  and its reader.
- `plugin_gate_runs.toml` holds five whole runs on the genome-wide ClinVar datasets, for the
  plugins verified on real data, and one run per set of every plugin corpus.

## Rust tools

The harness's Rust tools live under `tools/`, each with a Cargo root and a README of its own. The
structural-variant comparator, `tools/vep-sv-compare`, is a Rust tool with a Cargo root of its own
and is documented in `tests/sv_validation/README.md`.

| Tool | Purpose |
| --- | --- |
| [`tools/vep-prepare-benchmark-vcfs`](../../tools/vep-prepare-benchmark-vcfs/README.md) | Prepares the input VCFs of a `run_concordance.sh` run and writes `inputs/manifest.json` with each file's counts and digest |
| [`tools/vep-outputs-compare`](../../tools/vep-outputs-compare/README.md) | SNP/indel comparator: scores the tuples of two outputs in three modes across the host's cores and computes precision, recall, F1 |
| [`tools/vep-fields-compare`](../../tools/vep-fields-compare/README.md) | Per-column and per-`Extra`-key agreement over the shared consequence keys of two default-format outputs; writes `fields.json` |
| [`tools/vep-formats-compare`](../../tools/vep-formats-compare/README.md) | Per-column comparator for every output format: one Ensembl VEP output against a candidate's in the default, tab, VCF, JSON or Parquet format |
| [`tools/vep-stats-compare`](../../tools/vep-stats-compare/README.md) | Section-by-section comparator of two statistics reports, the `<output>_summary.txt` that `--stats_text` writes |
| [`tools/vep-plugin-pairs`](../../tools/vep-plugin-pairs/README.md) | `score` is the plugin tuple scorer; `compare` is the per-field plugin comparison `run_concordance.sh` runs under `--plugins` |
| [`tools/vep-fastvep-normalize`](../../tools/vep-fastvep-normalize/README.md) | Rewrites fastVEP's raw tab output so both engines' rows key alike before comparison |
| [`tools/vep-fastvep-plugin-tuples`](../../tools/vep-fastvep-plugin-tuples/README.md) | Writes the supplementary columns of fastVEP's tab output as plugin tuples, the form scored against Ensembl VEP's plugin and `--custom` fields |
| [`tools/vep-file-census`](../../tools/vep-file-census/README.md) | The passes the launchers make over whole files: record and row counts, the contig-prefix pass and the digests |
| [`tools/vep-cache-parity-audit`](../../tools/vep-cache-parity-audit/README.md) | Audits the Storable-to-JSON cache conversion for field coverage over a transcript sample |
| [`tools/vep-intermediates-compare`](../../tools/vep-intermediates-compare/README.md) | Joins a `trace_perl_intermediates.pl` TSV with vep-rs output on (location, allele, transcript) and reports which fields diverge |

Notes:

- Builds: `run_concordance.sh` builds the tools it runs through cargo.
  `run_clone_measurement.sh`, `generate_reference_output.sh` and `feature_oracle.sh` build
  nothing. Each runs the tree's release builds and stops before its first engine run where one it
  needs is missing. Build one with
  `cargo build --release --locked --manifest-path tools/<name>/Cargo.toml`.
- `feature_oracle.sh` runs another comparator build where `VEP_FORMATS_COMPARATOR` or
  `VEP_STATS_COMPARATOR` names one, as a path or a command on `PATH`.
- `vep-outputs-compare` sets intended divergences aside by pair rules and by one-sided classes. A
  pair is the reference's tuple and vep-rs's on one Location, Allele, Feature and Feature_type,
  with different consequence sets. The adjusted F1 is taken over the tuples these rules leave.
- `vep-outputs-compare`: its `EXCLUSION_REGISTRY` is the adjusted-F1 pair mask under both
  reference releases, and `--reference-release {115.2,116.2,116.3}` (default 116.3) selects the
  one-sided classes.
- The one-sided classes by release: under 115.2, the paper's scope class; under 116.2, the
  fourteen classes of
  [Divergence classes against Ensembl VEP 116.2](../../docs/concordance-provenance/116.2-divergence-classes.md).
  Those fourteen are the record Ensembl VEP 116 skips, the three shapes of its chromosome-aware
  overlap and ten further record shapes.
- `vep-stats-compare` holds the rules by which two statistics reports agree; the golden harness
  applies the same rules, those of the two documented differences excepted, to a manifest run's
  `stats_file`.
- The golden harness is the test harness under `crates/vep-cli/tests/` (`common/mod.rs`), which
  runs vep-rs on every golden corpus. A manifest run is a `runs` entry of a corpus manifest, and
  its `stats_file` names the Ensembl VEP statistics report its own report is compared with.
- The two documented differences are the `Novel / existing variants` row of a run under a
  frequency check, and a key of `[Consequences (all)]` that names no consequence type in a run
  under a `--custom` source keyed `Consequence`.
- The class `plugin_value_on_reference_skipped_record` of `vep-plugin-pairs score` is decided by
  the rule of the SNP/indel comparator, `tools/vep-outputs-compare`.
- `vep-formats-compare`: see
  [Format comparator classes and options](#format-comparator-classes-and-options).

## Tracing scripts

These scripts trace a variant inside Ensembl VEP, or extract its Perl modules for reading:

| Script | Purpose |
| --- | --- |
| [`trace_perl_intermediates.pl`](trace_perl_intermediates.pl) | Runs inside the Ensembl VEP container and dumps per-transcript intermediate values (CDS and translation coordinates, codons, peptides, consequence set) for a VCF of discordant variants |
| [`trace_perl_variant.sh`](trace_perl_variant.sh) | Runs Ensembl VEP on a single variant with injected `warn()` tracing in VariationEffect.pm, TranscriptVariationAllele.pm, and BaseTranscriptVariation.pm; produces a per-transcript predicate trace |
| [`extract_perl_reference.sh`](extract_perl_reference.sh) | Extracts five Ensembl VEP modules from the Docker image into a local directory for debugging and tracing |

## Tests

The test files, each with what it covers:

| Test file | Covers |
| --- | --- |
| [`test_run_concordance.sh`](test_run_concordance.sh) | `run_concordance.sh` on the script's own text, each block extracted and run with fabricated inputs |
| [`test_tree_tuple_comparator.sh`](test_tree_tuple_comparator.sh) | That `run_concordance.sh` and `../validation/compare_cache_outputs.sh` score tuples with their own tree's `tools/vep-outputs-compare` and with nothing else |
| [`test_plugin_comparator_switch.sh`](test_plugin_comparator_switch.sh) | The plugin comparator switch, `VEP_PLUGIN_COMPARATOR`, in `run_concordance.sh` |
| [`test_run_clone_measurement.sh`](test_run_clone_measurement.sh) | Adversarial tests for `run_clone_measurement.sh`: stub engines inject faults to prove each failure-propagation gate fires, fork parity included |
| [`test_feature_oracle.sh`](test_feature_oracle.sh) | `feature_oracle.sh`: a stub `docker` and a stub `vep` answer with committed golden outputs, so the real format comparator decides each format's verdict |
| [`test_species_harness.py`](test_species_harness.py) | The species as an input of the harness: `feature_oracle.sh` and `generate_reference_output.sh` plan their runs under a case's or a corpus manifest's species |
| [`test_generate_reference_output.sh`](test_generate_reference_output.sh) | `generate_reference_output.sh`: a stub `docker` exercises the dry run and every fail-closed path |
| [`test_harness_genomes.sh`](test_harness_genomes.sh) | `harness_genomes.sh` over the committed `harness_genomes.tsv` and over tables the test writes |
| [`test_reference_release.py`](test_reference_release.py) | Unit tests for the release derivation |
| [`test_plugin_gate_runs.py`](test_plugin_gate_runs.py) | `plugin_gate_runs.toml` against the derived rows, the corpora and the data layout |
| [`test_reproduce_plugin_concordance.py`](test_reproduce_plugin_concordance.py) | The driver's dry runs, refusals and printed rows, and the workflow step that counts the driver's tests that score |

## Format comparator classes and options

`feature_oracle.sh` starts `tools/vep-formats-compare`. The comparator's intended-divergence
`--masks` come from a corpus manifest plus these built-in classes:

- `regulatory_feature_rows` sets the reference's RegulatoryFeature and MotifFeature rows aside.
- `order_only` lets the set-valued columns `DOMAINS`, `FREQS`, `ZYG` and `NearestExonJB` agree as
  multisets. The `5UTR_annotation` groups agree by their pairs, and the `CLIN_SIG` lists of a
  row's known variants as a multiset of lists.
- `individual_allele_order` compares an individual's alleles as a set.
- `conservation_short_name_spelling` reads the reference's `phlyoP<N>way` key as `phyloP<N>way`.
- `pc_description_text` reads the reference's `PC` header line with the candidate's description
  of the share the field reports.
- `motif_score_reverse_strand_mnv` accepts a `MOTIF_SCORE_CHANGE` the candidate writes on a
  reverse-strand motif row whose allele is two or more bases.
- The registry pair classes `start_cooccurrence_swap` and `splice_family_swap` set aside the
  pairs the SNP/indel comparator's excluding rules admit.
- Each corrected behaviour of `docs/intended-divergences.md` has one field or warnings class,
  which accepts that behaviour's one shape of difference.

Every such agreement or rewrite is counted in the report under `masks.applied`.

Options:

- `--field-pairs` accepts named value pairs.
- `--nearest-sites` settles `NEAREST` by transcription start site through the candidate's JSON
  cache.
- `--unordered` compares the shared entries without their order, for a flag set whose rows
  Ensembl VEP emits in hash order (`"unordered": true` in the corpus manifest).
- `--warnings` compares two engines' `_warnings.txt` and skipped-variants files.
- `--input` keys the VCF lines and JSON objects by input record through a line's first five
  columns, since Ensembl VEP writes a structural variant's empty or `0` QUAL, FILTER or INFO
  back as `.`.
- The JSON report carries a `verdict`, and the exit code is 1 on red.

A default or tab comparison reads the `--input` records where a class reads more than a row
carries:

- under the three structural-variant classes: `reference_skipped_record`, which names a record
  from them and refuses a run without them, `breakend_mate_local_read` and
  `bnd_own_chromosome_rows_lost`;
- under a class that reads a record's alleles, which finds the one line that carries a row's
  identifier;
- and under `splice_term_past_the_record_span` and `stop_codon_overlap_insertion_range` with
  their plugin value classes, `stop_codon_completed_by_polyadenylation`,
  `stop_codon_overlap_without_stop_codon`, `stop_codon_behind_last_residue_without_stop_codon`,
  `start_codon_overlap_without_start_codon`, `refseq_edited_model_equal_span_insertion_term` and
  `hgvsp_frameshift_count_at_the_first_residue`, which take the reference bases the allele of a
  row under an identifier stands in for, since such a row's first column spells no alleles.

## Comparing regulatory feature rows

Both field comparators accept `--keep-only regulatory_feature_rows` to compare only
`RegulatoryFeature` and `MotifFeature` consequence rows from **both** inputs. They are the fields
comparator, `tools/vep-fields-compare`, and the formats comparator, `tools/vep-formats-compare`:

```bash
tools/vep-fields-compare/target/release/vep-fields-compare \
  --perl perl.txt --rust rust.txt --out regulatory-fields.json \
  --keep-only regulatory_feature_rows

tools/vep-formats-compare/target/release/vep-formats-compare \
  --format json --expected perl.jsonl --actual rust.jsonl --input variants.vcf \
  --report regulatory-json.json --keep-only regulatory_feature_rows
```

What the selector compares:

- The formats comparator supports this selector for `default`, `tab`, `vcf`, `json` and `parquet`
  (a tab-format expected file against the Parquet actual).
- VCF and JSON retain record-level entries only for records with retained regulatory or motif
  rows.
- On a JSON record that loses non-regulatory rows, `most_severe_consequence` is recomputed from
  the remaining rows on each side.
- Other record fields and every retained consequence field still compare normally, including
  `HIGH_INF_POS` and `MOTIF_SCORE_CHANGE` if present.
- Floors apply to the filtered entries; set an appropriate populated-count floor when an empty
  regulatory comparison should fail.

What each comparator reports:

- Both reports record the selector as `keep_only`.
- The fields comparator still reports one-sided keys without comparing their fields and exits
  zero after writing its report.
- The formats comparator exits by its green/red verdict.

Where the selector applies:

- It is available only in the formats comparator's comparison mode, not `--self-parity` or
  `--warnings`.
- It cannot be combined with `--masks regulatory_feature_rows`. That mask instead excludes the
  **reference's** regulatory rows for caches without regulatory data.
- The mask's warnings comparison accepts either the cache-unavailable notice or the notice of
  releases 0.1.0 to 0.5.0.

## Generating the Ensembl VEP ground truth

`run_clone_measurement.sh` only reads the ground-truth trees under `<data>/ground_truth/perl/`.
`generate_reference_output.sh` writes them, via Docker: one `output.txt` per SNP/indel dataset
and one `<vcf-basename>.txt` per SV input.

```bash
# Preflight everything and print the docker command for every output,
# running nothing.
scripts/concordance/generate_reference_output.sh --data-dir <data> --dry-run

# Generate both assemblies' SNP/indel and SV references
# (hours: ClinVar and gnomAD are large).
scripts/concordance/generate_reference_output.sh --data-dir <data>

# One assembly's SV set only, into an explicit location.
scripts/concordance/generate_reference_output.sh --data-dir <data> \
  --assembly GRCh37 --datasets sv \
  --sv-gt-dir <data>/ground_truth/perl/sv_per_vcf
```

The script uses the same Docker image (`release_116.3`), cache version (116) and `vep` flags as
the harness's Ensembl VEP engine, so the reference and the timed runs cannot diverge.
`--perl-image` and `--cache-version` move both together.

What it needs, all local (it fetches nothing and uses no cloud credentials):

- Docker and the `ensemblorg/ensembl-vep:release_116.3` image (`--perl-image` to override).
- The **full-genome** Ensembl VEP cache for each assembly, of the release the image pins:
  - The cache version is 116, the `cache_version` of the genome's row of `harness_genomes.tsv`;
    `--cache-version` names one for every genome.
  - The caches are extracted under one directory, so it holds `homo_sapiens/116_GRCh37/` and
    `homo_sapiens/116_GRCh38/` (`--perl-cache-dir`, default `<data>/caches/perl/vep-cache`).
  - Another species' cache extracts beside them as `<species>/<version>_<assembly>/`, the layout
    Ensembl VEP resolves from `--species`, `--cache_version` and `--assembly`.
  - Ensembl FTP serves the two human caches, about 24 GB each:
    `https://ftp.ensembl.org/pub/release-116/variation/indexed_vep_cache/homo_sapiens_vep_116_GRCh38.tar.gz`
    and
    `https://ftp.ensembl.org/pub/grch37/release-116/variation/indexed_vep_cache/homo_sapiens_vep_116_GRCh37.tar.gz`.
  - A chromosome-subset cache is refused before anything runs: it does not fail a VEP run, it
    under-annotates and exits 0.
  - A slice under homo_sapiens holds all 25 primary contigs, and a slice of another species at
    least one chromosome directory.
- An indexed reference FASTA per genome: the `fasta` path of the genome's row of
  `harness_genomes.tsv`, under `<data>`:
  - For `homo_sapiens:GRCh37` and `homo_sapiens:GRCh38` that is
    `<data>/reference/<asm>/genome.fa`.
  - `--fasta-for <species>:<assembly>=<path>`, repeatable, or `--fasta` with a single
    `--assembly` replaces it.
  - VEP receives `--fasta` on every call.
- The canonical inputs: `vcf/<asm>/all_variants_canonical/<base>.canonical.vcf.gz` for the six
  SNP/indel datasets and `<sv-gt-dir>/canonical_inputs/<asm>/*.vcf[.gz]` for the SV set.

Fork and buffer are part of the ground truth's identity:

- SNP/indel runs `--fork 16 --buffer_size 5000` and the SV set runs
  `--fork 4 --buffer_size 5000`, the settings of the released references.
- VEP's transcript selection above `--max_sv_size` is batch-dependent, so a different SV fork
  count changes the row count.
- `--fork` and `--sv-fork` override them, but a reference generated at other settings is a
  different reference.

Every run is guarded:

- Before anything runs, the pulled image's digest must match `--perl-image-digest` (default the
  `release_116.3` tag's manifest-list digest, or `VEP_PERL_IMAGE_DIGEST`), so a moved tag cannot
  produce a reference under this name. `--perl-image` and `--perl-image-digest` move together.
- Every run is gated on annotation volume: rows >= input records, per dataset and per SV set, the
  same floor the harness's `assert_perl_annotated` applies.
- A run refuses to overwrite an existing reference without `--force`.
- A run writes a `<name>.provenance.json` beside each output, recording the image digest, flags,
  input and output digests and counts.
- `test_generate_reference_output.sh` exercises the dry run and every fail-closed path with a
  stub `docker`.

## Flag families and output formats

`generate_reference_output.sh` also writes a flag family's reference, in any output format. A
flag family is the set of extra `vep` flags a reference is generated with, such as
`--everything`. Ensembl VEP writes one output format per run (`Runner.pm:871` builds the run's
single `OutputFactory`), so a reference in several formats is one container run per format:

```bash
# The --everything family in all four formats,
# into its own root beside the harness's.
scripts/concordance/generate_reference_output.sh --data-dir <data> \
  --format all --flags "--everything" \
  --snp-indel-gt-dir <data>/ground_truth/perl/everything/snp_indel \
  --sv-gt-dir <data>/ground_truth/perl/everything/sv_per_vcf \
  --sv-inputs-dir <data>/ground_truth/perl/sv_per_vcf/canonical_inputs
```

`--flags "<words>"` appends the words, split on whitespace, after the harness's flags and before
the format flag:

- A flag the script sets itself (`--fork`, `--fasta`, `--no_stats`, `--tab` and others) is
  refused rather than passed twice, in the single-dash and abbreviated spellings Ensembl VEP's
  option parser accepts as well.
- The one exception is `--format <input format>`, which names the input the words read (an
  Ensembl-format, region or HGVS file) and stands in place of the script's own `--format vcf`.

`--format default|tab|vcf|json|all` names the output format. Ensembl VEP's own `--format vcf` on
the command line is its input format.

- The default format keeps the names `output.txt` and `<vcf-basename>.txt`.
- The others take their extension on the same stem (`output.tsv`, `output.vcf`, `output.jsonl`;
  `<vcf-basename>.tsv`, `.vcf`, `.jsonl`), so a `*.txt` glob still pairs only the default output.
- `--no_headers` goes with the default format alone: the tab column line and the VCF
  `##INFO=<ID=CSQ...>` line name the columns of those formats.
- Sidecars take the output's name less a default-format `.txt` (`output.provenance.json`,
  `output.vcf.provenance.json`).

`--stats` keeps Ensembl VEP's statistics report as `<stem>.summary.log` instead of passing
`--no_stats`. The run passes `--stats_text`; without it Ensembl VEP writes the HTML report alone.

The volume gate is per format:

- The default and tab formats count consequence rows against input records.
- The VCF and JSON formats write one line per kept record, so their floor is that every written
  record carries a CSQ field or a consequences array.
- The VCF gate reads the field by name, so under `--keep_csq` a record whose input already
  carried the field counts as annotated.

`--volume-floor any` keeps only the one-annotated-unit floor. Two kinds of flag family take it:

- one that drops records or rows (`--chr`, `--coding_only`, `--no_intergenic`,
  `--filter_common`, `--allow_non_variant`, `--individual`, `--individual_zyg`, `--dont_skip`);
- one that writes one row per record (`--pick`, `--most_severe`, `--summary`) on an input with
  records Ensembl VEP skips before annotation.

## Golden corpus expected outputs

`generate_reference_output.sh --corpus <dir>` writes a golden corpus's expected outputs and its
`provenance.json` from `<dir>/variants.vcf`:

```bash
scripts/concordance/generate_reference_output.sh \
  --corpus tests/golden/116/GRCh38-release116 \
  --perl-cache-dir <perl-cache>
```

How the run is made:

- The outputs are `expected/{default.txt,tab.txt,vcf.vcf,json.jsonl}.gz`, the layout
  `crates/vep-cli/tests/golden.rs` and `format_parity.rs` read.
- The run takes the manifest's `species` (homo_sapiens when absent), `assembly`, `release` (the
  cache version), `flags` and `fasta`.
- It runs with `--fork 1` and keeps every format's headers.

What it records:

- `provenance.json` carries the image digest, the vep command and the sha256 of every expected
  file's uncompressed bytes.
- A regeneration needs `--force`. A key the script does not own survives it: the vep-rs binary
  the divergences were classified against, the pruned-cache summary.
- `input` and `fasta` are filled only when absent, so a record's own description of them stands.
- The warnings and statistics reports land beside the expected files as `<format>.warnings.log`
  and `<format>.summary.log`.
- A corpus run keeps the statistics report (it passes `--stats_text`) and records each report's
  sha256 beside the outputs'. `--no-stats` is the opt-out that passes `--no_stats`.

A flag word may hold a placeholder, and what it stands for depends on where the word is written.
In a manifest flag word (`generate_reference_output.sh --corpus`, the golden tests):

- `{corpus}` is the corpus directory. Ensembl VEP reads a read-only mount of it at
  `/work/corpus`, vep-rs the directory itself. So `--custom file={corpus}/custom/sites.vcf.gz,...`
  names a file beside the manifest (`scripts/golden/make_custom_fixtures.py` writes those).
- `{plugins}` is the plugin directory each engine reads: for Ensembl VEP the `--dir-plugins`
  directory, mounted read-only at `/work/plugins`, and for vep-rs the corpus's `plugin_data`.
- `{generated}` is the directory the manifest's `generated` block writes, which the golden tests
  fill before the run.

In a case-table flags cell (`feature_oracle.sh`):

- `{corpus}` is the input's directory, the same two ways.
- `{sources}` is `--sources-dir`, mounted read-only at `/work/sources` for Ensembl VEP.
- A `--dir` flag names its directory through one of the two, and one holding a `vep.ini` is
  refused.
- `{plugins}` and `{generated}` are, beside a `manifest.json`, the corpus's `plugin_data` and
  `generated` directories, read as `{corpus}/plugin_data` and `{corpus}/generated`. A flags cell
  written as the manifest writes one of its runs is therefore that run.
- With no manifest beside the input, a flags cell that holds `{plugins}` or `{generated}` is
  refused.

## fastVEP with its annotation databases

`run_clone_measurement.sh --engine fastvep` measures fastVEP, a comparator, and
`--fastvep-extra-args "<flags>"` appends its words to every `fastvep annotate` run of the
measurement. A measurement with annotation databases is one invocation per assembly:

```bash
# GRCh37 cells against the GRCh37 database directory.
scripts/concordance/run_clone_measurement.sh --engine fastvep \
  --fastvep-binary <fastvep> --data-dir <data> \
  --output-dir <out>/grch37 --cells <GRCh37 cells> \
  --fastvep-extra-args \
  "--exclude-readthrough --exclude-artifact --sa-dir <sa>/grch37"

# GRCh38 cells against the GRCh38 database directory.
scripts/concordance/run_clone_measurement.sh --engine fastvep \
  --fastvep-binary <fastvep> --data-dir <data> \
  --output-dir <out>/grch38 --cells <GRCh38 cells> \
  --fastvep-extra-args \
  "--exclude-readthrough --exclude-artifact --sa-dir <sa>/grch38"

# pLI: cells of one assembly against the directory that holds
# the pLI table alone.
scripts/concordance/run_clone_measurement.sh --engine fastvep \
  --fastvep-binary <fastvep> --data-dir <data> \
  --output-dir <out>/pli --cells <cells> \
  --fastvep-extra-args \
  "--exclude-readthrough --exclude-artifact --sa-dir <sa>/pli"
```

Why one invocation per assembly:

- fastVEP reads its annotation databases from the directory `--sa-dir` names and loads every
  database in it, and a directory holds the databases of one assembly.
- Each invocation therefore names that assembly's cells and directory.
- Words that carry `--sa-dir` over cells of two assemblies stop the run with one
  `ERROR: [run_clone_measurement]` line before any cell runs.
- A table measured apart from the others, as the pLI gene table is, sits in a directory of its
  own and takes one further invocation.

What each invocation takes and writes:

- `--cells` takes a comma-separated list of cell ids; the script's cell table names each cell's
  id and assembly, and `--help` shows the form.
- Each invocation writes its own `<output-dir>/provenance.json`: `fastvep_extra_args` is the
  words joined by single spaces, and `fastvep_executed_argv` lists every argument vector fastVEP
  ran with.
- A directory is one word of `[A-Za-z0-9_=.,:/-]`, given after `--sa-dir` or as
  `--sa-dir=<directory>`, so its path holds no space.
- With words, an `--output-dir` whose path holds `=` is refused before anything is written: the
  wrapper runs from that directory under `env`, which reads a path holding `=` as an assignment.
- Without words `env` starts the binary itself, so a `--fastvep-binary` path that holds `=` is
  refused the same way.

## Dataset severity

`analyze_all_discordants.py` reads an optional `<out>/dashboard.json` of the form
`{"suites": [{"id": "<dataset-id>", "name": "<display name>", "severity": "<severity>"}]}`.
The severity decides how many representative discordant rows the pattern map keeps
per category and dataset:

| Severity   | Discordant samples retained |
| ---------- | --------------------------- |
| `blocking` | 10                          |
| `major`    | 5                           |
| `minor`    | 5                           |

A dataset with no severity set, or no `dashboard.json` at all, is treated as `minor`.
