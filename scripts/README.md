# Scripts

Utility scripts for testing, benchmarking, validation and data preparation, indexed by directory, with the runbook for the published concordance.

## Environment

These scripts read their data locations from environment variables. Each has a repo-relative
default under `./.vep/`, so nothing depends on a specific machine layout.

- Override any of them to point at your own directories, or pass the equivalent `--flag` where a
  script exposes one.
- The optional S3 copy is off unless `VEP_BENCHMARK_S3` or `VEP_BENCHMARK_BUCKET` is set.

| Variable                  | Default                 | Used for                                                     |
| ------------------------- | ----------------------- | ------------------------------------------------------------ |
| `VEP_VCF_DIR`             | `./.vep/vcf`            | Downloaded input VCFs, laid out `<asm>/{sv,all_variants}/` by `data/download_real_world_vcfs.sh`; the canonical input location |
| `VEP_BENCHMARK_DIR`       | `./.vep/benchmark`      | `--benchmark-dir` of `concordance/run_concordance.sh` (a flat directory of VCFs); point it at `./.vep/vcf/<asm>/all_variants` |
| `VEP_PERL_CACHE_DIR`      | `./.vep/cache`          | Ensembl VEP cache (mounted into the Docker container)        |
| `VEP_PERL_REF_DIR`        | `./.vep/perl_reference` | Ensembl VEP modules extracted from Docker for tracing        |
| `VEP_WORK_DIR`            | `./.vep/work`           | Scratch files of `concordance/trace_perl_variant.sh`, under `perl_debug/`: the patched modules and a run's temporary files |
| `VEP_BENCHMARK_S3`        | (unset)                 | Optional S3 URI holding a copy of the VCFs `data/download_real_world_vcfs.sh` fetches |
| `VEP_BENCHMARK_BUCKET`    | (unset)                 | Bucket name for `data/setup_plugin_data.sh --source s3`; `data/download_real_world_vcfs.sh` accepts it too |

## Directory Layout

Each directory has a section below, except `docker/`, `bioconda/` and `ci/`.

| Directory | Purpose | Prerequisites |
| --- | --- | --- |
| [`concordance/`](concordance/) | Compare vep-rs output against Ensembl VEP | Docker, Ensembl VEP cache |
| [`validation/`](validation/) | Standalone test data generation and cache builder validation | Python 3.10+ |
| [`data/`](data/) | Download input VCFs and stage plugin annotation data | Internet access, tabix |
| [`genomes/`](genomes/) | Check one genome's ready-made Ensembl VEP cache against Ensembl VEP and write its row of `tests/genomes/` | Docker, the Ensembl VEP image, the release build of `../tools/vep-storable-to-json` |
| [`golden/`](golden/) | Build the per-release, per-assembly golden corpora under `tests/golden/` | Python 3.10+; Ensembl VEP outputs and a JSON cache |
| [`fixtures/`](fixtures/) | Write the plugin data files a golden corpus is verified on ([`fixtures/README.md`](fixtures/README.md)) | Python 3.10+; `bgzip` and `tabix` for the score files, `bigtools` for the cut |
| [`release/`](release/) | Render the GitHub release body, hold its Linux binaries to their glibc floor and processor, and train a Linux build's profile | Python 3.10+; for `train_profile.sh` the release's Rust toolchain with `llvm-tools` and the build tools of the release recipe |
| [`docker/`](docker/) | Choose, stage, tag and smoke-test what `.github/workflows/docker.yml` packages as the container image | `gh`, cargo, curl, Docker |
| [`bioconda/`](bioconda/) | Hold the Bioconda recipe to the release source tarball, the three binaries and the generic CPU floors | Python 3.10+ |
| [`parity/`](parity/) | Hold `tests/parity/matrix.tsv` to the tree and derive what a release scores each supported plugin on | Python 3.10+ |
| [`docs/`](docs/) | Build the documentation site, check its links, metadata and prose, and screenshot it for review | Python 3.10+, mdBook; Playwright for `site_screenshots.py` only |
| [`divergences/`](divergences/) | Hold `docs/intended-divergences.md` to a table of trigger frequencies, every entry once in the table's order, and re-run every entry's reproduction on both engines | Python 3.11+ (`tomllib`); the re-evaluation needs [more](#divergences) |
| [`ci/`](ci/) | Hold pull requests and issues to the admission policy, and assemble the changelog entry files at a release | Python 3.11+, `git` |

What the rows of `docker/` and `ci/` leave out:

- [`docker/`](docker/) stages one of two things for the image: a release's archives to publish, or
  a pull request's own build to test. That build follows the release workflow's recipe, without a
  training profile. The directory also decides the workflow's one check from its jobs' results.
- [`ci/admission.py`](ci/admission.py) holds a pull request to the admission policy of
  `CONTRIBUTING.md`, and an issue to the intended-divergences choice of its form
  (`.github/workflows/admission.yml`). `admission.py --local` applies the policy's static rules to a
  local branch before pushing.
- [`ci/changelog_entries.py`](ci/changelog_entries.py) reads the changelog entry files under
  `changelog.d/` and assembles them into the Unreleased section of `CHANGELOG.md` at a release.

## Reproducing the published concordance

The published F1 values come from
[`concordance/run_clone_measurement.sh`](concordance/run_clone_measurement.sh), which runs one
engine over every benchmark dataset against a populated data tree. They do not come from
`run_concordance.sh`. Two terms recur below:

- A tuple is the five-column key of an output row: Location, Allele, Feature, Feature_type and
  Consequence. F1 is computed over the tuples two outputs hold.
- A cell is one dataset measured for one engine.

Every published value also re-derives without a run:

- Each raw F1 is `2I/(A+B)` over the tuple counts in `manuscript/data/f1_observations.csv`: each
  engine's tuples and their intersection.
- The six SNP/indel adjusted values subtract that dataset's `masked_pairs`
  (`manuscript/data/discordance_taxonomy.csv`) from both denominators.
- The two structural-variant rows carry their own `adj_*` counts
  ([manuscript/data/README.md](../manuscript/data/README.md)).

To re-measure rather than re-derive, follow these four steps.

1. **Populate the data tree.** The harness expects this layout under `--data-dir`:

   | Path under `--data-dir` | Holds |
   | --- | --- |
   | `vcf/<asm>/all_variants/<base>.vcf.gz` | SNP/indel downloads (read by `--engine perl`) |
   | `vcf/<asm>/all_variants_canonical/<base>.canonical.vcf.gz` | SNP/indel inputs (read by `--engine vep-rs` and `fastvep`) |
   | `ground_truth/perl/snp_indel/<dataset>/output.txt` | SNP/indel reference output |
   | `ground_truth/perl/sv_per_vcf/canonical_inputs/<asm>/` | SV inputs |
   | `ground_truth/perl/sv_per_vcf/<asm>/` | SV reference output, one file per input VCF |
   | `caches/vep-rs/<asm>/` | vep-rs JSON cache |
   | `caches/fastvep/<asm>.bin` | fastVEP cache |
   | `caches/perl/vep-cache/` | Perl Storable cache |
   | `reference/<asm>/genome.fa[.fai]` | reference FASTA |
   | `reference/<asm>/annotation.gff3` | GFF3 annotation |

   There are no path flags. Each path is overridable by the `VEP_*` environment variable named
   beside its default in the script.

   The names in the layout:

   - `<asm>` is `grch37` or `grch38`.
   - `<base>` is the `vcf_base` column of the dataset table in the script.
   - The FASTA and the vep-rs JSON cache of a genome are the `fasta` and `json_cache` paths of its
     row of `concordance/harness_genomes.tsv`: the paths above for the two human rows.
     `VEP_FASTA_GRCH37`/`VEP_FASTA_GRCH38` and `VEP_RS_CACHE_GRCH37`/`VEP_RS_CACHE_GRCH38` replace
     them.
   - `annotation.gff3` is the literal default name, changed only through
     `VEP_GFF3_GRCH37`/`VEP_GFF3_GRCH38`.

   Where the inputs come from:

   - The raw inputs come from `data/download_real_world_vcfs.sh`, and the 13 synthetic SV files
     from `tests/sv_validation/<asm>/`.
   - `all_variants/` is the download script's tree. `--engine perl` reads
     `all_variants/<base>.vcf.gz` and derives a canonical copy per run with `bcftools`.
   - `all_variants_canonical/` holds the staged `<base>.canonical.vcf.gz` files that
     `--engine vep-rs`, `--engine fastvep` and `generate_reference_output.sh` (step 2) read. The
     harness does not derive them, so stage them before either runs.

   **Canonical inputs.** "Canonical" means Ensembl-style contig names (`21`, not `chr21`) on the
   canonical contigs only (`1`-`22`, `X`, `Y`, `MT`, `M`). Raw GRCh38 chr21 inputs score F1 = 0
   against a reference that names contigs the Ensembl way, so canonicalise every input
   symmetrically.

   A staged file is derived from its download the way the harness's own `canonicalize` function
   derives the Ensembl VEP copy:

   1. Strip a `chr` prefix from the records and the `##contig` lines.
   2. Run `bcftools view -G -t 1,2,...,22,X,Y,MT,M -O z`.
   3. Run `tabix -p vcf`.

   [`tools/vep-prepare-benchmark-vcfs`](../tools/vep-prepare-benchmark-vcfs/README.md) applies the
   same contig rule to a directory of inputs under `--canonical-contigs`; it does not drop
   genotypes.

   `-G` drops per-sample genotypes, which change no consequence: VEP annotates per position and
   allele, and the tab output carries no genotype column.

   - It is a no-op on the four ClinVar and gnomAD downloads, which are sites-only at source.
   - It is what the two 1000 Genomes timed cells need, because their downloads
     (`1kg_integrated_chr21.vcf.gz`, `1kg_highcov_chr21.vcf.gz`) carry genotypes.

   The dataset table names four canonical 1000 Genomes files, two of them under names the download
   script does not write. The two derived from `1kg_integrated_chr21.vcf.gz` are GRCh37, and the
   two derived from `1kg_highcov_chr21.vcf.gz` are GRCh38.

   | `<base>` | Derived from | Genotypes | Measures |
   | --- | --- | --- | --- |
   | `1kg_integrated_chr21_sitesonly` | `1kg_integrated_chr21.vcf.gz` | dropped | the published F1 and wall-time cell |
   | `1kg_integrated_chr21` | `1kg_integrated_chr21.vcf.gz` | kept | the sample-scaling wall time (`1kg_integrated_chr21_multisample` in `wall_times.csv`) |
   | `1kg_highcov_chr21` | `1kg_highcov_chr21.vcf.gz` | dropped | the published F1 and wall-time cell |
   | `1kg_highcov_chr21_multisample` | `1kg_highcov_chr21.vcf.gz` | kept | the sample-scaling wall time |

   What follows for the genotype-keeping copies:

   - They take the same contig filter without `-G`.
   - Because `--engine perl` reads `all_variants/<base>.vcf.gz`, that tree needs a
     `1kg_integrated_chr21_sitesonly.vcf.gz` (a `bcftools view -G` copy of the download) beside the
     downloads.
   - The Ensembl VEP branch drops genotypes on every input it canonicalises, so it never times a
     genotype-carrying form.
   - The sample-scaling rows run only when named in `--datasets` and are wall-time cells only. No
     reference output exists for them, their consequence output is that of the sites-only form, and
     the released rows for them are `vep-rs` and `fastvep`.

2. **Generate the reference output.**
   [`concordance/generate_reference_output.sh`](concordance/generate_reference_output.sh) runs
   Ensembl VEP over the canonical inputs and writes two things into the `ground_truth/` layout
   above:

   - the SNP/indel reference output per dataset;
   - the structural-variant reference output per input VCF.

   How it runs:

   - The image is `ensemblorg/ensembl-vep:release_116.3` with cache version 116 by default;
     `--perl-image` and `--cache-version` override.
   - It passes `--fasta` at every call site.
   - Each of the 16 structural-variant VCFs per assembly is annotated in its own invocation, so no
     file's transcript-cache population can affect another's.

   The published values were scored against reference output at cache version 115. The exception
   is ClinVar GRCh37, whose reference is the cache 113 set that a cache 115 regeneration reproduces
   key for key (`docs/concordance-provenance/2026-09-18-grch37-cache-113-vs-115.json`).

3. **Convert the cache both engines read.** vep-rs annotates from a JSON conversion of the Storable
   cache Ensembl VEP reads, which holds the transcript set fixed across the two engines. The
   converter is `tools/vep-storable-to-json` ([usage below](#vep-storable-to-json-usage)).

   **The audit.** [`tools/vep-cache-parity-audit`](../tools/vep-cache-parity-audit/README.md)
   audits the conversion. It reads a seeded sample of transcripts from both caches and classifies
   every Storable field against the converter's rules: identical, renamed, converted, dropped
   because undefined, dropped by a named rule, or an unexplained gap. Every field the audit
   classifies is carried or dropped under a named rule, so a conversion made with
   `tools/vep-storable-to-json` audits with no gap.

   **The published manifest.** `docs/concordance-provenance/2026-09-16-cache-parity-audit.json` is
   the manifest for the GRCh37 pair the published figures were measured on:

   - The pair is the cache-version-113 Storable that VEP release 115 ships for that assembly, and
     the JSON conversion of it those figures ran on.
   - The manifest names neither release nor assembly. Its `json_transcripts_indexed` of 195,232 is
     the GRCh37 cache's transcript count.
   - It records two Storable fields absent from that JSON side under no rule: `_gene_version` and
     `_uniprot_isoform`. That conversion carries neither, and vep-rs reads neither for consequence
     calling.
   - It records the SIFT and PolyPhen prediction matrices as dropped by a named rule.
   - The concordance tuple carries no prediction field, so none of this enters a published F1.
   - The conversion it records, the published GRCh37 conversion, carries no `seq_edits`.

   **Sequence edits.** The translation's sequence edits are the `Bio::EnsEMBL::SeqEdit` list VEP
   applies to the reference allele's peptide at annotation time.

   - They are carried as `variation_effect_feature_cache.seq_edits`, one object per edit (`code`,
     `name`, `start`, `end`, `alt_seq`, `length_diff`). The key is always an array, `[]` when the
     translation has none.
   - vep-rs applies them as VEP does.
   - The cached peptide cannot stand in for them. The release 115 Storable caches store `M` as the
     first residue over any start codon of the codon table, whether or not an `initial_met` edit
     exists.
   - A cache converted without the key loads. On such a cache vep-rs applies no edit, and a variant
     at codon 1 of a transcript with an alternative initiation codon is called from the cached
     peptide.

4. **Run the measurement.** Build the comparators the run needs, then run the harness:

   ```bash
   cargo build --release --locked \
     --manifest-path tools/vep-outputs-compare/Cargo.toml
   cargo build --release --locked \
     --manifest-path tools/vep-sv-compare/Cargo.toml
   cargo build --release --locked \
     --manifest-path tools/vep-fields-compare/Cargo.toml

   scripts/concordance/run_clone_measurement.sh \
     --engine vep-rs --vep-binary target/release/vep \
     --data-dir /path/to/data --output-dir /path/to/data/work
   ```

   The three comparators are Rust tools. A run stops before its first engine run when the binary
   of a comparator it needs is absent:

   - [`tools/vep-outputs-compare`](../tools/vep-outputs-compare/README.md) is the tuple comparator.
     It runs across the host's cores and scores each SNP/indel cell. Every measurement needs it.
   - [`tools/vep-sv-compare`](../tools/vep-sv-compare/README.md) is the structural-variant
     comparator. It runs across the host's cores and scores each structural-variant set, and a
     measurement that scores one needs it. Its `--reference-release {115.2,116.2,116.3}` (default
     116.3) selects the masks of the Ensembl VEP release scored against. Under 116.2 the input
     records are held to the reference's own skip routes (`--reference-max-sv-size` when it ran
     with another cap).
   - [`tools/vep-fields-compare`](../tools/vep-fields-compare/README.md) is the per-column field
     comparator. Every vep-rs SNP/indel cell also runs it, and it writes `report/fields.json`
     beside the F1 report. `--skip-fields` drops it; F1 is computed either way. A vep-rs run
     without `--skip-fields` needs it.

   What a run leaves:

   - Each cell's `report/` directory carries the raw and adjusted tuple counts.
   - `wall_times.csv` carries the timing.

   The published cells ran with `--fork 16` on 32-vCPU hosts; the host specification is recorded in
   `docs/concordance-provenance/2026-09-20-n20-parallel-clones.json`. `--fork` is overridable and
   F1 does not depend on it, which `crates/vep-cli/src/runner.rs` gates with a
   fork-1-versus-fork-4 equality test.

F1 is deterministic per binary and architecture-independent. A re-run on the same binary, cache,
reference FASTA, canonical inputs and reference output reproduces the committed tuple counts
exactly. Any difference points at one of those inputs rather than at the machine.

The plugin figures of a release are reproduced one row at a time with
[`concordance/reproduce_plugin_concordance.py`](concordance/reproduce_plugin_concordance.py).
[Reproducing the plugin concordance](../docs/plugins/reproducing-concordance.md) describes it: the
data per plugin, both engines' commands and the scorer.

## Script Index

Each section below lists one directory. A row links to the file itself, and a script's leading
comment or docstring gives its options. A row named `../tools/<name>/` is a Rust tool with its own
Cargo root, and links to the tool's README. The notes under a table hold what a row needs beyond
its one line.

## Repository gates (this directory)

| Script | Description |
| --- | --- |
| [`check_module_docs.sh`](check_module_docs.sh) | Every `crates/**/*.rs` file's module documentation survives the two-line licence header (CI job `Module Docs`) |
| [`check_api_docs.sh`](check_api_docs.sh) | The API documentation of the workspace (`workspace`) or of every Cargo root under `tools/` (`tools`) builds with rustdoc's warnings denied (CI job `Module Docs`) |
| [`test_check_api_docs.sh`](test_check_api_docs.sh) | Tests for `check_api_docs.sh`: scratch crates prove a failing crate is named with its count of diagnostics and the fixed crate passes |
| [`check_public_interface.py`](check_public_interface.py) | The documented public interface of every library crate equals the record under `tests/public-interface/`; `--update` writes the record again (CI job `Module Docs`) |
| [`test_check_public_interface.py`](test_check_public_interface.py) | Tests for `check_public_interface.py`: a made-up workspace proves each kind of change is refused by name and a doc comment or a private item alone passes |
| [`check_advisory_reachability.sh`](check_advisory_reachability.sh) | `cargo audit` advisories are a failure only when reachable from the production binary; `advisory-reachability-allow.txt` holds dated exceptions |
| [`test_check_advisory_reachability.sh`](test_check_advisory_reachability.sh) | Tests for `check_advisory_reachability.sh` with a stub `cargo`: made-up audit documents prove a yanked crate is listed and decides nothing, and which advisories fail |

## concordance/

| Script | Description |
| --- | --- |
| [`run_clone_measurement.sh`](concordance/run_clone_measurement.sh) | Measurement entrypoint: runs every benchmark dataset for one engine against a populated data tree and emits `wall_times.csv` and per-dataset concordance reports |
| [`test_run_clone_measurement.sh`](concordance/test_run_clone_measurement.sh) | Adversarial tests for `run_clone_measurement.sh`: stub engines inject faults to prove each failure-propagation gate fires, fork parity included |
| [`run_concordance.sh`](concordance/run_concordance.sh) | Development-time harness: runs both Ensembl VEP (via Docker) and vep-rs on the same input, then compares outputs semantically |
| [`../tools/vep-fields-compare/`](../tools/vep-fields-compare/README.md) | Per-column and per-`Extra`-key agreement of two default-format outputs over their shared consequence keys (`fields.json`), run by `run_clone_measurement.sh` from the tree's release build |
| [`../tools/vep-outputs-compare/`](../tools/vep-outputs-compare/README.md) | SNP/indel comparator: tuple matching on (Location, Allele, Feature, Feature_type, Consequence) with precision, recall and F1 |
| [`../tools/vep-formats-compare/`](../tools/vep-formats-compare/README.md) | Per-column comparator for every output format (default, tab, VCF, JSON, Parquet): an Ensembl VEP output against a candidate's |
| [`../tools/vep-stats-compare/`](../tools/vep-stats-compare/README.md) | Section-by-section comparator of two `--stats_text` reports |
| [`../tools/vep-sv-compare/`](../tools/vep-sv-compare/README.md) | Structural-variant comparator with per-type F1 scoring, run by `run_clone_measurement.sh` from the tree's release build |
| [`reference_release.py`](concordance/reference_release.py) | Derives `--reference-release` from a reference set's provenance (image tag, else cache version), an image reference or a checkout's `Constants.pm`; fails loudly when none names a release |
| [`test_reference_release.py`](concordance/test_reference_release.py) | Unit tests for the release derivation |
| [`../tools/vep-fastvep-normalize/`](../tools/vep-fastvep-normalize/README.md) | Rewrites fastVEP's raw tab output so both engines' rows key alike before comparison, run by `run_clone_measurement.sh` from the tree's release build |
| [`../tools/vep-fastvep-plugin-tuples/`](../tools/vep-fastvep-plugin-tuples/README.md) | Writes fastVEP's supplementary columns as plugin tuples through its map `data/fastvep_field_map.tsv`, for scoring against Ensembl VEP's plugin and `--custom` fields |
| [`../tools/vep-file-census/`](../tools/vep-file-census/README.md) | The launchers' passes over whole files: record and row counts, digests of files and of every file of a cache tree, the contig-prefix pass and the baseline metrics |
| [`count_warnings.py`](concordance/count_warnings.py) | Aggregates per-dataset ERROR/WARN/INFO counts from both engines' stderr logs into `reports/warning_counts.json` and a Markdown section (`--out-md`) |
| [`../tools/vep-cache-parity-audit/`](../tools/vep-cache-parity-audit/README.md) | Audits the Storable-to-JSON cache conversion for field coverage over a transcript sample |
| [`../tools/vep-plugin-pairs/`](../tools/vep-plugin-pairs/README.md) | The plugin comparison: `score` is the plugin tuple scorer and `compare` the plugin-specific output comparison with allele-aware matching |
| [`plugin_class_table.tsv`](concordance/plugin_class_table.tsv) | The plugin tuple scorer's class table: one row per documented class of plugin fields, with its plugins and field names |
| [`plugin_gate_runs.toml`](concordance/plugin_gate_runs.toml) | The runs a release scores its supported plugins on, as data, with every place outside the tree a named input |
| [`reproduce_plugin_concordance.py`](concordance/reproduce_plugin_concordance.py) | Runs one run of `plugin_gate_runs.toml` on both engines, scores it and prints each row's counts and F1 ([Reproducing the plugin concordance](../docs/plugins/reproducing-concordance.md)) |
| [`test_plugin_gate_runs.py`](concordance/test_plugin_gate_runs.py) | Holds `plugin_gate_runs.toml` to the tree: its derived rows, plugin arguments, paths and indexes, and every corpus set's folder and provenance |
| [`test_reproduce_plugin_concordance.py`](concordance/test_reproduce_plugin_concordance.py) | Tests for the driver: the dry run of every run, the container and generator commands, each refusal and the rows printed for one committed corpus |
| [`trace_perl_intermediates.pl`](concordance/trace_perl_intermediates.pl) | Trace Ensembl VEP intermediate values (codons, peptides, CDS bounds) for concordance debugging |
| [`../tools/vep-intermediates-compare/`](../tools/vep-intermediates-compare/README.md) | Joins a `trace_perl_intermediates.pl` trace with vep-rs output and reports which intermediate values diverge (consequence, CDS start, codons, peptides), for targeted discordant variants |
| [`analyze_all_discordants.py`](concordance/analyze_all_discordants.py) | Classifies the `discordant.tsv` of several datasets into a cross-dataset pattern map; reads `<out>/suites/<id>/report(s)/discordant.tsv`, which `run_concordance.sh --work-dir <out>/suites/<id>` writes |
| [`trace_perl_variant.sh`](concordance/trace_perl_variant.sh) | Run Ensembl VEP on a single variant with injected `warn()` tracing in 3 Perl modules, for a predicate trace; requires `extract_perl_reference.sh` setup |
| [`extract_perl_reference.sh`](concordance/extract_perl_reference.sh) | Extracts five Ensembl VEP modules from the Docker image into `$VEP_PERL_REF_DIR` for debugging and tracing |
| [`generate_reference_output.sh`](concordance/generate_reference_output.sh) | Writes the Ensembl VEP ground truth `run_clone_measurement.sh` scores against (one `output.txt` per SNP/indel dataset, one `<vcf>.txt` per SV input) via Docker, with the harness's own invocation |
| [`test_generate_reference_output.sh`](concordance/test_generate_reference_output.sh) | Tests for `generate_reference_output.sh`: a stub `docker` exercises the dry run and every fail-closed path |
| [`../tools/vep-prepare-benchmark-vcfs/`](../tools/vep-prepare-benchmark-vcfs/README.md) | The input preparation of `run_concordance.sh`, built by the run through cargo: decompress, normalize, and optionally truncate VCF files for benchmarking |

What the rows leave out:

- `run_clone_measurement.sh` takes `--engine vep-rs|fastvep|perl`. Each cell is one discarded
  warmup, whose output is flushed and deleted before the timed run, plus one timed run.
- The wall times and F1 values under `manuscript/data/` are outputs of `run_clone_measurement.sh`.
- `run_clone_measurement.sh --fastvep-extra-args "<flags>"` (fastVEP only) appends words to every
  fastVEP `annotate` run. Words that carry `--sa-dir`, fastVEP's annotation database directory,
  take cells of one assembly, one invocation per assembly
  ([concordance/README.md](concordance/README.md#fastvep-with-its-annotation-databases)).
- `run_concordance.sh` is independent of `run_clone_measurement.sh`. It compares under the release
  the Ensembl VEP image names (`--reference-release` overrides).
- `run_concordance.sh` runs Ensembl VEP itself by default (`--perl-vep-mode docker`). With
  `--perl-vep-mode fixtures` it reads saved Ensembl VEP outputs from `--fixtures-dir` instead.
  Those outputs are not committed: produce them with a `--perl-vep-mode docker` run, then point
  `--fixtures-dir` at the saved outputs.
- In `../tools/vep-outputs-compare/`, `EXCLUSION_REGISTRY` carries the adjusted-F1 pair mask and
  `--reference-release {115.2,116.2,116.3}` (default 116.3) selects the one-sided classes and the
  row-aware pair rules of the Ensembl VEP release scored against
  ([docs/concordance-provenance/116.2-divergence-classes.md](../docs/concordance-provenance/116.2-divergence-classes.md)).

## validation/

| Script | Description |
| --- | --- |
| [`generate_sv_test_vcfs.py`](validation/generate_sv_test_vcfs.py) | Generate 13 synthetic VCF files with 41 variant categories (15,400 variants per assembly, seeded) for GRCh37/GRCh38 |
| [`../tools/vep-discordant-classes/`](../tools/vep-discordant-classes/README.md) | Classify discordant tuples by root cause (coordinate_only, consequence_swap, transcript_selection, true_missing/true_extra), run by `concordance/analyze_all_discordants.py` from the tree's release build |
| [`validate_test_vcfs.py`](validation/validate_test_vcfs.py) | Validate all test VCFs: REF allele correctness, bcftools compliance, assembly consistency |
| [`../tools/vep-gtf-tags-compare/`](../tools/vep-gtf-tags-compare/README.md) | Compare the transcript attributes a GTF yields (`gencode_basic`, `gencode_primary`, `cds_start_NF`, `cds_end_NF`) with those a JSON cache carries, per code; exit 1 on any disagreement |
| [`../tools/vep-cache-diff/`](../tools/vep-cache-diff/README.md) | Structurally compare two JSON cache directories (transcripts, variations, info.json) with field-by-field diff and match-rate reporting, run by `compare_cache_outputs.sh` and `validate_builder_cache.sh` |
| [`capture_baseline.sh`](validation/capture_baseline.sh) | Capture baseline annotation metrics from a JSON cache: runs vep-rs, computes per-consequence-type counts, frequency field stats, and cache checksums |
| [`test_capture_baseline.sh`](validation/test_capture_baseline.sh) | Tests that `capture_baseline.sh` computes its metrics and cache checksums through the release build of `tools/vep-file-census` and stops before vep-rs runs where the build is missing |
| [`compare_cache_outputs.sh`](validation/compare_cache_outputs.sh) | Full side-by-side comparison of baseline vs builder caches: runs vep-rs with each, diffs caches structurally, compares annotations, checks hard validation gates (F1, delta thresholds) |
| [`../tools/vep-cache-output-gates/`](../tools/vep-cache-output-gates/README.md) | Score the five validation gates of `compare_cache_outputs.sh` and write `verdict.json`; the tool's exit code is the verdict |
| [`test_cache_output_gates.sh`](validation/test_cache_output_gates.sh) | Tests that `compare_cache_outputs.sh` scores its gates through the release build of `tools/vep-cache-output-gates` and takes its verdict from the tool's exit code |
| [`validate_builder_cache.sh`](validation/validate_builder_cache.sh) | Cache builder validation: builds `vep-cache-builder`, generates a cache for a test region and compares it with fixtures from an earlier run or an Ensembl VEP-derived baseline |

## golden/

A golden corpus is a small VCF of exemplar records beside a `manifest.json`: one or more records
for every consequence set an Ensembl VEP reference output holds.

| Script | Purpose |
| --- | --- |
| [`../tools/vep-golden-corpus/`](../tools/vep-golden-corpus/README.md) | The builder of the golden corpora, with seven subcommands: `select`, `classify`, `check`, `covers`, `flag-set`, `identifiers` and `generated` |
| [`prune_json_cache.py`](golden/prune_json_cache.py) | Cut a JSON transcript cache down to the transcripts a corpus can reach, with optional regulatory and variation slices; writes `CHECKSUMS.sha256` last |
| [`extract_reference.py`](golden/extract_reference.py) | Extract one contig of a reference FASTA into a FASTA of its own, with a samtools-style `.fai` beside it |
| [`make_custom_fixtures.py`](golden/make_custom_fixtures.py) | Write a corpus's `--custom` annotation sources under `custom/` from its own `variants.vcf`, deterministically |
| [`test_fixture_scripts.py`](golden/test_fixture_scripts.py) | Tests for `prune_json_cache.py`, `extract_reference.py` and `make_custom_fixtures.py` on synthetic inputs |

What the rows leave out:

- In `../tools/vep-golden-corpus/`, `classify` records which consequence keys differ between VEP
  and vep-rs, by `EXCLUSION_REGISTRY` class. A record no VEP row names is one VEP dropped before
  annotation, with its reason in the record's `reference_warning`.
- Its `flag-set` subcommand takes `--unordered` when Ensembl VEP emits a record's rows in hash
  order.
- `prune_json_cache.py` prints a summary of the slice. Its `transcripts_per_chromosome` counts the
  transcript records written, one for each shard a transcript occupies, and its
  `distinct_transcripts_per_chromosome` counts each transcript once; `test_prune_json_cache.py`
  holds both counts.

## fixtures/

[`fixtures/README.md`](fixtures/README.md) gives the conventions and the two kinds of fixture.

| Script | Purpose |
| --- | --- |
| [`cut_plugin_regions.py`](fixtures/cut_plugin_regions.py) | Cut a reference FASTA, an ancestral-allele FASTA or a GERP bigWig to the regions a plugin corpus reads, keeping every contig at its full length |
| [`loftee_conservation_database.py`](fixtures/loftee_conservation_database.py) | Write a corpus's synthetic conservation database for LoFTEE, the SQLite file the plugin opens under `conservation_file` |
| [`maxentscan_fixture_matrices.py`](fixtures/maxentscan_fixture_matrices.py) | Write a MaxEntScan matrix directory, in the layout the MaxEntScan plugin reads, from a seed and with fabricated scores |
| [`plugin_score_fixtures.py`](fixtures/plugin_score_fixtures.py) | Write a corpus's synthetic data file for a plugin whose data file the project does not redistribute (PrimateAI, ClinPred, BayesDel, SpliceVault, CADD, SpliceAI) |
| [`make_plugin_fixture.py`](fixtures/make_plugin_fixture.py) | Write a corpus's synthetic data file, at the corpus's own sites, for a plugin whose data file the project does not redistribute (dbNSFP, dbscSNV) |
| [`test_cut_plugin_regions.py`](fixtures/test_cut_plugin_regions.py) | Tests for the cut on a hand-built contig, cache and bigWig |
| [`test_loftee_conservation_database.py`](fixtures/test_loftee_conservation_database.py) | Tests on hand-built caches: the values, rows and tables, the provenance record, the refusals, and each committed corpus file against the rows of its recorded seed |
| [`test_maxentscan_fixture_matrices.py`](fixtures/test_maxentscan_fixture_matrices.py) | Tests for the generator: line counts, value range, spellings, determinism, digests, the scoring arithmetic and the boundary guard |
| [`test_plugin_score_fixtures.py`](fixtures/test_plugin_score_fixtures.py) | Tests on hand-built inputs: the rows per shape, determinism, the forms of a SpliceAI record, the written file and its record, the refusals (CI job `Comparator Tests`) |
| [`test_make_plugin_fixture.py`](fixtures/test_make_plugin_fixture.py) | Tests on hand-built inputs: the preparation per layout and assembly, the dbNSFP and dbscSNV rows, determinism, the provenance record, the refusals (CI job `Comparator Tests`) |

What the rows leave out, all of `make_plugin_fixture.py`:

- It names its synthetic files for dbNSFP 4.9a and dbscSNV 1.1.
- Every line the generator writes of the dbscSNV file ends in CRLF, which dbscSNV.pm:191 strips.
- The row it plants in the dbNSFP file sits in the region the plugin reads to find the `;`-joined
  columns (dbNSFP.pm:162).

## data/

| Script | Description |
| --- | --- |
| [`../tools/vep-storable-to-json`](../tools/vep-storable-to-json/README.md) | Convert an Ensembl VEP Storable cache to JSON for vep-rs; reads the Storable shards itself and needs no Perl ([usage](#vep-storable-to-json-usage)) |
| [`setup_plugin_data.sh`](data/setup_plugin_data.sh) | Stage the open plugin data files per assembly (`--assembly` REQUIRED): print each database's steps (`--source upstream`) or sync your own bucket's copy (`--source s3`) |
| [`plugin_data_layout.sh`](data/plugin_data_layout.sh) | The one table of staged plugin data file names, sourced by `setup_plugin_data.sh` and `concordance/run_concordance.sh` |
| [`test_plugin_data_layout.sh`](data/test_plugin_data_layout.sh) | Proves every plugin data path `run_concordance.sh` passes is a file `setup_plugin_data.sh` stages, on both assemblies, and holds the plugin argument strings |
| [`write_loftee_stand_ins.py`](data/write_loftee_stand_ins.py) | Writes stand-in files into the `maxEntScan/` directory of a LoFTEE checkout made without it, from the module's own call sites |
| [`test_write_loftee_stand_ins.py`](data/test_write_loftee_stand_ins.py) | Tests for the writer on a made-up module tree: the files and subroutines written, the second run, each refusal and the dry run |
| [`download_real_world_vcfs.sh`](data/download_real_world_vcfs.sh) | Idempotent seeder for the 14 real-world source VCFs (SV + all-variants, both assemblies, chr21 except the genome-wide ClinVar files) |
| [`../tools/vep-storable-digest`](../tools/vep-storable-digest/README.md) | Dump one line per transcript of a VEP Storable cache as `stable_id contig start end md5_full md5_content`; needs no Perl |
| [`../tools/vep-storable-digest-join`](../tools/vep-storable-digest-join/README.md) | Join two such dumps into id lists and a summary JSON; `--parity-csv` writes the `storable_113_*` columns of `manuscript/data/transcript_set_parity.csv` |
| [`../tools/vep-storable-dump`](../tools/vep-storable-dump/README.md) | For a file of transcript ids, write one canonical dump per transcript from a VEP Storable cache; needs no Perl |
| [`../tools/vep-storable-transcript-classes`](../tools/vep-storable-transcript-classes/README.md) | Read two such dumps for the same ids and classify each transcript's difference, writing a classes table and a per-class summary JSON |
| [`dump_genetic_codes.pl`](data/dump_genetic_codes.pl) | Print every genetic code `Bio::Tools::CodonTable` holds; runs inside the Ensembl VEP container image (`ensemblorg/ensembl-vep`), and `crates/vep-core/tests/data/genetic_codes.tsv` is its output |

## vep-storable-to-json usage

The tool converts Ensembl VEP Storable cache files to the JSON format expected by `json_cache.rs`:

```bash
cargo build --release --locked \
  --manifest-path tools/vep-storable-to-json/Cargo.toml

# Convert specific chromosomes (one comma-separated list)
tools/vep-storable-to-json/target/release/vep-storable-to-json \
  /path/to/cache /output/dir 21,22

# Convert all chromosomes
tools/vep-storable-to-json/target/release/vep-storable-to-json \
  /path/to/cache /output/dir
```

- This is a **testing tool** for concordance validation: it produces a cache derived from the exact
  same transcript data Ensembl VEP uses, eliminating transcript set differences.
- The tool takes positional arguments only: `cache_dir output_dir [chr1,chr2,...]`, with the
  optional chromosome list as ONE comma-separated argument.
- It is a Rust tool with its own Cargo root at `tools/vep-storable-to-json`. It reads the Storable
  shards itself and needs no Perl. [Its README](../tools/vep-storable-to-json/README.md) states its
  contract.
- To inspect a Storable object's raw structure, use Perl's `Data::Dumper` inside the
  `ensemblorg/ensembl-vep` container; the converter has no dump mode.

**Output.** A run writes four things:

- `{output}/transcripts/{chr}/{start}-{end}.json` for every chromosome directory of the cache: the
  assembled chromosomes and the patch, alternate-locus, scaffold and `LRG_` directories alike. The
  optional list restricts it.
- `{output}/info.json`: the `info.txt` metadata as the output headers read it, plus `contig_order`.
  `contig_order` holds the converted contigs as autosomes by number, then X, Y, MT, then every
  other contig by name. The `sift` and `polyphen` markers are written only when a matrix of that
  tool was written.
- `{output}/chr_synonyms.txt`, the cache's own copy.
- `{output}/sequence_regions.tsv`: a header line, then `name`, `length` and `circular` for each
  chromosome whose transcripts carry a slice, in `contig_order`. `circular` is `1`, `0`, or `-`
  where the slice states none.

**Refusals.** A run ends with `ERROR: [storable_to_json] ...` and exit status 1 on:

- a cache whose `info.txt` names the `sereal` serialiser, or whose chromosome directories hold
  `.sereal` shards;
- a cache with no `<start>-<end>.gz` shard at all;
- a listed chromosome that is not a directory of the cache;
- an unreadable chromosome directory;
- a run in which any shard failed to read or write. Each such shard is named on a `WARN:` line.
  The run stops before `chr_synonyms.txt` and `info.json` are written, so a partial output lacks
  both.

**What a transcript carries.** Each transcript carries every field the cache dumper keeps,
carried, flattened or dropped under a rule `tools/vep-cache-parity-audit` names. Dropped are the
Perl object references, the per-exon and per-intron strand, which is the transcript's, a sequence
edit's description and the dump-time flags. Among what it carries:

- the identifiers (`uniprot_isoform` included);
- the protein features, with the analysis label Ensembl VEP's `DOMAINS` column prints, as
  `analysis`;
- the SIFT and PolyPhen matrices: `predictions_data`, the Storable's gzip blob base64-encoded,
  beside `translation_md5`;
- in `variation_effect_feature_cache`, the `seq_edits`: the translation's `Bio::EnsEMBL::SeqEdit`
  list (`code`, `name`, `start`, `end`, `alt_seq`, `length_diff`, protein coordinates; `[]` when
  there are none), which vep-rs applies to the reference peptide.

A cache without a `seq_edits` key (the published conversions among them) loads. vep-rs applies no
edit and reads the reference peptide as cached, so convert again to get VEP's calls at alternative
initiation codons.

## genomes/

| Script | Description |
| --- | --- |
| [`check_genome.sh`](genomes/check_genome.sh) | Check one genome's ready-made Ensembl VEP cache and write its row of `tests/genomes/`, which [Genome checks](../docs/genome-checks.md) describes |
| [`test_check_genome.sh`](genomes/test_check_genome.sh) | Tests for the job with a stub `docker`, stub engines and stub tools: each mode's command lines, each exit code, each exclusion and each refusal |

How `check_genome.sh` works:

- Its first stages extract the archive, convert it with the release build of
  `../tools/vep-storable-to-json` in the Ensembl VEP image, and generate the seeded input records
  with `vep-seeded-variants`.
- Its later stages run Ensembl VEP and vep-rs offline under default flags (both are also given
  `--use_given_ref` on a cache whose converted `info.json` names an alignment file under `bam`),
  compare the outputs with `vep-outputs-compare` and take the digest with `vep-genome-table`.
- `check_genome.sh --help` gives the options, the files left and the exit codes.

## release/

| Script | Description |
| --- | --- |
| [`render_release_notes.py`](release/render_release_notes.py) | Renders the release page from the repository's own files, every header `##` |
| [`test_render_release_notes.py`](release/test_render_release_notes.py) | Tests on the 0.3.2 inputs and on records the tests build: the whole page against its expected text, each section's rule and the failure modes |
| [`check_glibc_floor.py`](release/check_glibc_floor.py) | Reads the glibc version each Linux binary requires; `--floor X.Y` fails the run on a binary above the floor, and `--json FILE` writes the measured floors |
| [`test_check_glibc_floor.py`](release/test_check_glibc_floor.py) | Tests on ELF files the tests assemble: the highest version per binary, the floor's failure line, archives, the JSON floors and the refused inputs |
| [`build_start.sh`](release/build_start.sh) | Holds a Linux release build to the processor of the machine it stands on, through `meets <archive>` and `refuses <command>` |
| [`test_build_start.sh`](release/test_build_start.sh) | Tests on fabricated `/proc/cpuinfo` files and a stand-in binary: each build's answer on each processor and each refusal |
| [`train_profile.sh`](release/train_profile.sh) | Trains the profile a release compiles one Linux archive's `vep` with, and proves it |
| [`test_train_profile.sh`](release/test_train_profile.sh) | Tests in a fabricated tree with stub tools: both builds' commands and flags, each run, the merge, the proof build and each refusal |

What the rows leave out:

- `render_release_notes.py`:
  - `.github/workflows/release.yml` runs it on every tag and on a `workflow_dispatch` dry run, and
    publishes the page as a draft.
  - The page is never more than 800 lines or 120,000 characters, and the `Highlights` list of
    `.github/release-notes/vX.Y.Z.md` holds two to eight bullets.
  - Its two tables come from the two provenance records under `docs/concordance-provenance/`: the
    whole-genome table (the six datasets and `All six`) and the structural-variant F1 table.
  - When the population record carries a `compressed_output_wall_time` block, one dataset's wall
    times with compressed output stand between the two tables: a sentence, a table with a row for
    each tool the block times, and a sentence for each tool with no row.
  - The plugin table has one row per plugin and kind of data, with raw and adjusted F1 per
    assembly.
  - The version's `CHANGELOG.md` section, on a page that carries it, has one line per bullet.
  - The measured build of each architecture is read from the release record's `measured_builds`
    block when the record carries one.
- `check_glibc_floor.py`: `.github/workflows/release.yml` runs it on every Linux binary of every
  archive, and `docker/stage_tree.sh` runs it on a pull request's build of one.
- `train_profile.sh` builds the instrumented `vep` by the archive's release recipe:
  `cargo-zigbuild`, the archive's `-C target-cpu` and the glibc floor. It merges the raw profiles
  with the toolchain's `llvm-profdata`. The release workflow pins the profiles a release was built
  with by checksum and never trains.

## parity/

| Script | Description |
| --- | --- |
| [`check_parity_matrix.py`](parity/check_parity_matrix.py) | Holds `tests/parity/matrix.tsv` to the tree, and the plugin support table of `docs/plugins.md` to the matrix's plugin rows (CI job `Comparator Tests`) |
| [`test_check_parity_matrix.py`](parity/test_check_parity_matrix.py) | Tests on a fixture tree: one per rule, every clap field shape the reader follows, the test-attribute rule, the header and vocabulary checks, the exit codes |
| [`plugin_gate_rows.py`](parity/plugin_gate_rows.py) | Derives from the support table of `docs/plugins.md` what a release scores each supported plugin on, and the plugins not ported in seven groups by reason |
| [`test_plugin_gate_rows.py`](parity/test_plugin_gate_rows.py) | Tests at the tree's own table: the three outputs held to each other field for field, a byte-identical rerun, and each refusal on a planted tree |

## docs/

The `Pages` workflow (`.github/workflows/pages.yml`) builds and checks the documentation site with
these scripts: the release at its root and the preview of main under `main/`.

| Script | Description |
| --- | --- |
| [`build_release_site.sh`](docs/build_release_site.sh) | Builds one channel of the site, a release or the development preview of HEAD, and checks it; the `Pages` workflow publishes both |
| [`mdbook_repo_links.py`](docs/mdbook_repo_links.py) | mdBook preprocessor (`book.toml`): makes repository files site pages, pastes README sections, fills the version tokens and sends other repository links to their GitHub view |
| [`render_home_page.py`](docs/render_home_page.py) | Writes the home page, `docs/index.md`, whole from `home_page.template.md` and the release's records; run at each release, after `render_release_figure.py` |
| [`render_plugin_wall_time.py`](docs/render_plugin_wall_time.py) | Writes the plugin wall-time section under `docs/benchmarks/` from the release's plugin wall-time record |
| [`check_site_links.py`](docs/check_site_links.py) | Fails on a link or redirect of the built site that names a missing page, heading id or repository path (CI job `Pages`; tests in `test_site_tools.py`) |
| [`site_postbuild.py`](docs/site_postbuild.py) | Finishes one built channel after `mdbook build`: canonical links, `versions.json`, `sitemap.xml` for a release, and the preview's `noindex` tags |
| [`site_build.py`](docs/site_build.py) | Runs `mdbook build` and exits 1 on a warning its `ADMITTED` list does not name (CI job `Pages`, on a pull request's pages; tests in `test_site_tools.py`) |
| [`site_metrics.py`](docs/site_metrics.py) | Prose metrics of the pages `docs/SUMMARY.md` lists and of every `README.md` of the repository, as a Markdown table or `--json`; `--gate` exits 1 on a page or README file over a limit |
| [`site_screenshots.py`](docs/site_screenshots.py) | Screenshots a built site at 14 widths from 320 to 2560 px and probes each view; needs Playwright with Chromium; run by hand, never in CI |
| [`render_release_figure.py`](docs/render_release_figure.py) | Renders the release's comparison figure, `docs/assets/comparison.png`, and its values file from the release's records; run at each release |
| [`test_site_tools.py`](docs/test_site_tools.py) | Tests on fixtures the tests write: the preprocessor, the metrics, the post-build step, the home page renderer, the site builds and the theme script (CI job `Comparator Tests`) |
| [`test_render_release_figure.py`](docs/test_render_release_figure.py) | Tests of the figure's values layer on records the tests write, every refusal by its message, and the committed figure held to the README and the results pages; no test draws |
| [`test_render_plugin_wall_time.py`](docs/test_render_plugin_wall_time.py) | Tests of the plugin wall-time section on trees the tests write and on this tree's committed plugin results page and record (CI job `Comparator Tests`) |

What the rows leave out:

- `render_home_page.py` also writes the release figure, with its alternative text and caption,
  where the tree holds `docs/assets/comparison.values.json`.
- `site_metrics.py` also holds the top-level `README.md` to 2,000 words over the whole file. A
  line of a code block over 80 characters fails a page of the site and no README file, in whose
  row it is counted. The script's `WORD_CAPS` gives four long reference README files and one
  page a word ceiling of their own.
- `render_release_figure.py` also reads a comparator's dataset record that states another release,
  carried forward. Such a record holds the comparator at the version the population record states,
  and is scored against the image and digest the release record names for its reference. Of two
  dataset records the release reads for one run of a comparator, the one with the later `date` is
  read.
- `render_plugin_wall_time.py`, for a record that carries one engine's times from an earlier
  release's record (`carried_from`), names that release and that record in the Method list. The
  tree must hold the record named, and `test_render_plugin_wall_time.py` holds the committed
  record's carried times to it.

## divergences/

The order check needs Python 3.11+ (`tomllib`). The re-evaluation needs:

- `../tools/vep-divergence-reevaluate/` built with cargo;
- Docker;
- the Ensembl VEP caches of the species the entries run on: human on both assemblies with the
  merged and RefSeq sets, and the fly, mouse and Arabidopsis caches;
- the Ensembl VEP plugin modules and the LoFTEE repository;
- `bgzip` and `tabix` for the prepared inputs;
- `bigtools` for the bigWig rebuilt with zoom levels;
- `samtools` for LoFTEE's ancestral allele;
- `vep-cache-builder` beside `vep`;
- Ensembl's public database for the database-mode and recoder entries.

| Script | Description |
| --- | --- |
| [`check_divergence_order.py`](divergences/check_divergence_order.py) | Checks `docs/intended-divergences.md` against a tab-separated table of trigger frequencies: its entries, their `Tier and count` cells and their order; exits 1 on any violation |
| [`test_check_divergence_order.py`](divergences/test_check_divergence_order.py) | Tests on a fabricated page, table and registry, one per rule the check applies, and on the committed page against the committed registry (CI job `Comparator Tests`) |
| [`../tools/vep-divergence-reevaluate/`](../tools/vep-divergence-reevaluate/README.md) | Runs every reproduction under [`reproductions/`](divergences/reproductions/) on Ensembl VEP and on vep-rs and prints a verdict per entry; `--check` runs nothing and holds the reproductions to the page |

What the rows leave out (the page is `docs/intended-divergences.md`):

- In the order `check_divergence_order.py` holds, a tool entry's cells count tool runs.
- A reproduction is one `<entry>.toml` per row of the page's category tables. It opens with the
  input, the flags, the committed cache or data, and the field or row where the engines differ.
  It then holds three more parts (both engines' recorded values, the entry's input class with its
  basis, and the `implementation` table that names the code, the tests and the comparison rules
  that implement the entry; the schema is `reproductions/README.md`).

`--check` of `../tools/vep-divergence-reevaluate/` exits 0 when:

- every entry of the page has a reproduction that passes the schema and is verified against
  `--reference` (116.3);
- the page's `Verified against` cell agrees, no reproduction lacks a row of the page, every
  reproduction names its input class (`observed`, `unobserved` or `malformed`) with a basis in the
  class's form, the class agreeing with the entry's tier;
- the class fits the section its row stands in, every reproduction holds an `implementation`
  table whose rows each name a file of the repository and an item that file defines, and every
  `Tier and count` cell that counts cache transcripts names the same total.
