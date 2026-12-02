# vep-cli

The command line of vep-rs: the `vep` binary, a drop-in for the Ensembl Variant Effect
Predictor (VEP) command line, and the `vep_cli` library behind it.

## Run it

Install the `vep` binary:

```bash
cargo install vep-cli --locked
```

Annotate one input:

```bash
vep -i input.vcf -o output.txt --json_cache /path/to/json_cache --offline --everything
```

The crate reads variants in Variant Call Format (VCF) or VEP's other input formats,
annotates them against a JSON transcript cache, and writes VEP's default, tab, VCF, JSON or
Parquet output from the `vep-io` field table.

Documentation: https://natera-open-source.github.io/vep-rs/

### Build and test

```bash
# target/debug/vep
cargo build -p vep-cli
# unit tests plus the integration tests under tests/
cargo test -p vep-cli
# the full flag list
cargo run -p vep-cli --bin vep -- --help
# target/debug/bench_plugins
cargo build -p vep-cli --features bench --bin bench_plugins
```

`cargo build -p vep-cli --no-default-features --bin vep` builds `vep` on the system
allocator instead of mimalloc and without the Parquet writer, so `--output_format parquet`
is refused. Adding `--features parquet` keeps the writer.

`cargo bench -p vep-cli --bench cache_load_bench` times cache loading and skips itself when
neither `$VEP_JSON_CACHE_DIR` nor its default path names a cache.

The repository's standard commands (the workspace test run, clippy, fmt, the release build)
are in [CONTRIBUTING.md](../../CONTRIBUTING.md).

### Integration tests

Each integration test under `tests/` covers one contract. Among them:

| Test file | What it does |
| --- | --- |
| `integration_test.rs` | Runs the built binary as a subprocess. |
| `golden.rs` and `format_parity.rs` | Compare every output format on the golden corpora with the Ensembl VEP files committed beside them. |
| `pipeline_parity.rs` | Checks that the output bytes do not change with the batch size, the thread count, the pipeline mode, depth and task size or the writer strategy. It also checks that the warnings and skipped-variants files list skipped records and the warnings a record draws in input order in both modes. |
| `parity_matrix.rs` | Checks that every long flag has a row in `tests/parity/matrix.tsv` at the repository root. |
| `dylib_plugins.rs` | Exercises the dynamic-library plugin path. |
| `regulatory.rs` | Checks the regulatory and motif rows, the picks and row filters over them and the cache shapes the loader refuses, against Ensembl VEP's rows on a slice of a converted cache. It also checks the rows `--regulatory_gff` writes from the GFF files under `tests/fixtures/regulatory-gff/`. |

## Command line

`vep` annotates one input per invocation. `vep filter` and `vep recode`, the companion
tools (Ensembl VEP's `filter_vep` and `variant_recoder`), read their own options
([vep filter](../../docs/cli/filter.md), [vep recode](../../docs/cli/recode.md)).

The flags are Ensembl VEP's, underscores included, so an existing VEP command line parses.
A flag the help marks "Accepted without effect" parses and changes no annotation.

The groups below name the flags that shape a run. The full list, with every flag's parity
note, is [docs/cli-reference.md](../../docs/cli-reference.md).

| Group | Flags |
| --- | --- |
| Input | `-i`/`--input_file` (default `STDIN`, in any case; a gzip or BGZF file is decompressed whatever its name) or `--input_data`/`--id`, the records as a string |
| Input | `--format` vcf, ensembl, hgvs, spdi, region, id (a list of variant identifiers, resolved from the cache's variation files), or `guess`, which reads the first data line as Ensembl VEP does and which standard input cannot use |
| Output | `-o`/`--output_file` (default `variant_effect_output.txt`, `STDOUT` for standard output) |
| Output | `--output_format` vep, vcf, json, tab or parquet, with `--vcf`, `--json` and `--tab` as shorthands |
| Output | `--force_overwrite`; `--no_headers`; `--vcf_info_field` (default `CSQ`) |
| Cache | `--dir_cache` (else `--dir`), `--species`, `--cache_version`, `--refseq` and `--merged` select the cache in Ensembl VEP's `<dir_cache>/<species>/<version>_<assembly>` layout |
| Cache | `--json_cache <dir>` (alias `--full_cache_dir`) names the directory itself |
| Cache | `--show_cache_info` prints the cache's source versions (and, under `--regulatory_gff`, the first of its `file`, `emars` and `motifs` files as `regulatory_gff`) |
| Cache | `--no_fasta` ignores a FASTA inside the cache directory |
| Cache | `--synonyms <file>` replaces the cache's `chr_synonyms.txt`, through which an input chromosome name reaches the cache's |
| Reference | `--fasta`/`--fa`, an indexed FASTA; `--hgvs`, `--hgvsg` and `--shift_3prime 1`, which require it; `--assembly`, read by the assembly-sensitive plugins |
| Runtime | `--fork`/`--threads` (0 = every logical CPU up to 32; on an inflate-bound indexed input, the logical CPUs less the decompression threads, up to 32 and never fewer than half the capped CPU count) |
| Runtime | `--decompression_threads` (0 = up to 10, for BGZF input; `auto`, the default on an aarch64 host, reads an indexed BGZF input's record width) |
| Runtime | `--buffer_size` (default 5000 variants per batch); `--max_sv_size` (-1 lifts the limit) |
| Fields | `--everything` and the field flags it implies: `--symbol`, `--canonical`, `--mane`, `--hgvs`, `--sift`, `--polyphen`, `--numbers`, `--domains`, `--variant_class`, `--af`, `--af_1kg`, `--af_gnomade`, `--af_gnomadg`, `--max_af`, `--pubmed`, `--check_existing` and the rest |
| Picking | `--pick`, `--pick_allele`, `--per_gene`, `--pick_allele_gene`, `--most_severe`, `--summary`, `--flag_pick`, `--flag_pick_allele`, `--flag_pick_allele_gene` |
| Plugins | `--plugin Name,key=value,...`, repeatable; `--dir_plugins`, where dynamic-library plugins are found |
| Plugins | `--custom <file>,<name>,<format>,...`, repeatable, a tabix-indexed VCF, BED or GFF source, or a bigWig, read as Ensembl VEP reads it ([Custom annotation](../../docs/custom-annotation.md)) |
| Parsing | `--dont_skip` keeps a record that fails a check |
| Parsing | `--allow_non_variant` keeps reference-only VCF records, which the VCF output carries as their line and the JSON output as their object while the default and tab outputs write no row for them |
| Parsing | `--chr`, `--check_ref` and `--lookup_ref` filter and check records as Ensembl VEP does |
| Verbosity | `-v`/`--verbose` (debug logging) |
| Verbosity | `-q`/`--quiet`: no status or progress lines and no standard-error echo of a warning. A plugin's transcript-set warning under `--refseq` or `--merged`, and dbNSFP's column warning and per-row `ERROR:` lines for a malformed transcript list, are printed whatever `--quiet` says. |

### Regulatory flags

- `--regulatory` annotates the regulatory and motif features of a cache converted with
  them, and warns once when the cache holds none.
- `--regulatory_gff file=<gff3>,motifs=<gff3>,emars=<gff>` reads the Ensembl regulatory
  annotation files in place of the cache's regulatory data.
- `--extended_promoters` widens their promoters to their extended bounds.

These flags are described in
[Regulatory and motif features](../../docs/regulatory.md).

### The `bench_plugins` binary

`bench_plugins`, the crate's second binary, takes `--input`, `--json-cache`, repeated
`--plugin` arguments in the `vep --plugin` format, `--variants`, `--runs` and
`--output-json`, and reports per-phase timings as JSON. It is a development tool behind the
default-off `bench` feature, so `cargo install vep-cli` installs `vep` alone.

## Public API

Who uses the `vep_cli` library:

- The crate's two binaries (`vep`, and `bench_plugins` under the `bench` feature) call the
  library.
- `vep-cache-converter` lists it as a dependency.
- A program that embeds annotation holds its `Annotator` across many batches.

The interface of the library is what its API documentation shows:

- the items re-exported at the crate root;
- the modules `annotator`, `argv`, `config`, `pick`, `row_filter`, `runner`,
  `transcript_index` and `vcf_parser`;
- the types their signatures and public fields name.

An item the documentation does not show is the binary's own, `pub` where a binary, a test
or a cache tool of this workspace names it, and may change in any release
([Versioning and compatibility](../../docs/project/versioning.md#the-libraries)).

The table lists the items re-exported at the crate root.

| Item | Use |
| --- | --- |
| `Config`, `Config::from_argv`, `resolve_fork`, `prepass` | The resolved run configuration. `resolve_fork` applies the same automatic thread count to an embedder's own setting, and `prepass` reads the `--config` file, `vep.ini` and the `VEP_*` variables into the command line `Config::from_argv` takes. |
| `Annotator` | One loaded cache plus a scoped thread pool, reused across batches. `from_config` loads every chromosome up front (the regulatory tree whole under `--regulatory`, so a corrupt shard fails construction), `annotate_batch` annotates `InputVariant`s in place, and `try_annotate_rows` takes `RawRow`s. |
| `AnnotationResources`, `PredictionConfig`, `build_thread_pool` | The shared transcripts, variation data, regulatory source, effects configuration and plugins behind an `Annotator`, the SIFT and PolyPhen output modes and the HumDiv matrix choice (`--humdiv`) it reads from `PredictionConfig`, and the pool it runs on |
| `AnnotationStats`, `AnnotationError`, `RawRow`, `validate_raw_row`, `row_to_input_variant` | The per-batch counts, the row-level error taxonomy, and the simple-allele input (chromosome, 1-based position, reference allele, alternate allele) with its validation and conversion |
| `apply_to_record`, `apply_to_batch`, `FilterConfig`, `RowFilters`, `PickCriterion` | The record-level steps over the annotated alleles of one input record: the `--coding_only` and `--no_intergenic` row filters, then VEP's pick algorithm and summaries |
| `LazyTranscriptIndexes`, `MaterializedTranscriptIndexes`, `TranscriptSet` | The per-chromosome transcript index, the guard that an `Annotator` requires before fanning out to the pool, and the transcript set (every transcript, or a GENCODE set) the indexes keep |
| `InputVariant`, `Consequence`, `Impact`, `TranscriptConsequence` | Re-exported from `vep-core`, so a caller constructs and inspects annotations without a direct dependency |
| `JsonOutputFormatter` | Re-exported from `vep-io` for an embedder that renders JSON |
| `parse_vcf_line`, `parse_vcf_line_with` | The reader the `vep` binary parses a VCF data line with, and the same reader under a run's own `--max_sv_size`, `--minimal` and FASTA |
| `VariationSource`, `ColocationRules`, `SourceType`, `NearestType` | Types a documented field names: the variation files of a cache and the flags that decide which known variants co-locate with a record (`AnnotationResources`), the transcript set a run selects (`TranscriptSet`) and the identifier `--nearest` reports (`Config`, `AnnotationResources`) |
| `Runner` | The file-to-file pipeline the `vep` binary drives: `Runner::new(config)` resolves the cache, then `.run()` |

## Modules

A cell that ends with a link keeps its detail in the section the link names, under
[Module details](#module-details).

| Module | Role |
| --- | --- |
| `src/main.rs` | The `vep` binary: parses `Args`, sets the log level from `--verbose` and `--quiet`, builds `Config`, answers `--resolved_config` before any cache opens, prints the version banner, and runs `Runner`. mimalloc is the global allocator under the default `mimalloc` feature. |
| `src/lib.rs` | The library root: re-exports the embedding surface (`Annotator`, `Config`, `apply_to_record`, the transcript index types, `InputVariant`, `JsonOutputFormatter`) and declares the modules |
| `src/args.rs` | The clap definition of every flag, named as Ensembl VEP names them (underscores included). A flag the error table of `config.rs` governs takes its help text from that table. |
| `src/argv.rs` | The command line before clap reads it. `prepass` lays the flags of the `--config` file, `<dir>/vep.ini` and the `VEP_<FLAG>` environment variables out around the command line in Ensembl VEP's priority (`Config.pm:693-698`), and resolves Ensembl VEP's option spellings against the clap definition. |
| `src/config.rs` | `Config::from_parsed`: the error table of refused and no-effect flags, the fields the option sets imply, the `--fork` and `--decompression_threads` automatic caps, `--distance`, tilde expansion and the cache root the cache directory is resolved under |
| `src/option_rules.rs` | Ensembl VEP's option rules as data (`Config.pm:327-645`): the lists, option sets, valid values, requirements, incompatibilities and deprecations, and the flag state they are applied to and checked on |
| `src/cache_resolve.rs` | `resolve`: the cache directory from `--json_cache`, else from `--dir_cache`, `--species`, `--refseq`/`--merged`, `--cache_version` and `--assembly` in Ensembl VEP's layout. It requires `transcripts/` and `info.json` and an assembly that agrees with the cache, and picks up an indexed FASTA inside it unless `--fasta` or `--no_fasta` is given. |
| `src/cache_left_out.rs` | The lines a run prints for what its cache does not carry and its command asks for, read from the cache's own record: the names of `left_out` in `info.json`, the frequency columns `variation_cols` declares, and the absence of variation data |
| `src/runner.rs` | `Runner::run`: opens input and output, loads FASTA, plugins, transcripts and variations, picks the output formatter (the Parquet writer with its footer metadata and chromosome order included), and drives the pipeline. It owns `annotate_one`, `annotate_batch` and `annotate_variant`. |
| `src/input_shape.rs` | `InputShape`: whether the input is an indexed BGZF file and, from four index-resolved windows of blocks, how many bytes its records inflate to and how many it holds, the signals `--decompression_threads auto`, `--fork 0` and `--resolved_config` read |
| `src/pipeline.rs` | The staged pipeline: reader thread, coordinator and writer thread, a bounded number of batches in flight between them. Its other parts: [The pipeline module](#the-pipeline-module). |
| `src/affinity.rs` | The CPUs a thread may run on, as the kernel's scheduler affinity holds them: read for the run's own set, and set when `config::reserve_reader_core` gives the reader thread a core of its own, the reader onto its CPU and every other thread of the process onto the rest. Linux carries the calls, and on any other system nothing moves. |
| `src/warnings.rs` | The warning `Sink`: every `warn!` event and skipped-variant report, written once per text to the warnings file (`--warning_file`, default `<output_file>_warnings.txt`) and echoed on standard error unless `--quiet`. Also the `--skipped_variants_file` written when the run ends. |
| `src/stderr.rs` | Standard error as the `vep` run writes it: `write`, `write_or_drop`, `progress`, `progress_or_drop` and `Stream`, re-exported from `vep_core::stderr`, which the banner, the status, progress and summary lines, the echo of a warning, a refusal's `ERROR:` line, the warning of `vep filter` and the lines of `vep recode` pass through. Refused writes: [Standard error](#standard-error). |
| `src/stats.rs`, `src/stats/` | The run statistics Ensembl VEP keeps (`Stats.pm`): each pool thread counts the records it renders and their rows into its own `ThreadStats`, folded into the run's `RunStats` once the run is complete. A `Report` built from those is rendered as the text report of `--stats_text` and as the HTML report written by default (`html.rs`). |
| `src/status_colour.rs` | `on_standard_error`: whether the timestamped lines `vep` and `bench_plugins` log on standard error carry colour codes, which they do only where standard error is a terminal and `NO_COLOR` is unset or empty. The lines a file or a pipe takes are plain text. |
| `src/render.rs` | `render_record` and `render_default_record`: one input record's rows, through the chosen `vep-io` formatter (the tab byte path included) or as VEP's default text format, appended to a render task's output bytes. A row whose plugin wrote a key named as one of the thirteen columns takes every column from the `vep-io` field table, so the plugin's value prints in the column. |
| `src/output_compress.rs` | `OutputCompression`: `--compress_output` gzip or bgzip encoding of the output in process, in place of the `gzip -c` or `bgzip -c` pipe Ensembl VEP opens. `CompressedOutput::finish` writes the stream's trailer once every line is written. |
| `src/annotator.rs` | The embedding entry point: `Annotator` over `AnnotationResources` and a scoped pool, the `RawRow` simple-allele input, the per-row `AnnotationError`, and the shared loaders for plugins and transcripts |
| `src/json_cache.rs` | Deserializes the JSON cache: enumerates `transcripts/<chr>/<start>-<end>.json` shards and loads one chromosome's transcripts |
| `src/gene_model.rs` | Gene-model files read beside the cache: `--gff <file>`, `--gtf <file>` and a `--custom` source of format `gff` or `gtf` in transcript mode, any number of them in one run. How each is read: [Gene-model files](#gene-model-files). |
| `src/regulatory/` | `RegulatorySource`: the cache's regulatory and motif features or, under `--regulatory_gff`, the tabix-indexed GFF files. File by file: [Regulatory sources](#regulatory-sources). |
| `src/variation_source.rs` | `VariationSource`: the cache's variation files under `variations/<chr>/`, opened on first use and read through their index for the records a variant's window reaches, with a per-batch prefetch |
| `src/variation_name_index.rs` | `resolve_names`: the `--format id` pass over the cache's variation files, every name of the list held in memory and every file read once, each name mapped to its variation features |
| `src/transcript_lookup.rs` | `TranscriptLookup`: the stable-id, translation-id and gene-name index over the run's transcript cache behind HGVS `c.`, `n.` and `p.` input. It is built on the first lookup from the reference sequences' shards and extended to the alternate loci, patches and LRG regions only when a stable id is found on none of them. |
| `src/transcript_index.rs` | The per-chromosome transcript interval index (UCSC binning), each chromosome's protein-coding transcription start sites beside it. Loading and release: [Transcript index](#transcript-index). |
| `src/nearest.rs` | `--nearest`: the protein-coding transcription start sites nearest a record, found as Ensembl VEP's `TranscriptTree::nearest` finds them over the chromosome's site table, and the identifiers reported for them |
| `src/vcf_parser.rs` | Parses one VCF data line into `InputVariant`s: the fixed fields, allele trimming and minimisation per alternate allele, structural records through `vep-core`'s routing, the `--max_sv_size` limit |
| `src/delimiter.rs` | `from_flag`: the `--delimiter` value as Ensembl VEP's column-based parsers read it, a regular expression every data line is split on, built as a `vep-io` `Delimiter`. The patterns format detection chooses and plain text are split directly, and any other value is compiled and split as a pattern. |
| `src/validate.rs` | Ensembl VEP's record validation, `validate_vf` (`Parser.pm:457-649`), over the alleles parsed from one input record. The checks: [Record validation](#record-validation). |
| `src/individuals.rs` | The per-individual readings of a VCF record under `--individual` and `--individual_zyg`, and the reference-allele row of `--process_ref_homs`. Each reading: [Per-individual readings](#per-individual-readings). |
| `src/frequency_filter.rs` | `FrequencyFilter`: the `--check_frequency` stage (`--freq_pop`, `--freq_freq`, `--freq_gt_lt`, `--freq_filter`, `--filter_common`), Ensembl VEP's population check, frequency lookup with the strand, remainder and matched-allele rules, the include and exclude verdicts, the `FREQS` entries and the rewritten allele string of a record that lost alleles |
| `src/variation_matcher.rs` | Matches input variants to the known variants of their window as Ensembl VEP does (by allele after trimming from either end, strand-aware, span-only for null alleles and under `--no_check_alleles`, `--failed` applied), and writes the Extra column fields (IMPACT, STRAND, the frequency and clinical fields, plugin keys) |
| `src/sv_source.rs` | `SvSource`: Ensembl's structural-variant VCF of `--check_svs <file>`, read through its index for the top-level records overlapping each variant, with a per-batch prefetch. The names fill `SV` and the JSON `colocated_structural_variants`. |
| `src/pick.rs` | `FilterConfig`, `apply_to_record` and `apply_to_batch`: the record-level steps over an input record, the row filters of `src/row_filter.rs` first, then VEP's pick algorithm and summaries for `--pick`, `--per_gene`, `--pick_order`, `--most_severe`, `--summary` and the `--flag_pick` variants |
| `src/row_filter.rs` | `RowFilters` and `affects_cds`: the `--no_intergenic` and `--coding_only` row filters, applied to each input record before the pick family as Ensembl VEP applies them |
| `src/filter_set.rs` | `FilterSet`: Ensembl VEP's filter grammar (`field operator value` units joined by `and` and `or`, grouped by parentheses and inverted by `not`), compiled from `--transcript_filter` over the cache's transcript keys and evaluated on each overlapping transcript before its consequences are calculated |
| `src/filter_regex.rs` | `translate`: Perl's regular expression dialect, as Ensembl VEP reads a filter's pattern (`/$pattern/i`, `FilterSet.pm:714-715`), rewritten for the `regex` crate that `filter_set.rs` compiles it with. Its rules: [Filter patterns](#filter-patterns). |
| `src/filter_cli.rs` | `vep filter`: Ensembl VEP's `filter_vep` over a VCF or tab output of `vep` or of Ensembl VEP, filtered line by line through the grammar of `filter_set.rs`. Its options: [Companion tools](#companion-tools). |
| `src/filter_input.rs` | The lines `vep filter` reads as `filter_vep` reads them: the header block of an annotated output, which names the fields a filter may read, the VCF or tab format of its data lines, and each line parsed into the record a filter is evaluated on |
| `src/recode.rs` | `vep recode`: a variant translated between its identifiers and notations as Ensembl VEP's `variant_recoder` translates it, from the cache alone. How the tool runs: [Companion tools](#companion-tools). |
| `src/recode_cli.rs` | The command line of `vep recode`. Its options and errors: [Companion tools](#companion-tools). |
| `src/dylib_plugins.rs` | Loads the `--plugin` names no built-in claimed as C-ABI dynamic libraries and runs them over a batch, merging their JSON results into each consequence's `plugin_data`, or the variant's on an intergenic row |
| `src/glob.rs` | `expand`: the `--dir_plugins` value (else `<dir>/Plugins`) expanded as Ensembl VEP's `glob` expands its plugins directory (`File::Glob::bsd_glob` under the `glob` operator's default flags). The rules: [Plugin directory expansion](#plugin-directory-expansion). |
| `src/bin/bench_plugins.rs` | The `bench_plugins` binary, built under the `bench` feature: times the phases of an annotation run with and without plugins and writes a JSON report |

## Module details

### The pipeline module

`src/pipeline.rs` holds the staged pipeline:

- the reader thread;
- the coordinator, streaming by default and batched, behind a prefetch stage, on request or
  when plugins, `--custom` sources, a known-variant source or the `--check_frequency` filter
  are in play;
- the writer thread;
- a bounded number of batches in flight between them;
- the resolution of each input chromosome name to the cache's through the synonym table (a
  bare `M` renamed `MT` over the chromosomes of every annotation source, as Ensembl VEP
  renames it);
- the chromosome prewarmer;
- the fused annotate-render pass;
- the output sink behind `--writer_strategy`.

### Standard error

Once the process calls `drop_refused_writes`, as the `vep` binary does at its start, a write
the stream refuses is dropped, so an unwritable stream never ends a run. `vep filter` writes
its own `ERROR:` line and drops a refused one the same way.

### Gene-model files

Each file is read once, whole, by the cache builder's reader
(`vep_cache_builder::gene_model`). Its transcripts join the cache's in the run's transcript
index, and nothing is written to the cache. Such a file in a run without a FASTA is refused.

### Regulatory sources

`RegulatorySource` (`source.rs`) reads one of two sources:

- The cache's regulatory and motif features under `regulatory/<chr>/`, with their binding
  matrices from `regulatory/binding_matrices.json`. A baked shard element's `source` and
  `ordinal` name the file its record came from and the record's place in that file. A
  converted cache's features are one file in shard order.
- Under `--regulatory_gff`, the tabix-indexed GFF files of `gff.rs`.

`gff.rs` covers:

- one source per key;
- the accepted types;
- the promoter widening of `--extended_promoters`, with a bound that is not a whole number
  ignored and warned about;
- a record without `ID` or `Name`, named by the file's own chromosome spelling with its
  coordinates and type;
- the warning on two distinct records of one file sharing an identifier;
- the motif matrix stubs.

One chromosome is loaded on first use into the start-sorted index of `index.rs`. That index
ranks each feature in the order it was met (its file, then its place in the file).

`rows.rs` adds a record's `RegulatoryFeature` and `MotifFeature` rows with their terms and
motif fields:

- A structural variant's rows carry that met rank as their order.
- A sequence variant inside two records of one file sharing an identifier gets one
  regulatory row, the later record's.

### Transcript index

`LazyTranscriptIndexes` loads a chromosome whole or in the windows of shards a batch's
records reach, and releases it once the input has left it. A chromosome loaded whole again
after that is kept to the end of the run. An index `prewarm` filled is never released.

`MaterializedTranscriptIndexes` proves every chromosome loaded.

### Record validation

`src/validate.rs` runs these checks:

1. the `--chr` list;
2. the coordinates;
3. the `--max_sv_size` bound;
4. the chromosome against the annotation sources (the cache's and every `--custom` or
   `--regulatory_gff` file's);
5. the allele string;
6. an insertion's coordinates;
7. the reference allele's length;
8. then `--check_ref` or `--lookup_ref`.

A failing record is reported through the warning sink and dropped, or kept under
`--dont_skip`.

### Per-individual readings

- Under `--individual`, each named sample's genotype, read from the record's sample
  columns, becomes a copy with its own allele string and zygosity.
- Under `--individual_zyg`, the record stays one feature whose `ZYG` list carries every
  named sample's zygosity.
- The module also holds the reference-allele row of `--process_ref_homs`.

### Filter patterns

The pattern runs over the value's bytes under Perl's default rules. It runs over their
Latin-1 reading once either of these holds:

- A `\p{}` or `\P{}` class, a `\x{}`, `\o{}` or octal escape above 255 or a `\N{U+}` escape
  puts it under Perl's Unicode rules, where a case-insensitive match compares full case
  folds.
- A `u`, `a` or `aa` flag switches a group.

A construct the `regex` crate lacks (a back-reference, look-around) is refused naming the
pattern.

### Companion tools

`vep filter` (`src/filter_cli.rs`) reads `--only_matched`, `--soft_filter`, `--count`,
`--list`, `--start`, `--limit` and `--test` as `filter_vep` reads them.

`vep recode` (`src/recode.rs`) is an annotation run under the recoder's fixed
configuration. Its JSON objects are regrouped into one object per input line keyed by
allele. Each carries the fields `--fields` names (`id`, `hgvsg`, `hgvsc`, `hgvsp` and
`spdi` by default) and the ones `--vcf_string`, `--var_synonyms`, `--mane_select` and
`--ga4gh_vrs` add.

The command line of `vep recode` (`src/recode_cli.rs`) takes `variant_recoder`'s options
less the ones that name an Ensembl database connection or a RefSeq alignment file, which
are refused by name. Every error is one `ERROR: [<component>] <message>` line and exit 1.

Both tools read an option after one dash or two, in any case, abbreviated to any prefix
that names one option of the release that reads it.

### Plugin directory expansion

`src/glob.rs` expands the `--dir_plugins` value by these rules:

- A backslash quotes the byte after it.
- The first brace group splits the pattern into alternatives.
- Each alternative has its leading `~` replaced, is walked against the file system a
  segment at a time and has its matches sorted.
- The value is one pattern, spaces included.

## How it works

Follow one VCF record.

### Setting up the run

1. **Parse the arguments.** `main.rs` parses the command line into `Args`.
2. **Resolve the configuration.** `Config::from_parsed` resolves the defaults and the fields
   `--everything` and `--vcf` imply.
3. **Open the run.** `Runner::run` starts with these steps:
   - It opens the indexed FASTA (the reference genome's sequence file) when `--fasta` names
     one, `--fasta_dir` holds one for the species and assembly or, without `--no_fasta`,
     the cache directory holds one.
   - It enumerates the cache's `transcripts/<chr>/` shards into a `LazyTranscriptIndexes`.
     Each batch loads from it the shards its records reach or, in a few cases, the whole
     chromosome. Among those cases (below) are a reach of half the chromosome's shards or
     more, a chromosome of eight shards or fewer, a structural variant and `--nearest`.
   - It opens the input, resolving the automatic `--decompression_threads` count against
     the input's shape. Under `--format id` it also lists the cache's variation files the
     identifiers are resolved through.
   - It refuses to overwrite an existing statistics report or output without
     `--force_overwrite`.
4. **Prepare the workers and sources.** `Runner::run` then takes these steps:
   - It resolves the automatic `--fork` count against the same shape.
   - It builds a rayon thread pool of `--fork` workers.
   - It loads each `--plugin` argument as a built-in from `vep-builtins` or, when no
     built-in claims the name, as a C-ABI (application binary interface) dynamic library
     through `vep-plugin`.
   - It lists the cache's variation files for the co-located variants only when
     `--check_existing`, or a flag that implies it such as `--af` or `--pubmed`, needs
     them. The files are `variations/<chr>/all_vars.gz`, one per chromosome and read
     through its index, or `<start>-<end>_var.gz` region files parsed whole, each opened on
     first use.

Every annotation source, the regulatory features of `--regulatory` or `--regulatory_gff`
among them, opens before the statistics report and the output file are created. Every
record of a `--regulatory_gff` file meets the reader's refusals there. So a refused source
or record leaves neither file behind.

### The pipeline, stage by stage

The run then proceeds as a pipeline of stages that holds a bounded number of batches in
flight: a reader thread, the coordinator and a writer thread. In the batched mode
([below](#streaming-and-batched-modes)), a prefetch stage stands between the reader and the
coordinator.

5. **Read.** The reader thread scans the input line by line:
   - A `#` line is held for the VCF writer's header block.
   - A data line is appended to the current `LineBatch` with its line number.
   - The 256th record in a row on one chromosome asks a helper thread to load that
     chromosome's transcript index whole, with the chromosomes after it in the input's
     tabix contig order as far as `--prewarm_ahead` says. Under `all` that is every indexed
     chromosome the cache holds, from the start of the run. The default `auto` chooses
     `all` for an input file of at least 32,768 bytes, and the next chromosome for a
     smaller file or an input that is not a regular file.
6. **Parse.** The batch's lines are parsed on the pool, by the streaming tasks of the
   coordinator (the calling thread) or as one pass of the batched mode's prefetch stage
   (both [below](#streaming-and-batched-modes)):
   - `parse_data_line` reads the record once (its columns, its `INFO` view and its
     tandem-repeat warnings).
   - It routes the record through `vep-core`'s structural-variant rules (a `<CNV:TR>`
     record expanded to explicit alleles when a FASTA is given).
   - It splits a sequence record into one `InputVariant` per alternate allele, alleles
     trimmed, a bi-allelic record's from both ends under `--minimal`.
   - The record then passes the checks of `validate`, its deletion test reading the
     record's parsed `INFO` (the view, or a copy of the column for a line that is not
     UTF-8).
   - After that, `split_minimal_record` trims each allele of a multi-allelic record under
     `--minimal`.
7. **Filter by frequency.** Under `--check_frequency` the prefetch stage co-locates the
   batch first and `frequency_filter` drops each allele and record that the population's
   frequencies rule out, as Ensembl VEP's variation source filters its buffer before any
   transcript is read.
8. **Annotate.** Each remaining variant then passes through `annotate_one`:
   - `annotate_variant` lists every transcript overlapping the variant's span that a
     `--transcript_filter` keeps. It builds the row of
     `vep_effects::calculate_consequences` for each at the end of the variant's row list
     (`consequences::append_consequences`).
   - A single-residue substitution gains its SIFT (Sorting Intolerant From Tolerant) and
     PolyPhen (Polymorphism Phenotyping) predictions.
   - A breakend gains its mate's consequences.
   - `variation_matcher` attaches the co-located known variants.
   - `sv_source` attaches the known structural variants of `--check_svs`.
   - A variant that overlaps nothing becomes `intergenic_variant`.
9. **Add regulatory rows.** Under `--regulatory`, `RegulatorySource::annotate_variant` then
   adds the variant's `RegulatoryFeature` and `MotifFeature` rows after its transcript
   rows, keeping the `intergenic_variant` row of an allele that overlaps no transcript.
10. **Run the plugins.** Built-in plugins see the whole batch in one
    `BuiltinRegistry::annotate_batch` call. Dynamic-library plugins run per consequence
    whose feature type they declare (transcript rows unless the plugin exports
    `vep_plugin_feature_types`). A plugin that declares `Intergenic` also runs on the
    intergenic row of a variant that overlaps no transcript, whether or not the variant
    has regulatory or motif rows.
11. **Pick.** `pick::apply_to_batch` applies the pick flags and summaries to each record's
    alleles together.
12. **Render.** `render_record` hands each record's alleles to the chosen `vep-io`
    formatter (the tab format's byte path, `render_tab_record`, included), or to
    `render_default_record` for VEP's default text format.
13. **Write.** The writer thread puts the rendered chunks back in input order and writes
    them to the output. A Parquet run renders each chunk into typed Arrow batches on the
    pool. The writer thread hands them, in input order, to the Parquet writer, whose own
    thread encodes each full block on the pool into the parts of the output directory.

### Streaming and batched modes

Without plugins, `--custom` sources, a known-variant source or the `--check_frequency`
filter the coordinator streams:

- It loads what the batch's records reach on each chromosome they name.
- It hands the batch to the pool as independent tasks that each annotate, filter, render
  and free their own records. For a VCF input the tasks parse them first; the other
  formats are parsed on the reader thread.
- It then takes the next batch without waiting for them.

The batched path runs with plugins or `--custom` sources, with the cache's variation files
or the `--check_svs` file open, or under the `--check_frequency` filter:

- The prefetch stage parses each batch, loads what its records reach and reads its sources
  ahead while the coordinator annotates the batch before it.
- Each batch then crosses the pool whole, one pass after another.

`--pipeline_mode batched` asks for that path on any run.

### Warnings

The warnings a task's records draw while they are annotated and filtered
(`Transcript-assembly mismatch`, `Unable to assign consequence type`) travel to the writer
with its chunk and are reported once the batch is complete. The batched coordinator reports
them once the batch is annotated. In both modes the warnings file lists a record's warnings
in input order, after the skipped-record warnings of its batch.

## Related

Depends on:

- [vep-core](../vep-core/README.md): variant, transcript and consequence types
- [vep-effects](../vep-effects/README.md): the consequence engine
- [vep-io](../vep-io/README.md): input parsers and output formatters
- [vep-builtins](../vep-builtins/README.md): the built-in plugins
- [vep-plugin](../vep-plugin/README.md): the C-ABI plugin loader
- [vep-fasta](../vep-fasta/README.md): the indexed FASTA reader
- [vep-cache-builder](../vep-cache-builder/README.md): the reader of a GTF or GFF3 gene
  model

Depended on by [vep-cache-converter](../vep-cache-converter/README.md).

Behaviour:

- [docs/cli-reference.md](../../docs/cli-reference.md): every flag
- [docs/output-formats.md](../../docs/output-formats.md): each format against Ensembl
  VEP's
- [docs/plugins.md](../../docs/plugins.md): plugin arguments and data files
- [docs/cache-setup.md](../../docs/cache-setup.md): building the `--json_cache` directory
- [docs/intended-divergences.md](../../docs/intended-divergences.md)

The root [README](../../README.md) and [CONTRIBUTING.md](../../CONTRIBUTING.md).
