# vep-core

The data model of vep-rs, a Rust reimplementation of the Ensembl Variant Effect Predictor (VEP): the types every other crate reads and writes.

Those types are the variant, transcript, consequence and coordinate types. The crate also holds the shared structural-variant, codon and prediction-matrix rules. Its product is the in-memory record the writers print.

All eight sibling crates depend on it:

- `vep-io` and `vep-cli` build an `InputVariant` from each input line.
- `vep-effects` fills it with `TranscriptConsequence` rows.
- `vep-cli`, `vep-builtins` and `vep-plugin` read and extend those rows.

Throughout this README "Ensembl VEP" is the reference implementation, `ensemblorg/ensembl-vep` release 116.3, the engine the [root README](../../README.md) measures vep-rs against.

## Run it

The crate follows the workspace's standard commands ([the contributing guide](../../CONTRIBUTING.md)). Scoped to this crate:

```bash
cargo build -p vep-core
cargo test -p vep-core
cargo doc --no-deps -p vep-core
```

`cargo test -p vep-core` runs the modules' unit tests and `tests/prediction_fixtures.rs`. That file decodes two prediction matrices taken from Ensembl's public variation database. It checks their per-category counts and sampled cells against the packing rule of Ensembl's `ProteinFunctionPredictionMatrix.pm`.

## Modules

Each row is one module of the crate. A row whose module needs more than a sentence or two names its section under [Module details](#module-details).

| Module           | Role                                                                                                                                                                                                                  |
| ---------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `lib.rs`         | Module list and the Ensembl VEP release the binary reports, as the constants `VEP_VERSION` and `VEP_SUB_VERSION`, with that release's API module versions as `VEP_API_MODULE_VERSIONS`                                |
| `allele.rs`      | Shared-prefix and suffix trimming to VEP-style minimised alleles (`"-"` for an empty side), transition versus transversion classification, IUPAC (International Union of Pure and Applied Chemistry) ambiguity codes |
| `allele_trim.rs` | The allele trim of Ensembl VEP's variant matcher (`get_matched_variant_alleles`, ensembl-variation `Utils/Sequence.pm:1144-1247`); hidden from the API documentation. Its items are under [`allele_trim.rs`](#allele_trimrs). |
| `assembly.rs`    | `Assembly`, the reference genome parsed from a run's assembly name (the cache's own, else the value of `--assembly`) by its whole aliases (`GRCh37`, `hg19` and `37` are one value) with its Ensembl and UCSC (University of California, Santa Cruz) names |
| `binding_matrix.rs` | `BindingMatrix`, a transcription factor binding matrix as the regulatory cache stores it, kept once per matrix in the cache's binding-matrices file and named by each motif feature through its stable id. What it carries is under [`binding_matrix.rs`](#binding_matrixrs). |
| `cache_info.rs`  | `CacheInfo`, the metadata a cache directory's `info.txt` or `info.json` carries: species, assembly, version, prediction availability, variation columns, the `regulatory` marker, source versions, contig order, the names of what the cache's maker left out |
| `cache_manifest.rs` | `CacheManifest`, the cache's checksum manifest (`CHECKSUMS.sha256`, beside `info.json`): one `sha256sum` line per file the cache holds, written last by the cache tools and verified by an annotation run for each file it reads whole. What a check refuses and passes is under [`cache_manifest.rs`](#cache_manifestrs). |
| `codon.rs`       | Codon translation under every genetic code of BioPerl's `Bio::Tools::CodonTable` (the 18 tables of ids 1 to 24 that it ships, the standard code the default) and under NCBI's genetic code 26, each table's start and stop codons, complement and reverse complement, three-letter amino acid names |
| `consequence.rs` | The 41 Sequence Ontology (SO) consequence terms with rank, impact, accession and text; `TranscriptConsequence`, the row the effects engine produces, with `FeatureType` (whose order is the order a record's rows print in) and `MotifFields`, a motif row's matrix fields; `LofteeContext`, the transcript structure the built-in plugins that read the transcript model (LoFTEE among them) find on a row |
| `coordinate.rs`  | `Strand`, `GenomicPosition`, `GenomicRange`, the coordinate ceiling `MAX_COORD`, Ensembl VEP-faithful `POS` parsing and `normalize_chromosome`                                                                         |
| `cpu_floor.rs`   | The build's name (`generic`, `avx2` or `avx512` on x86_64; `generic`, `sve` or `sve2` on aarch64), read from the target features the binary was compiled with and printed in the second line of `--version`, and `cpu_floor_check!`, the startup check that refuses in one line a Linux processor that lacks what the build needs; hidden from the API documentation |
| `custom_annotation.rs` | `CustomAnnotations`, what a `--custom` source leaves on a variant as Ensembl VEP keeps it on the variation feature. Its parts are under [`custom_annotation.rs`](#custom_annotationrs). |
| `minimal.rs`     | `--minimal` over one record's alleles: `trim_sequences`, the minimisation of a bi-allelic record and the per-allele split of a multi-allelic one, as Ensembl VEP minimises in its parser and its input buffer                        |
| `pick.rs`        | `pick_by_categories`, the category sort Ensembl VEP picks one transcript row with under `--pick` and its family and resolves a gene name to one transcript with. How it sorts is under [`pick.rs`](#pickrs). |
| `prediction.rs`  | Decoder for the gzip-compressed SIFT (Sorting Intolerant From Tolerant) and PolyPhen prediction matrices embedded in the cache, and the Ensembl VEP-style formatting of a score                                        |
| `regulatory_gff.rs` | What the two readers of the Ensembl regulatory annotation files in General Feature Format (GFF) share, so that the annotator under `--regulatory_gff` and the cache builder build the same feature from one record. The shared parts are under [`regulatory_gff.rs`](#regulatory_gffrs). |
| `so_ontology.rs` | The `is_a` ancestry of the 41 consequence terms within the Sequence Ontology, 57 terms with their accessions and direct parents, whose `descendants` the `is_child` filter operator reads                           |
| `spdi.rs`        | `spdi_genomic`, one allele's SPDI notation as Ensembl VEP writes it, and `ga4gh_vrs_from_spdi`, the GA4GH VRS (Variation Representation Specification) allele derived from it, for the `--spdi` and `--ga4gh_vrs` columns |
| `stderr.rs`      | Standard error as every program of the workspace writes it: `write`, `write_or_drop`, `progress`, `progress_or_drop` and the writer `Stream`. Progress lines and refused writes are under [`stderr.rs`](#stderrrs). |
| `sv_record.rs`   | `structural_variants`, which turns one structural VCF (Variant Call Format) record into the variants it writes rows for: class, span, breakends and mates, tandem-repeat expansion, allele numbering                                        |
| `sv_routing.rs`  | Whether a line is structural, how its `ALT` list is read, the type abbreviation Ensembl VEP derives from the joined ALTs and the SO term and class that abbreviation names                                               |
| `sv_span.rs`     | The start and end of a symbolic record from `POS`, `SVLEN` and `END` under the breakpoint, tandem and general rules, with the errors under which Ensembl VEP skips the record                                                |
| `synonyms.rs`    | `ChromosomeSynonyms`, the chromosome synonym table of a `chr_synonyms.txt` or `--synonyms` file (whitespace-split lines, the first token the reference name and every later token a synonym of it, both ways) and the name a source holds a chromosome under, as Ensembl VEP's `get_source_chr_name` resolves it |
| `terms.rs`       | `Vocabulary`, the `--terms` choice (`SO`, `display` or `NCBI`) of the name a consequence prints under, each label falling back to the SO term                                                                        |
| `transcript.rs`  | `Transcript` and its parts: `Exon`, `Intron`, `Translation`, `TranscriptVEFC`, the cDNA-to-genome `ExonCoordMapper`, protein features, prediction matrices, and the lazily computed per-transcript facts and ordinals |
| `variant.rs`     | `InputVariant`, one allele of one input record with its annotation results; `VariantClass` and its SO term; `ColocatedVariant`; the output helpers that print a variant as Ensembl VEP names it                         |
| `variation.rs`   | `CachedVariation`, one known variant from the variation cache: name, alleles, clinical significance, population frequencies                                                                                           |
| `vcf_header.rs`  | `fileformat_refusal`, the `##fileformat` test Ensembl VEP's VCF parser makes on every `##` header line, shared by the readers of the input, a `--custom` source, a plugin's data file and the variation files the cache builder reads. What the test refuses is under [`vcf_header.rs`](#vcf_headerrs). |
| `vcf_info.rs`    | `INFO` column lookups that reproduce the hash Ensembl VEP's parser builds: the last occurrence wins, a bare key is a flag, keys match exactly                                                                            |
| `warning_hold.rs` | The hold a thread places on the warnings it raises, so that a run reports them in an order no thread's timing decides. Its items are under [`warning_hold.rs`](#warning_holdrs). |

## Module details

Each section here holds the detail of a module whose table row names it.

### `allele_trim.rs`

The items of the trim:

- `trim_directions`: the orders a pair is trimmed in.
- `trim_sequences`: the trim of the bases a reference and an alternate allele share on a forward-strand pair. It returns what is left of each allele and how many bases left each end.
- `strip_shared_first_base`: takes the shared first base from a pair a plugin's table writes with its anchor base.
- `CaseRule`: whether bases are compared as written or in either letter case.

### `binding_matrix.rs`

A `BindingMatrix` carries:

- the nucleotide counts by position;
- the descriptive fields and the complexes that bind it;
- the scoring tables derived from the counts;
- the two scores Ensembl VEP reads from those tables: `relative_similarity` (a sequence's similarity to the matrix relative to its best and worst sites) and `is_position_informative`.

### `cache_manifest.rs`

What a check against the manifest refuses and passes:

- A file whose digest differs from its entry and a file the manifest does not list are the same refusal.
- A cache without the manifest passes every check.
- A directory whose manifest is the one line a build writes before its first file is refused by name as a build left early.

### `custom_annotation.rs`

A `CustomAnnotations` value holds:

- The matched records, each with its name, the allele it applies to, its fields and its score.
- Whether the source matched a record. A `COSV` record named like one an earlier source listed under the same short name lends it the fields it lacks and is not listed again, so a source can match and list nothing.
- The summary statistics over the matched records.

A field value (`CustomFieldValue`) is text, a `FILTER` list, or undefined. The text formats print an undefined value as the empty entry, and the JSON (JavaScript Object Notation) format prints it as `null`.

Every allele of an input record carries the record's whole list. A renderer keeps the records whose allele is the row's.

### `pick.rs`

The candidates left are sorted by one category at a time. Each value (`Rank`) is compared as a number and tied as text, so a Transcript Support Level (TSL) written `007` sorts with `7` without tying it.

### `regulatory_gff.rs`

The two readers share:

- the regulatory and motif feature types;
- the type `--extended_promoters` widens;
- a record's identifier: its `ID`, else its `Name`, else the chromosome as the file spells it with its coordinates and type;
- the texts of the three warnings both readers write (an unsupported type, an extended-promoter bound that is not a whole number, two distinct records of one file sharing an identifier);
- the GFF3 attribute escapes;
- the transcription-factor list.

### `stderr.rs`

A progress line has no line end, and any other text written after one ends it with a line end first.

Once a binary calls `drop_refused_writes`, a write the stream refuses, on a device that refuses every write or a pipe whose reader has gone, is dropped. An unwritable stream therefore neither ends a run nor changes its exit status. A process that never calls `drop_refused_writes` writes as `eprint!` does, which a test harness captures.

### `vcf_header.rs`

A major version other than 4, or a value with no `<digits>.<digits>` pair, ends the run in Ensembl VEP's words. The minor version is not read, so `VCFv4.5` passes.

### `warning_hold.rs`

The items of the hold:

- `holding` runs work and returns the warnings its thread raised meanwhile.
- `offer` gives a warning to the hold of the thread raising it.
- `hand_on` gives a pool task's warnings, in order, to the hold of the thread that started the task.
- `RECORD_FIELD` is the event field (`input_record`) through which a warning names the input record it is about, carried as `Held::input_record`.

## Public API

The table lists the items a caller reaches for, by module.

How the record types serialize:

- The record types implement `serde::Serialize`.
- `Transcript`, `CachedVariation` and `CacheInfo` also derive `serde::Deserialize`.
- `InputVariant` and `TranscriptConsequence` are written and never read back. Those two are the JSON (JavaScript Object Notation) documents a dynamic-library plugin receives ([docs/developers/writing-a-plugin.md](../../docs/developers/writing-a-plugin.md#what-run-receives)).

A `TranscriptConsequence` holds a shared handle on its `Transcript`. It reads the transcript's values through accessors of the same names (`transcript_id()`, `gene_symbol()`, `biotype()`, `flags()`, `mane_select()`, ...).

| Item                                                             | Module        | What it gives a caller                                                                                                                                   |
| ---------------------------------------------------------------- | ------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `InputVariant`                                                   | `variant`     | One allele of one input record: coordinates, alleles, class, `transcript_consequences` (transcript, regulatory and motif rows alike), `intergenic_overlap` (the allele overlaps no transcript and keeps its intergenic row beside its regulatory rows), `colocated_variants`, `plugin_data`, the structural-variant fields |
| `InputVariant::new`, `InputVariant::without_allele`, `allele_pair` | `variant`   | Build a variant from a chromosome, span and allele pair; build the no-allele record of a non-variant line (`ALT` `.`) over its reference; the `reference/alt` string `new` gives `allele_string`, built from the two alleles' bytes |
| `location`, `uploaded_variation`, `variation_name`, `display_allele` | `variant` | The Location, `Uploaded_variation`, JSON `id` and Allele columns as Ensembl VEP prints them                                                                |
| `first_vcf_id`, `id_names_record`                                | `variant`     | A VCF record's name as Ensembl VEP's parser stores it (the first `;`-joined ID, `.` and `0` kept, an empty field or element none) and whether a stored name names its record in `Uploaded_variation` and as a mate stand-in (Perl-true and not `.`) |
| `VariantClass`, `classify_variant`                               | `variant`     | The sequence and structural classes with `so_term()`, `is_structural()` and `is_span_type()`                                                              |
| `ColocatedVariant`, `MatchedAllele`, `colocated_in_output_order` | `variant`     | A known variant co-located with the input record, the input and record alleles it matched (`applies_to_allele` gates a row), and Ensembl VEP's report order |
| `Consequence`, `ConsequenceList`, `Impact`                       | `consequence` | The 41 terms with `rank()`, `impact()`, `so_term()`, `so_accession()`, `from_so_term()` and `most_severe()`; `Ord` follows rank                          |
| `TranscriptConsequence`, `FeatureType`, `MotifFields`            | `consequence` | One row of annotation against a transcript, regulatory feature or motif feature. Its parts are under [Annotation rows](#annotation-rows). |
| `LofteeContext`                                                  | `consequence` | Exons, introns, coding bounds and `cds_*_NF` flags, attached by the code that builds the row to the rows `vep_effects::EffectsConfig::loftee_context` names, which the `vep` binary chooses from the loaded plugins |
| `Transcript`, `TranscriptVEFC`, `ExonCoordMapper`                | `transcript`  | The cached transcript model; `facts()` and `feature_ordinals()` compute once per transcript and are shared by every row against it                        |
| `PredictionMatrix::lookup`, `decode_prediction`, `format_prediction` | `transcript`, `prediction` | A SIFT or PolyPhen prediction for a protein position and amino acid, printed as Ensembl VEP prints the score (`0.01`, not `0.010`)       |
| `Strand`, `GenomicRange`, `parse_pos`, `normalize_chromosome`    | `coordinate`  | Strand as `1` or `-1`, one-based inclusive ranges, `POS` as Perl numifies it, `chr21` to `21` and `chrM` to `MT`                                            |
| `translate_codon_with_table`, `is_start_codon`, `is_ter_codon`, `known_table`, `module_table`, `reverse_complement` | `codon` | Amino acid for a codon under a transcript's genetic code (`X` under one that is not known), whether a codon starts or ends a translation under it, whether a table id is known (one BioPerl ships, or 26), the table BioPerl reads an id under; strand conversion of a sequence |
| `trim_alleles`, `classify_ts_tv`, `ambiguity_code`               | `allele`      | Minimised alleles with the bases trimmed from the start; transition or transversion; the IUPAC code for a base set                                        |
| `Assembly::parse`                                                | `assembly`    | `Grch37` or `Grch38` from one of its whole aliases in any case, `None` for anything else                                                                   |
| `structural_variants`, `tandem_repeat_allele_string`, `tandem_repeat_stated_bases`, `tandem_repeat_alleles_as_long_as_the_run`, `parse_ci_field` | `sv_record` | The variants of one structural record, a `<CNV:TR>` record's allele string over its reference run, the bases each of its alleles states for itself and which of its alleles are exactly as long as that run, each read from the record's `InfoFields`; a `CIPOS` or `CIEND` pair |
| `trim_sequences`, `minimise_bi_allelic`, `apply_minimal_split`   | `minimal`     | Ensembl VEP's `--minimal`: the two-sided trim of one allele pair with its span, the bi-allelic record's minimisation and the split of a multi-allelic record whose alleles trim |
| `routes_to_structural`, `written_alts`, `sv_type_string`, `sv_type_abbreviation`, `sv_so_term_and_class`, `perl_true` | `sv_routing` | The structural-path decision, the `ALT` list as Ensembl VEP reads it, the record's type string, its abbreviation and SO term, and Perl's string truth (`""` and `0` are false, every other string is true), applied to an `SVTYPE` value and to a Perl-style plugin switch such as LoFTEE's `run_splice_predictions` |
| `structural_start`, `structural_end`, `SpanClass`, `SpanError`   | `sv_span`     | A symbolic record's span and the reason Ensembl VEP would skip it                                                                                           |
| `InfoFields`, `info_field`, `info_value`, `info_value_written`   | `vcf_info`    | One record's `INFO` column, split once and read by every lookup, and single-key scans of it: a key as Ensembl VEP's hash holds it, flag, written value or absent |
| `CacheInfo`, `CachedVariation`, `ChromosomeSynonyms`             | `cache_info`, `variation`, `synonyms` | Cache metadata, a known variant from the variation cache, a chromosome name map                                                   |
| `drop_refused_writes`, `write`, `Stream`                         | `stderr`      | The process's switch for standard error, the write that follows it and a writer for a log subscriber: once a program sets the switch, a line the stream refuses is dropped where `eprint!` would panic |

The full item list with doc comments is the rustdoc, built by the `cargo doc` command under [Run it](#run-it).

### Annotation rows

A `TranscriptConsequence` is one row of annotation against a transcript, regulatory feature or motif feature. It gives a caller:

- the transcript's values through accessors on a shared handle (`for_transcript`);
- a regulatory or motif row's `feature_id` and a regulatory row's `feature_biotype`;
- `feature_overlap()` for the structural-variant overlap columns;
- `ensembl_vep_key()` for the key Ensembl VEP sorts a record's rows of one kind by:
  - a transcript's stable id with `_` and its database id;
  - a regulatory feature's stable id;
  - a motif's database id, held in `motif_db_id`;
- `structural_feature_order()` for the order of a structural variant's regulatory and motif rows: the met rank in `id_rank`, then the start and the stable id.

`FeatureType`'s `Ord` is the order a record's rows print in (transcript, regulatory, motif).

`MotifFields` carries a sequence variant's motif row's `MOTIF_NAME`, `MOTIF_POS`, `HIGH_INF_POS`, `MOTIF_SCORE_CHANGE` and `TRANSCRIPTION_FACTORS`.

## How it works

Take the VCF (Variant Call Format) line `chr21 25000100 . ACG A . . .`, a two-base deletion. It passes through these stages:

1. **Read `POS` and `INFO`.** The VCF reader in `vep-cli` hands on the text of two columns:
   - The `POS` text goes to `coordinate::parse_pos`, which accepts any spelling that names an exact integer, the way Perl numifies the column (`3e7` is a position, `30425949.5` is not).
   - The `INFO` text goes to a `vcf_info::InfoFields` view, split once by its first lookup. The view's `value("SVTYPE")` is the last `SVTYPE` as Ensembl VEP's hash would hold it.
2. **Route the line.** `sv_routing::written_alts` splits the `ALT` column as Perl's `split` does, and `sv_routing::routes_to_structural` answers whether the line is a structural record.
3. **Build the variant.** Here `REF` and `ALT` are plain `ACGT` runs, so the reader trims the shared `A`, computes the one-based inclusive span and calls `InputVariant::new`, which:
   - normalises `chr21` to `21` through `coordinate::normalize_chromosome`;
   - keeps `chr21` in `original_chr` for output;
   - builds the allele string `CG/-` through `allele_pair`;
   - classifies the pair as `VariantClass::Deletion` through `classify_variant`.
4. **Fill in the consequence rows.** The variant then reaches `vep-effects`, which:
   - reads each overlapping `Transcript` (exons, introns, the coordinate mapper and translateable sequence of its `TranscriptVEFC`, loaded by `vep-cli` from the cache);
   - takes the per-transcript facts from `Transcript::facts()` once per transcript;
   - translates reference and alternate codons through `codon::translate_codon_with_table` under the transcript's codon table;
   - pushes one `TranscriptConsequence` per transcript into `transcript_consequences`. Each carries a `ConsequenceList` of Sequence Ontology (SO) terms whose `rank()` and `impact()` follow Ensembl Variation's table.
5. **Add plugin data.** Plugins add `plugin_data` entries to the variant or to a consequence row.
6. **Write the record.** The writers finish the record through `location()`, `uploaded_variation()`, `display_allele()` and `Consequence::so_term()`.

### A symbolic record

Had the `ALT` been the symbolic `<DEL>`, `routes_to_structural` would have sent the line to `sv_record::structural_variants`, which:

- gives the record one SO term and class through `sv_routing::sv_type_abbreviation` and `sv_so_term_and_class`;
- spans each allele from `POS` + 1 through `sv_span::structural_start` and `structural_end`;
- builds a breakpoint record's own breakend and its mates.

A `<CNV:TR>` record read with a reference sequence to hand is expanded first by `sv_record::tandem_repeat_allele_string` into the explicit alleles of a sequence record.

## Related

Crates that depend on vep-core:

- [vep-io](../vep-io/README.md): readers build `InputVariant`, writers print it.
- [vep-effects](../vep-effects/README.md): fills `transcript_consequences` against `Transcript`.
- [vep-cli](../vep-cli/README.md): loads the cache into `Transcript`, `CachedVariation` and `CacheInfo`, drives the pipeline.
- [vep-builtins](../vep-builtins/README.md) and [vep-plugin](../vep-plugin/README.md): read and extend the rows.
- [vep-fasta](../vep-fasta/README.md), [vep-cache-builder](../vep-cache-builder/README.md) and [vep-cache-converter](../vep-cache-converter/README.md).

vep-core depends on no other workspace crate.

Pages:

- [docs/developers/writing-a-plugin.md](../../docs/developers/writing-a-plugin.md): the plugin interface, whose JSON documents are the serde form of `InputVariant` and `TranscriptConsequence`.
- [docs/cache-predictions.md](../../docs/cache-predictions.md): where the prediction matrices come from and how the decoder prints them.
- [docs/intended-divergences.md](../../docs/intended-divergences.md): the records Ensembl VEP drops before annotation, which `sv_routing` and `sv_record` carry under the `vep_skip` mark, and the symbolic `<CNV:TR>` reading of a record without a reference sequence.
- [docs/output-formats.md](../../docs/output-formats.md): the columns the output helpers of `InputVariant` and `Consequence` print.
- [Root README](../../README.md): what vep-rs is, the current release's figures and the documentation index.
