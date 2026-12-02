# vep-io

Input parsers and output formatters for vep-rs, a Rust reimplementation of the
Ensembl Variant Effect Predictor (VEP).

What the crate does:

- It turns one line of input into `vep_core::variant::InputVariant` values.
  The input formats are Ensembl default, region, SPDI (Sequence Position
  Deletion Insertion), genomic, transcript or protein Human Genome Variation
  Society (HGVS), and variant identifier.
- It detects an input's format from its first data line.
- It renders annotated variants as VEP's `--tab`, Variant Call Format (VCF),
  JSON (JavaScript Object Notation) and Parquet outputs through one shared
  field table.

`vep-cli` is its only dependent in the workspace, and `vep-core` is the only
sibling crate it depends on.

## Run it

```bash
cargo build -p vep-io
cargo test -p vep-io
cargo doc --no-deps -p vep-io
cargo bench -p vep-io --bench json_format_bench
```

The unit tests live beside the code in each module.

The benchmark compares these lanes:

- `format_variant_value`: the embedding path, a direct `Value`.
- `format_variant_to_string`: that value serialised to one JSON line, the work
  `format_variant` does on the command-line path.
- A synthetic serialise-then-parse round trip.

A healthy build keeps the round-trip lane materially slower than the direct
lane.

The output parity tests against Ensembl VEP's golden corpora run from
`vep-cli` (`cargo test -p vep-cli --test golden --test format_parity`). The
repository's standard commands are in [CONTRIBUTING.md](../../CONTRIBUTING.md).

## Modules

| Module | Role |
| --- | --- |
| `error` | `IoError` and its variants, listed under [Error variants](#error-variants). |
| `input` | The `InputParser` trait, `Delimiter`, `ParserContext`, `minimise_alleles` and `empty_lines_warning`. Each is described under [The `input` module](#the-input-module). |
| `input::detect` | `detect_format`: Ensembl VEP's format detection from the first data line, returning the verdict, the delimiter it split the line on and the bytes read to reach it. |
| `input::ensembl` | `EnsemblParser`: VEP's four- to six-column default format split on the context's delimiter, one variant per ALT of the allele string. Strand tokens, class words, upper-casing and the minimisation of a bi-allelic indel are as Ensembl VEP reads them. |
| `input::region` | `RegionParser`: `chr:start-end[:strand]/allele`, the allele after a `/` or a `:`, matched whole against Ensembl VEP's region expression. Its rules are under [Region input](#region-input). |
| `input::spdi` | `SpdiParser`: `sequence:position:deletion:insertion`, the position 0-based, the deletion written as bases or as a length and the insertion as bases. Its rules are under [SPDI input](#spdi-input). |
| `input::hgvs` | `HgvsParser`: HGVS notation resolved against the context's reference sequence as Ensembl VEP resolves it through its database. The notations it reads are under [HGVS input](#hgvs-input). |
| `input::id` | `IdParser`: one variant identifier per line, whitespace removed, the list read whole. Its methods and warnings are under [Identifier input](#identifier-input). |
| `output` | The `OutputFormatter` trait: `write_header`, `format_variant`, `format_record` (every allele split from one input record together), `format_record_bytes` (the same lines as bytes, for a format that writes input bytes back) and `finish`. |
| `output::fields` | The field table every text format shares. Its contents are under [The field table](#the-field-table). |
| `output::frequency` | The allele frequency fields of a row (`AF`, the 1000 Genomes and gnomAD population columns, `MAX_AF` and `MAX_AF_POPS`), filled from a record's co-located variants as Ensembl VEP fills them. |
| `output::tab` | `TabOutputFormatter` and `render_tab_record`: the default columns, then the active flag fields, then plugin fields, each as its own column, `-` where a value is absent. |
| `output::vcf_output` | `VcfOutputFormatter`: the input line, or the line `to_vcf_record` builds for a non-VCF input, with one CSQ entry per row, VEP's escaping, an earlier CSQ entry replaced, and the header block built from the input's own header lines. |
| `output::json` | `JsonOutputFormatter`: one JSON Lines object per record, keys lowercased and renamed as VEP renames them, numeric-looking values emitted as numbers except for identifier keys. |
| `output::parquet` | `ParquetOutputFormatter`, `RowBatchBuilder` and `ParquetDirectoryWriter`: the typed schema, the Arrow batches of each record's rows, and the writer of the output directory's parts and manifest. The schema, the cells and the read-back are under [Parquet output](#parquet-output). |

The format specifications, with headers and examples, are in
[docs/output-formats.md](../../docs/output-formats.md).

## How it works

This section follows one record through the crate. Take the Ensembl-format
line `21 25000100 25000100 A/G/T 1 rs123` (one record, two ALT alleles).

### Step 1: parse the line

`EnsemblParser::next_variant` splits the columns on the context's delimiter,
upper-cases the allele string and reads the strand. It yields two
`InputVariant` values in ALT order, `allele_index` 0 and 1. Both are marked
`minimised` because the site is multi-allelic, and both carry `rs123` as the
record's name.

The parser reads a line by these rules:

- **Strand.** A token holding a `-`, as `-` and `-1` do, is reverse. Any other
  token, or none, is forward.
- **Un-minimised indel.** A bi-allelic indel written un-minimised
  (`21 100 101 AC/A`) is trimmed to `C/-` at 101 as Ensembl VEP trims it.
- **Structural variant.** An allele column without a `/` (`DUP`) is a
  structural variant over the line's span.

A VCF record follows the same path through the `vep-cli` crate's line parser.

### Step 2: annotate

Annotation happens outside this crate, and the two variants return as one
record slice.

### Step 3: order the rows

`OutputFormatter::format_record` receives that slice. `fields::record_rows`
orders the rows by feature kind (transcript, regulatory, motif). Each kind is
feature-major and allele-minor (ALT order). `record_rows` then adds one
intergenic row per allele that overlapped no transcript.

The feature order is by the key Ensembl VEP sorts its features under,
`TranscriptConsequence::ensembl_vep_key`:

- a transcript's stable id with `_` and its database id
- a regulatory feature's stable id
- a motif's database id

Some records take another order:

- **Structural variant.** A structural variant's regulatory and motif rows
  take `TranscriptConsequence::structural_feature_order` instead: the loader's
  met rank in `id_rank`, then the start and the stable id. The rank is the
  order the source lists the features: the `--regulatory_gff` files' record
  order, or a converted cache's listing order.
- **Per-gene pick.** A record that `--per_gene` or `--pick_allele_gene`
  reduced (`InputVariant::per_gene_pick`) lists its transcript rows after its
  regulatory and motif rows.
- **Split allele.** Under `--minimal` the feature rows of a split allele after
  the first sort behind the allele's trimmed string and `_`, the prefix Ensembl
  VEP's rejoin keys them by. Its intergenic row keeps ALT order.

### Step 4: answer each column

`fields::write_field_value` answers every column name from the row as bytes,
and `fields::field_value` collects them into a `String`. A plugin's value comes
first where the plugin wrote the name, the table's otherwise.

### Step 5: render each format

Each formatter writes the rows in its own way:

- **Tab.** The tab formatter prints each column with `-` for an absent value,
  as lines through `format_record` or as bytes through
  `tab::render_tab_record`.
- **VCF.** The VCF formatter folds every row into a `|`-joined CSQ entry (the
  INFO key VEP uses for its annotations). It joins the entries with `,` and
  appends `CSQ=...` to the record's own INFO column. That record's line
  depends on the input:
  - A VCF input's line is written as Ensembl VEP stores it, each column the
    bytes it was read from.
  - Any other input's line is built as Ensembl VEP's `to_VCF_record` builds
    it (`output::vcf_output::to_vcf_record`). The anchor base before an indel
    comes from the run's reference or is `N`. Reverse-strand alleles are
    reverse-complemented. A structural class is written as `<DEL>` with
    `END=`.
- **JSON.** The JSON formatter buckets the rows into `transcript_consequences`
  and its sibling arrays under VEP's lowercased, renamed keys.
- **Parquet.** The Parquet formatter types one row per (allele, consequence)
  into Arrow columns. `contig_index`, `chrom`, `pos`, `end`, `ref` and `alt`
  come ahead of the `--tab` columns. The Parquet directory writer encodes the
  batches, in input order, into the parts of one output directory with sorted
  row groups, Bloom filters and a manifest, with no external converter.

### How the `vep` binary uses the crate

- **VCF input.** The `vep` binary reads VCF through its own line parser in
  `vep-cli`, which keeps the input's header lines for VCF output passthrough.
  This crate has no VCF parser of its own.
- **The crate's parsers.** The Ensembl, region, SPDI, HGVS and identifier
  parsers are the ones the binary runs. The identifier parser yields the
  mappings its caller resolved from the cache's variation files (`vep-cli`'s
  `variation_name_index`), one record per mapping.
- **The default text format.** VEP's default text format has no formatter
  struct here. `vep-cli` renders its rows from this crate's field table
  (`record_rows_into`, `extra_keys_with`, `plugin_names_a_fixed_column`,
  `write_field_value`, `write_terms`, `write_versioned_id`) and takes its
  header from `default_format_header`.

## Module details

### Error variants

`IoError` has these variants:

| Variant | Meaning |
| --- | --- |
| `Io` | An underlying I/O error. |
| `VcfParse` | A parse failure of the Ensembl parser, and the JSON formatter's serialisation failure. |
| `SkippedLine` | A line Ensembl VEP's parser warns about and reads past, the warning's text as the message. |
| `Unsupported` | Input refused by design, the reason as the whole message. An HGVS notation read without a reference FASTA is such input. |
| `CacheUnreadable` | A transcript cache an input names a record in but a lookup cannot read, the message ending in the cache's own refusal. The run stops and prints it under the `cache` component. |
| `Parquet` | A Parquet file that cannot be written or read, the encoder's or decoder's reason after a `Parquet:` prefix as the message. |

### The `input` module

The `InputParser` trait has these methods:

| Method | What it gives |
| --- | --- |
| `next_variant` | One `InputVariant` per ALT allele, and `None` at end of input. |
| `take_empty_lines` | The empty lines read past. |
| `take_warnings` | The warnings the parser raised, in order. |
| `record_line_number` | The line number of the record last yielded, from a parser whose format counts its lines other than by records read. |

The module also holds:

| Item | Role |
| --- | --- |
| `Delimiter` | The column delimiter as `--delimiter` names it or detection chooses it. |
| `ParserContext` | The delimiter, the run's reference through the `ReferenceSequence` trait, synonyms, `--max_sv_size`, the annotation source's chromosomes and its transcripts through the `TranscriptSource` trait. |
| `minimise_alleles` | The minimisation of a bi-allelic indel. |
| `empty_lines_warning` | The text `skip_empty_lines` warns a run of empty lines with. |

### Region input

The rules of `RegionParser`:

- The strand is `:1`, `:+1` or `:-1`.
- The reference allele is `N` per base of the span for the run's reference
  lookup, `-` for an insertion.
- A word outside `ACGTN-` names a structural class.
- A line outside the expression or a class the table lacks is a `SkippedLine`.

### SPDI input

The rules of `SpdiParser`:

- The reference allele is checked against or read from the context's
  reference.
- The sequence name resolves to the source's chromosome through its synonyms.
- A refused notation is a `SkippedLine` carrying Ensembl VEP's text, as is a
  record whose minimised span exceeds `--max_sv_size`.

### HGVS input

The submodules of `input::hgvs` read these notations:

| Submodule | Notation | How it is read |
| --- | --- | --- |
| `input::hgvs::genomic` | `g.` and `m.` | The shapes substitution, `del`, `dup`, `delins`, `ins`, `inv` and `=`, with the genome's bases, the reference check and `--lookup_ref`. |
| `input::hgvs::transcript` | `c.` and `n.` | On the transcript the context's `TranscriptSource` finds by stable id or, through Ensembl VEP's pick order, by gene name. The position is placed through the transcript's exon mapper, and the transcript's strand is kept. |
| `input::hgvs::protein` | `p.` | On the transcript found by translation id, by transcript id or by gene name (every transcript of the gene tried in turn). The residue change becomes the one shortest nucleotide path to it (a substitution or `delins`) or the deletion of its codons. |

A notation Ensembl VEP's resolver refuses, an `r.` notation among them, or
`validate_vf` skips is a `SkippedLine` carrying its text.

### Identifier input

The methods and warnings of `IdParser`:

- `names` is for the caller to resolve, and `supply_mappings` is for it to
  hand back one `NameMapping` list per name.
- A name without a mapping is a `No variant found` warning.
- A run of empty lines is `skip_empty_lines`'s warning.
- Both warnings come through `take_warnings`.
- The empty lines are numbered as Ensembl VEP counts the list's lines.

### The field table

`output::fields` is the field table every text format shares. It holds:

- the thirteen default columns
- the flag-to-field order
- header descriptions
- `record_rows` ordering
- `write_field_value` and its `String` collector `field_value`
- the `Extra` column keys
- the default and tab headers and the VCF `##VEP=` meta line
- the `--custom` sources' keys (`<short_name>`, `<short_name>_<field>`,
  `<short_name>_<stat>`), their header lines and their values, a field a
  record leaves undefined printed as the empty entry

The field groups that `--symbol`, `--hgvs`, `--af` and the other boolean flags
switch on are listed once, in VEP's order, in `output::fields`. A group's
fields appear only when its flag is set, and the `user` group (`IMPACT`,
`DISTANCE`, `STRAND`, `FLAGS`) is always on.

A field a loaded plugin declares is a column of the output whatever the flags
(`FieldOptions::plugin_fields`, `field_is_produced`). Where its name is a group
field's (a `TSL` or `APPRIS` column a run selects through dbNSFP), the plugin's
value prints over the table's. A row the plugin left unwritten keeps the
table's value under the flag alone.

A plugin field that carries a list, `SpliceVault_top_events` alone
(`fields::plugin_value_is_a_list`), holds its elements `|`-separated
(`fields::PLUGIN_LIST_SEPARATOR`). Every writer but the JSON one joins them
with its format's list separator, as it joins the table's lists, and the JSON
formatter reads the elements.

### Parquet output

The typed schema of `ParquetOutputFormatter`:

- The schema is `KEY_COLUMNS` then the tab columns.
- It holds a `ColumnType` per tab column with its `parse_cell` and
  `to_tab_text` cell contract.
- A field a plugin or a `--custom` source declares is stored as a string, and
  every other column under `column_type(name)`.
- A tab column named as a key column is stored as `tab_<name>`
  (`stored_column_name`, with `tab_column_name` its inverse).
- A tab column whose name an earlier column carries in other letters is stored
  behind `tab_` too (`stored_column_names`). No two fields therefore share a
  name in any letter case.
- The schema's metadata states the tab columns' own names under
  `TAB_COLUMNS_KEY`, which every part's footer carries.

The cells and the read-back:

- A `-` is NULL except in `ref`, `alt` and the allele columns
  `fields::dash_is_a_value` names, where a dash is a real allele.
- `tab_rows` reads an output back, part by part, as `--tab` lines.
- `tab_column_types` names each tab column of an output with the type it is
  stored under.

## Public API

### Input

| Item | Description |
| --- | --- |
| `InputParser::next_variant` | The one method every parser implements. |
| `detect::detect_format(reader)` | The format of the first data line and the bytes read to find it, for the caller to replay. |
| `EnsemblParser::new(reader, &context)`, `SpdiParser::new(reader, &context)`, `RegionParser::new(reader, &context)`, `HgvsParser::new(reader, &context, lookup_ref)` | Line parsers over any `BufRead`. Blank lines are skipped, and so are `#` lines except by the SPDI parser, which reads them as Ensembl VEP's does. |
| `IdParser::read(reader)` | The identifier list read whole. |
| `IdParser::names` | The list's names. |
| `IdParser::supply_mappings` | The resolved mappings handed back before the first `next_variant`. |
| `IdParser::attempted_line` | The line of the name whose mapping was last built, for a skip warning to quote. |
| `Delimiter::from_flag` | The `--delimiter` value as a pattern: a tab, a space, a run of spaces, `\s+`, literal text, or a regular expression split by the caller's compiled splitter. |
| `ParserContext` | What the parsers share. |

### Output

| Item | Description |
| --- | --- |
| `OutputFormatter` | `write_header`, `format_variant`, `format_record`, `format_record_bytes`, `finish`. The default `format_record` formats each allele on its own. |
| `fields::FieldOptions` | One `bool` per field group, mirroring the command-line flags, plus `no_escape` (HGVSp keeps `=` instead of `%3D`). `set_plugin_fields` records the fields the loaded plugins declare, and each formatter's `new` calls it on the plugin list it is given, so a caller passes the list once. |
| `fields::ExtraFieldsPlan::new(options)` | The row-invariant part of the `Extra` column, computed once per run. |
| `fields::flag_fields` | The active optional fields in VEP's order. |
| `fields::field_description` | VEP's description of a field for the header blocks. |
| `fields::record_rows`, `fields::record_rows_into` | The rows one input record produces, in VEP's order. The `_into` form reuses a caller-owned vector. |
| `fields::field_value(field, variant, tc, options, sep)` | The value of one named field for one row, `sep` joining list values (`,` in text formats, `&` inside a CSQ entry). |
| `fields::write_field_value(out, field, variant, tc, options, sep)` | The same value appended to an output vector, nothing when the field is absent on the row. `field_value` collects it. |
| `fields::write_terms(out, terms, vocabulary)` | Consequence terms `,`-joined in the configured vocabulary. |
| `fields::write_versioned_id(out, id, version, flag)` | A stable id with `.<version>` appended when the flag asks for it. |
| `tab::render_tab_record(out, record, &formatter, rows)` | One record's tab lines appended as bytes, each column through `write_field_value`. `format_record` returns the same lines. |
| `fields::extra_keys`, `fields::extra_keys_with` | The `Extra` keys of a row: active flag fields first, then overlap and plugin keys alphabetically. A plugin key named as one of the thirteen columns is left out, since it prints in that column (`plugin_names_a_fixed_column` tells a renderer which rows carry one). |
| `fields::default_format_header`, `fields::tab_header` | The `##` header lines and the `#`-prefixed column line of the default and tab formats. |
| `fields::tab_columns` | The tab format's column list. |
| `fields::vcf_vep_meta_line` | The `##VEP=` meta line with version, time, cache directory, API module versions and source versions. |
| `fields::custom_headers` | The `--custom` sources' header lines (`CustomSourceInfo` per source, in `FieldOptions::custom_sources`). |
| `fields::custom_field_names` | The `--custom` sources' keys in header order (the tab, VCF and Parquet columns after the plugin columns). |
| `fields::custom_extra_keys` | Every `--custom` key a default-format row can carry. |
| `fields::custom_key_present` | Whether a row holds a `--custom` key. |
| `TabOutputFormatter::new(options, plugin_fields, selected_fields, header_lines, no_headers)` | `selected_fields` is the `--fields` list, which replaces the columns. `columns()` returns the output order. |
| `VcfOutputFormatter::new(info_field_name, options, plugin_headers, selected_fields)` | `plugin_headers` pairs each plugin field with its header description. `with_run_info` sets the cache and command line the meta lines carry, and `header_lines(input_headers)` builds the header block. |
| `JsonOutputFormatter::new(options, plugin_fields, assembly)` | `format_record_value` builds the `serde_json::Value` without a string round trip. `format_variant_value` treats one allele as a whole record. |
| `ParquetOutputFormatter::new(options, plugin_fields, contig_order)` | `contig_order` is the chromosome list `contig_index` ranks. Its schema is under [Parquet output](#parquet-output). |
| `RowBatchBuilder::new(formatter)` | Collects records into a `RowBatch` (the rows of one chunk with each row's input position). |
| `ParquetDirectoryWriter::create(dir, formatter, kv_metadata, order, partition)` | Encodes the batches `write` queues into the directory's parts. `close()` writes the last part and the manifest. |
| `IoError` | The crate's error type, re-exported at the root with `InputParser` and `OutputFormatter`. |

The flags behind `FieldOptions` are documented in
[docs/cli/output-control.md](../../docs/cli/output-control.md). The input
formats and their selection are in the CLI reference's
[Input](../../docs/cli/input-output.md#input) section.

## Related

- [vep-core](../vep-core/README.md): `InputVariant`, `TranscriptConsequence`,
  coordinate parsing, structural-variant routing and record construction, the
  cache info the headers print.
- [vep-cli](../vep-cli/README.md): the `vep` binary, which selects the parser
  and formatter from its flags, renders the default format from this crate's
  field table and drives the Parquet writer from its pipeline.
- [docs/output-formats.md](../../docs/output-formats.md): the five output formats,
  their headers, row order and parity with Ensembl VEP.
- [docs/cli-reference.md](../../docs/cli-reference.md): every flag, including the
  input and output selection.
- [docs/intended-divergences.md](../../docs/intended-divergences.md): where the
  output differs from Ensembl VEP on purpose.
- [Root README](../../README.md): installation, quick start and the published
  concordance figures.
