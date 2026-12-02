# vep-formats-compare

Compares a candidate's output with Ensembl VEP's in one output format, every field verbatim.
`scripts/concordance/feature_oracle.sh` runs it on each case.

## When to use it

The tool is the format comparator of the comparison oracle. It has three modes and one further
command:

- **Comparison.** One Ensembl VEP output against a candidate's in one output format: every
  row, CSQ entry and JSON object, every field verbatim. The documented divergence classes a
  comparison names are set aside and counted.
- **`--self-parity`.** One engine's formats against each other.
- **`--warnings`.** Two engines' warnings files against each other.
- **`field-class`.** One field class is asked about differing fields.

[Harness](#harness) says which build the runner uses.

## The command

```text
vep-formats-compare --format {default,tab,vcf,json,parquet,recoder} --expected FILE \
    --actual FILE [--input VCF] [--manifest JSON] [--masks CLASSES] \
    [--reference-release {115.2,116.2,116.3}] [--report JSON] [options]
vep-formats-compare --self-parity --default FILE --tab FILE --vcf FILE --json FILE \
    [--parquet PATH] [--input VCF] [--report JSON]
vep-formats-compare --warnings --expected FILE --actual FILE [--expected-skipped FILE] \
    [--actual-skipped FILE] [--masks CLASSES] [--reference-release {115.2,116.2,116.3}] \
    [--report JSON]
vep-formats-compare field-class --class CLASS --questions FILE --answers FILE \
    [--spliceai-table FILE]... [--reference-fasta FILE] [--json-cache DIR]
```

`--help` lists every option with what it reads:

- the manifest's run: `--run` and `--reference-sequence`;
- `--keep-only`, `--floors`, `--field-pairs`, `--unordered` and `--examples`;
- the files a class reads beside the two outputs: `--nearest-sites`, `--json-cache`,
  `--reference-fasta`, `--gwas-catalog`, `--revel-table` with `--revel-no-match`,
  `--spliceai-table` and `--utrannotator-sweep`.

An option is accepted as `--flag value`, `--flag=value` and an unambiguous prefix.
[Build and test](#build-and-test) gives the build command.

## Inputs and outputs

A comparison reads these files, beside the files a class reads:

| Option | What it names | How it is read |
| --- | --- | --- |
| `--expected` | The Ensembl VEP output, the reference. | In the format `--format` names, as a stream or whole. |
| `--actual` | The candidate's output. | In the same format, the same way. |
| `--input` | The input both outputs annotate. | As a stream, plain or gzip. |
| `--manifest` | The corpus manifest. | For the run that `--input` and `--run` select. |

A run writes these:

| Output | Where | What it holds |
| --- | --- | --- |
| The report | The file `--report` names. | One JSON report. |
| The verdict | The standard output. | `<format or mode>: green` or `red`, then one indented line a reason. |
| An error | The standard error. | One line, or the usage text and the parser's message. |
| The exit code | | 0, 1 or 2. |

The [Contract](#contract) states the rules of each.

## Contract

### The report and the verdict

A run writes one JSON report to `--report`, when the option names a file. It then writes its
verdict on the standard output: `<format or mode>: green` or `red`, followed by one indented
line a reason.

Nothing is written, to the report or to a standard stream, before the whole report exists. The
report is ASCII with one space of indentation a level, its members in the order they were set.

### Exit codes

| Exit code | When |
| --- | --- |
| 0 | A green verdict. |
| 1 | A red verdict. |
| 2 | A refused command line, an unreadable or malformed input, or a report that cannot be written. |

Each case of exit code 2 writes one line on the standard error:
`ERROR: [compare_vep_formats] <detail>`, or the usage text and the parser's message.

A malformed input that no reading of the comparison expects ends the run with the same line
and exit code 1, and no report.

### Entries and their keys

What an entry is, and what its key holds, depends on the format:

| Format | An entry | Its key holds |
| --- | --- | --- |
| Default, tab | One row. | The Location. |
| VCF | One CSQ entry or record line. | The input record's ordinal. |
| JSON | One consequence object or record object. | The input record's ordinal. |

Every key also holds the allele, the feature and the feature type, with a counter on exact
duplicates. The entries of one key are compared field by field.

A VCF line names its input record by its first five columns, and a JSON object by the first
five columns of its `input`. A line or object that names no line of `--input` is keyed by its
own ordinal in its output, counted over the data lines of a VCF output and over every line of
a JSON output. The VCF format of an input that is not a VCF writes such lines.

### Manifest items

A manifest item is looked up by an entry's Location, then by its input record's ordinal.

An item whose candidate sets hold the reference's own set beside another documents a key
several records share. A row of that key on which the candidate writes the reference's set is
compared like any other.

A `field_divergences` item that states `rows_alike` documents a field on such a key and
consequence set:

- A row of it on which both outputs print one value of the field is compared like any other.
- A row whose two values differ is held to the item's `vep_rs`.

An item without `rows_alike` holds every row of its key.

The number `rows_alike` states is the count of the rows alike. It is taken over the rows of
the item's Location in the default and tab formats, and over the entries of its records in the
VCF and JSON formats. An item whose count is another number is a stale line,
`<key>: field <name> documents <n> rows alike, <m> are`. The key of that line is the item's
Location, Allele and Feature between `|`. An item whose key no compared row reaches with the
field is held to no count.

Where `--input` is an input no run of the manifest names, the lists number another input's
records and no item is looked up by ordinal. Where the outputs hold an entry and none has a
Location or an ordinal an item is looked up by, no item meets a row and the items are left out
of `masks.applied`. A built-in class then takes a row from the row's own cells and counts it
once, and a class the manifest alone carries sets nothing aside.

### Reasons for a red verdict

Any reason is a red verdict. A reason is one of these:

- an entry on one side only;
- a field that differs after the masks and field pairs;
- a divergence the manifest documents that no entry shows;
- the shared entries standing in another order (unless `--unordered`);
- a floor that is not met.

### Masks

A class named under `--masks` is applied from one of two sources:

- the corpus manifest (`--manifest`, whose run `--input` and `--run` select);
- for a built-in class, the rows alone and the files the class reads.

One built-in class, `dbnsfp_mitochondrial_record_named_m`, reads the manifest as well, for its
assembly and the columns its run hands dbNSFP.

Every entry or field set aside is counted in the report under `masks.applied`. A requested
class that set nothing aside is listed under `masks.unused`.

### The reference release

`--reference-release` names the Ensembl VEP release that wrote the reference output: `115.2`,
`116.2` or `116.3`. Without the option it is `116.3`.

A class whose defect Ensembl VEP corrects is applied under a release before the one that
corrects it and under no other. Under the correcting release and every later one, the class is
taken out of the classes `--masks` names before the manifest or a rule reads them. Then:

- a row or field it would set aside is a difference;
- a manifest's items under it are those of a class `--masks` does not name;
- the report names the class under `masks.corrected` with the release that corrects its
  defect.

The report of a run that names no such class lacks the member `masks.corrected`.

`data/classes.tsv` states that release in its column `CORRECTED_IN`: `116.3` for
`frequency_filter_zero_value` and `frequency_filter_allele_key_order`. The warnings mode takes
the option beside `--masks`, and its report lists the classes it applied alone.

### The two outputs are streams

In the default, tab, VCF and JSON formats each output is read twice, in blocks cut at line
ends, and never held whole.

A record group is every data line of one side that shares a key:

| Format | Key of a record group |
| --- | --- |
| Default and tab | A Location. |
| VCF | The first five columns of a VCF line. |
| JSON | The first five columns of a JSON object's `input` text. |

The first reading keeps one small row a run of lines of one group and one 128-bit digest a
group.

A group is kept back where its lines give the same entries in the same order on both sides and
nothing forces it. A kept-back group adds its entries to the counts, its fields to the
populated columns and its place to the order of the shared keys. Its lines are never parsed
into entries.

The same entries means the same text in every format but JSON:

- JSON objects are read member by member, so that two lines whose members stand in another
  order are one form.
- JSON numbers are read as values, so that a fraction or an exponent spelt two ways is one
  form, while a whole number against the same value with a fraction is two.

The second reading counts the populated fields of the kept-back lines. It hands every other
group, in file order, to the comparison of entries.

### Forced groups and digests

Three readings force a group whatever its text:

- a key the manifest documents (its staleness is checked on equal values too);
- `regulatory_feature_rows` (reference rows are dropped before the comparison);
- `conservation_short_name_spelling` (the reference text is rewritten).

In the VCF and JSON formats the lines of one key name the input's lines of that key in order.
A group of more lines than the input holds of its key is handed over.

A digest only routes. Where the kept-back lines stand in one order on both sides, their text
is held against the other side's as it streams by. A group whose text differs after all is
handed over, and one line on the standard error says how often the outputs were read again for
it.

Under `--unordered` the kept-back lines of two outputs whose groups stand in different orders
pass each other, and the digests alone settle those groups.

### A Parquet comparison as a stream

A Parquet comparison is read through the same stream:

1. Each side is written as its canonical form ([A Parquet output](#a-parquet-output), below),
   with the rows in the side's own order, a few thousand rows at a time.
2. The two texts are read as two tab outputs whose order is not read. A record group that both
   sides hold line for line is never held or parsed, whatever its place in either side.
3. The groups handed over are put in the byte order of their lines before they are parsed.
   That is the order the sorted canonical form has them in, so the report is the one the whole
   outputs give.

Each side is written once a reading, by one thread, and no file is written.

### Outputs compared whole

The outputs are compared whole in these cases:

- in the recoder format;
- under `--keep-only`;
- under `individual_allele_order`;
- in the default and tab formats, under a class that reads across records
  (`reference_skipped_record`, `breakend_mate_local_read`, `bnd_own_chromosome_rows_lost`);
- under a JSON floor on a field whose name holds a dot or on a column no single line holds;
- in the two other modes.

A Parquet comparison compares them whole as well in these cases:

- where the reference is refused;
- where a tab reference's or a tab candidate's column line follows a data line;
- where a row of either side holds a line end;
- where a row of a Parquet side opens with `#`.

In the VCF and JSON formats the three classes that read across records hand over the groups of
the input records they can touch and stream the rest. Those records are:

- a record on a skip route;
- a breakend (a bracket, `<BND>`, a single breakend or `SVTYPE=BND`);
- every record whose span lies within two bases of one of those.

`VEP_FORMATS_COMPARE_WHOLE=1` compares the whole outputs in every format. Both paths write the
same report, the same standard output and the same exit code, but for the one input
[Bounds](#bounds) names.

### The input

`--input` is read as a stream, plain or gzip. Of each data line the comparison keeps the part
it reads:

- the line up to its fifth column, lengthened to the end of its fifth white-space field where
  that field ends later;
- the whole line where it has fewer than five columns.

The structural-variant classes read the file themselves, INFO column included. They read a
gzip file as GNU gzip's `zcat` writes it: up to the first zero byte after a member, and no
member whose header checksum is not the header's or whose header carries the encryption flag
or a reserved flag.

A comparison under such a class whose two readings of the input count different numbers of
records is refused with exit code 2.

### Floors

`--floors COL=MIN,...` asks that the populated count of column `COL` reach `MIN` on both
sides. The populated count is the column's entries with a value other than `-`. `COL` is the
default-format name in every format.

In the JSON format the count is taken under the column's JSON key:

- the name in lower case, renamed as the JSON output renames it;
- SIFT and PolyPhen under either of their two keys;
- a position under either of its start and end keys.

A column outside Ensembl VEP's own that no entry of either side carries under that key is
counted under the key of the same name inside a plugin's object.

A column with no row count in the JSON format has no floor there and is listed under
`floors_not_applicable`. Such a column is a record-level column, `Feature_type`, `Extra` or a
custom source's column.

In the tab and VCF formats a floor on a column that neither header declares is not applicable
in the same way. A column one header declares and the other does not stays a difference of the
field comparison.

Under `conservation_short_name_spelling` a floor spelt with the misspelt key is read under the
renamed one.

### A Parquet output

A Parquet output is a file, a directory of part files or a directory of `chrom=<c>/`
directories of them. It is read column by column and written as tab rows. The key columns lead
every file and the columns after them are the tab columns, one the writer stored behind `tab_`
(a name an earlier column carries in any letter case) under the name the file's footer states
under `tab_columns`, each cell as below.

| Stored cell | Written as |
| --- | --- |
| A NULL cell | `-` |
| A string | As stored. |
| An integer | In decimal. |
| A double | The shortest decimal that reads back. |
| A list | `,`-joined. |
| A struct of positions | `start`, `start-end` or `-`, then `/total`. |

Both sides are brought to the canonical form (every number in its shortest text) and compared
as a multiset of rows. The comparison of the whole outputs sorts the rows of each side.

A column the Parquet output stores as strings is no number column whatever its name. The
output stores a field a plugin or a `--custom` source declares that way. The cells of such a
column are compared as stored and as the tab output writes them.

A cell of a number column that is no number of its type stays as written, so a NULL in its
place is a difference.

Pages are read uncompressed and under snappy, gzip, brotli, LZ4 and ZSTD. These are the
comparator's error:

- a file under LZO;
- a stored type outside those cells (binary, date, time, timestamp, decimal, a list of lists
  or of structs, a map);
- a damaged file.

### Text

An output, an input or a side table whose name ends in `.gz` is read through gzip. Every member
of the file is read, and zero bytes after a member are padding.

Text is UTF-8, and a line ends at `\n`, `\r\n` or a lone `\r`. An argument that is not UTF-8
names its file by its bytes and is printed with each such byte escaped.

### Bounds

A whole number is held in 64 bits, in 128 by the structural-variant classes. By where it is
read, a longer one is the comparator's error, the end of the run, no number, or the nearest
value held. A function that reads only a number's digits, its sign or its being zero stays
exact at any length.

The lines of a kept-back group are never parsed into entries. So a longer whole number in a
group that both outputs write alike can be passed over as the outputs stream by, where the
comparison of the whole outputs is refused. A VCF line whose position is longer than 18
characters is handed over, and both paths refuse it.

A JSON string that holds half a surrogate pair is refused, as is a JSON value nested deeper
than 81,578 levels.

The usage and the help are laid out at 80 columns under the program's own name, whatever the
terminal's width and colours. A refused command line is worded as CPython 3.14's `argparse`
words it.

### The class data file

`data/classes.tsv` is the tool's class tables as one tab-separated file. A program outside the
tool reads it by its path to hold its own lists of class names to the tool's.

The first line names the columns. Every other line is one name and has as many cells as the
first line. The first column, `class`, is the name, a class's but for one row, and a name
stands on one line.

Every other column but the last is one table of the comparison under the table's name:
`FIELD_CLASSES`, `REGISTRY_CLASSES`, `TERM_PAIR_CLASSES`, `RECODER_MASKS`,
`PLUGIN_WARNING_CLASSES`, `WARNING_TEXT_CLASSES`, `INTRON_GAP_CLASSES`, `DOWNSTREAM_CLASSES`,
`TRANSCRIPT_READING_CLASSES`, `STRUCTURAL_VARIANT_CLASSES`, `CACHE_READING_CLASSES`,
`MANIFEST_CLASSES`, `RECORD_DROPPING_CLASSES`, `RECORD_READING_CLASSES`,
`ALLELE_READING_CLASSES`, `SIBLING_ALLELE_CLASSES`, `TERM_PAIR_FOLLOWING_CLASSES`,
`RECORD_REFERENCE_CLASSES`, `FRONT_END_WHOLE_CLASSES` and `RECODER_CORPUS_MASKS`.

A cell of a table's column is empty where the class is not in the table. Otherwise it holds
the class's place in the table, counted from 0 in the table's own order.

A table that gives each of its classes a value has that value in the column after its own:

| Column | Its value |
| --- | --- |
| `FIELD_CLASSES.values` | The field-name patterns the class reads, comma-joined. |
| `RECODER_MASKS.values` | The prefixes the class drops, comma-joined. |
| `PLUGIN_WARNING_CLASSES.value` | The warning's text. |

The last column, `CORRECTED_IN`, holds no place. Its cell is the first Ensembl VEP release
that corrects the defect the row's class sets aside, and is empty for a class no release
corrects.

The places say which rows are which classes:

- The classes of the corrected behaviours are the rows with a place in `REGISTRY_CLASSES`,
  `FIELD_CLASSES`, `PLUGIN_WARNING_CLASSES` or `MANIFEST_CLASSES`.
- The classes the `masks` of a recoder corpus may carry are the rows with a place in
  `RECODER_CORPUS_MASKS`, the one column of places that is no table of the comparison.
- A row with no place in any table is a class the comparison names outside its tables, but
  for one. `second_expected_divergence` is no class: it is the manifest member under which an
  item names its second class.

### Lists held to the class data file

`scripts/concordance/feature_oracle.sh` lists the built-in classes and the classes that read
the input, and its test holds both lists to `data/classes.tsv`. Its list of built-in classes
leaves out `dbnsfp_mitochondrial_record_named_m`, which accepts nothing without a manifest. So
a case that names the class needs a manifest.json beside its input.

`tools/vep-plugin-pairs` holds the rules of the classes
`scripts/concordance/plugin_class_table.tsv` names, with the fields of each class in its
`data/field_classes.tsv`. `tools/vep-plugin-pairs/tests/twin_class_data.rs` holds that file to
`data/classes.tsv` for the classes both carry, so a change to such a class edits both tools.

### The cache class file

`data/json_cache_classes.tsv` names the classes whose rules read the candidate's JSON cache.
It holds one line a class, with the side table a comparison builds from `--json-cache` where
`--masks` names the class. The side table is `structural_variants`, `sequence_edges`,
`partial_codon_models`, `length_edits`, `codon_tables`, `downstream_sequences`,
`transcript_edges`, `intron_ends` or `splice_windows`.

What a run builds of them:

- The command line decides from this file which of the last eight it builds, `sequence_edges`
  beside `--reference-fasta` alone.
- For the classes of `TRANSCRIPT_READING_CLASSES`, which the file lists under
  `downstream_sequences`, it builds `partial_codon_models` as well.
- The structural-variant comparator is built where the masks name a class of
  `STRUCTURAL_VARIANT_CLASSES`. It refuses a run without a cache for the two classes this file
  lists under `structural_variants`, which are the `CACHE_READING_CLASSES` column of the class
  data file.
- A comparison of the recoder format builds `sequence_edges`, `transcript_edges` and
  `intron_ends` alone.

`scripts/concordance/feature_oracle.sh` lists the classes it hands the cache, and its test
holds those lists to this file.

Two classes for which a comparison opens the cache have no line:

- `spliceai_multi_entry_cell`, whose score table reads the cache on `--spliceai-table`
  whatever the masks name;
- `reference_skipped_record`, for which the structural-variant comparator opens a cache it is
  given and asks nothing of it.

A class whose rule reads the cache gets its line here and its name in the runner's list in one
change. `tests/json_cache_classes.rs` fails on a class the command line opens the cache for
and the file lacks.

### The `field-class` command

A command line whose first argument is `field-class` asks one field class about differing
fields. It is for a program that classifies the differences of two default-format outputs
itself:

```text
vep-formats-compare field-class --class CLASS --questions IN --answers OUT
```

The command line also carries the options the class reads. Anywhere but first, `field-class`
is an argument of the comparison.

`IN` holds one question a line. Its columns are separated by tabs and stand in this order:

1. the row's Location, Allele and Feature;
2. the name of the differing field;
3. the reference's value and the candidate's, `-` for a row that lacks the field;
4. the cells of the reference's row the class reads, then the same cells of the candidate's
   row.

Each field of those cells has its text as the default format prints it, and `-` for a field
the row lacks. The row's consequence terms are no column: neither class reads them.

`OUT` takes one line a question, in the questions' order: `1` where the class accepts the
field, `0` where it does not. The answer is that of the comparison's own predicate of the
class over the two rows.

### The two classes of `field-class`

The command answers for two classes:

| Options of the class | Its questions | The cells of a row |
| --- | --- | --- |
| `--class spliceai_multi_entry_cell --spliceai-table FILE [--spliceai-table FILE] [--json-cache DIR]` | 30 columns, twelve fields a row. | `SpliceAI_pred`, `SpliceAI_pred_SYMBOL`, `SpliceAI_pred_DS_AG`, `SpliceAI_pred_DS_AL`, `SpliceAI_pred_DS_DG`, `SpliceAI_pred_DS_DL`, `SpliceAI_pred_DP_AG`, `SpliceAI_pred_DP_AL`, `SpliceAI_pred_DP_DG`, `SpliceAI_pred_DP_DL`, `SpliceAI_cutoff`, `SYMBOL`. |
| `--class hgvs_shift_sequence_edge_window --reference-fasta FILE --json-cache DIR` | 24 columns, nine cells a row. | The row's `Feature_type`, then its `STRAND`, `HGVSc`, `HGVSp`, `HGVS_OFFSET`, `SHIFT_LENGTH`, `cDNA_position`, `CDS_position` and `Protein_position`. |

The options name these:

| Class | Option | What it names |
| --- | --- | --- |
| `spliceai_multi_entry_cell` | Each `--spliceai-table` | A score file the run's SpliceAI plugin read (its `snv=` file, its `indel=` file): a bgzipped VCF with its tabix index beside it at `FILE.tbi`, the index the plugin demands of a file it reads. A `.csi` index alone is refused. |
| `spliceai_multi_entry_cell` | `--json-cache` | The candidate JSON cache, whose transcripts give the gene of a row that states no `SYMBOL`. It is given where the cache holds a `transcripts` directory. |
| `hgvs_shift_sequence_edge_window` | `--reference-fasta` | The run's reference sequence, an uncompressed FASTA beside its `.fai` index. |
| `hgvs_shift_sequence_edge_window` | `--json-cache` | The candidate JSON cache, whose transcripts the class reads. |

A command line of `hgvs_shift_sequence_edge_window` names both of its options. Its answer is
the one a comparison under `--masks hgvs_shift_sequence_edge_window` gives a default-format
row beside the same two files, the row's span read from its Location.

### Exit codes of `field-class`

Every question is answered before `OUT` is opened, and nothing is written to the standard
output. Under exit codes 2 and 1 `OUT` is not written.

| Exit code | When | What is printed |
| --- | --- | --- |
| 0 | Once `OUT` is written. | |
| 2 | On a usage error. | The usage block and `vep-formats-compare field-class: error: ...` on stderr. |
| 2 | On a score file, a reference sequence, a cache or a questions file that cannot be read. | `ERROR: [compare_vep_formats] --spliceai-table: ...`, `--reference-fasta: ...`, `--json-cache: ...`, `cannot read ...` |
| 2 | On a question of another number of columns. | `--questions: IN line N has M columns, a question of CLASS has 30`, or `has 24` |
| 2 | On an `OUT` that cannot be written. | |
| 1 | Where a comparison would end on the same file with `ERROR: [compare_vep_formats] <what>` and exit code 1. | |

Among the usage errors:

- Another class than the two the command answers for is an invalid choice of `--class`.
- An option the class reads that the command line lacks is a required argument.

### The case table

`tests/data/builder_parity/cases.tsv` states the answers of the items of the comparison that
the golden corpus builder keeps copies of, so that each side's tests hold its own items to the
same lines.

One line is one case of three tab-separated cells:

| Cell | What it holds |
| --- | --- |
| The item | A function by its name, a constant by its name, a pattern's text as `<NAME>.pattern` and its flags as `<NAME>.flags`. |
| Its arguments | A JSON list. |
| Its answer | A JSON value, in which a tuple is a list, a set a sorted list and an absent answer `null`. |

The arguments of three items:

- `notation_inserted_bases` takes its pattern by the pattern's name.
- `lone_insertion_gaps` takes four arguments where its last two are 0.
- `SpliceWindows.holds` takes a transcript's stable id, its strand, its introns in the
  transcript's order as `[first, last]` pairs and the first and last of a run of positions of
  chromosome 1. It answers the positions of the run that lie in two windows of the transcript.

## Threads

These are read across the host's available cores:

- the two readings of a default, tab, VCF, JSON or Parquet comparison;
- the keys of the input beside a VCF or JSON comparison;
- the row groups of a Parquet output that is compared whole;
- the transcript shards of a candidate JSON cache.

`VEP_FORMATS_COMPARE_THREADS=<n>` bounds the threads at work. It is an environment variable
and not an option, and a value that is not a whole number of 1 or more is refused with exit
code 2.

A gzip output is inflated by one thread, and each side of a Parquet comparison is written by
one thread, while the workers scan the blocks of both sides. The comparison of entries and the
report stay on one thread. Every thread count writes the same bytes to the report and to the
standard output.

## Layout

### Sources and data

| Path | What it holds |
| --- | --- |
| `src/main.rs`, `src/handover.rs`, `src/cli.rs`, `src/argparse.rs` | The binary, how a run ends, the three modes and the command line. `data/usage.txt` and `data/help.txt` are its usage and help texts. |
| `src/classes.rs`, `data/classes.tsv`, `src/consts.rs` | The class names, the class tables and the constants several modules read. |
| `src/input.rs`, `src/parse/` | Reading a file as text and the input records. The parsers of the default and tab formats (`text.rs`), VCF (`vcf.rs`), JSON (`json.rs`), Parquet (`parquet.rs`) and the recoder (`recoder.rs`), and the reference side's text classes (`mod.rs`). |
| `src/stream/`, `src/remainder/` | The record groups of two outputs read as streams and what a comparison keeps back of them. [Stream modules](#stream-modules), below, lists what the streams cover. |
| `src/compare_files.rs`, `src/compare.rs`, `src/entry.rs`, `src/counter.rs`, `src/fields.rs`, `src/lists.rs`, `src/floors.rs`, `src/regulatory.rs`, `src/record_rows.rs` | The comparison-mode report of one format, the comparison of two entry lists, and what it counts and reads of an entry. |
| `src/manifest.rs` | The corpus manifest and the divergences it documents. |
| `src/genetic_codes.rs` | The genetic codes a transcript is translated under. [Genetic codes](#genetic-codes), below, says what the file holds. |
| `src/rules/` | The built-in classes, one module a family, with the readers they share: a record's alleles, a transcript model, transcript edges and splice windows. `mod.rs` holds what a rule reads and the dispatch by class name. |
| `src/cache.rs`, `src/nearest.rs`, `src/fasta.rs` | The transcript shards of a candidate JSON cache, its nearest transcription start sites, and a reference sequence read through its index. |
| `src/shared.rs`, `src/shared/` | The row, span and stop-codon readings the comparison shares with the tuple comparison. |
| `src/self_parity.rs`, `src/warnings.rs` | The two other modes. |
| `src/field_class.rs` | The `field-class` command. |
| `src/report.rs`, `src/error.rs` | The report and its writer; the comparator's error. |
| `src/pyfmt.rs`, `src/pyfmt/`, `src/pyjson.rs`, `src/pattern.rs` | The text forms, number readings, Unicode character classes, JSON reading and writing, and pattern matches the reports and error lines are written in. |

### Stream modules

The record groups read as streams cover blocks cut at line ends, the gzip members, the UTF-8
check, the digests, the two order conditions and the workers. Three of their files cover the
formats:

| File | What it covers |
| --- | --- |
| `columns.rs` | The default and tab formats. |
| `vcf.rs` | The VCF format and the input's keys. |
| `json.rs` | The JSON format and its canonical form. |

### Genetic codes

`src/genetic_codes.rs` holds the genetic codes a transcript is translated under. They are read
from `crates/vep-core/tests/data/genetic_codes.tsv` (the 64 codons under every table of
`Bio::Tools::CodonTable`), with genetic code 26 beside them. The file also holds:

- each engine's reading of a code (Ensembl VEP reads code 26 under its module's last table,
  vep-rs as the code itself);
- the codes that read every codon as the standard code does, found by comparing the tables.

A row that asks for a transcript whose `codon_table` names no held code ends the run with
`ERROR: [compare_vep_formats] transcript <id>: ...` and exit code 2. `tools/vep-golden-corpus`
compiles `src/genetic_codes.rs` as well.

### Tests

`tests/` holds one file a family of cases, each naming what it shows.

| Path | What it does |
| --- | --- |
| `tests/cli_suite.rs`, `tests/cli_captures.rs`, `tests/cli_parquet.rs` | Run the binary on planted files and hold its report, standard output, standard error and exit code. |
| `tests/compare_both_paths.rs` | Holds a streamed comparison to the comparison of the whole outputs. |
| `tests/parquet_stream.rs` | Holds a streamed Parquet comparison to the comparison of the whole outputs. |
| `tests/parquet_memory.rs` | Holds the bytes a streamed Parquet comparison holds at once under the bytes of the reference's rows. |
| `tests/field_class.rs`, `tests/data/field_class/` | Hold the `field-class` command to planted questions and answers. |
| `tests/data/builder_parity/`, `tests/data/builder_cases/` | Hold the items the golden corpus builder keeps copies of. |
| `tests/data/` | Holds the planted cases. |
| `tests/parquet_writer/` | Writes the Parquet files the tests read. |

## Build and test

The tool is its own Cargo root outside the repository workspace. Every command names the
manifest:

```bash
m=tools/vep-formats-compare/Cargo.toml
cargo build --release --locked --manifest-path $m
cargo test --locked --manifest-path $m
cargo clippy --all-targets --locked --manifest-path $m -- -D warnings
cargo fmt --all --manifest-path $m -- --check
```

CI runs the test, clippy and fmt commands above in its Test, Clippy and Format jobs, builds the
package on the declared `rust-version` in MSRV and audits its lockfile. Its Harness Tests job
builds the release binary and runs `scripts/concordance/test_feature_oracle.sh` through it.

## Harness

`scripts/concordance/feature_oracle.sh` compares every output format of a case, and the two
default runs' warnings files, with this binary, and reads back its report. One environment
variable, `VEP_FORMATS_COMPARATOR`, names the build:

| `VEP_FORMATS_COMPARATOR` | The build |
| --- | --- |
| Unset or empty | This tree's release build, `tools/vep-formats-compare/target/release/vep-formats-compare`. The runner builds nothing. |
| Any other value | A build of the tool, as a path or a command on `PATH`. |

A comparator that is not an executable stops the runner, a dry run as well, before its first
engine run with one line that names the build command and the variable.

The runner reads a comparison as failed when the binary exits 2 or leaves no report, and puts
the end of its standard error into the case's record. Exit codes 0 and 1 are both a result,
judged from the report.

`scripts/concordance/test_feature_oracle.sh` runs through the build `VEP_FORMATS_COMPARATOR`
names, else a release build under `CARGO_TARGET_DIR`, else the tree's own.
