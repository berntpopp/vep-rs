# vep-plugin-pairs

The plugin comparison of the concordance harness, run by its scripts: one binary with two commands,
each reading its inputs on every core.

## When to use it

The binary has two commands:

- `score` is the plugin tuple scorer. It scores each engine's output against one Ensembl VEP
  default-format output. Per source, engine and projection it writes the integer counts a raw and
  an adjusted F1 are derived from. The documented classes of difference are set aside and every
  tuple left over is listed.
- `compare` is the per-field plugin comparison. It compares the fields plugins write, record by
  record, between an Ensembl VEP output and a vep-rs output in the default format or VCF. It
  passes or fails each plugin.

Both resolve field names through one registry, `data/plugin_fields.tsv`: which plugin writes a
field name.

The scripts that run each command are listed under [Harness](#harness).

## The commands

```text
vep-plugin-pairs score --reference OUTPUT --engine ID=PATH [--engine ID=PATH ...] --report JSON \
    [--plugins A,B] [--custom-source NAME=PREFIX ...] [--run-command COMMAND] \
    [--engine-binary ID=SHA256 ...] [--engine-commit ID=COMMIT ...] \
    [--class-table TSV] [--classes A,B] [--class-population CLASS=N ...] \
    [--input FILE] [--gwas-catalog FILE] [--revel-table FILE] [--revel-no-match] \
    [--utrannotator-sweep PATH ...] [--json-cache DIR] [--spliceai-table FILE ...] \
    [--residuals DIR] [--work-dir DIR] [--pairing-threads N]

vep-plugin-pairs compare (--perl-output PATH --rust-output PATH | --perl-dir DIR --rust-dir DIR) \
    --plugins A,B [--fields A,B] [--json-output PATH] [--max-mismatches N] [--tolerance X] \
    [--min-annotated N] [--threads N] [--block-bytes N] [--shard-bytes N] [--work-dir DIR]
```

Both command lines are read as CPython's `argparse` reads one:

- `--name value` or `--name=value`;
- a prefix that only one option has;
- the last value of an option given twice;
- every value of one that repeats.

`--help` after a command lists its options.

`score` also takes `--pairing-tool BINARY`, which must name a file, `--sort-memory SIZE` and
`--sort-threads N`. It reads none of them, so a command line that carries them runs as written.

## Inputs and outputs

The tables name what each command reads and writes. The contract sections after them give the
rules.

### What `score` reads and writes

`score` reads:

| Option | What it names | Rules |
| --- | --- | --- |
| `--reference OUTPUT` | The reference: an Ensembl VEP default-format output, plain or gzip. | [Input files](#input-files) |
| `--engine ID=PATH` | A scored engine's path: a default-format output or a tuple file. | [Input files](#input-files) |
| `--plugins A,B` | The plugins the scored run loaded. | [Tuples and sources](#tuples-and-sources) |
| `--custom-source NAME=PREFIX` | The fields of a `--custom` source, grouped by their prefix. | [Tuples and sources](#tuples-and-sources) |
| `--run-command COMMAND` | The scored run's command line. | [Tuples and sources](#tuples-and-sources), [The run's command line](#the-runs-command-line) |
| `--class-table TSV` | The table that declares the documented classes. | [The class table](#the-class-table) |
| `--classes A,B` | The declared classes the run applies. | [The classes a run applies](#the-classes-a-run-applies) |
| `--class-population CLASS=N` | The population of a class: the keys the class can reach in the scored input. | [Summary](#summary) |
| `--input`, `--gwas-catalog`, `--revel-table`, `--revel-no-match`, `--utrannotator-sweep`, `--json-cache`, `--spliceai-table` | What a class reads beside the two rows. | [What a class reads](#what-a-class-reads) |
| `--engine-binary ID=SHA256`, `--engine-commit ID=COMMIT` | The `binary_sha256` and the `commit` the report lists for an engine. | [Report](#report) |
| `--work-dir DIR` | The directory the run's scratch is made under. | [Threads, scratch and memory of `score`](#threads-scratch-and-memory-of-score) |
| `--pairing-threads N` | The run's threads. | [Threads, scratch and memory of `score`](#threads-scratch-and-memory-of-score) |
| `--pairing-tool BINARY`, `--sort-memory SIZE`, `--sort-threads N` | Taken and not read. | [The commands](#the-commands) |

`score` writes:

| Where | What it holds | Rules |
| --- | --- | --- |
| `--report JSON` | The report. | [Report](#report) |
| Standard output | The summary. | [Summary](#summary) |
| `--residuals DIR` | The residual files, one per scored source, engine and projection. | [Residual files](#residual-files) |
| Standard error | The error line of a run that is refused or stopped. | [Refusals and exit codes](#refusals-and-exit-codes) |

### What `compare` reads and writes

`compare` reads:

| Option | What it names | Default |
| --- | --- | --- |
| `--perl-output PATH`, `--rust-output PATH` | One file pair. | |
| `--perl-dir DIR`, `--rust-dir DIR` | Two directories, of which every pair is compared. | |
| `--plugins A,B` | Registry plugins, or `all` for every plugin of the registry. | |
| `--fields A,B` | Replaces the registry's entries where the run names exactly one plugin. | |
| `--tolerance X` | Two numbers less than this apart count as the same. | `1e-06` |
| `--min-annotated N` | A plugin fails where an engine annotated fewer records than this. | 1 |
| `--max-mismatches N` | How many of the first mismatches the JSON report keeps per file pair and plugin. | 10 |
| `--threads N` | The run's threads. | Every core |
| `--block-bytes N` | The bytes of a range a plain output is read in. | 64 MiB |
| `--shard-bytes N` | The bytes of its longer output for which a pair has one shard. | 128 MiB |
| `--work-dir DIR` | The directory the run's scratch is made under. | The system's temporary directory |

`compare` writes:

| Where | What it holds | Rules |
| --- | --- | --- |
| Standard output | Per plugin, each file pair's result, then the aggregate and `STATUS: PASS` or `STATUS: FAIL`. | [Report and verdict](#report-and-verdict) |
| `--json-output PATH` | The JSON report. | [Report and verdict](#report-and-verdict) |

## Contract of `score`

### Tuples and sources

A plugin tuple is one populated plugin field of one output row: (Location, Allele, Feature, field
name, value). A field is populated when its value is neither empty nor `-`. So a row where neither
side writes the field contributes nothing.

The sources of a run are its plugins and its custom sources. A run names its plugins, its custom
sources or both:

- `--plugins A,B` names the plugins the scored run loaded, by their names in the registry or by
  the names the registry lists as their aliases.
- `--custom-source NAME=PREFIX` groups the fields of a `--custom` source: those starting with the
  prefix that no plugin of the run claims.

A field belongs to the one plugin among the run's that the registry gives it, never to a plugin
the run did not load. So a field name two plugins write is counted once, for the run's own.

`--run-command` hands the registry the words of the scored run's command line. A run is refused
whose flags make the name of a loaded plugin's column a key of Ensembl VEP's own as well. In such
a run both engines would score that key as the plugin's.

Every populated Extra key that no source claims and that is not a column of Ensembl VEP's own is
listed per input under `unclaimed_keys`. It is listed with the number of times the input writes
it, up to 100,000 distinct keys an input. So is a field two plugins of the run both write, where
no custom source claims it.

### Input files

| Input | What it is |
| --- | --- |
| The reference | An Ensembl VEP default-format output, plain or gzip. |
| A scored engine's path | A default-format output or a tuple file. The two are told apart by the column count of the first data line (14 or 5). |
| A tuple file | What a comparator's normaliser writes: tab-separated, with no header and one line per row that writes the value. Its five columns are Location, Allele and Feature as Ensembl VEP writes them, the Ensembl VEP field name and the decoded value. |

Every input is opened and its column header and first data line checked before any is scored. A
gzip input is unpacked whole, every member of it, with zero padding after a member skipped. It is
digested as stored.

### Extraction

How lines are read:

- A line ends at its line feed and loses every carriage return before it.
- An empty line is skipped.
- In a default-format output a line that opens with `#` is no row. One that opens with a single
  `#` names 14 columns, and the last such line is the input's column header.
- A row has 14 columns and a tuple line five, or the run is refused with the line's number.
- A tuple file has no header, so a line of it that opens with `#` is a tuple.

How the columns are read:

| Column | How it is read |
| --- | --- |
| Location | With each coordinate written as its number. |
| Allele, Feature | They lose their surrounding ASCII whitespace, the vertical tab included. |
| Extra | Each `;`-separated item with an `=` and a value that is neither empty nor `-` is a field. Its value has the percent-encoding of `=` and `;` undone (`%3D`, `%3B`), the form a tuple file carries. |
| The value of a tuple line | Taken as written. |

Every line of a tuple file is counted. Those whose populated value belongs to no source of the
run are counted apart (`tuples_outside_every_source`).

### Pairing and the value rule

Under each key and each field, the two sides' values pair one to one, a value written more than
once as often as each side writes it. The key is (Location, Allele, Feature) in the feature
projection and (Location, Allele) in the allele projection.

Rows that share a (Location, Allele, Feature) are never collapsed. A tuple counts as often as the
rows of its side write it and pairs with as many of the other side's.

The values equal as text pair first. What neither side pairs that way is the remainder, which the
value rule and the classes settle.

The value rule is the same for every engine. Two values are equal in either of two cases:

- their text is equal;
- both are decimal numbers that differ, in exact decimal arithmetic, by at most 0.000001 of the
  larger of the two and by at most 0.000001 outright.

Both bounds hold, so that two small numbers are never equal by their size alone and two whole
numbers are equal only when they are the same number.

A pair equal as numbers alone is counted under `text_only_differences`.

## Classes of `score`

### The class table

`--class-table TSV` declares the documented classes, one per line, tab-separated. `#` lines are
skipped.

| Column | What it holds |
| --- | --- |
| First | The class: `order_only` or a class of `data/field_classes.tsv`. |
| Second | The plugins the class belongs to, joined by `;`. |
| Third | For each plugin, joined by `;` likewise, the field names the class reads there, joined by `,`. A `*` stands for any run of characters. |
| Further | Carried into the report and onto the class's lines of the summary, unread but for the fourth. |

A run that names no table reads the tree's `scripts/concordance/plugin_class_table.tsv`, which is
built into the binary. Its report names that table as `plugin_class_table.tsv`.

Under a table with no row no class is declared and the adjusted counts equal the raw ones.

### The classes a run applies

`--classes A,B` names the declared classes the run applies:

- an empty value applies none;
- a run that names none applies every class but those whose fourth column reads `not met`.

A class is applied to the fields of its own plugins alone.

The rules are in `src/rules/`, one per class the tree's table names. A class of
`data/field_classes.tsv` that the tree's table never names has no rule here. A run whose table
declares such a class ends in the error line when the class is consulted
(`<class>: no rule of this build`).

## What a class reads

What a class reads beside the two rows comes from the run's own files and command line. Each is
named by an option and listed in the report.

| Option | What it names | Read for |
| --- | --- | --- |
| `--gwas-catalog FILE` | The associations file the scored run's GWAS plugin read. | The classes of `GWAS`. |
| `--revel-table FILE` | The table the run's REVEL plugin read, its tabix index beside it. | The classes of `REVEL`: [The REVEL table](#the-revel-table). |
| `--utrannotator-sweep PATH`, repeatable | Ensembl VEP's default-format outputs of the input under fixed Perl hash seeds. | The classes of `UTRAnnotator`: [The UTRAnnotator sweep](#the-utrannotator-sweep). |
| `--json-cache DIR` | The candidate JSON cache of the scored run. | The classes that [The JSON cache](#the-json-cache) names. |
| `--spliceai-table FILE`, repeatable | A score file the run's SpliceAI plugin read. | A row a class asks about: [The SpliceAI score files](#the-spliceai-score-files). |
| `--input FILE` | The scored run's input VCF. | The records the rows name: [The rows of an input record](#the-rows-of-an-input-record). |
| `--run-command COMMAND` | The scored run's command line. | `dbnsfp_mitochondrial_record_named_m`: [The run's command line](#the-runs-command-line). |

Without its file a class accepts no row it reads the file to accept. A line of the summary says
so where the class is applied on a run that loaded its plugin.

Two classes read on without `--json-cache`: `plugin_value_follows_stop_codon_term_pair` and
`hgvs_insertion_left_where_the_shift_stops`. The sections
[Coding ends from the JSON cache](#coding-ends-from-the-json-cache) and
[`dup` runs and the JSON cache](#dup-runs-and-the-json-cache) say how.

### The REVEL table

`--revel-table FILE` is read at a position as a class asks. Its tabix index is the first that
exists of these, the order `tabix` looks in:

1. `FILE.csi`;
2. `FILE` with `.csi` for its last extension;
3. `FILE.tbi`;
4. `FILE` with `.tbi` for its last extension.

The index is read in the CSI or the TBI layout, whichever its bytes name.

`--revel-no-match` says the run set the plugin's `no_match`, under which the table's transcript
ids are not read.

### The UTRAnnotator sweep

`--utrannotator-sweep PATH`, repeatable, names Ensembl VEP's default-format outputs of the input
under fixed Perl hash seeds, one run a file. A path is such a file, or a directory, of which
every file that opens as such an output is taken.

One of the classes of `UTRAnnotator` reads the runs to refuse as well:
`utrannotator_lost_stop_written_before_stop_codon` leaves a lost stop the engine alone reports
where a run writes the lost stop on the row.

### The JSON cache

`--json-cache DIR` is the candidate JSON cache of the scored run. These classes read it:

| Class | What it reads from the cache |
| --- | --- |
| The classes of `Downstream` and of `Blosum62` | Its coding sequences, 3' UTRs and codon tables. |
| The class of `MaxEntScan` | The cache's introns. |
| `spliceai_multi_entry_cell` | The gene of a row that writes no `SYMBOL`. |
| `hgvs_insertion_left_where_the_shift_stops`, where the table declares it for `HGVSIntronOffset` | The exon spans of a row's transcript. |

The classes of `Downstream` are handed the applied classes as well: a value two causes change is
set aside only where the second cause's class is applied too.

For the classes of `Downstream`, the summary's line on a run without `--json-cache` is written
for a run that loaded `Downstream`.

### Coding ends from the JSON cache

The read of the coding sequences, 3' UTRs and codon tables keeps what stands at the two coding
ends of every transcript. That is whether a stop codon closes its coding sequence and a start
codon opens it, as vep-rs reads the record (`src/rules/downstream/ends.rs`, held to
`tests/fixtures/coding_ends/verdicts.tsv` of the repository).

By it:

- the two Downstream start classes take a value on a row whose two Consequence sets differ as a
  class of a coding end takes them;
- `plugin_value_follows_stop_codon_term_pair` takes a value beside such a pair.

What `plugin_value_follows_stop_codon_term_pair` takes depends on the cache:

- With the cache, the class takes a value beside a pair of a stop codon class only on a
  transcript that shows that class's stop codon. It takes none on a transcript the cache holds no
  reading of. The exception is a pair of `stop_codon_settled_before_unknown_bases` or of
  `frameshift_inside_a_held_stop_codon`, which the class reads by the two rows alone.
- Without the cache, the class takes nothing beside a pair of a coding end. It reads the pairs of
  the stop codon classes by the two rows alone.

### `dup` runs and the JSON cache

`hgvs_insertion_left_where_the_shift_stops`, where the table declares it for `HGVSIntronOffset`,
reads the exon spans of a row's transcript. By them it tells whether the two coordinates of a
`dup` are those of the first and last base of a run of as many bases as the allele holds beside
the notation's point. Two exonic coordinates of such a run count the allele's bases less those of
the introns between them.

How the class reads the two sides' `dup`:

- On the row of an insertion of 1,001 bases that the reference does not walk, the reference's
  `dup` is the class's only as such a run. A row whose transcript the cache does not hold on the
  row's strand stays a difference. So does a `dup` with one coordinate in the 3' UTR and the other
  before it.
- An engine `dup` of two exonic coordinates of one region is the class's where it counts as many
  bases as the allele holds or is such a run.

Without the cache the class reads a `dup` by its count alone:

- that reference `dup` is taken from 2 bases up to the allele's own, but for two fewer, whatever
  intron would explain the count;
- an engine `dup` around an intron stays a difference.

### The SpliceAI score files

`--spliceai-table FILE`, repeatable, names a score file the run's SpliceAI plugin read: its
`snv=` file and its `indel=` file. Each has its tabix index beside it, found as the index of
`--revel-table` is. A file is read through the index at the variant of a row a class asks about,
never a file whole.

Under the files the last lines of the summary count, per engine, the rows
`spliceai_multi_entry_cell` was asked about and the rows it refused, by the ground of the
refusal. They are counts alone, a row once under the first ground met for it.

A row whose gene neither its `SYMBOL` nor the cache names is not set aside.

### The run's command line

`--run-command COMMAND` is the scored run's command line. `dbnsfp_mitochondrial_record_named_m`
reads the assembly its words name: GRCh37 under `--grch37`, and else the value of the last
`--assembly` or `-a`. The class sets nothing aside in a run that gives no command line or names
no assembly.

The class takes a field the registry gives dbNSFP among the run's plugins, and a rule is handed
that plugin with the field.

The scorer reads the two outputs and never a plugin's data file. Of a mitochondrial record it
tells the spelling and which output fills the field. It tells none of these:

- the name the plugin's table gives the contig;
- the sequence its rows count on;
- whether the run gave the engine a reference sequence.

## Adjusted counts of `score`

### When a tuple is set aside

A tuple left unpaired is set aside on both sides when both of these hold:

- an applied class of its own plugin reads its field;
- the class's rule accepts it.

The first class to accept in table order is credited under `masked`. A difference no applied
class accepts stays in the raw and the adjusted counts alike.

A declared class that is not applied is consulted after the applied ones. An entry in which it
would set a tuple aside names it under `not_applied` and carries no `adj_` count.

A rule reads the row. So it is consulted only with both of these rows:

- a reference row under the (Location, Allele, Feature) that wrote the reference's value, or
  wrote no value of the field where the reference has none to pair;
- an engine row that did the same on its side.

A tuple file states no rows, so there the engine's side of the row is the tuples it wrote under
that key.

A side that wrote no value of the field is handed to a rule as absent, with one exception. The
classes that read a transcript's sequence read an empty value as a value: the plugin's own where
the first codon it reads is a stop. So they are handed the empty text where the side's row writes
the field with an empty value. Such a value is still no tuple and moves no raw count.

Those classes are `#transcript_reading` of `data/field_classes.tsv`: the two Downstream classes
and `plugin_hgvs_shifted_cds_coordinates`.

### Rows that share a key

Rows that share a key each stand for one unpaired tuple of the field, in the order their input
writes them:

- the nth unpaired copy of a value reads the nth row that wrote it;
- the nth value left with none to pair reads the nth row of the other side that wrote no value
  of the field.

A value left over where the other side has no such row left, as under a key two input records
share, is put to no class and stays a residual.

Under a key that rows of the reference or of a default-format engine share, the values left pair
by input record before they pair in their order. A row names its input record in its
`Uploaded_variation`. The order is:

1. A value pairs with the other side's value whose row carries the same `Uploaded_variation`.
2. Else it stands against that record's row of the other side that wrote no value of the field.
3. The values no record places this way pair in their order with the rows still free.

The pairs equal as text or as numbers are counted before any of this and move with none of it.

### The rows of an input record

A rule is handed the reference's rows of the same input record on the Feature. They are the rows
at the Location under the same `Uploaded_variation`, where it spells the record's alleles.

Under an identifier the rows state neither that they are one record's nor its alleles in order,
and `--input` settles it. Of the input's lines that carry the rows' identifier, the one line
gives the record's rows with an entry of the input line. Of several such lines it is the one that
writes the row at its Location with its allele.

A line carries the first `;`-joined element of its ID column, the name both engines print for its
rows. It carries none where that element is a dot, empty or `0`.

Nothing is handed, and a class that needs the record's rows sets nothing aside, in these cases:

- without `--input`;
- where no line carries the identifier;
- where none or more than one of several lines writes the row;
- where an allele repeats among the rows, which rows of more than one record do.

A sibling-allele class (`#sibling_allele`) is handed the engine's rows of the same input record
on the Feature as well. They are found among a default-format engine's rows at the Location by
the same rule. A tuple file states no rows, so for it such a class sets nothing aside.

### The reference bases of a record

Some classes read the reference bases a row's allele stands in for:

- `#record_reference`;
- the classes of `#transcript_reading`, which ask on a row whose two Consequence sets differ
  whether a class of a coding end takes the pair.

Such a class takes the bases from one of two places:

- from a row whose `Uploaded_variation` spells the record's alleles;
- for a row under an identifier, from the lines of `--input` that carry the identifier, read by
  position.

Without `--input`, and where no such line or two that differ give the row at its Location, the
class reads the row without its record.

### A class decided without a reference row

One class is decided without a reference row, since its shape is that the reference wrote none.
`plugin_value_on_reference_skipped_record` takes a value a default-format engine alone wrote at a
Location of a record the reference dropped. That is told from the two sides' rows at the Location
and the reference's first column. The gVCF variant sites that its rows' names and the lines of
`--input` show are left to their own class.

### Projections

Both projections are reported for every engine:

| Projection | Its tuple |
| --- | --- |
| `feature` | The plugin tuple of [Tuples and sources](#tuples-and-sources). |
| `allele` | It drops the Feature on both sides and keeps a value once: (Location, Allele, field name, value). |

An allele tuple left unpaired is set aside when every unpaired feature tuple it projects from
was, at least one. It is credited to the first of their classes in table order.

The projected values pair anew, so an allele tuple can stay unpaired although its feature tuples
all paired. Such a tuple stays in the raw and the adjusted counts alike.

## Outputs of `score`

### Report

Where its path is free or is a regular file and no link, `--report JSON` is written whole or not
at all: staged beside its path and moved onto it.

`scores` holds one entry per source, engine and projection, integers only. Its keys are the count
key names of the concordance provenance records:

| Key of an entry | What it holds |
| --- | --- |
| `perl`, `rust` | The reference's and the engine's tuples. |
| `intersection` | With `perl` and `rust`, the counts raw F1 is derived from. |
| `adj_perl`, `adj_rust`, `adj_intersection` | The `adj_` counts, from which adjusted F1 is derived. |
| `masked` | Per applied class of the source, the keys under which it set a field's tuple aside, zero included. |
| `not_applied` | The declared classes not applied that would set a tuple aside in the entry. |
| `text_only_differences` | The pairs equal as numbers alone. |
| `residual_rows` | The tuples of either side that are outside the intersection and that no applied class set aside. |
| `shared_keys` | The keys of the projection under which the reference or the engine writes one field of the source more than once. In `feature` they are the keys that rows share, in `allele` those with more than one value of a field. |

No F1 is stored: raw F1 is 2 x intersection / (perl + rust), adjusted F1 the same over the `adj_`
counts.

The other keys of the report:

| Key | What it holds |
| --- | --- |
| `class_table` | The table and its `sha256`. |
| `gwas_catalog` | The catalog and its `sha256`. |
| `revel_table` | The REVEL table, its `sha256` and whether the run set `no_match`. |
| `utrannotator_sweep` | Each output read, with its `sha256`. |
| `run_input` | The input of `--input` with its `sha256` and its number of records. |
| `json_cache`, `spliceai_table` | The directory `--json-cache` gave and the files `--spliceai-table` gave, by path alone. |
| `spliceai_refusals` | Under those files, the engines whose rows `spliceai_multi_entry_cell` was asked about. Each has the rows `asked` about, the rows `refused` and the refused rows of each of the `grounds`. |
| `classes` | The declared classes with their plugins, field names, further columns and whether the run applied them. |
| `not_populated` | Each source the reference wrote no field of. |
| `run_command` | The words `--run-command` gave. |

Each input is listed with its `sha256` and its `unclaimed_keys`. A tuple file is listed with
`tuples_outside_every_source`. An engine is listed with the `binary_sha256` and the `commit` that
`--engine-binary` and `--engine-commit` give it.

### Summary

The summary on standard output prints each entry's counts and one line per class of it, with the
class's further columns. It marks two kinds of class:

- a class that set nothing aside;
- a class whose count is above the population `--class-population CLASS=N` gives it, the keys
  the class can reach in the scored input.

It names the unclaimed keys and the sources not populated.

A character the stream's encoding lacks is written as its backslash escape. The encoding is the
locale's, UTF-8 under the `C` and `POSIX` locales.

### Residual files

`residual_rows` counts the tuples of either side that are outside the intersection and that no
applied class set aside. `--residuals DIR` writes them, never truncated, to
`DIR/<source>.<engine>.<projection>.tsv`:

- one line per tuple, tab-separated;
- the side (`reference` or `engine`) and then the tuple's columns, five under `feature` and four
  under `allele`;
- in the order `sort` gives the tuples under C collation.

Every scored source has its file, empty when nothing is left, and `residual_rows` is the file's
line count.

A run is refused in two cases:

- its `DIR` holds a `.tsv` file of an earlier run;
- two scored pairs of a source and an engine would share a file name.

### Refusals and exit codes

| Exit | When |
| --- | --- |
| 0 | The report is written and the summary printed. |
| 2 | A refusal: one `ERROR: [score_plugin_tuples] <message>` line on standard error. |
| 2 | A command line `argparse` would refuse: the usage line and `vep-plugin-pairs score: error: <message>`. |
| 130 | An interrupt or a termination signal ends the run in the error line. A repeat of either is ignored while the run stops. |
| 120 | A summary that cannot be written to standard output. |

A refusal is one of these:

- a wrong value of an option;
- an input that cannot be read;
- a line with the wrong number of columns (the first such line of the file is the one named);
- a column header that names other than 14 columns;
- a reference without a data row;
- too many distinct unclaimed keys;
- a class table that cannot be read;
- a registry refusal;
- a class with no rule.

A run that ends in the error line, its report unwritten, keeps none of its residual files and
leaves no scratch.

## Resources and bounds of `score`

### Threads, scratch and memory of `score`

The run uses `--pairing-threads` threads, every core where none is named. Every thread count
writes the same bytes.

- Each input is extracted in blocks on every thread into shards by Location, so that equal
  Locations stay together. There is one shard per 128 MiB of the longest input.
- Each thread sorts and pairs one shard of each side at a time.
- The remainder is settled on the same threads in ranges of whole Locations, about 1 MiB of each
  of its sorted files a range. A thread holds one range's rows, verdict lines and residual lines
  at a time.
- What the ranges leave is joined in their order. So a run that a class refuses ends in the
  refusal of the first Location that refuses.
- The shards of a chromosome of `--json-cache` are read when a class first asks for it, on the
  run's threads and at most 16 at a time.

The scratch is a directory of the run's own under `--work-dir`, or under the system's temporary
directory. It is removed when the run ends. It holds:

- one record per row with a claimed field;
- the unpacked copy of a gzip input;
- the remainder as sorted tuple lines;
- when a class is declared, both sides' rows at the Locations of the remainder;
- the sorted verdict lines of each range while it is settled.

The named lines of `--input` are sorted by identifier there and searched in place.

The Locations of the feature remainder are held in memory, so a run is sized for outputs that
mostly agree.

`VEP_PLUGIN_PAIRS_TIMINGS` in the environment prints the time each pass ended on standard error.

### Bounds

| What is bounded | The bound |
| --- | --- |
| A whole number a rule reads (a coordinate, an offset, a count) | Read up to 128 bits. A longer one is no number to the rule that reads it. |
| Such a number in the HGVSIntronOffset rules, which add such numbers | One above 10^37 is refused. |
| A Location coordinate | One of more than 4,300 digits stays as written. |
| A `--class-population` count | At most 2^64-1. |
| `--pairing-threads` | At least 1. |
| A JSON object in a value | One nested deeper than 497 levels is refused. |

The command line is read as UTF-8 under every locale.

A damaged gzip stream is refused in these words:

- for a stream cut short and a wrong magic, trailer or method, the words of CPython's `gzip`;
- for corrupt deflate data, `Error -3 while decompressing data: invalid deflate data`.

Deflate data that copies from before its own start is seen at the stream's check sum alone. It is
refused in the check sum's words or, inside the column header or the first data line, by that
line's column count. An output of 64 KiB or more damaged so in a `--utrannotator-sweep` directory
ends the run.

## Contract of `compare`

### File pairs

The run reads one file pair (`--perl-output`, `--rust-output`) or every pair of two directories
(`--perl-dir`, `--rust-dir`).

How a file is read:

| The file's name | How the file is read |
| --- | --- |
| Ends in `.vcf` or `.vcf.gz`, in any case | As VCF. |
| Any other | As the default format. |
| Ends in `.gz` | As gzip, every member of the file, by the name alone and never by the bytes. |

Text is read as UTF-8 with replacement, and a line ends at a line feed or a carriage return.

How the files of two directories pair:

- A directory lists its `*.txt`, `*.vep.vcf`, `*.vep.vcf.gz`, `*.vcf` and `*.vcf.gz` files.
- A file pairs with the one whose name is the same without its ending and without a leading
  `perl_` or `rust_`.
- Of two files of one directory with one such name, the one listed last within the last matching
  ending is taken.

### Records

`--plugins A,B` names registry plugins, and `all` names every plugin of the registry. An unknown
name is refused. A record is the fields of one plugin under one key, (Location, Allele, Feature).

In a default-format output:

- a data line is stripped of white space at both ends and split at tabs;
- a line of fewer than 14 columns is skipped;
- the fields are the `key=value` items of the Extra column that an entry of the plugin's registry
  list claims;
- an entry with a placeholder (`<word>`, `<N>`) claims every name of that shape.

In a VCF output:

- the CSQ field names come from the header's `##INFO=<ID=CSQ` line;
- the key is `CHROM:POS` with the entry's Allele and Feature;
- each value has its percent-encoding undone;
- a value that is empty or `.` is no field.

A later row under a key replaces an earlier one.

A field name two requested plugins write counts for the first of them in registry order. It is
reported for both under `shared_fields`.

`--fields A,B` replaces the registry's entries where the run names exactly one plugin.

### Comparison

The comparison runs per plugin and file pair, over the keys either output annotates, in sorted
order. Each key adds to one of four counts:

| Count | The key |
| --- | --- |
| `match` | Both outputs annotate it, and every field of either side has the same text on both, or two numbers less than `--tolerance` apart (default 1e-06). |
| `mismatch` | Both outputs annotate it, otherwise. |
| `perl_only`, `rust_only` | One side alone annotates it. |

Two texts of `5UTR_annotation` count as the same text where both of these hold:

- they hold the same groups of the same `key=value` pairs, with the groups, or the pairs inside
  one, in another order;
- vep-rs's pairs stand in the order of their keys.

Ensembl VEP's UTRAnnotator writes both in the order of a hash. The rule is the one of the
scorer's class `utrannotator_annotation_pair_order`.

The concordance is match over annotated keys, and none where neither engine annotated a record: a
plugin that annotated nothing is not measured.

### Report and verdict

Standard output carries, per plugin:

- each file pair's fields, record counts, the four counts, the concordance and the first three
  mismatches;
- then the aggregate and `STATUS: PASS` or `STATUS: FAIL` with its reasons.

The reasons are a value mismatch, a record on one side alone, or an engine that annotated fewer
than `--min-annotated` records (default 1).

`--json-output PATH` writes:

- the plugins, the tolerance, the floor and the file count;
- per file pair and plugin, the fields compared, the counts and the first `--max-mismatches`
  mismatches, with `total_mismatches`;
- per plugin, the aggregate with its `pass`.

`--max-mismatches` defaults to 10. A value of 0 keeps none, and a negative value is refused.

The summary and the error lines are written as UTF-8 under every locale. A standard stream that
takes no line changes neither the exit status nor the JSON.

The exit codes:

| Exit | When |
| --- | --- |
| 0 | Every plugin passes. |
| 1 | A plugin fails. |
| 1 | The directories hold no matching pair. |
| 1 | Neither input mode is named. |
| 1 | An input cannot be read (`ERROR: [vep-plugin-pairs] <path>: <reason>`). |
| 2 | An unknown plugin. |
| 2 | A command line `argparse` would refuse: the usage line and `vep-plugin-pairs compare: error: <message>`. |
| 130 | An interrupt or a termination signal ended the run. |

### Threads of `compare`

The run uses `--threads N` threads, every core where none is named. Every thread count writes the
same report. Of several file pairs as many are compared at a time as there are threads, which are
shared out among them.

How an output is read:

- A plain output is read in ranges of `--block-bytes` bytes (default 64 MiB), a thread a range.
- A gzip output and a pipe are read as one stream on one thread. Beside a gzip output the other
  output is read on the rest.

What a row gives the run's plugins goes to the scratch as one record, in the shard that the key's
hash names, the same for both sides. The record holds the place of its line in the output, the key
and, per plugin, the fields' numbers and values. A pair has one shard per `--shard-bytes` bytes
(default 128 MiB) of its longer output, 4,096 at most.

Each thread then reads one shard of both sides at a time. It sorts its records by key and place,
takes per key and plugin the fields of the last row and walks the two sides together in the keys'
order.

`--threads`, `--block-bytes`, `--shard-bytes` and `--work-dir` are taken by their whole names
alone.

`VEP_PLUGIN_PAIRS_TIMINGS` in the environment prints on standard error when a pair was read and
when it was compared.

### Scratch and memory of `compare`

| Part of the run | What it holds |
| --- | --- |
| A reading thread | One line, its buffers for the shards (about 16 MiB together at most) and the plugins of up to 100,000 field names. |
| A comparing thread | One shard of each side: about `--shard-bytes` of each output at most where the keys spread evenly, whatever the outputs' length. |
| The pair | It keeps, per plugin, its counts, the names of the fields met and each shard's first `--max-mismatches` mismatches, of which the first in the keys' order are reported. |

The scratch is a directory of the run's own under `--work-dir`, or under the system's temporary
directory. It holds the two sides' shards of the pairs in work. It is removed when the run ends,
on an error and on a stop signal as well. Such a signal ends the run with
`ERROR: [vep-plugin-pairs] interrupted before the report was written`.

## Layout

| Path | What it holds |
| --- | --- |
| `src/main.rs` | The first word of the command line, which names the command. |
| `data/plugin_fields.tsv`, `src/registry.rs` | The plugin registry, with its aliases and the plugin columns that carry the name of one of Ensembl VEP's own keys. |
| `data/field_classes.tsv`, `src/rules/` | The fields each class reads and the class rules, a file per plugin or family of classes. |
| `src/score/` | The `score` command. |
| `src/input.rs`, `src/extract.rs`, `src/pair.rs`, `src/rows.rs`, `src/resolve.rs`, `src/order.rs` | The passes over the inputs. |
| `src/slots.rs` | The threads of the passes that work at one time, the caller's and those that take a plain input's digest among them. |
| `src/compare/` | The `compare` command. |
| `src/pytext.rs`, `src/score/text.rs`, `src/score/paths.rs`, `src/score/shlex.rs`, `src/compare/text.rs` | The CPython text, path and number rules the reports and the messages are defined in. |

Of the files of `src/rules/`:

| File | What it holds |
| --- | --- |
| `entry.rs`, `record.rs` | An output row and the rows of an input record as the rules read them. |
| `shared.rs`, `cache.rs`, `tabix.rs` | What several plugins' rules read. |
| `exon_spans.rs` | The exon spans a class of `hgvs_offsets.rs` reads from the cache. |

`tools/vep-formats-compare` holds the rules of the same classes, with the fields of each in its
`data/classes.tsv`. `tests/twin_class_data.rs` holds the two data files to each other for the
classes both carry, so a change to such a class edits both tools.

Some source files of that tool are compiled into this crate:

- `../vep-formats-compare/src/coding_ends.rs` with `coding_end_terms.rs`;
- `../vep-formats-compare/src/rules/coding_end.rs`;
- `../vep-formats-compare/src/genetic_codes.rs`.

They are compiled as `rules::coding_ends`, `coding_end` and `genetic_codes`. So the following
have one definition for both tools:

- the coding ends of a cache transcript;
- the terms derived on a row there;
- the shapes of `alternate_codon_past_the_coding_end`.

The files of `src/score/`:

| File | What it holds |
| --- | --- |
| `cli.rs` | The command line. |
| `mod.rs` | The run in its order. |
| `pass.rs` | The passes. |
| `sources.rs`, `class_table.rs` | The run's sources and classes. |
| `reads.rs`, `input_index.rs` | The files a class reads. |
| `number.rs` | The value rule. |
| `settle.rs`, `merge.rs`, `projection.rs`, `context.rs`, `tally.rs` | The settling of the remainder. |
| `residuals.rs`, `report.rs`, `summary.rs` | The outputs. |
| `interrupt.rs` | The stop signals. |

The passes over the inputs:

| File | What it holds |
| --- | --- |
| `src/input.rs` | An input's digest, plain copy, kind and blocks. |
| `src/extract.rs` | The extraction rules and the shard records. |
| `src/pair.rs` | The pairing of one shard, the counts and the remainder. |
| `src/rows.rs` | The rows of the remainder. |
| `src/resolve.rs` | The fields met and what settles a new one. |
| `src/order.rs` | The byte rules every pass shares. |

The files of `src/compare/`:

| File | What it holds |
| --- | --- |
| `cli.rs` | The command line. |
| `files.rs` | The file pairs. |
| `read.rs` | The readers of the two formats. |
| `fields.rs` | The plugins, their entries and the field names met. |
| `shards.rs` | The scratch and its records. |
| `tally.rs` | The comparison of a shard and the joining of the shards. |
| `report.rs` | The printed and the JSON report. |

The files of `tests/`:

| File | What it holds |
| --- | --- |
| `pairs.rs` | Runs the passes over small outputs, one test per extraction rule. |
| `commands.rs` | The first word of the command line. |
| `score_*.rs`, `settle_threads.rs`, `compare.rs` | The two commands. |
| The other files | Hold the class rules to made-up rows, tables and caches, a file per family. |

## Build and test

The tool is its own Cargo root outside the repository workspace. Every command names the
manifest:

```bash
m=tools/vep-plugin-pairs/Cargo.toml
cargo build --release --locked --manifest-path $m
cargo test --locked --manifest-path $m
cargo clippy --all-targets --locked --manifest-path $m -- -D warnings
cargo fmt --all --manifest-path $m -- --check
```

CI does the following with the tool:

- It runs the test, clippy and fmt commands above in its Test, Clippy and Format jobs.
- It builds the package on the declared `rust-version` in MSRV.
- It audits the package's lockfile.
- After the Test job's build it runs the plugin concordance driver's tests that score and the
  driver itself on one committed corpus through the binary. The printed rows are held to the
  committed ones.

## Harness

Two scripts of the harness run the commands.

`scripts/concordance/reproduce_plugin_concordance.py`, the driver of `plugin_gate_runs.toml`,
scores each run with `vep-plugin-pairs score` under the tree's class table. The binary it runs
is, in this order:

1. the file `--pairing-tool` names;
2. else this tree's release build (`tools/vep-plugin-pairs/target/release/vep-plugin-pairs`);
3. else its debug build.

It refuses a run that scores with none built, naming the build command.

`scripts/concordance/run_concordance.sh` runs `vep-plugin-pairs compare` over its two output
directories under `--plugins`. `VEP_PLUGIN_COMPARATOR` says which binary it runs:

- unset or empty, the variable builds this tool through cargo before any engine runs;
- any other value names a built binary, as a path or a command on `PATH`.

A build that fails, or a value that names no executable, stops the script before its first engine
run.
