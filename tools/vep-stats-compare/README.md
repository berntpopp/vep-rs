# vep-stats-compare

Compares two VEP statistics reports section by section: one from Ensembl VEP, one from a
candidate. Run it to check the candidate's report.

## When to use it

Use it to compare one Ensembl VEP statistics report against a candidate's. A statistics report is
the `<output>_summary.txt` that `--stats_text` writes. A golden corpus keeps Ensembl VEP's as
`expected/<format>.summary.log`.

The comparison goes section by section. It gives a JSON report with a `verdict`, and the tool
exits 0 on `green`, 1 on `red` and 2 on an error.

## Command

```text
vep-stats-compare --expected <Ensembl VEP report> --actual <candidate report> [--tolerance N] [--mask-row LABEL ...] [--report <stats.json>]
```

`-h` and `--help` print the options and exit 0.

## Inputs and outputs

### Inputs

Each input is an option of the command:

| Option | Value | What it gives |
|---|---|---|
| `--expected` | `<Ensembl VEP report>` | The Ensembl VEP statistics report. Leaving it out is a usage error. |
| `--actual` | `<candidate report>` | The candidate's statistics report. Leaving it out is a usage error. |
| `--tolerance` | `N` | How far the two counts of a chart key may differ. The default is 0. |
| `--mask-row` | `LABEL` | A row label whose value is set aside. Every `--mask-row` given is kept. |
| `--report` | `<stats.json>` | The path of the JSON report. |

A report whose name ends in `.gz` is read as a gzip file. [The bytes](#the-bytes) gives the rule.

### Outputs

| Output | Where | What it holds |
|---|---|---|
| The verdict lines | stdout | `stats: <verdict>`, then the reasons and the rows set aside. See [Stdout](#stdout). |
| The JSON report | the `--report` path | The keys that [The JSON report](#the-json-report) lists. |
| An error line | stderr | `ERROR: [compare_vep_stats] <detail>`. See [The errors](#the-errors). |

### Exit codes

| Exit code | When |
|---|---|
| 0 | The verdict is `green`. `-h` and `--help` exit 0 too. |
| 1 | The verdict is `red`. |
| 2 | An error, a usage error included. |

## Contract

The contract has five parts, each a section below:

- [The rules](#the-rules) of the comparison
- [The outputs](#the-outputs)
- [The errors](#the-errors)
- [The bytes](#the-bytes)
- [Memory and cores](#memory-and-cores)

## The rules

### The grammar

The grammar is `Stats.pm:806-831` at release/116.3:

- A `[Section]` line opens each section.
- A row is `key<TAB>value`. A row without a tab is a key with no value.
- The first three sections are tabular: `[VEP run statistics]`, `[Data version]` and
  `[General statistics]`.
- Every other section is a chart of `key<TAB>count` rows.

### Tabular sections

A tabular section compares row by row: the same keys in the same order, every value verbatim.

In a tabular section the rows no second run reproduces compare by key alone:

- `Command line options`
- `Start time`
- `End time`
- `Run time`
- `Input file`
- `Input data`
- `Output file`
- every `--mask-row LABEL`, wherever the label occurs

In a chart section a key with one of these labels is left out of the comparison, also where one
side alone holds it.

In `Annotation sources` every path reads `[PATH]` before the values compare. A path is a token
carrying `/`, up to a blank or `;`.

### The documented row

One row of `[General statistics]` is held to a documented difference,
[`stats_existing_variants_check_frequency`](../../docs/divergences/stats-existing-variants-check-frequency.md).
The row is `Novel / existing variants`, where the expected report ran a frequency check and counts
every variant as existing. Of such an expected report two things hold:

- Its `Command line options` row names `--check_frequency` or `--filter_common` as a word of its
  own (`Config.pm:734-749`). A flag before the value `0` is off.
- Its `Novel / existing variants` value is `0 (0.0) / N (100.0)`, where N is its
  `Variants processed`.

The actual value then agrees when it is the row `Stats.pm:727-734` writes for some count of
existing variants among the N:

- `-` for none
- else `a (p) / b (q)` with `a + b = N` and each percentage `100 * (count / N)` under `%.1f`

Any other pair of values compares verbatim. A `--mask-row` of the label sets both values aside
unread, as for any row.

### Chart sections

A chart section compares as a set of `(key, count)` pairs, since Ensembl VEP sorts ties in hash
order.

- At the default `--tolerance` of 0 the two sets must be equal.
- Under `--tolerance N` (N at least 1) the two counts of a key may differ by up to N. A key on
  one side alone counts as 0 on the other where its own count is 0 or more.

A count is an integer where `int()` reads the value as one, and the text as written where it does
not. A text count agrees only with the same text.

### The documented key

One kind of key of `[Consequences (all)]` is held to a second documented difference,
[`stats_consequences_custom_key_named_consequence`](../../docs/divergences/stats-consequences-custom-key-named-consequence.md).
It is a key the expected report alone holds that names no consequence type, where the expected
report's `Command line options` row names a `--custom` source whose key is `Consequence`.

The row names such a source as the word `--custom` before a value of one of two kinds
(`AnnotationSourceAdaptor.pm:351-363`):

- a value whose last `short_name=` item is `Consequence`
- a value that holds no `=` and whose second item is `Consequence`

Such a key is the name of a record of that source, which Ensembl VEP counts once for each row of
the allele the record names. A consequence type is a name of `data/consequence_terms.tsv` in any of
its three vocabularies.

These compare as in any chart:

- a key that names a consequence type
- a key the actual report holds too
- a count that is no integer
- a key of any other section

### Sections and their order

Both files must carry the same sections in the same order. Each of these is a reason for `red`:

- a section on one side alone
- the shared sections in another order
- a section title or a row key printed twice (its first copy is the one compared)
- a file without a section

## The outputs

### Stdout

Stdout carries `stats: <verdict>`, then one line per reason and one per row set aside under a
documented difference. The line of a row set aside is `[<section>]: <row> set aside as <class>`.
Each line after the first is indented by two.

### The JSON report

`--report` writes the JSON report, its directory made first. A `red` verdict writes the report as
a `green` one does; an error writes none.

The report holds these keys, in this order:

| Key | What it holds |
|---|---|
| `mode` | `stats`. |
| `format` | `stats`. |
| `verdict` | The verdict, `green` or `red`. |
| `reasons` | The reasons for `red`. |
| `tolerance` | The `--tolerance` value. |
| `masked_rows` | The labels whose values are set aside, sorted. |
| `sections` | Each file's titles in order and `order_agrees`. |
| `compared` | `sections` and `rows`. |
| `documented` | The rows set aside under a documented difference. It is an empty list where none was. |
| `differences` | Section title to its list of differences. |
| `expected` | The path of the expected file. |
| `actual` | The path of the actual file. |

Each row of `documented` carries its `class`, `section`, `row`, `expected` and `actual`. A chart
key has its count as written and a `null` `actual`.

Each difference carries a `kind`: `value`, `count`, `missing`, `unexpected`, `order`, `duplicate`,
`section_missing` or `section_unexpected`. It carries `row`, `side`, `expected` and `actual` where
they apply.

## The errors

An error is one line on stderr, `ERROR: [compare_vep_stats] <detail>`, and exit 2. The details, in
the order they are looked for:

1. `cannot read <path>: <reason>` for the expected file, then for the actual file.
   [The reason a file cannot be read](#the-reason-a-file-cannot-be-read) gives the reasons.
2. `--tolerance N is negative`.
3. `line N precedes the first [section] header: <repr of the line>` for the expected file, then
   for the actual file. A non-blank line before the first section means the file is no statistics
   report.
4. `cannot write <path>: <strerror>` for the report.

### The reason a file cannot be read

The reason is the text of the exception Python raises for the same file:

- for a file that cannot be opened, `[Errno N] <strerror>: <repr of the path>`
- for text that is not UTF-8, `'utf-8' codec can't decode byte 0x.. in position N: <reason>` (or
  `bytes in position N-M`)
- for a `.gz` file, one of the texts listed next

For a `.gz` file the text is one of:

- `Not a gzipped file (<repr of its first bytes>)`
- `Unknown compression method`
- `Compressed file ended before the end-of-stream marker was reached`
- `CRC check failed 0x.. != 0x..`
- `Incorrect length of data produced`
- `Error -3 while decompressing data: <zlib's name of the fault>`

A file that cannot be read to its end is reported before text that is not UTF-8.

### Usage errors and help

A usage error prints a usage line and exits 2: an unknown option, a missing `--expected` or
`--actual`, a `--tolerance` that is no integer. `-h` and `--help` print the options and exit 0.

The command line is read as Python's `argparse` reads it:

- an option by its name or any unambiguous prefix of it
- its value as the next argument or after `=`
- a value that starts with `-` only where it is `-` alone, opens like a negative number, carries
  a space or comes after `=`
- the last value of a repeated option
- every `--mask-row`

## The bytes

Every byte of stdout, of an error line and of the report follows the CPython rule that defines it.
The printable code points and the decimal digits are those of Unicode 16.0.0, the database of
CPython 3.14.

### Gzip files

A file whose name ends in `.gz` is read as Python's `gzip` module reads one:

- every member in turn, each held to its CRC and length
- zero bytes between and after members skipped
- an empty file an empty text

### Text and lines

Text is strict UTF-8 read with universal newlines. It is split into lines as `str.splitlines()`
splits it: `\n`, `\r`, `\r\n`, `\v`, `\f`, U+001C to U+001E, U+0085, U+2028, U+2029.

A line is blank where `str.strip()` leaves nothing (U+001C to U+001F included). The blanks around
a path in `Annotation sources` are those of `\s` in `re`, the same set.

### Integers

A count and `--tolerance` are read as `int()` reads a `str`:

- blanks at both ends (U+001C to U+001F excepted)
- one sign
- decimal digits of any script with single underscores between them
- an integer of any size up to 4300 digits

### The report and its paths

The report is `json.dumps(indent=1)` under `ensure_ascii=True`, followed by one newline.

- A path is written as `str(pathlib.Path(argument))`, and its `.gz` ending is read from that form.
- `masked_rows` is in the order `sorted()` gives a list of `str`.
- An argument that is not UTF-8 is written as the `str` Python decodes it to under
  `surrogateescape`: `\udcxx` for each undecodable byte, in the report and on stderr.

### A `repr` in an error line

A `repr` in an error line is `repr()` of a `str` or of `bytes`:

- the quote chosen by the quotes in the text
- `\t`, `\n` and `\r` by name
- each code point `str.isprintable()` refuses as `\xNN`, `\uNNNN` or `\UNNNNNNNN`

## Memory and cores

Each file is read as a stream on a thread of its own and is never held whole. The parsed rows of
both reports are held until the comparison ends, because a section of one file is looked up by
title in the other and a row by key.

## Layout

| File | What it holds |
|---|---|
| `src/main.rs` | The run, the order of the errors, the report file, the exit code. |
| `src/cli.rs` | The command line. |
| `src/input.rs` | One file as a stream: gzip members, strict UTF-8, lines, sections. |
| `src/report.rs` | Sections, the comparison rules, the report and the stdout lines. |
| `src/report_tests.rs` | The tests that hold `src/report.rs` to the reports [The unit tests](#the-unit-tests) names. |
| `src/terms.rs` and `data/consequence_terms.tsv` | The names a consequence type is counted under, one row for each entry of Ensembl VEP's consequence table with its three vocabularies. |
| `src/json.rs` | The report's values and their text. |
| `src/pyfmt.rs` | The CPython text rules listed above, each with a unit test pinning Python's output. |
| `src/unicode.rs` | The two Unicode tables. |
| `tests/golden.rs` and `tests/fixtures/` | The cases and the fixture reports that [The golden cases](#the-golden-cases) describes. |

### The unit tests

`src/report_tests.rs` holds the sections, the comparison rules, the report and the stdout lines to
an Ensembl VEP 116.3 report with one change at a time. It holds two rules to reports of their own:

- the rule of the documented row to two made-up reports of a run under `--check_frequency`
- the rule of the documented key to both engines' reports of a run under a source keyed
  `Consequence`

### The golden cases

`tests/golden.rs` and `tests/fixtures/` hold the cases:

- `cases.tsv` lists the command lines over the fixture reports.
- `expected/` holds each case's stdout, stderr and report where it writes one.
- `cargo test` runs the binary over the cases and compares bytes. A usage case is held to its exit
  code alone.

The fixture reports `reference.summary.log` and `predictions.summary.log` are the Ensembl VEP
116.3 reports of the `GRCh38-statistics` corpus. The others are:

- those reports with changes
- small reports of counts and of text outside ASCII
- the made-up `frequency_*` reports of a run under a frequency check
- the `consequence_key_expected` and `consequence_key_actual` reports, which are both engines'
  reports of one record of the `GRCh38-custom` corpus under a source keyed `Consequence` with
  their paths, times and command lines rewritten
- the two other `consequence_key_*` reports, which are those with one change each
- gzip files, whole and damaged

## Build and test

The tool is its own Cargo root outside the repository workspace; every command names the manifest:

```bash
cargo build --release --locked --manifest-path tools/vep-stats-compare/Cargo.toml
cargo test --locked --manifest-path tools/vep-stats-compare/Cargo.toml
cargo clippy --all-targets --locked --manifest-path tools/vep-stats-compare/Cargo.toml -- -D warnings
cargo fmt --all --manifest-path tools/vep-stats-compare/Cargo.toml -- --check
```

CI runs the test, clippy and fmt commands above in its Test, Clippy and Format jobs. It builds the
package on the declared `rust-version` in MSRV and audits its lockfile in Advisory Reachability.

### The goldens are the contract

The goldens under `tests/fixtures/expected/` are the contract. A change that moves a byte of them
changes the contract, and the case's golden changes with it in the same commit.

### The inflater

The inflater is `flate2` on its `zlib-rs` backend, which names a damaged stream as zlib does. It
inflates into 256 bytes at a time: with 260 or more bytes of room that backend takes its fast
loop, which reports every fault it meets as `repeated call with bad state`. Three cases of
`cases.tsv` (`distance_too_far_back`, `invalid_distance_code`, `invalid_length_code`) hold the
fault's own name.
