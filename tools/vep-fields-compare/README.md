# vep-fields-compare

The concordance harness runs this per-column field comparator to count, column by column, the paired
rows on which two VEP default-format outputs agree.

## When to use it

The tool compares two VEP default-format outputs, a reference and a scored one, in three steps:

1. It reads the two outputs.
2. It pairs their rows on the consequence key: Location, Allele, Feature, Feature_type and the
   consequence set.
3. It reports, for every other column and for every `KEY=VALUE` pair of the Extra column, on how
   many of the paired rows the two outputs agree.

It writes one JSON report, `fields.json`, and a summary on stdout. Both are fixed to the byte.

`scripts/concordance/run_clone_measurement.sh` runs it on each SNP/indel cell of the vep-rs engine,
after the tuple comparison. [Harness](#harness) says how.

## Command

```text
vep-fields-compare --perl <reference output> --rust <scored output> --out <fields.json> \
    [--examples 20] [--tmp-dir DIR] [--keep-only regulatory_feature_rows]
```

## Inputs and options

| Option | Meaning |
|---|---|
| `--perl` | The reference output. A name that ends in `.gz` is gunzipped on read. |
| `--rust` | The scored output. A name that ends in `.gz` is gunzipped on read. |
| `--out` | The report. Its parent directories are created. |
| `--examples` | How many mismatch shapes a field keeps, the most frequent first (default 20). A count at or below zero keeps none. |
| `--tmp-dir` | Where the directory of sort intermediates is made (default: the system's temporary directory). |
| `--keep-only regulatory_feature_rows` | Drops every row of both inputs whose Feature_type is neither `RegulatoryFeature` nor `MotifFeature`. [Keeping one row class](#keeping-one-row-class) says what follows from it. |
| `-h`, `--help` | Print the usage and the options. |

A mismatch shape is one pair of differing values, reference and scored.

### Keeping one row class

`--keep-only regulatory_feature_rows` drops every row of both inputs whose Feature_type is neither
`RegulatoryFeature` nor `MotifFeature`. The rows are dropped before sorting, so the key totals, the
duplicate counts and the field comparison cover the kept rows alone. The report then ends with the
key `"keep_only": "regulatory_feature_rows"`. `regulatory_feature_rows` is the one class the option
names.

### How the command line is read

The command line is read as CPython's `argparse` reads it:

- An option may be shortened to any prefix that fits it alone (`--ex 5`).
- An option takes its value as the next argument or after `=`.
- A later value replaces an earlier one.
- A value that starts with `-` is taken as the next argument only when it is `-` alone, starts like
  a negative number or holds a space.

`--examples` takes what `int()` takes in ASCII digits: blanks around the number, a sign, single
underscores between digits, at any length. A digit outside ASCII, which `int()` reads, is refused.

## Outputs

| Output | Where | What it holds |
|---|---|---|
| The report, `fields.json` | The `--out` path | One JSON report of the key counts, the columns and the Extra keys. |
| The summary | stdout | One line of key totals and one line a field. |
| Error lines | stderr | The lines [Exit codes](#exit-codes) lists. |

The report and the summary are fixed to the byte. [The report](#the-report) describes both.

## Contract

### Rows and keys

How a line is read:

- A line that starts with `#` is skipped, and so is a row under seven columns.
- A row of seven to thirteen columns reads its missing value columns as empty.
- Columns past the fourteenth are not read.

A row's key is its Location, Allele, Feature and Feature_type and its consequence set. The
consequence set is the Consequence column split on `,`, emptied of empty terms, deduplicated and
sorted by code point.

How a key is counted:

- A key that one side alone holds is counted under `reference_only` or `scored_only` and compared no
  further.
- A key that a side repeats counts once and keeps the first of its rows in the bytewise order of key
  and values. The others are added to `reference_duplicate_keys` or `scored_duplicate_keys`.

### Values

On a key both sides hold, eight columns are compared verbatim:

- Uploaded_variation
- Gene
- cDNA_position
- CDS_position
- Protein_position
- Amino_acids
- Codons
- Existing_variation

`-` and the empty string are different values and nothing is normalised.

The Extra column is split on `;` into `KEY=VALUE` parts:

- A part without `=` is a key with the empty value.
- A repeated key keeps its last value.
- `-` and the empty column hold no key.

Every key either side holds is compared under `extra`. A key one side lacks compares as `<absent>`
there.

### The report

`fields.json` holds these keys, in this order:

1. `totals`: the seven key counts
2. `fields`: the eight columns
3. `extra`: the Extra keys in code point order
4. `inputs`: the two input names
5. `key`
6. `comparison`
7. `keep_only`, under `--keep-only`

A field's block holds:

- `compared`
- `equal`
- `differ`
- `agreement`: `equal / compared` rounded to six places, `null` where nothing was compared
- `distinct_mismatch_shapes`
- `top_mismatches`, each a `reference` value, a `scored` value and a `count`

Stdout holds one line of key totals and one line a field. The line of an Extra key names it as
`Extra:<key>`.

### Bytes

Wherever a byte could be written in more than one way it follows a CPython rule, named here by its
CPython name.

| What is written or read | The CPython rule |
|---|---|
| The end of a record | Records end at `\n`, `\r\n` or a lone `\r`, as universal newlines read them. |
| The text of a record | Records are decoded as UTF-8 with `errors="replace"`. |
| A field | Fields are stripped with `str.strip()`'s whitespace set (U+001C to U+001F included). |
| A path option | Every path option is read through `str(pathlib.Path(arg))`, and the `inputs` block holds those strings. |
| A byte of an input's name outside UTF-8 | It is written as `surrogateescape` reads it: `\udcXX`, in the `inputs` block and in the not-a-file line. |
| The JSON | `json.dumps(indent=2, ensure_ascii=True)` and a final newline. |
| An agreement | `round(x, 6)` written as `float.__repr__`. Stdout holds `None` where the report holds `null`. |
| The stdout counts | They are grouped as `f"{n:,}"`. |
| `top_mismatches` | It keeps `Counter.most_common`'s order: by count, equal counts in the order the merge first met them. |

### Inputs

**Gzip.** An input whose name ends in `.gz` is read as the `gzip` module reads it:

- Member after member is read.
- The zero bytes that pad the file after a member are skipped.
- A zero-byte file is an empty input.
- Any other byte where a member would start is a corrupt stream.

**Sorting.** Both sides are sorted bytewise by a child `sort -S 20%` under `LC_ALL=C` with
`LC_COLLATE` removed:

- The two sorts run in parallel and inherit `TMPDIR`.
- The rows reach them as UTF-8 under any locale.
- A host without `sort` sorts each side in memory to the same order.

**Intermediates.** The sorted sides live in a directory `vep_fields_<8 characters>` under
`--tmp-dir`, removed when the run ends. The merge reads them as two streams.

### Exit codes

The tool exits 0 when the report and the summary are written. The other exit codes each write on
stderr:

| Code | When | What stderr holds |
|---|---|---|
| 2 | A command line that is refused. | The usage line, then `vep-fields-compare: error: <message>`. |
| 2 | An input that is not a file. | `ERROR: [compare_vep_fields] not a file: <p>`, the name in brackets a fixed part of the line. |
| 1 | Any other failure, as listed below. | One line, `ERROR: [vep-fields-compare] <detail>`. |

The other failures, which exit 1:

- a `sort` that fails
- an input that cannot be read or is a corrupt gzip stream
- a `--tmp-dir` that is no directory
- an `--out` that cannot be written

A run that exits 1 writes no summary.

## Layout

### Source

| File | What it holds |
|---|---|
| `src/main.rs` | The run: the two sorts in parallel, the merge, the report and the summary. |
| `src/cli.rs` | The command line as `argparse` reads it, the usage line and the help text. |
| `src/gzip.rs` | The members of a gzip file and the zero padding after them. |
| `src/input.rs` | Records, lossy decoding, the `--keep-only` row class, the prepared row (five key columns, nine value columns) and the `sort` child. |
| `src/merge.rs` | The sorted merge, duplicate-key collapse, per-field and per-Extra-key counts and mismatch shapes. |
| `src/report.rs` | The JSON emitter and the stdout lines. |
| `src/pyfmt.rs` | The CPython rules named above, each with a unit test that holds its bytes. |

### Tests

Unit tests:

- `src/main_compare_tests.rs`: the comparison over the `pair_*` fixture.
- `src/input_consequence_set_tests.rs`: the consequence set in the key.
- `src/cli_parse_tests.rs`: the command line.

Fixtures, in `tests/fixtures/`:

- Made-up output pairs: `reference.txt` and `scored.txt`, then `<name>_reference.txt` and
  `<name>_scored.txt`.
- The goldens `expected_<name>_fields.json` and `expected_<name>_stdout.txt`, which hold the report
  and the summary of each to the byte.
- A `.gitattributes` beside this page keeps their line endings as committed.

Tests of the binary:

- `tests/golden.rs` runs the binary over:
  - `reference.txt` and `scored.txt` under two `--examples` counts
  - a pair with no shared key
  - the `pair_*` pair
  - gzipped inputs
  - input names outside UTF-8
  - the `regulatory_*` pair with `--keep-only` and without
- `tests/input_shapes.rs` runs the binary over a generated pair of 20,001 keys and over pairs that
  each hold one shape of input:
  - a zero-byte file
  - repeated keys
  - Extra keys on one side
  - ragged rows
  - line endings
  - blanks and bytes outside UTF-8
  - a byte order mark
  - tied mismatch shapes
- `tests/command_line.rs` holds the binary's exit code and bytes for:
  - abbreviated options
  - counts
  - refused command lines
  - a missing, unreadable or directory input
  - an unwritable `--out`
  - a host without `sort`
  - a `sort` that fails
  - help
- `tests/common/` holds what the test files share.

## Build and test

The tool is its own Cargo root outside the repository workspace; every command names the manifest:

```bash
cargo build --release --locked --manifest-path tools/vep-fields-compare/Cargo.toml
cargo test --locked --manifest-path tools/vep-fields-compare/Cargo.toml
cargo clippy --all-targets --locked --manifest-path tools/vep-fields-compare/Cargo.toml -- -D warnings
cargo fmt --all --manifest-path tools/vep-fields-compare/Cargo.toml -- --check
```

CI does three things with the tool:

- It runs the test, clippy and fmt commands above in its Test, Clippy and Format jobs.
- It builds the package on the declared `rust-version` in its MSRV job.
- It audits the tool's lockfile.

### Rewriting the goldens

The goldens are the contract in bytes, and `cargo test` holds the binary to them. A change that is
meant to move the contract rewrites the goldens it moves with the binary's own output, so that the
diff of the goldens shows the change.

Run the binary from this directory, which makes the `inputs` block hold the fixture paths as the
goldens do:

```bash
target/release/vep-fields-compare --perl tests/fixtures/reference.txt --rust tests/fixtures/scored.txt \
    --out tests/fixtures/expected_fields.json > tests/fixtures/expected_stdout.txt
```

## Harness

`scripts/concordance/run_clone_measurement.sh` runs this tree's release build of the tool,
`tools/vep-fields-compare/target/release/vep-fields-compare`. It runs it on each SNP/indel cell of
the vep-rs engine, after the tuple comparison, with these arguments:

| Option | What the script passes |
|---|---|
| `--perl` and `--rust` | The cell's two outputs. |
| `--out` | `report/fields.json`. |
| `--tmp-dir` | The cell's directory. |

How the script treats the tool:

- It reads no environment variable for the comparator and builds nothing. A build that is missing or
  is not an executable stops the script before its first engine run, with one line that names the
  build command above.
- The field comparison is not asked for under `--walltime-only` or `--skip-fields`, nor for another
  engine.
- The field comparison bears no F1: a comparison that fails is recorded as a
  `fields_compare_failed` row of the run's CSV and the cell completes.
