# vep-intermediates-compare

Joins a trace of Ensembl VEP's intermediate values with vep-rs's output and reports which values
diverge. Run it to study a small VCF of discordant variants.

## When to use it

Use it for a small VCF of discordant variants, the ones on which vep-rs and Ensembl VEP disagree.
It shows whether a disagreement starts at the coordinates, the codons, the peptides or only the
consequence.

The tool joins two files of the same variants and reports, row by row, which values diverge:

- **The trace** of Ensembl VEP's intermediate values. It is the tab-separated file
  `scripts/concordance/trace_perl_intermediates.pl` prints inside the Ensembl VEP container. It
  holds one row per variant, allele and transcript. A row carries the coding and translation
  coordinates, the reference and alternative codon and peptide, and the consequence terms.
- **The output**: vep-rs's default-format output of the same variants.

## Command

```text
vep-intermediates-compare --perl-trace TRACE.tsv --rust-output OUTPUT.txt [--discordant-only] [--output REPORT]
```

A run after the tracer, from the repository root:

```bash
tools/vep-intermediates-compare/target/release/vep-intermediates-compare \
    --perl-trace perl_intermediates.tsv --rust-output rust_output.txt --discordant-only
```

[Build and test](#build-and-test) holds the command that builds the binary this run names.

### Options

| Option | Value | What it does |
|---|---|---|
| `--perl-trace` | `TRACE.tsv` | Names the trace. |
| `--rust-output` | `OUTPUT.txt` | Names vep-rs's output. |
| `--discordant-only` | none | Prints only the rows with a diverging value. |
| `--output` | `REPORT` | Names the report file. The default `-` is standard output. |
| `-h`, `--help` | none | Print the usage and the options. |

### How the command line is read

The command line is read as CPython's `argparse` reads it:

- An option may be shortened to any prefix that fits it alone (`--perl`, `--disc`).
- An option takes its value as the next argument or after `=`.
- A later value replaces an earlier one.
- A value that starts with `-` is taken only when it is `-` alone, starts like a negative number
  in ASCII digits or holds a space. After `=` any value is taken.

## Inputs and outputs

### Inputs

| Input | Option | What it is |
|---|---|---|
| The trace | `--perl-trace` | The tab-separated file the tracer prints. [The trace](#the-trace) says how it is read. |
| The output | `--rust-output` | vep-rs's default-format output. [The output](#the-output) says how it is read. |

The two files are joined on a key: the location, the allele and the transcript of a row. Each
file holds the key in three columns and the values in others:

| File | Key columns | Value columns |
|---|---|---|
| The trace | `location`, `allele`, `transcript_id` | `cds_start`, `cds_end`, `ref_codon`, `alt_codon`, `ref_peptide`, `alt_peptide`, `consequence_set` |
| The output | Location, Allele, Feature | Consequence, CDS_position, Amino_acids, Codons |

### Outputs

| Output | Where | What it holds |
|---|---|---|
| The report | The `--output` file. The default `-` is standard output. | Three counts, one line per compared key and the summary. See [The report](#the-report). |
| An error line | Standard error | `ERROR: [vep-intermediates-compare] <detail>`. See [Exit codes](#exit-codes). |
| The usage | Standard error | Printed on a usage error. |

## Contract

The contract says what the tool reads, how it joins and compares, what it writes and what it
refuses.

### Both input files

Both files are read as text:

- `\n`, `\r\n` and a lone `\r` end a line, as universal newlines read them.
- The bytes are UTF-8 whatever the locale.
- A byte sequence that is not UTF-8 anywhere in either file, a comment line included, refuses the
  run.
- A gzip file is not gunzipped and is refused the same way.

Each input path goes through `str(pathlib.Path(arg))`. The report path is used as given.

### The trace

The trace is read as `csv.DictReader(file, delimiter="\t")` reads it.

Its records and fields:

- A field that starts with `"` runs to its closing quote across tabs and line ends.
- `""` inside such a field is one quote, and text after the closing quote is kept.
- A blank line is skipped.
- A field longer than 131,072 code points, `csv.field_size_limit()`, refuses the run.

Its columns:

- The first record is the header, and the columns are found by name. Where a name stands twice,
  the last one is the column.
- The three key columns are `location`, `allele` and `transcript_id`. A header without one of them
  refuses the run at its first row.
- The value columns are `cds_start`, `cds_end`, `ref_codon`, `alt_codon`, `ref_peptide`,
  `alt_peptide` and `consequence_set`. One the header lacks reads as the empty string.

### The output

Of the output, two kinds of line are skipped:

- a line that starts with `#`
- a row of fewer than 14 tab-separated columns

Location, Allele and Feature key a row. Consequence, CDS_position, Amino_acids and Codons are its
values. No field is stripped.

### The join

- Under one key the last row of each side counts.
- The keys are ordered as Python orders tuples of `str`: by code point, a shorter string before
  any string it starts.
- In the report, `Perl rows` and `Rust rows` are the keys of each side. `Unique keys` are the keys
  of both together.

### The comparison

These fields are compared, for every key both sides hold:

- `consequence`: both texts are split on `,` and `&`, empty terms dropped, and compared as sets.
- `cds_start`: the trace's value is compared against the text before the first `-` of
  CDS_position. That happens when both are present and CDS_position is not `-`.
- `ref_codon` and `alt_codon`: they are compared against the two sides of Codons under
  `str.upper()`, the full Unicode mapping of the toolchain's tables. That happens when the trace
  has a reference codon and Codons holds exactly one `/`.
- `ref_peptide` and `alt_peptide`: they are compared against the two sides of Amino_acids,
  exactly. That happens when the trace has a reference peptide and Amino_acids holds exactly one
  `/`.

### The report

The report holds, in this order:

1. Three counts and a blank line.
2. One line per compared key, in key order. A line holds `DISCORD` or `match`, the key, the
   diverging fields in the order of [The comparison](#the-comparison) and both sides' values.
3. The summary. It holds the four totals, each diverging field with its count and its share of the
   discordant rows as `f"{x:.1f}"`, and the 20 most frequent consequence disagreements.

Both lists of the summary keep `Counter.most_common`'s order: the larger count first and, between
equal counts, the one counted first.

The labels `Perl` and `Rust` in the report and in the option names stand for the trace and the
output.

### A trace row shorter than its header

Such a row holds `None` in the columns it does not reach, as `DictReader` fills them. Such a value
prints as `None`, and an absent `alt_peptide` diverges.

Three shapes end the report early. Each gives exit code 1 and one line on standard error, and the
report written so far is kept:

- Two keys that differ first in a field one of them lacks have no order, as `sorted()` has none
  between `None` and a `str`. The report ends after its three counts.
- A compared row without `consequence_set`. The report ends before that row.
- A compared row with a reference codon and without `alt_codon`, where Codons holds one `/`. The
  report ends before that row.

### Exit codes

| Exit code | When |
|---|---|
| 0 | A complete report. |
| 2 | A usage error, with the usage on standard error. |
| 1 | Any other failure, reported as `ERROR: [vep-intermediates-compare] <detail>` on standard error. |

Exit code 1 covers these failures:

- an input that cannot be read or is refused above
- a report path that cannot be written
- a `sort` failure
- a report that ends early

An input failure writes nothing and leaves an existing report file untouched, since both inputs
are read to their ends before the report file is opened. The report may therefore be written over
one of the inputs.

### Memory

How the run holds its rows:

- Each side is read as a stream and reduced to its key and value columns.
- Both sides are ordered at once, each by a child `sort -S 1G`, under `LC_ALL=C` with
  `LC_COLLATE` removed. A side larger than the buffer is sorted in runs that `sort` keeps under
  `TMPDIR` and merges.
- The merge of the two sides holds one row of each.
- The row lines wait in a file until the counts that open the report are known. That file and
  the sorted sides live in a directory under `TMPDIR` that is removed on exit.

The resident memory is therefore bounded by the two `sort` buffers and one entry per distinct
consequence disagreement, whatever the size of the inputs. A host without `sort` orders each side
in memory.

## Layout

| File | What it holds |
|---|---|
| `src/cli.rs` | The command line as `argparse` reads it, the usage line and the help text. |
| `src/input.rs` | Lines under universal newlines, the UTF-8 check, the `csv` reader and the header lookup of the trace, the 14-column rows of the output, the `sort` child. |
| `src/rowcodec.rs` | The row each side hands to `sort`, encoded so that bytewise order is the order of the keys as tuples of strings. |
| `src/compare.rs` | The sorted merge, the last row under a key, the comparison and the report's lines. |
| `src/main.rs` | The two sides in parallel, the temporary directory, the report and the exit code. |
| `tests/golden.rs` and `tests/fixtures/` | Synthetic inputs that reach each branch and the report each run must write. See [The tests](#the-tests). |

### The tests

`tests/golden.rs` and `tests/fixtures/` hold synthetic inputs that reach each branch:

- `trace.tsv` and `output.txt` for the comparison
- the `*_trace.tsv` files for headers in another order, short rows and refused traces

They also hold the report each run must write, byte for byte, as `expected_<run>.txt`.

`cargo test` runs the binary over the fixtures and compares standard output, the report file and
the exit code.

## Build and test

The tool is its own Cargo root outside the repository workspace. Every command names the manifest:

```bash
cargo build --release --locked --manifest-path tools/vep-intermediates-compare/Cargo.toml
cargo test --locked --manifest-path tools/vep-intermediates-compare/Cargo.toml
cargo clippy --all-targets --locked --manifest-path tools/vep-intermediates-compare/Cargo.toml -- -D warnings
cargo fmt --all --manifest-path tools/vep-intermediates-compare/Cargo.toml -- --check
```
