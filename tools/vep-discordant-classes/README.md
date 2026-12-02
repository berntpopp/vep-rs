# vep-discordant-classes

Classes each row of a discordant-tuple table by why it has no equal on the other side.
`scripts/concordance/analyze_all_discordants.py` runs it.

## When to use it

A concordance comparison lists the tuples that one engine wrote and the other did not, a row a
tuple. This tool pairs the reference-only rows of such a table with its scored-only rows. For every
row it names why the row has no equal on the other side:

- the end of its Location alone differs;
- its consequence set differs;
- the other engine annotated the variant under other transcripts;
- the other engine wrote nothing for the variant.

It reads the table of the tuple comparator (`discordant.tsv` of `tools/vep-outputs-compare`) and the
table of the structural-variant comparison. It writes the table again with the class in a last
column, `mismatch_type`, and prints a summary on stdout. Both are fixed to the byte.

`scripts/concordance/analyze_all_discordants.py` runs the tool on every `discordant.tsv` it finds.
[Harness](#harness) describes that run.

## The command

```text
vep-discordant-classes <discordant.tsv> [-o <classified table>]
```

| Argument | What it names |
| --- | --- |
| `<discordant.tsv>` | The one argument is the table to class. |
| `-o`, `--output` | The table to write. The default is `discordant_classified.tsv` in the input's directory. |

[Build and test](#build-and-test) has the build command.

### How the command line is read

The command line is read as CPython's `argparse` reads it.

- `--output` may be shortened to any prefix (`--out`).
- `--output` takes its value as the next argument or after `=`. `-o` takes it as the rest of its own
  argument as well (`-oclassified.tsv`).
- A later value replaces an earlier one.
- Before `--`, a value that stands as an argument of its own and starts with `-` is taken only when
  it is `-` alone, starts like a negative number or holds a space.
- `--` ends the options.
- `-h` and `--help` print the usage and the options.

## Inputs and outputs

| What | Where | Its rules |
| --- | --- | --- |
| The table to class | The one argument | [Columns](#columns) and [Bytes](#bytes) |
| The written table | `-o`, or `discordant_classified.tsv` in the input's directory | [The written table](#the-written-table) |
| The summary | Stdout | [The summary](#the-summary) |
| The lines of a run that ends with exit code 2 or 1 | Stderr | [Exit codes](#exit-codes) |
| The thread bound | `VEP_DISCORDANT_CLASSES_THREADS` | [The thread bound](#the-thread-bound) |

## Contract

### Columns

The first record names the columns. The table of the structural-variant comparison has its own
names for three of them:

| What the column holds | Structural-variant comparison | Tuple comparator |
| --- | --- | --- |
| The engine of a row | `direction` | `source` |
| The file of a row | `source_file` | `file_name` |
| The consequence set of a row | `consequence` | `consequence_set` |

Where a table lacks one of the structural-variant comparison's names, the tuple comparator's is
read in its place.

- Beside these three a table needs `location`, `allele` and `feature`.
- Every other column is carried into the written table unread.
- A row is reference-only where its engine column holds `only_perl` or `missing_in_rust`. It is
  scored-only on any other value.

### Classes

A row's key values are its Location, the start of its Location, its Allele, its Feature and its
consequence set, each compared as text.

The start is the text between the first colon of the Location and the first colon or `-` behind it.
It is the whole Location where the Location holds no colon. The chromosome is no part of it.

Rows are taken in file order, and each row is paired once at most. The classes are given in this
order:

1. `coordinate_only`: a reference-only row and a scored-only row with one start, Allele, Feature and
   consequence set and two different Locations.
   - A reference-only row looks through the scored-only rows of its key from where the
     reference-only row of that key before it stopped. It takes the first whose Location differs
     from its own.
   - The rows it passes on the way, each at its own Location, are not looked at again.
   - Neither is any row of the key once a reference-only row has found no partner.
2. `consequence_swap`: among the rows the first pairing left, a reference-only row and a scored-only
   row with one Location, Allele and Feature.
   - Each reference-only row takes the first scored-only row of its key that is not taken.
   - The two consequence sets are not compared.
3. `transcript_selection`: a row left unpaired whose start and Allele the other engine wrote, in any
   of its rows, under other Features alone.
4. `true_missing` for every other reference-only row and `true_extra` for every other scored-only
   row.

### The written table

The written table holds one header row, the names read and `mismatch_type` behind them. Then comes
every row of the table in file order with its class in that last column.

- Rows end in CR LF.
- A row is written with as many fields as the header names. One that ends early is filled with empty
  fields, and the fields behind the header's last column are dropped.
- An empty line is no row.
- A column whose name the header holds more than once shows, in each of its places, the value of the
  last such column.
- A column named `_start` shows the start of the row's Location.

A table that already holds a `mismatch_type` column is not classed again. Each row keeps the value
it holds there, in that column and in the appended one. Only the rows the second pairing takes are
written `consequence_swap`.

### The summary

Stdout carries these parts:

1. a title between two rules of 70 `=`;
2. `Total discordants: <rows>`;
3. three blocks, each under its own line and a blank line.

The three blocks are:

1. the rows of each class with their share of all rows in percent;
2. the rows of each class and engine value;
3. the thirty largest counts of file and class with their share.

Every block runs from its largest count down, equal counts in the order in which the table first
shows them.

A class, an engine value or a file that the summary would have to print for a row that ends before
that column cannot be printed. The summary then ends with the line before it, and the run ends with
exit code 1, behind a whole written table.

### Bytes

Wherever a byte could be read or written in more than one way it follows a CPython rule, named here
by its CPython name.

- **The input** is text read with universal newlines: strict UTF-8 under any locale, and `\r\n` and
  a lone `\r` each read as `\n`. A byte order mark is not skipped, so the first column name of a
  table that starts with one is not the name it shows.
- **Records** are those of `csv.reader` in the `excel` dialect with a tab delimiter.
  - A field that opens with `"` runs to its closing quote across tabs and line endings.
  - `""` inside it is one quote.
  - Text behind the closing quote is appended to the field.
  - A quote left open ends with the input.
  - A `"` anywhere else is a character of its field.
  - No blank is stripped.
  - A field holds at most 131,072 code points (`csv.field_size_limit()`).
- **Rows** are those of `csv.DictReader`: the first record is the header, an empty line included,
  and empty lines behind it are skipped.
- **The written table** is `csv.writer`'s under `QUOTE_MINIMAL`: a field is written between quotes,
  its quotes doubled, only where it holds a tab, a quote or a line ending.
- **The summary's lines** are the three listed under this item. A text is filled with blanks up to
  its width in code points and never cut. A share is `100 * count / total` to one decimal of its
  exact binary value, a tie going to the even digit. The order of a block is
  `Counter.most_common()`'s.
  - `f"  {class:25} {count:>8} ({share:5.1f}%)"`
  - `f"  {class:25} {engine:12} {count:>8}"`
  - `f"  {file:35} {class:25} {count:>8} ({share:5.1f}%)"`
- **The default table** is `str(pathlib.Path(input).parent / "discordant_classified.tsv")`.

### Order of work

The input is read to its end, and every row classed, before the written table is made or, where it
exists, emptied. A run that refuses its input therefore leaves an existing table as it was and
prints nothing.

A table that names the input itself, by its name or through a link, is written over it with the
classes of the rows it held. The default table of an input named `discordant_classified.tsv` is that
case.

### Exit codes

| Code | The run |
| --- | --- |
| 0 | The table and the summary are written. |
| 2 | A command line that is refused: the usage line, then `vep-discordant-classes: error: <message>`, on stderr. |
| 1 | Any other failure but the one of code 120, with the single line `ERROR: [vep-discordant-classes] <detail>` on stderr. |
| 120 | A summary that stdout does not take, with the line `ERROR: [vep-discordant-classes] stdout: <the system's error>`. |

Exit code 120 is the code CPython ends with when it cannot flush stdout at exit.

The `<detail>` of exit code 1 is one of these:

- `<input>: <the system's error>` for an input that cannot be opened or read;
- `<input>: is a directory`;
- `<output>: <the system's error>` for a table that cannot be made or written;
- `<input>: the byte at offset <n> is not UTF-8`, the offset counted from 0; a gzipped table is this
  case;
- `<input>: no header row` for an input of no bytes;
- `<input>: Unsupported discordant TSV schema; missing required columns: <names>`, the names in code
  point order;
- `<input>: row <n> ends before its location column`, the rows counted from 1 behind the header;
- `<input>: field larger than field limit (131072)`;
- `<input>: more than 4294967294 rows`, the bound of the tool;
- `<input>: the summary ends at a row that ends before its <column> column`;
- `<input>: the table changed while it was read`, where the second read does not find the rows of
  the first;
- a thread bound that is no count.

## Threads and memory

### Memory

The class of a row depends on rows anywhere in the table, so the table is read twice and its text is
never held.

1. The first read keeps four numbers a row, one for each of its Location, Allele, Feature and
   consequence set, and each distinct value of those columns once.
2. The pairing works on the numbers.
3. The second read writes each row with its class and counts the summary.

Memory follows the rows and the distinct values of the four columns, not the bytes of the table. Of
the two halves of a table, its reference-only rows and its scored-only rows, the pairings index the
smaller. The rows of the larger half are held only under the keys the smaller half holds.

Two inputs are held whole instead, since they can be read only once:

- an input that is no regular file (a pipe, `/dev/stdin`);
- an input that the written table replaces.

### Threads

The work is spread over a few threads, each taking its share in row order, so every bound writes the
same bytes.

| Stage | Threads at work |
| --- | --- |
| The first read | The calling thread cuts the text into records and up to four threads number the four columns. |
| The two pairings | They run on one thread, in file order as their definition has it, beside a thread that collects what each engine wrote. The classes are then filled in across the bound. |
| The second read | The calling thread lays out the rows, one thread writes them and one counts. |

### The thread bound

`VEP_DISCORDANT_CLASSES_THREADS=<n>` bounds the threads at work.

- `1` keeps the whole run on the calling thread.
- Unset or empty, the bound is the host's available cores.
- A value that is not a whole number of 1 or more is refused.

It is an environment variable and not an option, since the command line names the table and the
bound changes no byte written.

## Layout

| Path | What it holds |
| --- | --- |
| `src/main.rs` | The run: the input as a file read twice or held whole, the two reads, the order in which the files are opened, the error lines and the exit codes. |
| `src/cli.rs` | The command line as `argparse` reads it, the usage line and the help text. `src/cli_parse_tests.rs` holds its cases. |
| `src/text.rs` | The input as text, in runs: strict UTF-8 and universal newlines. |
| `src/csv.rs` | The reader of records and the writer of a field. `src/csv_tests.rs` holds both to what the `csv` module makes of the same text, at every run length. |
| `src/table.rs` | The header, the two schemas, what each written column shows, and the start of a Location. |
| `src/intern.rs` | The distinct values of a column as numbers, the batches of values on their way to a thread, and sets of rows. |
| `src/scan.rs` | The first read: the header and the numbers of every row. |
| `src/classes.rs` | The two pairings and the class of every row. `src/classes_tests.rs` holds them to tables worked by hand, at every bound. |
| `src/report.rs` | The second read: the written table, the counts and the summary's text. |
| `src/pyfmt.rs` | The CPython formatting rules named above, each with a unit test that holds its bytes. |
| `src/threads.rs` | The thread bound. |
| `tests/fixtures/` | Made-up tables (`<name>.tsv`), and for each the goldens that hold the written table and the summary to the byte (`expected_<name>.tsv`, `expected_<name>.stdout`; a run that writes neither has neither) and its exit code in `cases.tsv`. |
| `.gitattributes` | Beside this page. It keeps the line endings of the files under `tests/fixtures/` as committed. |
| `tests/golden.rs` | The binary over every fixture under five thread bounds, and the error line of each refused fixture. |
| `tests/command_line.rs` | The binary's exit code and bytes for the default table, a table written over its input, a pipe, a device, files that cannot be read or written, refused command lines, the thread bound and help. |
| `tests/common/` | What the test files share. |
| `tests/input_shapes.rs` | The binary over tables made at run time and held to bytes laid out row by row: a table of many runs under every bound, every kind of line ending, quoted fields across the runs, and fields at and past the limit. |

## Build and test

Its own Cargo root outside the repository workspace; every command names the manifest:

```bash
cargo build --release --locked --manifest-path tools/vep-discordant-classes/Cargo.toml
cargo test --locked --manifest-path tools/vep-discordant-classes/Cargo.toml
cargo clippy --all-targets --locked --manifest-path tools/vep-discordant-classes/Cargo.toml -- -D warnings
cargo fmt --all --manifest-path tools/vep-discordant-classes/Cargo.toml -- --check
```

The goldens are the contract in bytes, and `cargo test` holds the binary to them. A change that is
meant to move the contract rewrites the goldens it moves with the binary's own output, so that the
diff of the goldens shows the change:

```bash
cd tools/vep-discordant-classes
target/release/vep-discordant-classes tests/fixtures/tuple.tsv -o tests/fixtures/expected_tuple.tsv \
    > tests/fixtures/expected_tuple.stdout
```

## Harness

`scripts/concordance/analyze_all_discordants.py` runs this tree's release build of the tool,
`tools/vep-discordant-classes/target/release/vep-discordant-classes`, on every `discordant.tsv` it
finds. It reads the classified tables into its pattern map.

- It builds nothing. A build that is missing or is not an executable stops the script before it
  classes a table, with one line that names the build command above.
- A table the tool refuses is skipped with a warning that carries the tool's error line.
