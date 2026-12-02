# vep-prepare-benchmark-vcfs

The concordance harness runs this tool to write each VCF file of a directory as plain text that
every engine of a run annotates alike.

## When to use it

The tool is the input preparation of the concordance harness.
`scripts/concordance/run_concordance.sh` prepares its inputs with this tree's build of the tool:

1. The tool is built through cargo before the first engine run, as the tuple comparator is. A
   build that fails stops the script with one line that names the build command.
2. The script passes the benchmark directory, `<work-dir>/inputs`, `--chrom-mode auto`, the JSON
   cache directory, the assembly and the contig option of the run, and `--max-variants` in smoke
   mode.
3. The script reads the prepared `*.vcf` files and `manifest.json` from `<work-dir>/inputs`.

## The command

```text
vep-prepare-benchmark-vcfs --input-dir DIR --output-dir DIR [--chrom-mode {auto,keep,strip,add}]
    [--cache-dir DIR] [--max-variants N] [--assembly NAME]
    [--canonical-contigs [FILE_OR_LIST]] [--no-canonical-contigs]
```

### Options

| Option                   | What it does |
| ------------------------ | ------------ |
| `--input-dir`            | The directory whose `.vcf` and `.vcf.gz` files are prepared. |
| `--output-dir`           | Where the prepared files and `manifest.json` are written. It is created with its parents. |
| `--chrom-mode`           | The contig naming of the variant lines: `auto` (the default), `keep`, `strip` or `add`. [Contig naming modes](#contig-naming-modes) says what each does. |
| `--cache-dir`            | A converted JSON cache directory, read for its contig naming alone. Only `auto` acts on that naming. |
| `--max-variants`         | Writes at most that many variant lines a file. [The cap](#the-cap) says how. |
| `--assembly`             | Recorded in the manifest. It also decides what the bare `--canonical-contigs` means. |
| `--canonical-contigs`    | On by default: keeps the variant lines on canonical contigs and drops the others. [The canonical-contig filter](#the-canonical-contig-filter) says which contigs those are. |
| `--no-canonical-contigs` | Switches the filter off. |
| `-h`, `--help`           | Print the usage and the options. |

### Contig naming modes

`--chrom-mode` sets the contig naming of the variant lines through their first column:

| Mode    | The first column                                           |
| ------- | ---------------------------------------------------------- |
| `keep`  | Left as it is.                                             |
| `strip` | A leading `chr` is taken off it.                           |
| `add`   | `chr` is put before a name that has none.                  |
| `auto`  | The default: one of the modes above, decided file by file. |

`auto` decides as follows:

- `strip` where the file's first variant line names a `chr` contig and the cache names plain ones
- `add` the other way round
- `keep` in every other case

### The canonical-contig filter

`--canonical-contigs` is on by default. It keeps the variant lines on canonical contigs and drops
the others. The set of canonical contigs depends on whether the option is bare, that is given
without a value, and on `--assembly`:

| How the option is given                                   | The set                                             |
| --------------------------------------------------------- | --------------------------------------------------- |
| Bare, under no `--assembly` or under `GRCh37` or `GRCh38` | The human one: `1` to `22`, `X`, `Y`, `MT` and `M`. |
| With a value                                              | The names in the file the value names, or the comma-separated names of the value itself. |
| Bare, under any other assembly                            | No set: the filter is off for the run and one `WARNING:` line on stdout says so. |

`--no-canonical-contigs` switches the filter off.

### How the command line is read

The command line is read as CPython's `argparse` reads it:

- An option may be shortened to any prefix that fits it alone (`--max 5`).
- An option takes its value as the next argument or after `=`.
- A later value replaces an earlier one.
- As the next argument, a value that starts with `-` is taken only when it is `-` alone, starts
  like a negative number or holds a space.
- `--canonical-contigs` takes the next argument as its value only where that argument is not an
  option.
- `--max-variants` takes what `int()` takes: blanks around the number, a sign, single underscores
  between digits, the decimal digits of any script as Unicode 16.0 lists them, up to 4,300 digits.

## Inputs and outputs

The tool reads every `.vcf` and `.vcf.gz` file of a directory and writes each as plain VCF text
that every engine of a run annotates alike.

| It reads                                              | Named by                             | Detail |
| ----------------------------------------------------- | ------------------------------------ | ------ |
| Every `.vcf` and `.vcf.gz` file of a directory        | `--input-dir`                        | [Inputs](#inputs) |
| The contig naming of a converted JSON cache directory | `--cache-dir`                        | [The naming of a file and of a cache](#the-naming-of-a-file-and-of-a-cache) |
| A contig set, as a file or as a list                  | The value of `--canonical-contigs`   | [A named contig set](#a-named-contig-set) |
| A bound on the worker threads                         | `VEP_PREPARE_BENCHMARK_VCFS_THREADS` | [Threads](#threads) |

| It writes                                   | Where                     | What it holds |
| ------------------------------------------- | ------------------------- | ------------- |
| The prepared files                          | `--output-dir`            | Each input as plain VCF text, as the list below says. |
| `manifest.json`                             | Beside the prepared files | The run's options and, for each file, its counts and the SHA-256 of what was written. |
| One line a file                             | Stdout                    | [Stdout](#stdout) gives the line. |
| The lines of a run that is refused or fails | Stderr                    | [Exit codes](#exit-codes) gives them. |

A prepared file holds:

- header lines as they are
- the first column of every variant line under one contig naming
- under the canonical-contig filter, the variant lines on the canonical contigs alone

The prepared files, the manifest and stdout are fixed to the byte.

## Contract

### Inputs

The inputs are these entries of `--input-dir`, in this order:

1. the entries whose names end in `.vcf`, in code point order
2. the entries whose names end in `.vcf.gz`, in code point order

No other entry is read, and names are matched in the case they are written in.

A name that ends in `.gz` is read as CPython's `gzip` module reads a file:

- member after member
- the header checksum of a member is not checked
- the zero bytes that pad the file after a member are skipped
- a zero-byte file is an empty input
- any other byte where a member would start is a corrupt stream

A prepared file carries its input's name less the `.gz`. Two inputs that are written under one
name are prepared one after the other in input order. The file therefore holds the later one, and
the manifest lists both with the digest each had when it was written.

An input's naming is read first. Then the input is opened, its prepared file is created and its
lines are read. So where `--input-dir` is `--output-dir`, a `.vcf` input is its own prepared file
and is cut to nothing before a line of it is read.

### Lines

Every line is read in the same way:

- A line ends at `\n`, `\r\n` or a lone `\r`, as universal newlines read it.
- A line is decoded as UTF-8 with `errors="replace"`, so a byte outside UTF-8 is written as
  U+FFFD.

**Header lines.** A line that starts with `#` is a header line, wherever it stands. It is written
as it is, its line end as `\n`, and a last line without a line end stays without one.

**Variant lines.** Every other line is a variant line, an empty line and a line that starts with
a byte order mark among them. A variant line goes through these steps:

1. Its first column, the bytes before its first tab, goes through the naming mode.
2. Under the filter, a name that still starts with `chr`, in any letter case, and is not in the
   set then loses those three characters.
3. Under the filter, a line whose name is not in the set is dropped. A set that names a prefixed
   contig keeps that spelling.
4. A variant line that is kept is written with its first column as it came out and a `\n`,
   whatever its line end was.

### The cap

Under `--max-variants N` a file is read up to the first variant line that follows the `N`th
written one:

- Header lines met until then are written.
- Dropped lines count as dropped and not towards `N`.
- Nothing behind that line is read.

`N` at or below zero writes the header lines that precede the first variant line.

### The naming of a file and of a cache

A file's naming is that of the first variant line whose first column is not empty:

| Naming    | Where                                             |
| --------- | ------------------------------------------------- |
| `chr`     | The column starts with `chr`, in any letter case. |
| `plain`   | Otherwise.                                        |
| `unknown` | The file holds no such line.                      |

A cache's naming is that of the first directory, in code point order, under its `transcripts`
directory, else under its `variations` directory. It is `unknown` where neither holds a directory
or no `--cache-dir` is given.

### A named contig set

The value of `--canonical-contigs` names a file where one exists at that path; otherwise it is the
list itself.

- A file is read as UTF-8 text, strictly, in the lines of `str.splitlines()`. A line whose first
  character after its leading blanks is `#` is left out.
- Names are separated by commas and by the blanks of `str.isspace()`.

A value that names no contig ends the run before anything is created.

### The manifest

`manifest.json` holds these keys, in this order:

1. `generated_at_utc`
2. `input_dir`
3. `output_dir`
4. `requested_chrom_mode`
5. `cache_dir`
6. `max_variants`
7. `assembly`
8. `canonical_contigs_policy`: `universal_ensembl_style`, `named_set` or `disabled`
9. `canonical_contigs_filter_active`
10. `canonical_contigs_set`: the names in code point order, or `null`
11. `files`

Each entry of `files` holds these keys:

- `input_file`
- `output_file`
- `detected_input_chrom_style`
- `detected_cache_chrom_style`
- `normalization_mode`
- `headers_written`
- `variants_written`
- `variants_dropped_non_canonical`
- `output_sha256`
- `chr_stripped`: true where the filter took a `chr` off at least one line of the file

The three directories are written as `pathlib.Path.resolve()` names them.

### Stdout

Stdout holds one line a file, in input order:

```text
prepared <input> -> <prepared file> (mode=<mode>, variants=<n>, headers=<n>)
```

- Under the filter, `, canonical_dropped=<n>` stands after the header count.
- ` chr_stripped=true` stands after that where it holds.

Then comes `wrote manifest: <path>`. The `WARNING:` line of a bare filter that names no set comes
first.

### Bytes

Wherever a byte could be written in more than one way it follows a CPython rule, named here by its
CPython name.

| What                     | Its CPython rule |
| ------------------------ | ---------------- |
| The manifest             | It is `json.dumps(indent=2, ensure_ascii=True)` with no newline after it. |
| `generated_at_utc`       | It is `datetime.isoformat()` of the UTC time the manifest is written at: the date, `T`, the time, six decimals of a second where the microseconds are not zero, and `+00:00`. |
| Every directory option   | It is read through `str(pathlib.Path(arg))` and resolved as `os.path.realpath` resolves it without `strict`: against the working directory, through every symbolic link, a component that does not exist kept as it is named. |
| `max_variants`           | It is written as `str(int)` writes the value, at any length. |
| An argument or a file name that is not UTF-8 | It is read as `surrogateescape` reads it. Each such byte is `\udcXX` in the manifest and sorts as that code point, and stdout carries the name in its own bytes. |

### Exit codes

| Code | When                                                                                 |
| ---- | ------------------------------------------------------------------------------------ |
| 0    | Every file, the manifest and stdout are written.                                     |
| 2    | A command line is refused. Stderr holds the usage, then `vep-prepare-benchmark-vcfs: error: <message>`. |
| 1    | A `--canonical-contigs` value names no contig. Stderr holds the one line `error: --canonical-contigs <value> names no contig`, the value as `repr()` writes it. |
| 1    | Any other failure, as below.                                                         |

Any other failure exits 1:

- an input directory that holds no input (the output directory is created first)
- an input that cannot be read or is a corrupt gzip stream
- an output that cannot be written
- a contig list that is not UTF-8
- a thread bound that is no count

Such a run writes one line, `ERROR: [vep-prepare-benchmark-vcfs] <detail>`, on stderr and no
manifest. Stdout holds the lines of the inputs before the first one that failed, which are
prepared whole.

### Where the bytes are not CPython's

- `repr()` escapes every character Unicode does not class as printable. The refusal lines escape
  the ASCII ones, U+0080 to U+00A0, U+00AD, the blanks of `str.isspace()` and a byte outside
  UTF-8, and write any other character as it is.
- After a failure, inputs behind the failed one that were already being prepared are finished, so
  the output directory may hold their prepared files.
- What a failed input leaves of its own prepared file is not fixed.

## Threads

The preparation runs across the host's available cores. Every thread count writes the same bytes
to every file and to stdout.

### The thread bound

`VEP_PREPARE_BENCHMARK_VCFS_THREADS=<n>` bounds the worker threads. It is an environment variable
and not an option, since the command line names the preparation and the thread count changes no
byte of it. A value that is neither empty nor a whole number of 1 or more fails the run.

### How the work is split

Up to eight inputs are prepared at once. An input of up to a mebibyte on disk is prepared on one
thread. For any other input the work is split in this way:

- One thread reads the input and cuts it into pieces.
- The worker threads inflate the pieces of a BGZF file and process the whole lines of every piece.
- One thread joins the lines that cross from a piece to the next and writes the prepared file.
- One thread digests what is written.

A gzip file that is not BGZF is inflated on its reading thread. Under `--max-variants` the lines
are counted in order on one thread and the input is read no further than the cap needs.

No input is held in memory: at most twelve pieces of about two mebibytes each are in flight for
one input, and a single line longer than that is held whole.

## Layout

### Source

| File              | What it holds |
| ----------------- | ------------- |
| `src/main.rs`     | The run: the options resolved, the inputs prepared across threads and reported in input order, the manifest written. |
| `src/cli.rs`      | The command line as `argparse` reads it, the usage and the help text. |
| `src/paths.rs`    | A directory as `pathlib` resolves it, the inputs of a directory in their order, the naming of a cache. |
| `src/contigs.rs`  | The human contig set and the set a `--canonical-contigs` value names. |
| `src/gzip.rs`     | The members of a gzip file as the `gzip` module reads them, and the blocks of a BGZF file. |
| `src/lines.rs`    | What a run of whole lines is written as, and the join of an input's pieces at the lines that cross them. |
| `src/pipeline.rs` | One input from its file to its prepared file and digest: the reading thread, the worker threads, the writing and the digest. |
| `src/manifest.rs` | The manifest's JSON and its time. |
| `src/pyfmt.rs`    | The CPython rules named above, each with a unit test that holds its bytes. |
| `src/lines_tests.rs`, `src/pipeline_tests.rs` and `src/cli_parse_tests.rs` | Unit tests of the line rules, of an input cut at every byte, of both ways an input is prepared (on one thread and across threads) against the goldens, and of the command line. |

### Tests

| File                    | What it holds |
| ----------------------- | ------------- |
| `tests/fixtures/`       | Made-up inputs, two cache layouts, two contig lists, `expected/<case>/` and `expected_help.txt`. [The fixtures](#the-fixtures) says what each holds. |
| `tests/golden.rs`       | The binary over the three fixture directories under the options of every case, and again under several thread bounds, against the goldens. |
| `tests/input_shapes.rs` | The binary over inputs made in the test: files larger than a piece as plain text, one gzip member and BGZF blocks, under several thread bounds, with and without a cap; names outside UTF-8; an input directory that is the output directory; directories named through links. |
| `tests/command_line.rs` | The binary's exit code and bytes for help, refused command lines, a value that names no contig, a thread bound that is no count and runs that fail. |
| `tests/common/`         | What the test files share. |

### The fixtures

`tests/fixtures/` holds made-up inputs in three directories:

| Directory  | Its inputs                                                               |
| ---------- | ------------------------------------------------------------------------ |
| `contigs/` | The two namings and contigs that are dropped.                            |
| `shapes/`  | Line ends, bytes outside UTF-8, empty inputs, two inputs under one name. |
| `gzip/`    | BGZF blocks, members with every header field, zero padding.              |

It also holds two cache layouts, two contig lists and these:

- `expected/<case>/`, which holds the prepared files, `manifest.json` and `stdout.txt` of one run
  each
- `expected_help.txt`, which holds the help

A golden carries `{{INPUT_DIR}}`, `{{OUTPUT_DIR}}`, `{{FIXTURES}}` and `{{GENERATED_AT}}` for the
values that depend on the checkout and the run. A `.gitattributes` beside this page keeps the line
endings of every fixture as committed.

## Build and test

The tool is its own Cargo root outside the repository workspace; every command names the manifest:

```bash
m=tools/vep-prepare-benchmark-vcfs/Cargo.toml
cargo build --release --locked --manifest-path $m
cargo test --locked --manifest-path $m
cargo clippy --all-targets --locked --manifest-path $m -- -D warnings
cargo fmt --all --manifest-path $m -- --check
```

Nothing regenerates the goldens. The files under `tests/fixtures/expected/` are the contract:
`cargo test` holds the binary to them, and a change of the contract changes them in the same
commit.
