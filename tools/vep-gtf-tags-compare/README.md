# vep-gtf-tags-compare

Compares the transcript tags of a GTF with the transcript attributes of a JSON cache and reports,
for each of four attributes, which transcripts disagree.

## When to use it

`vep-cache-builder --gtf` turns the `tag` values on each GTF `transcript` line into the four cache
attributes VEP keeps. A cache converted from an Ensembl VEP cache holds the same four from the
Ensembl core database.

The GTF `tag` values and the cache attribute each one becomes:

| GTF `tag` value | Cache attribute |
|---|---|
| `basic` or `gencode_basic` | `gencode_basic` |
| `gencode_primary` | `gencode_primary` |
| `cds_start_NF` | `cds_start_NF` |
| `cds_end_NF` | `cds_end_NF` |

The right-hand column holds the four codes this page speaks of.

This tool reads a GTF the way the builder does and the transcript shards of a cache the way the
runtime does. For each of the four codes it reports how many transcripts agree on its presence and
which disagree.

It prints a summary on stdout and, with `--out`, writes a JSON report. Both are fixed to the byte.

## Command

```text
vep-gtf-tags-compare --gtf <GTF> --cache <JSON cache directory> [--out report.json] \
    [--max-mismatches 50]
```

The four options:

| Option | What it names |
|---|---|
| `--gtf` | The GTF. A name that ends in `.gz` is gunzipped on read. |
| `--cache` | The cache directory, the one that holds `transcripts/<chromosome>/`. |
| `--out` | The JSON report. Its directory has to exist, and an empty value writes no report. |
| `--max-mismatches` | How many disagreeing transcripts a code keeps as examples in the report (default 50). A count at or below zero keeps none. |

Stdout shows the first five of the examples a code keeps.

### How the command line is read

The command line is read as CPython's `argparse` reads it:

- An option may be shortened to any prefix (`--g`, `--max`).
- An option takes its value as the next argument or after `=`.
- A later value replaces an earlier one.
- Given as the next argument, a value that starts with `-` is taken only when it is `-` alone,
  starts like a negative number in ASCII digits or holds a space.
- `--max-mismatches` takes what `int()` takes in ASCII digits: blanks around the number, a sign,
  single underscores between digits, up to 4,300 digits. A digit outside ASCII, which `int()`
  reads, is refused.
- `-h` and `--help` print the usage and the options.

## Inputs and outputs

What a run reads:

| Input | What it is | Described under |
|---|---|---|
| The GTF | The file `--gtf` names, read as text. | The GTF side, Bytes, Gzip and streams |
| The shards | The transcript shards of the cache directory `--cache` names. | The cache side, Bytes, Gzip and streams |
| `VEP_GTF_TAGS_COMPARE_THREADS` | An environment variable that bounds the threads at work. | Threads |

What a run writes:

| Output | What it is | Described under |
|---|---|---|
| The summary | Lines on stdout: one line of transcript counts, then one line a code with the code's first five examples under it. | The report and the summary |
| The report | One JSON object, in the file `--out` names. | The report and the summary |
| Error lines | Lines on stderr, for a run that exits 2 and for a run that exits 1 on a failure. | Exit codes |

## Contract

The contract is set out in the sections that follow, from the GTF side to the bounds.

### The GTF side

A line counts when all three hold:

- it does not start with `#`;
- it has nine tab-separated columns or more;
- its third column is `transcript`.

Its ninth column is read in three steps:

1. The column is split on `;`.
2. Each part is stripped and, where it holds a space, split at the first one into a key and a
   value.
3. The value is stripped and then freed of the double quotes at its ends.

The last `transcript_id` names the line, cut at its first `.`. A line without one is passed over,
and an empty id is an id like any other.

Each `tag` whose value is one of the five kept tags adds its code. The five kept tags are the
values in the left-hand column of the table under When to use it. The lines of one id add up to
one set of codes.

### The cache side: the shards

The shards are the `.json` and `.json.gz` files under `transcripts/` of the cache directory, or
under the cache directory itself where it holds no `transcripts` directory.

They are read in one order: top down, the files of a directory sorted by name, then its
subdirectories in the order the directory lists them. A symbolic link to a directory is not
followed.

### The cache side: the transcripts of a shard

A shard is one JSON document. Where its transcripts stand depends on what the document is:

- **A top-level array.** Its transcripts are the elements of the array.
- **A top-level object.** Its transcripts are the elements of every array that is a member of the
  object, in member order. A repeated member name keeps its first place and its last value.
- **Any other document.** It holds none.

An element Python counts false (`null`, `false`, zero, an empty string, array or object) is passed
over. Any other element that is no object ends the run.

### The cache side: ids and codes

**The id.** A transcript's id is `str(value).split(".")[0]` of its `stable_id`. The value is read
by its type:

- a string as it stands;
- `null` as `None`;
- `true` as `True`;
- a number as `repr` writes it.

A transcript without an id, or with an empty one, is passed over.

**The codes.** A transcript's codes are the `code` strings among the four that the objects of its
`attributes` array carry. `attributes` that is missing, false to Python, a string or an object
carries none.

**Copies of one id.** A stable id stored in several shards counts once, with the codes of its
first copy in reading order. `attributes` that is `true` or a number other than zero ends the run
where the copy is the first of its id, and is read past on a later copy.

### The comparison

The transcripts both sides hold are compared code by code, in the order of their ids by code
point.

A code counts the transcripts on which the two sides agree, those on which they disagree and those
that carry it on each side. It keeps its first disagreements as examples while it holds fewer than
`--max-mismatches`.

A transcript only one side holds is counted and is no disagreement.

### The report and the summary

**The report.** The report is one object with three members:

| Member | What it holds |
|---|---|
| `transcripts` | `gtf`, `cache`, `shared`, `gtf_only`, `cache_only` |
| `per_code` | The four codes, in the order of the table under When to use it. |
| `exact_agreement` | True when no code disagrees. |

Each code of `per_code` has `agree`, `disagree`, `present_in_gtf`, `present_in_cache` and
`examples`. An example is a `transcript` id with `gtf` and `cache` as booleans.

**The summary.** Stdout holds one line of transcript counts, then one line a code and under it the
code's first five examples as `<id>: gtf=True cache=False`.

### Bytes

Wherever a byte could be read or written in more than one way it follows a CPython rule, named
here by its CPython name.

**What is read.**

- The GTF is text with universal newlines: `\n`, `\r\n` and a lone `\r` each end a line.
- Both inputs are UTF-8, and a byte outside UTF-8 anywhere in them ends the run.
- GTF parts are stripped with `str.strip()`'s whitespace set (U+001C to U+001F included).
- A shard is read by the grammar of `json.load`, set out below.

**The shard grammar.** The grammar of `json.load` is strict JSON:

- plus `NaN`, `Infinity` and `-Infinity`;
- plus a `\u` escape of a lone surrogate;
- without a byte order mark;
- without a control character inside a string;
- without an integer of more than 4,300 digits.

**What is written.**

- The report is `json.dump(indent=1)` with `ensure_ascii` escapes and a final newline.
- The stdout counts are grouped as `f"{n:,}"`.
- On stdout the code is padded as `{code:<16}` and its four counts as `{n:>9,}`, `{n:>7,}`,
  `{n:>8,}` and `{n:>8,}`.

### Gzip and streams

An input whose name ends in `.gz` is read as the `gzip` module reads it:

- member after member;
- the zero bytes that pad the file after a member are skipped;
- a zero-byte file is an empty input;
- any other byte where a member would start is a corrupt stream.

The GTF and every shard are read as streams. A shard is read through a window that grows to the
longest string the shard holds. Each value the comparison does not read is skipped under the same
grammar, the shard grammar under Bytes.

The run holds the ids and code sets of both sides and one window a thread. It never holds a
shard's document and never the cache.

### Exit codes

| Exit code | When |
|---|---|
| 0 | Every code agrees on every shared transcript. |
| 1 | A code disagrees. The summary and the report are written as on exit 0. |
| 1 | Any other failure. **Exit 1 on a failure** below lists them. |
| 2 | The command line is refused, or `--gtf` names nothing or `--cache` no directory. |

**Exit 2.** Both cases write to stderr:

- A command line that is refused writes the usage line, then
  `vep-gtf-tags-compare: error: <message>`.
- A `--gtf` that names nothing or a `--cache` that names no directory writes the line below. The
  name in brackets is a fixed part of the line.

```text
ERROR: [compare_gtf_tags_to_cache] --gtf must be a file and --cache a directory
```

**Exit 1 on a failure.** The exit code is 1 as well on any other failure:

- an input that cannot be read, is no UTF-8 or is a corrupt gzip stream;
- a shard outside the grammar;
- an element or `attributes` value that ends the run.

Such a run writes one line, `ERROR: [vep-gtf-tags-compare] <file>: <detail>`, on stderr, no
summary and no report. An `--out` that cannot be written fails the same way after the summary is
on stdout.

### Bounds

Each row sets what the tool does beside what Python does:

| This tool | Python |
|---|---|
| A `stable_id` that is an array or an object ends the run. | Python makes an id of its `repr`. |
| Arrays and objects nest to any depth. | Python stops at its recursion limit. |
| Text is UTF-8 under any locale. | Python reads a `.gz` input and writes stdout in the locale's encoding. |

## Threads

The inputs are read across the host's available cores. The GTF is one task and every shard one
more, and the tasks share the threads.

`VEP_GTF_TAGS_COMPARE_THREADS=<n>` bounds the threads at work:

- `1` keeps the whole run on the calling thread.
- A value that is not a whole number of 1 or more is refused, except an empty one, which is read
  as an unset variable.
- It is an environment variable and not an option, so that the command line holds the four
  options alone.

Every thread count writes the same bytes. The shards are merged in reading order once they are
read, so the first copy of a stable id is the same copy on any count.

## Layout

| Path | What it holds |
|---|---|
| `src/main.rs` | The command line as `argparse` reads it, the reading tasks and the exit codes. |
| `src/input.rs` | How a file is opened, the members of a gzip file and the zero padding after them, and the records of a text. |
| `src/gtf.rs` | The `transcript` lines of a GTF, their ids and their kept tags. |
| `src/json.rs` | The stream scanner of a JSON document under the shard grammar that Bytes sets out. |
| `src/cache.rs` | The shards in reading order, the transcripts of a shard and the merge that keeps the first copy of every stable id. |
| `src/report.rs` | The comparison, the JSON report and the stdout lines. |
| `src/pyfmt.rs` | The CPython rules this page names, each with a unit test that holds its bytes. |
| `src/threads.rs` | The thread bound and the indexed fan-out. |
| `tests/fixtures/` | Made-up GTFs and caches, `cases.tsv` and `expected/`. **The fixtures** below lists them. |
| `tests/golden.rs` | The tests of the binary. **The golden tests** below lists them. |

### The fixtures

`tests/fixtures/` holds made-up GTFs and caches in these directories:

- `agree/`
- `disagree/`
- `shapes/`, with every value shape the two readers meet
- `many/`, with counts past a thousand
- `edge/`
- `faults/`, with one refused input each

Two more entries stand beside them:

- `cases.tsv`, with one command line a row;
- `expected/`, with the stdout, stderr and report of each row to the byte.

A `.gitattributes` there keeps the line endings as committed.

### The golden tests

`tests/golden.rs` holds:

- the binary over every row of `cases.tsv` on one thread, on two and on the host's default;
- a generated cache of 60 shards that store each transcript up to three times, over five thread
  counts;
- the thread bound;
- the failure line.

## Build and test

The tool is its own Cargo root outside the repository workspace. Every command names the manifest:

```bash
cargo build --release --locked --manifest-path tools/vep-gtf-tags-compare/Cargo.toml
cargo test --locked --manifest-path tools/vep-gtf-tags-compare/Cargo.toml
cargo clippy --all-targets --locked --manifest-path tools/vep-gtf-tags-compare/Cargo.toml -- -D warnings
cargo fmt --all --manifest-path tools/vep-gtf-tags-compare/Cargo.toml -- --check
```

### Rewriting a golden

The goldens are the contract in bytes, and `cargo test` holds the binary to them.

A change that is meant to move the contract rewrites the goldens it moves with the binary's own
output, so that the diff of the goldens shows the change.

From `tests/fixtures`, for a row of `cases.tsv` named `agree`:

```bash
../../target/release/vep-gtf-tags-compare --gtf agree/genes.gtf --cache agree/cache \
    --out expected/agree.json > expected/agree.stdout
```
