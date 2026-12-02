# vep-storable-dump

Writes named transcripts of an Ensembl VEP Storable cache as `Data::Dumper` text, for anyone who
compares two cache builds field by field.

## When to use it

Use it for a field-level comparison of two cache builds. The tool writes the transcripts that a
list names as `Data::Dumper` text, one block per transcript. Each prediction matrix is summarised
as its length and its translation digest, so that the text stays readable.

`tools/vep-storable-transcript-classes` reads two such dumps.

The tool reads the Storable images itself and needs no Perl.

## Command

```bash
vep-storable-dump <cache_dir> <ids.txt> <out.txt>
```

The binary is built with the first command of [Build and test](#build-and-test).

## Inputs and outputs

### Inputs

| Input | What it is |
|---|---|
| `cache_dir` | The directory of one cache (`.../homo_sapiens/116_GRCh38`). |
| `ids.txt` | Holds one transcript id a line, without a version. |
| `VEP_STORABLE_DUMP_THREADS` | Sets the number of worker threads (default: the host's cores). |

[The ids](#the-ids) says which lines of the list name an id.

### Outputs

| Output | What it holds |
|---|---|
| `out.txt` | One block per transcript that is dumped. [A block](#a-block) gives its form. |
| Standard error | One line when the run reaches its end, which [The end of a run](#the-end-of-a-run) gives. |

### Exit codes

| Exit code | When |
|---|---|
| 0 | The run reaches its end. |
| 255 | Fewer than three arguments are given, or the run dies after the output file is opened. |
| The system's error number | The list of ids cannot be opened. |

## Contract

The output is fixed to the byte: the file, every line on standard error and the exit code.
`tests/fixtures/expected/` holds the reference bytes of 32 runs, made by perl 5.34.0 with Storable
3.23, Data::Dumper 2.179 and IO::Uncompress::Gunzip 2.102, and `cargo test` holds the binary to
them. Where a byte could be written in more than one way it follows the rule of the Perl module
that defines it, named here by its Perl name.

### Command line

Three arguments are needed. With fewer the tool prints
`usage: <program> <cache_dir> <ids.txt> <out.txt>` on standard error and exits 255. Arguments past
the third are not read.

### The ids

The list is read first. One that cannot be opened gives
`cannot read <ids.txt>: <the system's reason>`, and the exit code is the system's error number.

A line names an id when it opens with `ENS`. Its line feed and a final `.<digits>` are taken off,
and the rest is the id, whatever it holds. A carriage return or further columns stay part of it
and name no transcript. Every other line is passed over.

### The walk

The walk goes in this order:

1. The output file is opened next, after the list is read. One that cannot be opened gives
   `cannot write <out>: <reason>`.
2. The chromosome directories `1` to `22`, `X`, `Y` and `MT` are read in that order.
3. In each directory the files named `<digits>-<digits>.gz` are the transcript shards, in the byte
   order of their names.
4. A shard file is read as `IO::Uncompress::Gunzip::gunzip` and Storable's `fd_retrieve` read it,
   and its transcripts are listed, as `tools/vep-storable-digest` does (its README's
   "A shard file").

### A transcript

A transcript is dumped when both of these hold:

- its `stable_id` without a final `.<digits>` is an id of the list;
- no earlier transcript of the walk had that id.

An item that is undef, one without a `stable_id` and one whose `stable_id` is a reference are
passed over. An item that is a string or a reference to anything but a hash ends the run with
Perl's message for it.

### A block

A block is `### <id>`, a line feed, the text, and an empty line. The text is what
`Data::Dumper::Dumper` returns under `$Data::Dumper::Sortkeys = 1`, `$Data::Dumper::Indent = 1`
and `$Data::Dumper::Terse = 1` for a copy of the transcript.

The copy is made by these rules:

- The copy is an unblessed hash of the transcript's own values, so the text opens with `{`.
- Where `_variation_effect_feature_cache` is an unblessed hash it is copied the same way. Where
  that copy's `protein_function_predictions` is an unblessed hash, every value of it is replaced
  by a string, which [A prediction matrix](#a-prediction-matrix) gives.
- Every other value is the transcript's own, at any depth.
  [The text of a value](#the-text-of-a-value) gives how it is written.

### A prediction matrix

The string that replaces a value of `protein_function_predictions` is one of two:

| The value | The string |
|---|---|
| A reference that is not blessed into the class `0` | `matrix:<length> md5:<translation_md5>` |
| Any other value | `none` |

The first string has two parts:

- `<length>` is the length of `matrix` in characters, or `undef` where it is undef;
- `<translation_md5>` is the digest, or empty where it is undef.

A matrix that is a reference to anything but a hash ends the run.

### The text of a value

A value is written by these rules:

| The value | Its text |
|---|---|
| A hash | `{`, its keys in the order of Perl's `cmp` one a line, `}` |
| An array | `[`, its items one a line, `]` |
| A blessed value | `bless( <value>, '<class>' )` |
| An integer | Bare, in quotes when it is more than ten characters |
| A string | In quotes |
| A value met a second time | The path of its first place |

Each level is two spaces deeper. `tools/vep-storable-digest`'s README gives the rules in full
under `md5_full`.

### The transcript inside its translation

A transcript's translation holds a reference to the transcript itself. The copy is another hash,
so that reference is dumped as the whole transcript once more, matrices included, under
`'translation' => ... 'transcript' => bless( {`.

### The end of a run

The run ends with one line on standard error:

```text
[dump_storable_transcripts] <cache_dir>: <n> of <m> requested transcripts dumped
```

The exit code is 0.

### Order and cores

Shards are read and dumped on the worker threads, one shard a thread. Their blocks are written by
one thread in the order of the walk, so the file is the same at any thread count.

A worker starts no shard more than twice the thread count ahead of the writer: a whole shard is
held in memory for each shard in flight, and never a whole cache.

### Differences from Perl

**Where the tool does not write what Perl writes.** A reference run that meets one of these cases
holds the tool's bytes for it.

Lines on standard error and the exit code:

- A line that Perl ends with the place of a `die` (` at <file> line <n>.`, also chained) is printed
  without it.
- A run that dies after the output file is opened exits 255. Perl exits with the error number its
  last failed system call left, which depends on what the run did before (2 once a chromosome
  directory was absent).

Values and the order they are read in:

- A matrix or a translation digest that is itself a reference: Perl writes its address in memory,
  or the length of that address, which no other run repeats; the tool stops and says so.
- A shard whose hash holds several lists of transcripts: Perl walks a hash in an order of its own
  that changes from run to run; the tool walks it in the order the image stores it.
- `\d` in an id's version is an ASCII digit, also on a string with Perl's UTF-8 flag, where Perl
  takes any Unicode digit.

The cache path, a failed write and images that are refused:

- A cache directory whose path holds white space or one of `*?[]{}~\` is read as the directory it
  names; Perl's `glob` reads such a path as a pattern.
- A write to the output file that fails ends the run with `cannot write <out>: <reason>`, where
  Perl's `print` returns false and ends nothing.
- Images Storable 3.23 refuses are refused with its message, and what the reader does not decode
  with the reader's own, as in `tools/vep-storable-digest`.

## Layout

### Source files

| File | What it holds |
|---|---|
| `src/lib.rs` | The modules, all but one compiled from other tools by `#[path]`. |
| `src/run.rs` | The list of ids, the copy of a transcript that is dumped, and the run. |
| `src/main.rs` | The command line. |

### Modules compiled from other tools

`src/lib.rs` compiles these modules by `#[path]`:

| From | The modules |
|---|---|
| `tools/vep-storable-to-json` | The reader of Storable images, Perl's handling of a retrieved value, Storable's outcomes and the worker threads. |
| `tools/vep-storable-digest` | The shards of a cache, `Data::Dumper`'s text and Perl strings. |

### Tests

`tests/golden.rs` with `tests/fixtures/` runs the binary against the reference bytes of 32 runs,
each on one thread and on four. The runs go over the caches of
`tools/vep-storable-digest/tests/fixtures/caches/` and the three of `tests/fixtures/caches/`
(`README.md` there says what they hold).

## Build and test

The tool has its own Cargo root outside the repository workspace, and every command names the
manifest:

```bash
cargo build --release --locked --manifest-path tools/vep-storable-dump/Cargo.toml
cargo test --locked --manifest-path tools/vep-storable-dump/Cargo.toml
cargo clippy --all-targets --locked --manifest-path tools/vep-storable-dump/Cargo.toml -- -D warnings
cargo fmt --all --manifest-path tools/vep-storable-dump/Cargo.toml -- --check
```

The package compiles files of `tools/vep-storable-to-json` and of `tools/vep-storable-digest` by
`#[path]` (`src/lib.rs` names them), and its tests read the caches of the second. It therefore
builds and tests with those two directories beside it, as in a checkout of the repository. A copy
of this directory alone does not build.

The reference bytes are the contract, and `cargo test` holds the binary to them. A change that is
meant to move the contract rewrites the files it moves under `tests/fixtures/expected/<case>/` with
the binary's own output, so that the diff of the fixtures shows the change.
