# vep-storable-digest

Writes one line per transcript of an Ensembl VEP Storable cache, for anyone who compares two builds
of a cache transcript by transcript.

## When to use it

Use it when two builds of a cache are to be compared transcript by transcript. The tool writes a
file of one line per transcript, and `tools/vep-storable-digest-join` joins two such files.

The tool reads the Storable images itself and needs no Perl.

## Command

```bash
vep-storable-digest <cache_dir> <out.tsv>
```

The binary is built with the first command of [Build and test](#build-and-test).

## Inputs and outputs

### Inputs

| Input | What it is |
|---|---|
| `<cache_dir>` | The directory of one cache (`.../homo_sapiens/116_GRCh38`). |
| `<out.tsv>` | The file the lines are written to. |
| `VEP_STORABLE_DIGEST_THREADS` | Sets the number of worker threads (default: the host's cores). |

### The output file

Each line of the output file is one transcript:

```text
stable_id  contig  start  end  md5_full  md5_content
```

| Column | What it holds |
|---|---|
| `stable_id` | The transcript's id, without a final `.<digits>`. |
| `contig` | The name of the chromosome directory the transcript is read from. |
| `start`, `end` | The transcript's `start` and `end`, written as Perl writes the scalar. |
| `md5_full` | The MD5 of the transcript's `Data::Dumper` text. |
| `md5_content` | The MD5 of the same text after what a cache build changes without changing what Ensembl VEP annotates is taken out. |

Three things are taken out for `md5_content`:

- the keys `dbID`, `adaptor`, `created_date`, `modified_date` and `_gene_version` at every depth;
- the difference between an integer stored as a number and one stored as a string;
- the classes values are blessed into.

[A transcript](#a-transcript), [`md5_full`](#md5_full) and [`md5_content`](#md5_content) give the
rules in full.

### Exit codes

| Exit code | When |
|---|---|
| 0 | The run reaches its end and no conflict was met. |
| 1 | The run reaches its end and a conflict was met. |
| 255 | Fewer than two arguments are given, or the run dies. |
| The system's error number | The output file cannot be opened. |

[A transcript met again](#a-transcript-met-again) says what a conflict is.

## Contract

The output is fixed to the byte: the file, every line on standard error and the exit code.
`tests/fixtures/expected/` holds the reference bytes of 24 runs, made by perl 5.34.0 with Storable
3.23, Data::Dumper 2.179, Digest::MD5 2.58 and IO::Uncompress::Gunzip 2.102, and `cargo test` holds
the binary to them. Where a byte could be written in more than one way it follows the rule of the
Perl module that defines it, named here by its Perl name.

### Command line

Two arguments are needed. With fewer the tool prints `usage: <program> <cache_dir> <out.tsv>` on
standard error and exits 255. Arguments past the second are not read.

### The walk

The walk goes in this order:

1. The output file is opened first. A file that cannot be opened gives the line
   `cannot write <out>: <the system's reason>`, and the exit code is the system's error number.
2. Only the chromosome directories `1` to `22`, `X`, `Y` and `MT` are read, in the order their
   names sort as strings (`1`, `10`, `11`, ..., `2`, `20`, ..., `MT`, `X`, `Y`). One that is absent
   is passed over.
3. In a directory the files named `<digits>-<digits>.gz` are the transcript shards, read in the
   byte order of their names. `_var.gz` and `_reg.gz` files and every other name are not read.

### A shard file

A shard file is read as `IO::Uncompress::Gunzip::gunzip($file => \$buffer)` reads it, then as
Storable's `fd_retrieve` reads the result. Reading a file that way means:

- the first gzip member alone is read, whatever follows it;
- the member's checksum and length are not checked;
- a file that does not open with the gzip magic is read as its own bytes.

The image is a hash of lists of transcripts or a list of transcripts. A hash holds one list a
chromosome, and a list that is undef or another false value is empty. An image that ends early
holds no transcript and still counts as a shard file.

### A transcript

A transcript is an item that is a reference. One blessed into the class `0` is not taken.

- **The id** is `stable_id`, or `_stable_id` where that is undef, without a final `.<digits>`. An
  item with neither is passed over.
- **`start` and `end`** are written as Perl writes the scalar: an integer as its digits, a double
  with C's `%.15g`, undef as the empty string.
- **The line** is written by Perl's `print`. A string with Perl's UTF-8 flag goes out one byte a
  character when every character of the line is below 256, else as UTF-8.

### A transcript met again

A transcript that spans a shard boundary is in two shards. The first copy is written. A later copy
of the same id is counted as a duplicate.

When the later copy's `md5_content` is not the first copy's, it is also counted as a conflict, with
the line `WARN: <id> differs between two shards of <cache_dir>` on standard error.

### The end of a run

The run ends with one line on standard error:

```text
[compare_storable_cache_versions] <cache_dir>: <n> shard files, <n> transcript records, <n> distinct transcripts, <n> shard-boundary duplicates, <n> conflicting duplicates
```

The exit code is 1 when a conflict was met, else 0.

### `md5_full`

`md5_full` is `Digest::MD5::md5_hex` of what `Data::Dumper::Dumper` returns for the transcript, by
the module's compiled implementation. It returns that text under three settings:

- `$Data::Dumper::Sortkeys = 1`
- `$Data::Dumper::Indent = 0`
- `$Data::Dumper::Terse = 1`

The text has one form for each kind of value:

| Value | Its text |
|---|---|
| A hash | `{'key' => value,...}` with its keys in the order of Perl's `cmp`. |
| An array | `[item,...]`. |
| A blessed value | `bless( <value>, '<class>' )`. |
| A compiled pattern blessed into `Regexp` | `qr/<source>/<flags>`. |
| A scalar the cache stores as an integer | Its digits, in quotes when they are more than ten characters. |
| A scalar the cache stores as a string | In single quotes with `'` and `\` escaped, also when it is all digits. |
| A double | The quoted text Perl gives it. |
| undef | `undef`. |
| A string with Perl's UTF-8 flag that holds a character above 127 | In double quotes with those characters as `\x{<hex>}` and `"`, `\`, `$` and `@` escaped. |
| A version string | Its literal. |
| A reference to a scalar | `\<scalar>`, a blessed one `do{\(my $o = <scalar>)}`. |
| A value met a second time | The path of its first place, as the paragraph under this table says. |
| A weak reference whose target nothing else holds | `undef`, as it is to Perl once the image is read. |

A hash and an array are written with no white space but the ` => `.

A value met a second time is the path of its first place (`$VAR1->{'_trans_exon_array'}[0]`,
`$VAR1` for the transcript itself). A hash or an array is written by the path of the reference that
first led to it. A scalar a reference also points at is written as `\<path>` or `${<path>}`.

### `md5_content`

`md5_content` is the same digest of a copy of the transcript. The copy follows these rules:

- A hash or an array, blessed or not, is an unblessed one.
- The five keys (`dbID`, `adaptor`, `created_date`, `modified_date` and `_gene_version`) are left
  out of every hash.
- A scalar whose text is an optional `-` and ASCII digits is the number `<text> + 0`. The number is
  an integer while it fits 64 bits, signed or unsigned. Past that it is a double, which is written
  as a quoted string.
- A reference to a scalar is a reference to a copy of that scalar as it stands.
- A hash or an array reached twice is copied once, so the copy shares what the transcript shares.
- A reference to anything else (a reference, a compiled pattern, a version string, a value blessed
  into the class `0`) stays the reference it is, to the value it points at, class and keys
  included.

### Order and cores

Shards are read and digested on the worker threads, one shard a thread. Their lines are written by
one thread in the order of the walk, so the file and the lines of a run are the same at any thread
count.

A worker starts no shard more than twice the thread count ahead of the writer. A whole shard is
held in memory for each shard in flight, and never a whole cache.

### Differences from Perl

**Where the tool does not write what Perl writes.** A reference run that meets one of these cases
holds the tool's bytes for it.

Lines on standard error and the exit code:

- A line that Perl ends with the place of a `die` (` at <file> line <n>.`, also chained) is printed
  without it: `Not a HASH reference`, `File is not a perl storable`.
- A run that dies exits 255. Perl exits with the error number its last failed system call left,
  which depends on what the run did before (2 once a chromosome directory was absent).
- The reason after `gunzip <file> failed: ` is the tool's own wording (`the deflate stream is
  damaged or short`), not the module's.
- Perl's own warning lines (`Wide character in print`) are not printed.

Values and the order they are read in:

- A reference where an id, a start or an end is expected: Perl writes its address in memory, which
  no other run repeats; the tool stops and says so.
- A shard whose hash holds several lists of transcripts: Perl walks a hash in an order of its own
  that changes from run to run; the tool walks it in the order the image stores it.
- `\d` in the id's version and in the test for an integer is an ASCII digit, also on a string with
  Perl's UTF-8 flag, where Perl takes any Unicode digit.
- An integer past 64 bits becomes the nearest double; Perl's own conversion can differ from it in
  the last place.

The cache path, a failed write and images that are refused:

- A cache directory whose path holds white space or one of `*?[]{}~\` is read as the directory it
  names; Perl's `glob` reads such a path as a pattern.
- A write to the output file that fails ends the run with `cannot write <out>: <reason>`, where
  Perl's `print` returns false and ends nothing.
- Images Storable 3.23 refuses (another native layout, a later binary major, the boolean opcodes of
  binary minor 12) are refused with its message.
- Tied values, hooks, code references and an opcode the format does not define are refused with the
  reader's own message, which names the opcode and its offset.

## Layout

### Source files

| File | What it holds |
|---|---|
| `src/lib.rs` | The modules, and the ones compiled from `tools/vep-storable-to-json` by `#[path]`. |
| `src/shards.rs` | The shards of a chromosome directory, `gunzip` and `fd_retrieve` on one, the list of its transcripts, and the weak references Perl clears. |
| `src/dumper.rs` | `Data::Dumper`'s text for a value of an image or of an overlay beside it. |
| `src/digest.rs` | The copy behind `md5_content` and the line of a transcript. |
| `src/md5.rs` | MD5. |
| `src/text.rs` | Perl strings joined and printed. |
| `src/run.rs` | The run. |
| `src/main.rs` | The command line. |

`tools/vep-storable-dump` compiles `src/dumper.rs`, `src/shards.rs` and `src/text.rs` by `#[path]`.

### Modules compiled from another tool

`src/lib.rs` compiles these modules from `tools/vep-storable-to-json` by `#[path]`:

| Module | What it is |
|---|---|
| `storable` | The reader of Storable images. |
| `perl`, `number`, `json` | What Perl does with a retrieved value. |
| `shard` | Storable's outcomes for an image. |
| `pool` | The worker threads. |

### Tests

| Test | What it checks |
|---|---|
| `tests/dumper.rs` with `tests/fixtures/values/` | The dumper against `Data::Dumper`'s own text for 16 images, at both indentations. |
| `tests/crafted_images.rs` | The dumper and the content copy on images built in the test, nested to `Data::Dumper`'s recursion limit of 1,000 levels and past it, on a stack of a worker thread's size. |
| `tests/golden.rs` with `tests/fixtures/caches/` and `tests/fixtures/expected/` | The binary against the reference bytes of 24 runs, each on one thread and on four. |

`tests/fixtures/caches/README.md` says what each cache holds.

## Build and test

The tool has its own Cargo root outside the repository workspace, and every command names the
manifest:

```bash
cargo build --release --locked --manifest-path tools/vep-storable-digest/Cargo.toml
cargo test --locked --manifest-path tools/vep-storable-digest/Cargo.toml
cargo clippy --all-targets --locked --manifest-path tools/vep-storable-digest/Cargo.toml -- -D warnings
cargo fmt --all --manifest-path tools/vep-storable-digest/Cargo.toml -- --check
```

The package compiles files of `tools/vep-storable-to-json` by `#[path]` (`src/lib.rs` names them).
It therefore builds with that directory beside it, as in a checkout of the repository. A copy of
this directory alone does not build.

The reference bytes are the contract, and `cargo test` holds the binary to them. A change that is
meant to move the contract rewrites the files it moves under `tests/fixtures/expected/<case>/` with
the binary's own output, so that the diff of the fixtures shows the change.
