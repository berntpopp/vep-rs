# vep-file-census

Counts, digests and row passes over whole files, read across the host's cores. The concordance
and validation launchers run it.

## When to use it

The tool makes the passes that the concordance and validation launchers make over whole files:

- counting the records of an input VCF and the rows of an output
- digesting inputs, outputs and every file of a cache tree
- the row passes of an `awk` program

Each subcommand writes on standard output, byte for byte, what the shell pipeline it stands for
writes for the same files. It leaves with that pipeline's status where a launcher tests it.

`line-sum` stands for no pipeline. It reduces a file to the count of its lines and a sum that
does not depend on their order. That way two outputs that hold the same rows in another order
are compared without a sort.

The files are read as streams across the host's cores. A release-scale input or output is tens
of gigabytes, and a pass over it on one core is minutes of a run that annotates nothing
meanwhile.

[Harness](#harness) names the four launchers and the build each one runs.

## The command

```text
vep-file-census count [--gunzip] RULE [RULE ...] FILE
vep-file-census digest --algorithm {sha256,md5,xxh128} [--algorithm ...]
    [--names {lines,read,nul,words}] [--directory DIR] [--gunzip]
    [--without-lines-starting TEXT | --after-leading-lines-starting TEXT]
    [--chunk-bytes N] [FILE ...]
vep-file-census strip-chr FILE
vep-file-census metrics OUTPUT REPORT SECONDS
vep-file-census contigs [--gunzip] FILE
vep-file-census slice --records N --tally FILE [--label TEXT] [--table FILE] [--gunzip] FILE
vep-file-census fetched --list TSV --root DIR [--jobs N] [--report TSV]
vep-file-census line-sum [--gunzip] [--without-lines-starting TEXT] FILE [FILE ...]
```

How the words of a command line are read:

- An option takes its value as the next word or after `=`.
- `--` ends the options, so that a file whose name starts with `-` can be named.

A command line the tool cannot take is refused with exit code 2. The refusal is one
`ERROR: [vep-file-census] <detail>` line and the usage, on stderr. Every other failure is one
such line, without the usage.

## Inputs and outputs

The table names what each subcommand reads and what it writes. The sections after it state the
contract of each subcommand.

| Subcommand | Reads | Writes |
| --- | --- | --- |
| `count` | FILE, in one pass. | On standard output, one count a rule. |
| `digest` | The FILE operands, or the files named on standard input with `--names`. | On standard output, one line a file and algorithm. |
| `strip-chr` | FILE, a VCF. | On standard output, the lines of the VCF without the `chr` prefix of its contig names. |
| `metrics` | OUTPUT, one default-format output. | `REPORT`, then seven summary lines on standard output. |
| `contigs` | FILE, a VCF. | On standard output, the tally of its records by contig. |
| `slice` | The same file as `contigs`, and the tally named by `--tally`. | On standard output, a slice of the file. `--table FILE` gets one line appended for each contig the records name. |
| `fetched` | The list named by `--list` and the files under `--root`. | On standard output, the keys that differ or are held by bytes alone and a closing line. `--report` gets one line a key. |
| `line-sum` | One FILE or more. | On standard output, one line a FILE: the count of its lines, a tab and a sum. |

## count

`count` writes one count a rule, one a line, in the order the rules are given, from one pass over
FILE.

| Rule | The pipeline it stands for | A line counts where |
| --- | --- | --- |
| `--starting TEXT` | `grep -c '^TEXT' FILE` | it starts with TEXT |
| `--not-starting TEXT` | `grep -vc '^TEXT' FILE` | it does not start with TEXT |
| `--containing TEXT` | `grep -c 'TEXT' FILE` | it holds TEXT |
| `--info-field NAME` | `awk -F'\t' '!/^#/ && index(";" $8, ";NAME=") {c++} END {print c + 0}' FILE` | it does not start with `#` and its eighth tab-separated column holds the key NAME: `NAME=` at its start or after a `;` |
| `--extra-key NAME` | `awk -F'\t' '!/^#/ && index(";" $NF ";", ";NAME=") {c++} END {print c + 0}' FILE` | it does not start with `#` and its last tab-separated column holds the key NAME |

TEXT is a fixed text of one line, not a pattern. Where a line ends depends on the rule:

- For the three `grep` rules a line ends at a newline and at a zero byte, as `grep` reads a file
  that holds a zero byte. A last line without either is a line.
- For the two `awk` rules a line ends at a newline alone.

`--gunzip` counts what `gzip -dc FILE` writes (`gzip -dc FILE | grep -vc '^#'`, `zcat FILE | ...`).

### Exit codes of count

The exit codes are those of the pipeline under `set -o pipefail`: 0, or one of these.

| Exit code | Case | What is printed |
| --- | --- | --- |
| 1 | A `grep` rule counts no line. | The count `0`. |
| 2 | The file cannot be opened. | No count. |
| 2 | The file cannot be read to its end. | The count of the lines read. |

An `awk` rule never changes the status.

Under `--gunzip`:

| Exit code | Case | What is printed |
| --- | --- | --- |
| 1 | The file cannot be opened, is no gzip file or ends early. | The count of what was inflated. |
| 2 | Bytes after the last member start no member (`gzip` warns of trailing garbage). | The count, before the tool leaves. |

## digest

`digest` writes one line a file and algorithm, as `sha256sum`, `md5sum` and `xxh128sum` print it:
the digest in hexadecimal, two spaces, the name.

- `sha256sum` and `md5sum` escape a name that holds a backslash or a newline (`\\`, `\n`) and
  start its line with a backslash. `xxh128sum` writes the name as it is.
- With several `--algorithm` the file is read once and its lines stand in the options' order.
- The files of a run are read at once on as many threads as the run has. Their lines are written
  in the order the names were given.
- A file that cannot be read has no line.

### Names

The names are the operands (`-` is standard input, named `-`). With `--names` they are the names
on standard input, in one of the four ways a pipeline hands names to a digest program:

| `--names` | The pipeline it stands for | A name is | Exit code |
| --- | --- | --- | --- |
| `lines` | `... \| while IFS= read -r f; do sha256sum "$f"; done` | a line, whole; a last line without a newline is not read | that of the last name: 0, or 1 where it has no line |
| `read` | `... \| while read -r f; do md5sum "$f"; done` | a line without the blanks at either end | as `lines` |
| `nul` | `... \| xargs -0 sha256sum` | what a zero byte ends | 123 where a name has no line |
| `words` | `... \| xargs sha256sum` | what blanks and newlines separate; a quote of either kind and a backslash are read as `xargs` reads them | as `nul` |

Beside the table:

- Under `nul` and `words` no name at all prints the one line the digest program writes of an
  empty standard input, since `xargs` starts its command once on an empty list.
- Over operands the exit code is 1 where a file has no line.
- `--directory DIR` reads the names inside DIR and prints them as given: the names of
  `(cd DIR && find . -type f -print0 | LC_ALL=C sort -z)`.

### Bodies

A body is digested as the digest program reads it from a pipe. Its line therefore names standard
input: `-` or, for `xxh128`, `stdin`. These options make a body:

| Option | The pipeline it stands for |
| --- | --- |
| `--gunzip` | `gzip -dc FILE \| sha256sum` |
| `--without-lines-starting TEXT` | `grep -a -v '^TEXT' FILE \| sha256sum` |
| `--without-lines-starting TEXT` with `--gunzip` | `gzip -dc FILE \| grep -a -v '^TEXT' \| sha256sum` |
| `--after-leading-lines-starting TEXT` | `tail -c +$((n + 1)) FILE \| sha256sum` |
| `--chunk-bytes N` | `... \| split -b N --filter=sha256sum \| awk '{print $1}' \| sha256sum` |

What the body is under three of them:

- `--without-lines-starting TEXT`: the lines that do not start with TEXT, a last line without a
  newline gaining one. A body without a line leaves with 1, as `grep` does.
- `--after-leading-lines-starting TEXT`: `n` counts the bytes of the file's leading lines that
  start with TEXT.
- `--chunk-bytes N`: the digest of the digests of the body's chunks of N bytes, one hexadecimal
  digest a line in chunk order. An empty body is the digest of nothing. The chunks are read and
  digested across the threads.

### Bodies that fail

- A body of a file that cannot be opened is the digest of nothing, with exit code 1.
- A gzip file that ends early is digested to where it ends, with exit code 1.
- Trailing garbage after the last member of a gzip file leaves with 2.

## strip-chr

`strip-chr` writes the lines of a VCF without the `chr` prefix of its contig names, as this
program writes them:

```text
zcat -f FILE | awk 'BEGIN{OFS="\t"} /^##contig=/ {sub(/ID=chr/,"ID=",$0); print; next}
                    /^#/ {print; next} {sub(/^chr/,"",$1); print}'
```

| Line | How it is written |
| --- | --- |
| A `##contig=` line | It loses the `chr` of its first `ID=chr`. |
| Any other line that starts with `#` | As it is. |
| A record whose first column starts with `chr` | It loses that prefix and is written with one tab between its columns. |
| Any other record | As it is. |

The columns of a record that loses its prefix are what blanks (spaces and tabs) separate, as
`awk` builds a record again from its fields once one of them changes. Every line written ends in
a newline.

How FILE is read:

- FILE is inflated where it starts as a gzip file and read as it is otherwise.
- Bytes after a gzip member that start no member are read as they are, as `zcat -f` reads them.

The exit code is 1 for a file that cannot be read.

## metrics

`metrics` computes the annotation metrics of one default-format output. `REPORT` is written, then
seven summary lines on standard output. The bytes follow the CPython rules this section names.

### How OUTPUT is read

OUTPUT is UTF-8 text read under universal newlines: a row ends at `\n`, `\r\n` or a lone `\r`.

| Line | How it is read |
| --- | --- |
| A line that starts with `##` | It is skipped. |
| A line that starts with `#` | It names the columns, split at tabs after `lstrip("#")`, for the rows after it. |
| An empty line | It is skipped. |
| Every other line | It is a row. |

A row under seven columns is counted and read no further. These columns of a row are read:

- The Consequence column is split at `,` and each term stripped with `str.strip()`.
- The Existing_variation column counts where it is neither empty after `str.strip()` nor `-`.
- The Extra column is split at `;` into `KEY=VALUE` parts, a key that stands twice keeping its
  last value.

The Extra column is the first column named `Extra` after `str.strip()` where a line named the
columns and the row reaches it. It is the fourteenth column otherwise.

### The report

The report is `json.dump(indent=2)` of these keys in this order, then a newline:

1. `total_annotation_lines`
2. `consequence_counts`: the terms in `Counter.most_common()` order, which is the most frequent
   first and equal counts in the order first met
3. `existing_variation_count`
4. `clin_sig_count`: the rows whose `CLIN_SIG` value is not empty
5. `hgvsc_count`: the rows whose `HGVSc` value is not empty
6. `hgvsp_count`: the rows whose `HGVSp` value is not empty
7. `frequency_field_counts`: the same for `AF`, `gnomADe_AF`, `gnomADg_AF`, `MAX_AF`, `EUR_AF`,
   `AFR_AF`, `AMR_AF`, `EAS_AF`, `SAS_AF`
8. `elapsed_seconds`: SECONDS as `int()` reads it in ASCII digits

### Failures and threads of metrics

The exit code is 1, with no report and no summary, in three cases:

- SECONDS is no whole number
- OUTPUT cannot be read or is not UTF-8
- REPORT cannot be written

The rows are read across the threads. A line that names the columns after the first row changes
what the rows after it mean, so such a file is read again on one thread, in order.

## contigs and slice

### contigs

`contigs` is the tally of a VCF's records by contig, in the order first met:

```text
awk -F'\t' '!/^#/ {if (!($1 in c)) o[++k] = $1; c[$1]++}
            END {for (i = 1; i <= k; i++) print o[i] "\t" c[o[i]]}'
```

### slice

`slice` is the pass that follows it over the same file. It writes:

- every line that starts with `#`
- of each contig, the records at which `floor(i * q / c)` moves

| Letter | What it is |
| --- | --- |
| `i` | The record's number on its contig, from 1. |
| `c` | The contig's count in the tally. |
| `q` | The contig's share of the `--records N` asked for over the `k` lines of `--tally`. |

The share `q` is `floor(N / k)`, one more for the first `N mod k` contigs of the tally, and no
more than `c`. The products and quotients are `awk`'s, in double precision.

`--table FILE` gets one line appended for each contig the records name, in that order. The line
holds `--label`, the contig, its count and its share. A file without a record leaves no table.

The slice is selected in file order on one thread, the file inflated across the others.

### Reading and failures of contigs and slice

`--gunzip` reads what `gzip -dc FILE` writes. Both write what they read before a failure and
leave with 1 after it, as a pipeline whose reader failed.

## fetched

`fetched` holds fetched files to a list of key, bytes and ETag: every file under `--root` against
the size and the ETag an object store states for its object.

### The list

The list is tab-separated lines `key<TAB>bytes<TAB>etag` without a header, cut as
`str.splitlines()` cuts them. A blank line and a line that starts with `#` are skipped.

| Third cell | What it is |
| --- | --- |
| 32 hexadecimal digits | An ETag: the md5 of the file. |
| `<32 hex>-<parts>` | An ETag for an object uploaded in parts: the md5 of the parts' binary md5s joined, then the count of parts. |
| 64 hexadecimal digits | The file's sha256. |

### Verdicts

Each key gets one verdict:

- `md5`
- `sha256`
- `multipart-md5 <MiB>`: the ETag is that of an upload in parts of that size
- `bytes-alone`: the size holds and no part size tried gave the ETag
- `DIFFERS`: missing, unreadable, of another size or of another digest, or an ETag of neither
  shape

The part sizes tried are the whole MiB for which the size makes the stated count of parts. The
order is 8, 16, 32, 64, 128, 256, 512 and 1024 MiB first, then every other from 5 to 5120 MiB
upwards. Twelve are tried at most, and one alone where the object is one part.

### Outputs and exit codes of fetched

- `--report` gets one line a key in the list's order: key, bytes, verdict.
- Standard output names every key that `DIFFERS` or is held by `bytes-alone`, key and verdict.
- Standard output ends
  `held: <a> by md5, <b> by multipart md5, <c> by bytes alone, <d> differ of <n>`. Where a key
  is held by sha256, `<e> by sha256, ` stands before the differing.
- `--jobs` files are read at once (default: the threads of the run, 32 at most).

| Exit code | Case |
| --- | --- |
| 0 | No key differs. |
| 3 | A key differs. |
| 2 | Words the tool cannot take, with nothing checked and no report. |

The words the tool cannot take are a line without three columns, bytes that are no number, a
root that is no directory and fewer than one job.

## line-sum

`line-sum` takes the lines of a file in any order. It writes one line a FILE, in the order the
files are given. The line holds the count of the file's lines, a tab, and the sum of the lines'
SHA256 digests modulo 2**256.

Two files that hold the same lines, each as often, print the same line wherever the lines stand
in them. A line that stands twice is counted and summed twice.

### The CPython rule

The bytes follow the CPython rules this section names:

- A line ends as universal newlines end one: at `\n`, at `\r\n` and at a lone `\r`. A last line
  needs no line end.
- An empty line is no line.
- The bytes of a line without its line end are digested as they stand.
- Each digest is the integer `int.from_bytes(hashlib.sha256(line).digest(), "big")`.
- The sum prints as `format(total % 2**256, "064x")`: 64 hexadecimal digits in lower case.
- A file without a line prints `0`, a tab and 64 zeros.

### Options of line-sum

- `--without-lines-starting TEXT` leaves out the lines that start with TEXT, a fixed text of one
  line. With `#`, what is counted and summed is the rows of a tab or default-format output
  without its header lines, or the records of a VCF.
- `--gunzip` sums what `gzip -dc FILE` writes.

### Exit codes of line-sum

The exit code is 0, or one of these:

| Exit code | Case | What is written |
| --- | --- | --- |
| 1 | A file cannot be opened or read to its end, a gzip file that ends early among them. | No line for that file, and no file is read after it. |
| 2 | Bytes after the last member of a gzip file start no member. | The line of what the members inflate to, before the tool leaves. |

A file that cannot be opened or read to its end has no line, since the sum of a part of a file
would pass for the file's.

## Files and threads

### How a file is read

| File | How it is read |
| --- | --- |
| A plain file | It is cut into ranges that the threads read themselves. |
| A block-gzipped file (BGZF) | It is cut into runs of whole blocks, which inflate independently on the threads. |
| Any other gzip file | It is one stream and is inflated member by member on one thread, its lines still processed on the others. |

### Gzip members

- A member is held to its header checksum, its CRC32 checksum and its length.
- After a member, zero bytes to the end of the file are padding.
- Any other bytes that start no member are trailing garbage and end the reading.
- A stream that ends early is read to where it ends. What it inflates to there may be a few
  bytes more than `gzip` writes of it.

### What a run holds of a file

- No more of a file is held than the pieces in flight and the line being joined across two of
  them.
- A digest holds its state.
- A line sum holds its count and its 32 bytes, to which the threads' sums are added as they
  arrive.

### The thread bound

`VEP_FILE_CENSUS_THREADS=<n>` bounds the threads at work. Unset or empty, the host's available
cores are the bound. A value that is not a whole number of 1 or more is refused.

It is an environment variable and not an option, since the command line names the pass and the
thread count changes no byte of it.

## Layout

| Path | What it holds |
| --- | --- |
| `src/main.rs` | The command line, the subcommands and their exit codes. |
| `src/pipeline.rs` | The source thread, the worker threads and the ordered hand-over; a file as pieces, and a file as runs of whole lines joined across pieces; the thread bound. |
| `src/gzip.rs` | The members of a gzip file as `gzip -dc` and `zcat -f` read them, and the blocks of a BGZF file. |
| `src/count.rs` | The five rules. |
| `src/digest.rs` | The three algorithms, the digest line, the bodies and the digest in chunks. |
| `src/names.rs` | The four forms of a list of names. |
| `src/strip.rs` | The contig-prefix pass. |
| `src/metrics.rs` | The metrics of an output and the CPython rules its report follows. |
| `src/contigs.rs` | The tally and the slice. |
| `src/fetched.rs` | The list, the part sizes and the verdicts. |
| `src/line_sum.rs` | The lines of a run, their digests and the sum modulo 2**256. |
| `src/*_tests.rs` | Unit tests of eight of them. |
| `tests/fixtures/` | Made-up inputs and `expected/`, the goldens, which the section Fixtures lists. |
| `tests/count.rs`, `tests/digest.rs`, `tests/rows.rs`, `tests/metrics.rs`, `tests/fetched.rs`, `tests/line_sum.rs` | The binary held to the goldens and to the exit codes, on one thread, on two and on the host's default; `tests/fetched.rs` holds it with one job, two and seven instead. |
| `tests/command_line.rs` | Refused command lines, the two ways an option takes its value, names the digest programs escape, a gzip stream that ends early. |
| `tests/threads.rs` | Generated files of several pieces, plain, gzipped in members and block-gzipped, across thread counts. |

### Fixtures

`tests/fixtures/` holds made-up inputs and `expected/`, the goldens. The made-up inputs are:

- VCFs plain, gzipped, block-gzipped, cut short, with bytes after the member
- a file with zero bytes
- outputs in three formats
- a small tree
- lists of names
- the same lines in two orders

Each `.out` golden of `count`, `digest`, `strip-chr`, `contigs` and `slice` is the standard
output of the shell pipeline its case names, written by that pipeline. Each `line_sum_*.out` is
written by the CPython rule of the `line-sum` section. A `.gitattributes` beside this page keeps
their bytes as committed.

## Build and test

The tool is its own Cargo root outside the repository workspace. Every command names the
manifest:

```bash
m=tools/vep-file-census/Cargo.toml
cargo build --release --locked --manifest-path $m
cargo test --locked --manifest-path $m
cargo clippy --all-targets --locked --manifest-path $m -- -D warnings
cargo fmt --all --manifest-path $m -- --check
```

Nothing regenerates the goldens:

- The files under `tests/fixtures/expected/` are the contract.
- `cargo test` holds the binary to them.
- A change of the contract changes them in the same commit. Each whose case names a pipeline is
  written by that pipeline, and each of `line-sum` by the CPython rule its section states.

## Harness

Four launchers read whole files through this tree's build of the tool, and no environment
variable selects another program:

- `scripts/concordance/generate_reference_output.sh` counts each input's records and each
  output's rows and annotated units (`count`) and digests the input and the output of every
  provenance sidecar (`digest`).
- `scripts/concordance/run_clone_measurement.sh`, in its Ensembl VEP cells, takes the `chr`
  prefix off a raw input (`strip-chr`) and counts the rows and records of its output-volume
  floor (`count`).
- `scripts/concordance/run_concordance.sh` digests both caches, the FASTA and every prepared
  input for its provenance record and its output cache key (`digest`).
- `scripts/validation/capture_baseline.sh` computes the metrics of the output (`metrics`) and
  the checksums of the cache's JSON files (`digest`).

### The build a launcher runs

- The first, the second and the fourth run the release build,
  `tools/vep-file-census/target/release/vep-file-census`, and build nothing. A build that is
  missing or is not an executable stops the script with one line that names the build command,
  before its first engine run.
- A dry run of `generate_reference_output.sh` and the vep-rs and fastVEP engines of
  `run_clone_measurement.sh` read no whole file and ask for no build.
- `run_concordance.sh` builds the tool through cargo, as it builds the engine it runs. A build
  that fails stops it the same way.
