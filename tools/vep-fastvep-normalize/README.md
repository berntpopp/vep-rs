# vep-fastvep-normalize

Rewrites a fastVEP tab output so that its intergenic rows carry the Feature_type that
Ensembl VEP writes. The concordance harness runs it before scoring.

## When to use it

fastVEP through v0.4.0 writes `Transcript` in the Feature_type cell of a row whose Gene and
Feature cells are `-`; Ensembl VEP writes `-` there. Feature_type is one of the five fields the
tuple comparison keys a row on (Location, Allele, Feature, Feature_type, Consequence), so without
the rewrite every intergenic row of such an output scores as a discordant tuple. From v0.5.0
fastVEP writes `-` there itself, and the tool rewrites no row of such an output.

The [Harness](#harness) section says how the measurement script runs the tool.

## Command

```text
vep-fastvep-normalize <fastVEP output> <rewritten output>
```

The command line is the two file names and nothing else: there is no option, and a name that
starts with `-` is a file name.

## Inputs and outputs

| Name | Direction | What it is |
| --- | --- | --- |
| `<fastVEP output>` | in | The fastVEP tab output to read, the first file name. |
| `VEP_FASTVEP_NORMALIZE_THREADS` | in | An environment variable that bounds the rewriting threads. See [Threads and memory](#threads-and-memory). |
| `<rewritten output>` | out | The rewritten output, the second file name. The file is created, or emptied where it exists. |
| stderr | out | One line that counts the rows. |
| stdout | out | Nothing goes to it. |

The line on stderr:

```text
normalize: rewrote <rows rewritten>/<rows> intergenic Feature_type=Transcript → -
```

## Contract

### Lines

- A line that starts with `#` is written as it stands and is not counted.
- Every other line is a row and is counted, an empty line among them.
- Cells are separated by tabs alone.

A row is rewritten when all of these hold, each cell compared whole and byte for byte:

- it holds six cells or more;
- its fourth and fifth cells (Gene, Feature) are `-`;
- its sixth cell (Feature_type) is `Transcript`.

In such a row the sixth cell is written `-`, and no other byte of the row changes.

### Bytes

- A line ends at `\n`, at `\r\n` or at a lone `\r`, as universal newlines read it. A `\r` inside
  a row therefore splits it into two rows.
- Every line ending is written `\n`.
- No other character ends a line.
- A last row without a line ending gains one; a last `#` line without one stays without.
- The input is read as UTF-8 and refused where it is not.
- A byte order mark is not skipped, so a first line that starts with one is a row.
- The arrow of the stderr line is U+2192, written as UTF-8.

### Order of work

The input is opened before the output is made.

- A run whose input cannot be opened leaves no output file.
- A run given one name for both files reads an emptied file, writes nothing and counts `0/0`.

### Exit codes

| Exit code | When | On stderr |
| --- | --- | --- |
| 0 | The output and the count line are written. | The count line. |
| 1 | Otherwise. | One line, and no count line. |

The one line of exit code 1 is one of these:

- `usage: vep-fastvep-normalize <in> <out>` for any number of arguments but two.
- `ERROR: [vep-fastvep-normalize] <detail>` for each of these:
  - an input that cannot be opened or read or is a directory;
  - an output that cannot be made or written;
  - a thread bound that is no count;
  - an input that is not UTF-8 (`<input>: the byte at offset <n> is not UTF-8`, the offset
    counted from 0).

A run stopped by its input or its output leaves in the output file the rows written until then. A
run stopped at a byte outside UTF-8 leaves the rewrite of every line before the line of that
byte.

## Threads and memory

The input is read as a stream and never held whole. The work is shared among threads:

- One thread reads the input in runs of whole lines of about 1 MiB.
- Rewriting threads take the runs as they come.
- One thread writes the rewritten runs in input order.

A rewriting thread is started when a run is ready and none waits for one, up to the host's
available cores. A run of the tool whose reading or writing is the slower part therefore keeps
few threads.

`VEP_FASTVEP_NORMALIZE_THREADS=<n>` bounds the rewriting threads:

- `1` keeps the whole run of the tool on the calling thread.
- A non-empty value that is not a whole number of 1 or more is refused.
- It is an environment variable and not an option, so that the command line stays the two file
  names.
- An input that is one run of lines stays on the calling thread under any bound.
- Every bound writes the same bytes.

Two runs for each rewriting thread, and two more, are held at most, each as read and as
rewritten, so memory follows the threads at work and not the input. A line longer than a run is
held whole. A pipe is read as a file is.

## What is not rewritten

The Feature_type cell is the one difference the tool removes, in an output of fastVEP through
v0.4.0. Two more are left as fastVEP writes them, the first in a tab output of every fastVEP
release through v0.6.2 and the second in an output of fastVEP through v0.5.0:

- The column count, which does not affect concordance.
- The consequence vocabulary, which does.

**The column count.** The harness's own command asks fastVEP for its tab format, whose header
names 17 columns where Ensembl VEP's default format has 14. After `Existing_variation` it names
`IMPACT`, `DISTANCE`, `STRAND` and `FLAGS` as columns of their own, which Ensembl VEP writes as
keys of its one `Extra` column. The 13 columns before them stand in the same order in both, the
five fields of the key among them, so the difference lies outside the key and does not affect
concordance.

**The consequence vocabulary.** fastVEP through v0.5.0 emits VCF 4.4 copy-number terms that
Ensembl VEP release 115 never emits:

- `copy_number_increase`
- `copy_number_decrease`
- `copy_number_change`
- `transcript_variant`

No Ensembl VEP tuple carries any of them. fastVEP through v0.5.0 emits them beside the term
Ensembl VEP uses, so `{copy_number_increase, feature_elongation}` cannot match
`{feature_elongation}` on a key that includes the whole consequence set.

Per dataset its `feature_elongation` and `copy_number_increase` counts are equal
(`manuscript/data/f1_by_consequence_class_by_dataset.csv`):

- 174 on the GRCh37 1000 Genomes Phase 3 chromosome 21 dataset;
- 1,774 on the GRCh38 1000 Genomes high-coverage dataset.

That equality identifies the added term, and not a missing annotation, as the cause. From v0.6.0
fastVEP emits none of the four terms.

The vocabulary is left as fastVEP writes it, and the reason is the difference between the two
cases:

- Writing `-` for `Transcript` on an intergenic row corrects the formatting of a field both
  engines agree about.
- Rewriting another engine's consequence vocabulary would change what is measured.

The reported quantity is concordance with Ensembl VEP's output on that key, because the claim
under test is drop-in replacement. A pipeline whose filters are written against Ensembl VEP's
consequence sets does get a different answer from fastVEP's. That discordance is real and belongs
in the result.

## Layout

| Path | What it holds |
| --- | --- |
| `src/main.rs` | The command line, the order in which the two files are opened, the stderr lines and the exit codes. |
| `src/rewrite.rs` | The rewrite of one run of whole lines and its row counts, with unit tests of every row shape and line ending. |
| `src/stream.rs` | The reader that cuts the input into runs of whole lines, the rewriting threads, the writer that keeps input order and the bound on the buffers in work. Its unit tests run inputs at every run length under several thread counts. |
| `src/threads.rs` | The thread bound. |
| `tests/fixtures/` | Made-up fastVEP outputs and their goldens, listed below the table. |
| `tests/golden.rs` | The binary over every fixture under four thread bounds, the refused command lines and files, a pipe as input, and a generated input of several runs held to a rewrite written out cell by cell. |

The files of `tests/fixtures/`:

- `<name>.tab` is a made-up fastVEP output.
- `expected_<name>.tab` and `expected_<name>.stderr` are the goldens that hold the rewritten
  output and the stderr line of each to the byte.
- `not_utf8.tab` and `not_utf8_at_the_end.tab` begin with `raw.tab` followed by a row that is not
  UTF-8, so the output they leave is `expected_raw.tab`.

A `.gitattributes` beside this page keeps the line endings of the fixtures as committed.

## Build and test

The tool is its own Cargo root outside the repository workspace; every command names the
manifest:

```bash
cargo build --release --locked --manifest-path tools/vep-fastvep-normalize/Cargo.toml
cargo test --locked --manifest-path tools/vep-fastvep-normalize/Cargo.toml
cargo clippy --all-targets --locked --manifest-path tools/vep-fastvep-normalize/Cargo.toml -- -D warnings
cargo fmt --all --manifest-path tools/vep-fastvep-normalize/Cargo.toml -- --check
```

The goldens are the contract in bytes, and `cargo test` holds the binary to them. A change that is
meant to move the contract rewrites the goldens it moves with the binary's own output, so that the
diff of the goldens shows the change:

```bash
cd tools/vep-fastvep-normalize
target/release/vep-fastvep-normalize tests/fixtures/raw.tab tests/fixtures/expected_raw.tab \
    2> tests/fixtures/expected_raw.stderr
```

## Harness

`scripts/concordance/run_clone_measurement.sh` runs this tree's release build of the tool,
`tools/vep-fastvep-normalize/target/release/vep-fastvep-normalize`, on each SNP/indel cell of the
fastVEP engine. The raw output of the timed run goes in, and the cell's `rust/output.txt`, which
the tuple comparator scores, comes out.

- The script builds nothing: a build that is missing or is not an executable stops it before its
  first engine run, with one line that names the build command above.
- The tool is not asked for under `--walltime-only`, nor for another engine.
- A rewrite that fails is recorded as a `normalizer_failed` row of the run's CSV and the cell is
  not scored; the raw output is never compared in its place.
