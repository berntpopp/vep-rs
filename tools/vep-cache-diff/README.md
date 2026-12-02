# vep-cache-diff

Compares two JSON caches structurally and reports where they differ. The validation scripts
`compare_cache_outputs.sh` and `validate_builder_cache.sh` run it.

## When to use it

The tool is the structural comparison of two JSON caches. It reads two cache directories, a
baseline and a builder's, and holds the cache under test against the baseline. It makes three
comparisons:

- **Transcripts.** The transcript shards of the two caches are paired on the shard's path.
- **Variations.** The variation files of the two caches are paired on the chromosome.
- **`info.json`.** The two `info.json` are compared key by key.

For the transcripts and the variations it reports three things:

- how many the two caches share;
- how many of those agree;
- under which fields the others differ.

It writes one JSON report and a summary on stdout. Both are fixed to the byte.

Two validation scripts run the tool for their structural comparison. The Harness section names
them.

## Command

```text
vep-cache-diff --baseline-dir <cache> --builder-dir <cache> --output-report <report.json>
```

The three options:

| Option | What it names |
|---|---|
| `--baseline-dir` | The cache the other is held against, for instance one converted from an Ensembl VEP cache. |
| `--builder-dir` | The cache under test, for instance one `vep-cache-builder` wrote. |
| `--output-report` | The report. Its parent directories are created. |

The first command under Build and test builds the binary.

### How the command line is read

The command line is read as CPython's `argparse` reads it:

- An option may be shortened to any prefix that fits it alone: `--ba`, `--bu`, `--o`. `--b` fits
  two and is refused.
- An option takes its value as the next argument or after `=`.
- A later value replaces an earlier one.
- As the next argument, a value that starts with `-` is taken only when it is `-` alone, starts
  like a negative number or holds a space.
- `-h` and `--help` print the usage and the options.

## Inputs and outputs

What a run reads:

| Input | What it is | Described under |
|---|---|---|
| Transcript shards | The entries under `transcripts/` of a cache whose name ends in `.json` or `.json.gz`. | Transcripts |
| Variation files | `variations/<chromosome>/all_vars.gz` of a cache. | Variations |
| `info.json` | A cache's `info.json`. The two are compared key by key, and its `variation_cols` give the order of the cells of a variation line. | info.json, Variations |
| `VEP_CACHE_DIFF_THREADS` | An environment variable that bounds the threads at work. | Threads and memory |
| `VEP_CACHE_DIFF_BUFFER_BYTES` | An environment variable that sets the bytes of variation records one chromosome holds in memory before it writes them to its temporary file. | Threads and memory |

What a run writes:

| Output | What it is | Described under |
|---|---|---|
| The report | One JSON object, at the path `--output-report` names. | The report |
| The summary | Lines on stdout: the two directories, one line of counts for each comparison, `matches=True` or `matches=False`, and the report's path. | The summary on stdout |
| Error lines | Lines on stderr for a command line that is refused and for a run that fails. | Exit codes |
| Temporary files | The partitions of a chromosome whose variation records pass the bound in memory. The run removes their directory. | Temporary files |

## Contract

The contract is set out in the sections that follow, from the transcripts to the bounds.

### Transcripts: the shards

A shard is an entry under `transcripts/` of a cache whose name ends in `.json` or `.json.gz`, at
any depth. The shards are listed as `Path.rglob` lists them:

- an entry of any type counts;
- a directory is entered unless it is a symbolic link;
- a name that starts with `.` is a name like any other.

The two sides are paired on the shard's path under `transcripts/` with a `.gz` suffix removed, so a
gzipped shard pairs with a plain one. Where one side holds both under one name, the gzipped file is
read. A link that leads nowhere is a shard without records.

### Transcripts: the records

A shard is one JSON document. Its records depend on what the document is:

- **A top-level array.** Its records are the objects among the items of the array.
- **A top-level object with a member `transcripts`.** The object stands for that member: an
  array's objects, or an object's members.
- **A top-level object without such a member.** Each member gives the objects of its array, or is
  one record where it is an object. A repeated member name keeps its first place and its last
  value. The same two rules hold for the members of an object under `transcripts`.
- **Any other document.** It holds no record.

A record's id is its `stable_id`, or its `id` where `stable_id` is missing or false to Python.
False to Python is `null`, `false`, zero, an empty string, array or object. Two rules follow:

- a record without an id is passed over;
- of two records of one id in a shard the later one counts.

### Transcripts: the comparison

Under each shard name the ids of the two sides are compared. An id one side alone holds is counted.
Two records of one id are compared in the three steps that follow, in this order, and each
difference is counted under its name.

**Step 1: members of the record.** The members are `start`, `end`, `strand`, `biotype`, `source`,
`gene_stable_id`, `gene_symbol`, `hgnc_id` and `canonical`. They are compared as Python's `!=`
compares what `json.load` returns:

- a missing member is `null`;
- `1`, `1.0` and `true` are equal;
- an object equals an object of the same members in any order;
- `NaN` differs from `NaN` as a member and equals it inside an array or object.

**Step 2: the counts.** Each count is the length of a member where the member is of the type the
table names, and zero otherwise:

| Name | Length of | Where the member is |
|---|---|---|
| `exon_count` | `sorted_exons` | an array |
| `intron_count` | `introns` | an array |
| `mapper_pair_count` | `mapper` | an array or an object |

Each member is read from the record's feature cache or, where the cache's member is missing or
false to Python, from the record itself. The feature cache is the member
`variation_effect_feature_cache` where Python counts it true, else the member `vefc`, else an empty
object.

**Step 3: members of the feature cache.** The members are `introns`, `sorted_exons`,
`five_prime_utr`, `three_prime_utr`, `codon_table`, `protein_features` and `seq_edits`. They are
compared as the nine members of step 1 are. A difference is counted under one of two names:

- under `vefc_<member>_count` where both sides hold an array or an object and the two lengths
  differ;
- under `vefc_<member>` otherwise.

### Variations: the files

A variation file is `variations/<chromosome>/all_vars.gz`, as `Path.glob` lists them:
`<chromosome>` is a directory or a link to one.

Its lines are tab-separated cells in the order of the `variation_cols` of the cache's `info.json`.
The columns are what `list()` reads from that member:

- an array of names;
- the characters of a string;
- the keys of an object;
- no column where the member is missing or false to Python, or the cache has no `info.json`.

A line is read by these rules:

- A line keeps as many cells as the cache declares columns.
- An empty cell and a cell that is `.` alone are no value.
- Of two columns of one name the last cell with a value counts.
- A line without a `variation_name` is passed over.
- Of two lines of one name in a file the later one counts.

### Variations: the comparison

Under each chromosome the names of the two sides are compared, whatever the `chr` column holds. A
name one side alone holds is counted. Two records of one name are compared in two ways:

- **On thirteen columns, one by one.** The columns are `failed`, `somatic`, `start`, `end`,
  `allele_string`, `strand`, `clin_sig`, `phenotype_or_disease`, `clin_sig_allele`,
  `clin_sig_ref_allele`, `clinical_impact`, `pubmed` and `var_synonyms`. Each difference is counted
  under the column's name.
- **On the frequency columns, together.** A difference is counted under `frequencies`. The
  frequency columns are those the baseline declares that the builder declares as well, other than
  the thirteen, `chr` and `variation_name`.

### info.json

The two documents match where Python's `==` holds for them. Where it does not, the keys either
document holds are gone through in the order of their code points:

- a key whose two values differ is listed with `str()` of both values cut to 200 characters;
- a key one side lacks reads as `None` there.

A cache without the file is named, and two caches without it match.

### The report

The report is one object. Its members, in this order:

| Member | What it holds |
|---|---|
| `baseline_dir` and `builder_dir` | The two directories as `Path.resolve()` gives them. |
| `transcripts` | The comparison block of the transcripts. |
| `variations` | The comparison block of the variations. |
| `info_json` | `matches`, `diffs` and, where neither cache has the file, a `note`. |

The two comparison blocks open with `total_baseline`, `total_builder`, `shared`, `only_baseline`,
`only_builder`, `matched`, `differed` and `field_mismatches`. Each holds `match_rate` after them.
The rate is `matched / shared` rounded to six places, over 1 where nothing is shared.

Each block holds one member of its own:

- The `transcripts` block ends with `regions_with_diffs`, after its rate. It holds the first fifty
  shard names, in sorted order, under which an id is held by one side alone or differs. Each name
  stands with its counts and the first ten ids of each side alone.
- The `variations` block holds `frequency_columns_compared` before its rate, and the rate closes
  the block.

### The order of `field_mismatches`

`field_mismatches` holds each name that was counted, the largest count first. Among equal counts
the order differs by block:

- The transcript names stand in the order the comparison first met them, going through the shard
  names and the ids under each in sorted order, and a record's differences in the order of the
  comparison's three steps.
- The variation names stand in the order of the first chromosome each was met in, and within one
  chromosome in the order listed above, under Variations: the comparison.

### The summary on stdout

Stdout holds the two directories, one line of counts for each comparison, `matches=True` or
`matches=False`, and the report's path.

### Bytes

Wherever a byte could be read or written in more than one way it follows a CPython rule, named
here by its CPython name.

| What | The CPython rule it follows |
|---|---|
| Every path option | It goes through `Path(arg).resolve()` without `strict`. |
| Shard names and chromosomes | They sort as `sorted()` sorts `str`: by code point. A byte of a file name outside UTF-8 stands as the lone surrogate `surrogateescape` gives it and is written `\udcXX` in the report. |
| A shard and an `info.json` | They are read by the grammar of `json.load`, set out under the table. |
| A variation file | It is text with universal newlines: `\n`, `\r\n` and a lone `\r` each end a line. |
| The report | It is `json.dump(indent=2)` with `ensure_ascii` escapes and a final newline. |
| A rate | It is `round(x, 6)`, written as `float.__repr__` in the report and as `f"{x:.4f}"` on stdout. |
| A value of `info.json` | It is written as `str()` writes it, set out under the table. |

**The grammar of `json.load`.** A shard and an `info.json` are read as:

- strict JSON;
- plus `NaN`, `Infinity` and `-Infinity`;
- plus a `\u` escape of a lone surrogate;
- without a byte order mark;
- without a control character inside a string;
- without an integer of more than 4,300 digits.

An integer keeps every digit.

**A value of `info.json` as `str()` writes it.** Three rules:

- a string is written as it stands;
- anything else is written as `repr()` writes it;
- a string inside it is written in the quotes `repr()` chooses and with the escapes
  `str.isprintable()` asks for under Unicode 16.0.0.

### Reading the inputs

Neither cache is ever held in memory.

**Gzip files.** A file whose name ends in `.gz` is read as the `gzip` module reads it:

- member after member;
- the zero bytes that pad the file after a member are skipped;
- a zero-byte file is an empty input;
- any other byte where a member would start is a corrupt stream.

**Shards.** A shard is read whole, one pair of shards a thread. Of its records only the members
the comparison reads are kept. Every other value is read past under the same grammar, that of
`json.load`.

**Variation files.** A variation file is read as a stream, in these steps:

1. Each line is reduced to its name and the cells the comparison reads. It is reduced to its name
   alone where the other cache has no record of the chromosome to hold it against.
2. The line is routed, by a hash of the name, into one of 256 partitions of its side.
3. A chromosome that holds more than 256 MiB of such records writes its partitions to a temporary
   file and joins them one at a time. A partition that is itself past that bound is joined in
   several passes. A record that a later line of its name replaces is dropped where a partition is
   read back.

### Temporary files

The temporary files stand in a directory `vep_cache_diff_<process id>_<8 characters>` under the
system's temporary directory (`TMPDIR`). The run removes that directory. A run that stays under the
bound makes none.

A chromosome's file holds its names and compared cells of both sides once and is removed when the
chromosome is joined. The directory therefore needs that much room for each chromosome a thread is
at work on.

### Exit codes

| Code | When |
|---|---|
| 0 | The report and the summary are written. |
| 2 | The command line is refused. |
| 1 | A cache directory is missing, and any other failure. |

**Exit 2, a command line that is refused.** Stderr holds the usage line, then
`vep-cache-diff: error: <message>`.

**Exit 1, a cache directory that is missing.** Stderr holds
`ERROR: [diff_caches] baseline directory not found: <path>` or
`... builder directory not found: <path>`. The name in brackets is a fixed part of the line. The
baseline is looked at first.

**Exit 1, any other failure.** The failures are:

- a shard or an `info.json` outside the grammar or outside UTF-8;
- a corrupt gzip stream;
- a file that cannot be read;
- an `info.json` that is no object;
- `variation_cols` that is a number or `true`;
- a shared id whose feature cache is no object;
- an id that is an array or an object;
- a report that cannot be written.

Such a run writes one line, `ERROR: [vep-cache-diff] <file>: <detail>`, on stderr and no report.
Stdout holds the lines of the steps that ended before the failure, so a failure among the shards
leaves `Comparing transcripts...` as its last line.

### Bounds

The bounds, each with what Python does in the same case:

- **An id.** An id that is a number or `true` ends the run, where Python keeps it as a key.
- **A column name.** An item of `variation_cols` that is no string ends the run, where Python
  compares a column named by a number, a boolean or `null`.
- **Nesting.** A value the comparison reads may nest 1,000 arrays and objects deep. A value it
  reads past nests to any depth, where Python stops when its stack is used up.
- **Text.** Text is UTF-8 under any locale, where Python reads `info.json` and the variation files
  in the locale's encoding.
- **A path outside UTF-8.** Such a path is written on stdout as its bytes, which Python does under
  the C, POSIX and C.UTF-8 locales alone.
- **The order among equal counts.** Among variation names of equal counts Python's order follows
  the iteration of a `set` and can change from run to run. The order above, set out for
  `field_mismatches`, is one of the orders Python gives, and the only one where its order cannot
  change.

## Threads and memory

The comparison runs across the host's available cores. Every pair of shards is one task and every
chromosome one more, the largest chromosomes first.

Two environment variables bound a run:

| Variable | What it does |
|---|---|
| `VEP_CACHE_DIFF_THREADS=<n>` | It bounds the threads at work. `1` keeps the whole comparison on the calling thread. |
| `VEP_CACHE_DIFF_BUFFER_BYTES=<n>` | It sets the bytes of variation records one chromosome holds in memory before it writes them to its temporary file (default 268435456). |

Three facts about the two variables:

- Both are environment variables and not options, so that the command line holds the three options
  alone.
- A value that is not a whole number of 1 or more is refused before anything is read.
- Every thread count and every bound writes the same bytes.

What a run holds in memory grows with the threads at work:

- each chromosome a thread compares holds up to its bound of records, and at most twice that while
  a buffer grows;
- each pair of shards holds its two texts.

## Layout

| Path | What it holds |
|---|---|
| `src/main.rs` | The run: the three comparisons in order, the stdout lines, the report's blocks and the exit codes. |
| `src/cli.rs` | The command line as `argparse` reads it, the usage line and the help text. |
| `src/paths.rs` | `Path.resolve()`, the shards and the variation files as `rglob` and `glob` list them, and the two sides paired on their names. |
| `src/input.rs` | The members of a gzip file and the zero padding after them, and the records of a text. |
| `src/json.rs` | The reader of a JSON document under the grammar above, the values it keeps, and Python's `==`, `!=` and truth for them. |
| `src/transcripts.rs` | The records of a shard, what is kept of one, the comparison of two records and the counts of one shard name. |
| `src/variations.rs` | The columns, the record of a line, the partitions, the temporary file and the join of one chromosome. |
| `src/info.rs` | The comparison of the two `info.json`. |
| `src/report.rs` | The JSON emitter and the stdout line of a comparison. |
| `src/pyfmt.rs` and `src/unicode.rs` | The CPython rules named above, each with a unit test that holds its bytes, and the code points `str.isprintable()` refuses. |
| `src/threads.rs` | The two environment variables and the indexed fan-out. |
| `tests/fixtures/` | Made-up cache pairs under `caches/`, `cases.tsv` and `expected/`. The fixtures section lists them. |
| `tests/golden.rs` | The binary over every row of `cases.tsv` under four bounds of threads and memory, a generated pair of 60 shards and five chromosomes whose counts are known from how it is made, and the temporary directory. |
| `tests/command_line.rs` | The binary's exit code and bytes for shortened options, refused command lines, help, the report's path, the two environment variables, names outside UTF-8, caches made of links and the inputs of the Bounds section. |
| `tests/common/` | What the test files share. |

### The fixtures

`tests/fixtures/` holds:

- `caches/`: made-up cache pairs;
- `cases.tsv`: one pair a row;
- `expected/`: the stdout, stderr and report of each row, to the byte.

The cache pairs under `caches/`:

- `identical/`;
- `transcripts/`, with every container, every mismatch name and more shard names than the report
  lists;
- `variations/`, with columns in two orders, every mismatch name and every line end;
- caches with `info.json` on one side;
- `faults/`, with one refused input each;
- `bounds/`, with the inputs of the Bounds section.

A `.gitattributes` in `tests/fixtures/` keeps the bytes as committed.

## Build and test

The tool is its own Cargo root outside the repository workspace. Every command names the manifest:

```bash
cargo build --release --locked --manifest-path tools/vep-cache-diff/Cargo.toml
cargo test --locked --manifest-path tools/vep-cache-diff/Cargo.toml
cargo clippy --all-targets --locked --manifest-path tools/vep-cache-diff/Cargo.toml -- -D warnings
cargo fmt --all --manifest-path tools/vep-cache-diff/Cargo.toml -- --check
```

### Rewriting the goldens

The goldens are the contract in bytes, and `cargo test` holds the binary to them. A change that is
meant to move the contract rewrites the goldens it moves with the binary's own output, so that the
diff of the goldens shows the change.

The commands that follow run from `tests/fixtures`, for a row of `cases.tsv` named `transcripts`.
They put the directory's own path back as `{{FIXTURES}}` and the report's as `{{REPORT}}`:

```bash
../../target/release/vep-cache-diff --baseline-dir caches/transcripts/baseline \
    --builder-dir caches/transcripts/builder --output-report report.json \
    | sed -e "s#$PWD/report.json#{{REPORT}}#" -e "s#$PWD#{{FIXTURES}}#g" > expected/transcripts.stdout
sed -e "s#$PWD#{{FIXTURES}}#g" report.json > expected/transcripts.json && rm report.json
```

## Harness

`scripts/validation/compare_cache_outputs.sh` and `scripts/validation/validate_builder_cache.sh` run
the tool for their structural comparison and read its report. Each comes by the binary in its own
way:

- `compare_cache_outputs.sh` runs this tree's release build,
  `tools/vep-cache-diff/target/release/vep-cache-diff`, and builds nothing. A build that is missing
  or is not an executable stops the script before its first engine run, with one line that names
  the build command above.
- `validate_builder_cache.sh` builds the tool through cargo, as it builds the cache builder it
  runs. A build that fails stops it before a cache is generated.

`scripts/validation/test_cache_comparison_callers.sh` holds both scripts to this. It also runs the
comparison step of `compare_cache_outputs.sh` once on the tree's own release build where there is
one.
