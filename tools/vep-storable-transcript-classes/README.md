# vep-storable-transcript-classes

Classifies how two builds of an Ensembl VEP Storable cache differ on the transcripts whose content
differs, for anyone who compares two such builds.

## When to use it

Use it on the transcripts whose content differs between two builds of a cache. The tool reads two
dumps of `tools/vep-storable-dump` for the same transcript ids. For each transcript it names the
groups of fields that differ once number quoting, `dbID` and `_gene_version` are neutralised:

| Group | What it covers |
|---|---|
| `peptide` | The stored translation. |
| `predictions` | SIFT and PolyPhen matrices. |
| `protein_features` | Domain annotations. |
| `other` | Anything else, with its keys. |

With `--json-cache` it also says which build the stored translation of a vep-rs JSON cache agrees
with.

## The command

```text
vep-storable-transcript-classes --version-a 113 --dump-a a.txt --version-b 115 --dump-b b.txt \
    --out-dir <dir> [--json-cache <cache dir> [--json-cache-label <name>]]
```

| Option | Meaning |
|---|---|
| `--version-a`, `--version-b` | The names of the two builds, used in file names and messages. |
| `--dump-a`, `--dump-b` | The two dumps. |
| `--out-dir` | Where the table and the summary go. It is made with its parents. |
| `--json-cache` | A vep-rs JSON cache, the directory that holds `transcripts/`. |
| `--json-cache-label` | The name the summary gives the JSON cache (default: the directory's name). |

The command line is read as CPython's `argparse` reads it:

- An option may be shortened to any prefix that fits it alone.
- An option takes its value as the next argument or after `=`.
- A later value replaces an earlier one.

`-h` and `--help` print the usage and the options.

`VEP_STORABLE_TRANSCRIPT_CLASSES_THREADS` sets the number of worker threads (default: the host's
cores).

## Inputs and outputs

The tool reads two dumps and, with `--json-cache`, a JSON cache:

| Input | Option | What it is |
|---|---|---|
| The two dumps | `--dump-a`, `--dump-b` | Dumps of `tools/vep-storable-dump` for the same transcript ids. |
| The JSON cache | `--json-cache` | A vep-rs JSON cache, the directory that holds `transcripts/`. |

It writes two files under `--out-dir` and one line on standard output. In a file name `<a>` and
`<b>` stand for the values of `--version-a` and `--version-b`.

| Output | What it is |
|---|---|
| `differing_<a>_<b>_classes.tsv` | The table, one line an id. |
| `differing_<a>_<b>_classes.json` | The summary. |
| Standard output | One line. |

The contract below states each of them to the byte.

## Contract

Every output is fixed to the byte: the two files, standard output, the lines on standard error and
the exit code. `tests/fixtures/expected/` holds the reference bytes of 26 runs made by CPython 3.14,
and `cargo test` holds the binary to them. Wherever a byte could be written in more than one way it
follows a CPython rule, named here by its CPython name.

### A dump

A dump is read in these steps:

1. The file is read as UTF-8 with `errors="replace"` and universal newlines.
   - A byte sequence that is not UTF-8 reads as U+FFFD.
   - `\r\n` and a lone `\r` end a line as `\n` does.
2. The text is cut at every `### `, wherever it stands. What precedes the first one is dropped.
3. In each piece the first line is the transcript id, without the white space `str.strip()` takes
   off. The rest are the block's lines.
4. A later block of an id replaces an earlier one.
5. In every line an integer in quotes at the line's end loses its quotes: `=> '12',` becomes
   `=> 12,`. The digits are decimal digits of any script, Unicode 16.0.0.
6. A line that holds `'dbID' =>` or `'_gene_version' =>` is then left out.

### The ids

The ids are those both dumps hold, in code point order.

An id in one dump only ends the run with
`ERROR: [classify_storable_transcript_differences] <n> ids are in one dump only: <the first five as
repr() writes a list>` and exit code 1, before anything is written.

### The lines that differ

The lines that differ are those `difflib.unified_diff(a, b, n=0)` marks with `-` and `+`. They are
every line outside the matching blocks of `difflib.SequenceMatcher` with its default `autojunk`.
Under `autojunk` a line that fills, beyond its first place, more than one place in a hundred of a
`--dump-b` block of 200 lines or more takes no part in the search of the blocks.

A removed line that opens with `--` and an added one that opens with `++` are passed over, as lines
the diff itself would write.

### The classes

In each line that differs the first `'<word>' =>` names a key, a word of ASCII letters, digits and
`_`. The key gives the class:

| Class | Keys |
|---|---|
| `peptide` | `peptide`, `translateable_seq` |
| `predictions` | `sift`, `polyphen_humdiv`, `polyphen_humvar`, `protein_function_predictions`, `matrix`, `matrix_compressed`, `peptide_length`, `sub_analysis`, `translation_md5` |
| `protein_features` | `hseqname`, `_display_label`, `analysis`, `protein_features`, `hstart`, `hend`, `score`, `percent_id`, `p_value`, `logic_name`, `db`, `db_version`, `interpro_ac`, `idesc`, `ilabel`, `start`, `end` |
| `other` | any other key |

A line without a key gives no class. A transcript with no line that differs is
`identical_after_normalisation`.

### The JSON cache

**The shards** are `transcripts/<directory>/<name>.json` and `<name>.json.gz`, any directory and
any name. These rules hold for them:

- Directories and names that open with a dot are included.
- A directory that is a symbolic link is followed.
- The shards stand in the order `sorted()` gives their `pathlib` paths: by directory name, then by
  file name.
- Each shard is read as `json.load` reads it and is a list of transcripts or an object of such
  lists.

**The stored translation.** A transcript is an object. Its id is its `stable_id` up to the first
`.`; a false value is the empty id. The first transcript of an id in the order of the shards gives
the id's stored translation: the `peptide` of its `variation_effect_feature_cache`. A cache that is
a false value has none.

**The match** of a transcript is the first of these that applies:

1. `absent`, when the JSON cache has no translation for it.
2. `both` or `neither`, where both dumps hold the same translation. A dump's translation is the
   first `'peptide' => '<capital letters and *>'` of the block, or none.
3. The version whose translation it equals, or `neither`.

### The table

The table is `differing_<a>_<b>_classes.tsv`, one line an id, with these columns:

| Column | Content |
|---|---|
| `transcript_id` | The transcript id. |
| `classes` | The classes, joined by `+` in name order. |
| `other_keys` | The keys of the class `other`, joined by `,` in name order. |
| `json_cache_peptide_matches` | The match. It is empty without `--json-cache`. |

### The summary

The summary is `differing_<a>_<b>_classes.json`. It is `json.dumps(summary, indent=2)` and a
newline, with these keys:

- `version_a`
- `version_b`
- `transcripts`
- `per_class`
- `class_combinations`
- with `--json-cache`, `json_cache`: the label, or the directory's `Path.name`
- with `--json-cache`, `json_cache_peptide_matches`

The keys of `class_combinations` and of `json_cache_peptide_matches` stand in the order of their
first transcript, as a `collections.Counter`'s do.

### Standard output

Standard output is one line:

```text
[classify_storable_transcript_differences] 310 transcripts: peptide 236, predictions 235, protein_features 265; combinations {"peptide+predictions+protein_features": 191, ...}; JSON cache peptide matches {"113": 236, "both": 74}
```

### Cores and memory

- The two dumps are read on two threads and both are held in memory: a block of one is compared
  with the same id's block of the other.
- The transcripts are classified on the worker threads.
- The shards of the JSON cache are read on the worker threads, one shard a thread, and what the
  shards say is taken in their order.
- A shard is held in memory while it is read, and never the whole JSON cache.

### Exit codes

The sections of this contract state these exit codes:

| Exit code | When |
|---|---|
| 1 | An id is in one dump only, as "The ids" says. |
| 1 | CPython would end on a traceback, as "Outside the contract" says. |
| 2 | `argparse` reports an error, as "Outside the contract" says. |

### Outside the contract

These parts of a run are outside the contract:

- The order of the keys of `per_class`. CPython counts the classes of one transcript in the order of
  a `set`, which changes from run to run; the tool counts them in the order of their names. A class
  still stands where its first transcript puts it.
- `argparse`'s own usage and error text is not reproduced beyond the exit code 2 and the message
  after `error: `; the usage line names this tool.
- Where CPython ends on a traceback the tool prints one line
  `ERROR: [vep-storable-transcript-classes] <detail>` and exits with 1 as CPython does. The cases
  are these:
  - a dump that cannot be read
  - a block whose first line has no end
  - an output directory that cannot be made
  - a file that cannot be written
  - a shard that is not UTF-8 or not JSON as `json.load` takes it (a nesting past 1,000 levels and
    an integer of more than 4,300 digits included)
  - a shard that is neither a list nor an object
  - a `stable_id` that is a true value and no string
  - a `variation_effect_feature_cache` that is a true value and no object under an id without a
    translation yet
  - a shard that cannot be opened or gunzipped
  - a version or a label that is not UTF-8

## Layout

| Path | What it holds |
|---|---|
| `src/lib.rs` | The modules, and the two compiled from `tools/vep-storable-digest-join` by `#[path]`: the command line as `argparse` reads it (`argparse`) and text as CPython reads and writes it (`py`). |
| `src/dumps.rs` | A dump as its blocks, a line's key and a block's translation. |
| `src/difflib.rs` | The lines `unified_diff(a, b, n=0)` marks. |
| `src/jsoncache.rs` | The shards of a JSON cache and what each says of the wanted ids. |
| `src/classify.rs` | The classification, the table, the summary and the line. |
| `src/main.rs` | The command line. |
| `tests/golden.rs` with `tests/fixtures/inputs/` and `tests/fixtures/expected/` | The binary against the reference bytes of 26 runs, each on one thread and on four. |
| `tests/fixtures/difflib/cases.txt` | 154 pairs of sequences with the lines CPython's `difflib` marks, which the unit test of `src/difflib.rs` holds the matcher to. |

## Build and test

The tool is its own Cargo root outside the repository workspace. Every command names the manifest.

The package compiles `src/argparse.rs` and `src/py.rs` of `tools/vep-storable-digest-join` by
`#[path]`. It therefore builds with that directory beside it, as in a checkout of the repository. A
copy of this directory alone does not build.

```bash
cargo build --release --locked --manifest-path tools/vep-storable-transcript-classes/Cargo.toml
cargo test --locked --manifest-path tools/vep-storable-transcript-classes/Cargo.toml
cargo clippy --all-targets --locked --manifest-path tools/vep-storable-transcript-classes/Cargo.toml -- -D warnings
cargo fmt --all --manifest-path tools/vep-storable-transcript-classes/Cargo.toml -- --check
```

The reference bytes are the contract, and `cargo test` holds the binary to them. A change that is
meant to move the contract rewrites the files it moves under `tests/fixtures/expected/<case>/` with
the binary's own output, so that the diff of the fixtures shows the change.

An output whose name holds a character outside printable ASCII, a double quote or a backslash is
kept as `<case>/files/<plain name>`. `<case>/files.tsv` spells the path the run writes it to.
