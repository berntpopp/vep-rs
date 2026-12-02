# Reproductions of the intended divergences

One TOML record per intended divergence, which `vep-divergence-reevaluate` runs on Ensembl VEP and
on vep-rs to see whether the two still differ.

## What the directory holds

The directory holds one file per entry of the category tables of `docs/intended-divergences.md`,
named `<entry>.toml`. Each file records:

- how to run the entry's example on Ensembl VEP and on vep-rs,
- where the two outputs differ,
- what each engine printed when the entry was last verified.

## The tool that runs the records

`tools/vep-divergence-reevaluate` runs all the records and says, per entry, whether the divergence
is:

- `still-present`,
- `closed` (the engines agree),
- `changed` (they differ in another way),
- or `error`, when the reproduction could not run.

This is so that every entry is re-judged whenever vep-rs moves to a newer Ensembl VEP reference.
[The verdict](#the-verdict) gives the rule for each of the four.

`vep-divergence-reevaluate --check` confirms that:

- every entry has a file,
- every file is verified against the release's reference,
- each file names its entry's input class,
- each file names, in its `implementation` table, code and tests the repository holds.

## Shape

A record is a TOML file. The sketch below shows its tables and keys with example values. A line
that opens with `#` shows a key or a table the sketch does not set. The tables after the sketch say
what each key means.

```toml
entry = "minimal_no_intergenic"
page = "docs/divergences/minimal-no-intergenic.md"
verified_against = "116.3"
image = "ensemblorg/ensembl-vep@sha256:..."
input_class = "observed"
input_class_basis = "2 · 121.0 per million · ..."
notes = "..."

prepare = [ "<shell command>", ... ]

[input]
format = "vcf"
text = """
21	8885975	str_ENST00000624291_8885976	GT	GA,GTC	.	.	.
"""
# or: path = "tests/golden/116/<corpus>/variants.vcf"
# header = ["##INFO=<ID=END,...>"]
# samples = ["S1", "S2"]
# name = "record.vcf"

[cache]
species = "homo_sapiens"
assembly = "GRCh38"
source = "ensembl"
version = "116"
json_cache = "tests/golden/116/GRCh38-pick-summary/json_cache"
# fasta = "tests/golden/116/<corpus>/reference.fa.gz"
# gxf = "{corpus}/chr21_genes.gtf.gz"; gxf_kind = "gtf"
# corpus = "tests/golden/116/<corpus>"
# perl_cache = "{stage}/perl-cache"
# chromosomes = ["MT"]
# writable = true

[run]
flags = ["--minimal", "--no_intergenic"]
# ensembl_vep_flags = [...]; vep_rs_flags = [...]
# format = "default"
# format_flag = true
# assembly_flag = true
# tools = ["samtools"]
# stats = true
# buffer_size = 5000
# stdin = true
# perl_hash_seed = "0"
# perl_mode = "offline"
# tool = "filter"
# args = ["-i", "{input}", "-o", "{out}", ...]

[compare]
kind = "rows"
where = { record = "str_ENST00000624291_8885976" }
columns = ["Location", "Allele", "Feature", "Consequence", "DISTANCE"]

[expected]
ensembl_vep = []
vep_rs = ["21:8885976 | A | ENST00000624291 | downstream_gene_variant | 5000"]
# ensembl_vep_exit = 255; vep_rs_exit = 1

# [[also]]
# [also.input], [also.run], [also.compare] and [also.expected]

[implementation]
code = ["crates/vep-cli/src/<file>.rs::<function>"]
tests = ["crates/vep-cli/tests/<file>.rs::<test>"]
# rules = ["tools/<tool>/src/<file>.rs::<function>"]
# none = "<one sentence>"
```

### Top-level keys

| Key | Meaning |
| --- | --- |
| `entry` | The file's own name. |
| `page` | Where the entry is explained. |
| `verified_against` | The Ensembl VEP release last run. |
| `image` | That release's image, pinned by digest. |
| `input_class` | `observed`, `unobserved` or `malformed`. See [The input class](#the-input-class). |
| `input_class_basis` | One line: what gives the entry that class. |
| `notes` | Optional: what the example shows. |
| `prepare` | Optional: build a synthetic input. See [The `prepare` steps](#the-prepare-steps). |

### `[input]`

| Key | Meaning |
| --- | --- |
| `format` | `vcf` (default), `ensembl`, `hgvs`, `spdi`, `region`, `id`, or `guess`. |
| `text` | Inline records. A VCF gets the two header lines unless it brings its own. |
| `path` | Given in place of `text`: a committed file, or `"{stage}/<file>"`. |
| `header` | Extra header lines for an inline VCF. |
| `samples` | Sample columns of an inline VCF (FORMAT is added). |
| `name` | The inline file's name. |

### `[cache]`

| Key | Meaning |
| --- | --- |
| `species` | Default `homo_sapiens`. |
| `assembly` | The `<assembly>` of [the fixed arguments](#the-fixed-arguments). |
| `source` | `ensembl` (default), `merged` or `refseq`: the Ensembl VEP species directory. |
| `version` | Default `116`. |
| `json_cache` | vep-rs's cache, committed. |
| `fasta` | A bgzipped FASTA with `.fai` and `.gzi`. |
| `gxf`, `gxf_kind` | Ensembl VEP reads the file; vep-rs the `json_cache`. |
| `corpus` | The directory `{corpus}` names (default: `json_cache`'s parent). |
| `perl_cache` | A prepared Ensembl VEP cache root instead of `--perl-cache-dir`. |
| `chromosomes` | The chromosomes the Ensembl VEP cache must hold (default: the input's). |
| `writable` | Mount the Ensembl VEP cache writable (`--nearest` writes into it). |

### `[run]`

| Key | Meaning |
| --- | --- |
| `flags` | Given to both engines after the fixed arguments. |
| `ensembl_vep_flags`, `vep_rs_flags` | One engine's extra flags. |
| `format` | `default`, `tab`, `vcf` or `json` (inferred from `compare.kind` when absent). |
| `format_flag` | Pass `--tab`, `--vcf` or `--json`; `false` when the flags select the format. |
| `assembly_flag` | Pass `--assembly <cache.assembly>`; `false` for an entry about a run that names none. |
| `tools` | Programs a plugin shells out to that the image lacks, found in the run's `--tool-dir` directories. |
| `stats` | `--stats_text` in place of `--no_stats`. |
| `buffer_size` | The `<n>` of `--buffer_size <n>` in [the fixed arguments](#the-fixed-arguments). |
| `stdin` | Pipe the input as `-i STDIN`. |
| `perl_hash_seed` | `PERL_HASH_SEED` for Ensembl VEP (`""` leaves Perl's own). |
| `perl_mode` | `database`: Ensembl VEP runs `--database --db_version <version>` against Ensembl's public database and no cache. That is the route of the input formats its offline parsers refuse. |
| `tool` | `filter` or `recode`: Ensembl VEP's `filter_vep` and `variant_recoder` against vep-rs's `vep filter` and `vep recode`. |
| `args` | With `tool`: these arguments in place of the fixed ones. |

### `[compare]`, `[expected]`, `[[also]]` and `[implementation]`

| Table or key | Meaning |
| --- | --- |
| `[compare]` | See [What is compared](#what-is-compared). |
| `expected.ensembl_vep`, `expected.vep_rs` | See [What is compared](#what-is-compared). |
| `expected.ensembl_vep_exit`, `expected.vep_rs_exit` | The exit status an engine's refusal of the input produces. |
| `[[also]]` | A further run of the entry ([Further runs](#further-runs)), its tables written as `[also.input]`, `[also.run]`, `[also.compare]` and `[also.expected]`. |
| `implementation.code` | The items that hold the entry's behaviour. |
| `implementation.tests` | The tests that pin vep-rs's row: at least one. |
| `implementation.rules` | The comparison rules that recognise the difference. |
| `implementation.none` | In place of `code`: why no item of vep-rs is specific to the entry. |

[What implements the entry](#what-implements-the-entry) gives the rules of the `implementation`
table.

## What implements the entry

The `implementation` table names the smallest items that hold the behaviour the entry records. Each
is written `<path>::<item>`, under one of three keys:

- `code`: the functions, methods or constants that make vep-rs's value;
- `tests`: the tests that pin that value;
- `rules`: the functions of the comparison tools that recognise the difference.

An entry whose row vep-rs's ordinary path writes, the difference being Ensembl VEP's alone, gives
that reason as one sentence under `none` and lists no `code`.

### How an item is named

An item is the chain of names from its file's top level, joined by `::`:

- `function`,
- `Type::method` for a method of any `impl` block of the type,
- `Trait::method`,
- `tests::function`,
- a constant or a static by its name.

A function written inside another function is named by the outer one.

### What is refused

`vep-divergence-reevaluate --check` refuses:

- a record without the table,
- a path the repository lacks,
- an item its file does not define.

The admission check refuses a pull request that states it touches no intended divergence while a
line it changes lies in a listed item.

## The input class

Every reproduction names the class of the input that reaches its entry and gives one line of basis
for it. The class is judged on the triggering input as the entry's own page states it.

| `input_class` | The entry's input | `input_class_basis` |
| --- | --- | --- |
| `observed` | Measured real data carries the shape: the chromosome 21 cuts, a concordance dataset, a release file or a committed corpus built from real data. Every tier 1 or tier 2 entry of the index is `observed`, and so is a tier 3 entry whose own page records a measured figure of the shape in such data | At tier 1 or tier 2 the entry's `Tier and count` cell of the index, as printed; at tier 3 `seen in <the real data its page names>: <the figure its page measures there>` |
| `unobserved` | The entry is tier 3, its page measures no figure of the shape in real data, and the format and the documentation allow the input. An input that is unusual, deprecated, or undocumented but accepted is `unobserved` | `well-formed under <format or option contract>; not seen in the measured datasets` |
| `malformed` | The entry is tier 3, its page measures no figure of the shape in real data, and the input breaks the syntax or a stated constraint of its file format's specification, or the documented contract of the option, plugin data file or cache that reads it. [What a malformed input breaks](#what-a-malformed-input-breaks) lists the cases | The rule the input breaks, with its source: the clause of the VCF, GFF3, GTF, BED, bigWig, tabix, BGZF or gzip specification, the UTF-8 requirement, or the line of Ensembl VEP's documentation or of a plugin's header that states the contract |

### What a malformed input breaks

A `malformed` input breaks the syntax or a stated constraint of its file format's specification, or
the documented contract of the option, plugin data file or cache that reads it:

- a coordinate that is not a number,
- bytes that are not UTF-8 where the format requires it,
- an index that disagrees with its table,
- a value the documentation excludes.

### Choosing the class

- A classification in doubt is `unobserved`: `malformed` is for clear cases alone.
- A format's version is no part of the shape. A shape that the version the input declares, or a
  later one, admits is not `malformed`, and its basis names the version that admits it. A basis
  otherwise cites the declared version where it states the clause.
- A malformed shape that measured real data carries is `observed`, whatever rule it breaks.
- An entry that covers several shapes takes the class of its most reachable one, `observed` before
  `unobserved` before `malformed`, and its basis says so.
- The measured datasets an `unobserved` basis names are the measured real data of the table above,
  as the index and the entry's own page measure it. A corpus line written to make a shape is not
  among them.

### The tier and the class

The tier and the class answer two questions:

- The tier counts the index's own data alone, the chromosome 21 cuts and the committed corpora. At
  tier 3 their ordinary data does not carry the shape.
- The class says whether any measured real data carries the shape.

So an entry is `observed` and keeps its tier 3 when its page records a measured figure of the shape
in one of these:

- a concordance dataset or a release file,
- a corpus record the tier does not count as ordinary data.

A page that names such data and gives no figure leaves its entry `unobserved`.

### What `--check` holds a class to

The index lists the `malformed` entries in its last section of entries,
`Differences only malformed input reaches`, and every other entry in the category tables above it.

`vep-divergence-reevaluate --check` refuses:

- a reproduction that lacks either field (`input_class` or `input_class_basis`), names a class
  outside the three or gives a basis of more than one line,
- an `observed` basis that is neither the entry's cell at tier 1 or tier 2 nor a `seen in` line at
  tier 3,
- an `unobserved` basis in another form,
- a `malformed` basis in the form of another class.

It holds each class to the entry's tier and to the section its row stands in, as
`scripts/divergences/check_divergence_order.py` does:

- a tier 1 or tier 2 entry is `observed`,
- a `malformed` entry is tier 3 and stands in the last section,
- no other entry stands there.

## The fixed arguments

Ensembl VEP is run in the image, with `PERL_HASH_SEED=0 PERL_PERTURB_KEYS=0`, as:

`vep -i <input> -o <out> --offline --cache --dir_cache <root> --cache_version <version> --species <species> --assembly <assembly> --format <input.format> --buffer_size <n> --fork 1 --force_overwrite --quiet --no_stats [--fasta <plain FASTA>] <flags> [--tab|--vcf|--json]`

Ensembl VEP's arguments change in these cases:

- When the flags name a plugin and no `--dir_plugins`, `--dir_plugins <plugins>` is added from
  `--plugins-dir`, which such a run needs.
- A `gxf` cache replaces the cache arguments with `--gtf <file>` or `--gff <file>`.
- `perl_mode = "database"` replaces the cache arguments with `--database --db_version <version>`.

vep-rs is run as:

`vep -i <input> -o <out> --offline --json_cache <json_cache> --species <species> --assembly <assembly> --format <input.format> --buffer_size <n> --force_overwrite --quiet --no_stats [--fasta <FASTA>] <flags> [--tab|--vcf|--json]`

Neither engine is given `--format` when `input.format` is `guess`, nor `--assembly` when
`run.flags` holds `--grch37`.

### Placeholders

A flag or argument may carry these placeholders:

- `{corpus}`: the committed corpus directory,
- `{stage}`: the directory the `prepare` steps write,
- `{plugins}`: the plugin directory, which is the corpus's `plugin_data` for vep-rs and the plugin
  modules for Ensembl VEP,
- `{repo}`: the repository root,
- `{input}` and `{out}`: the input file and the output file,
- `{<name>}` for each `--extra-dir <name>=<path>` the run was given: a plugin repository outside
  the plugin modules, such as `{loftee}`.

A `run.tools` list names programs the image lacks (LoFTEE's `samtools`). Each is found in a
`--tool-dir` directory, which Ensembl VEP then has first on its PATH.

Ensembl VEP reads each of these at a read-only mount, the stage writable. vep-rs reads the host
path.

### What a reproduction reads

A reproduction fetches no file at run time. Everything it reads is committed, prepared from
committed files, or named by one of the options above.

A `perl_mode = "database"` entry reaches Ensembl's public database. So does a `tool = "recode"`
run, whose `variant_recoder` resolves identifiers through it.

## The `prepare` steps

`prepare` steps run under `bash -euo pipefail` in the stage directory, with these variables in the
environment:

- `STAGE`, `REPO`, `CORPUS` and `JSON_CACHE`,
- `PERL_CACHE` (the resolved Ensembl VEP cache),
- `VEP` (the vep-rs binary),
- `VEP_CACHE_BUILDER` (that binary's sibling),
- `IMAGE` (the Ensembl VEP image of the run, empty without `--image`).

### What a step needs

- A `prepare` step may call `bgzip` and `tabix`, which the host then needs.
- The one that rebuilds a bigWig with zoom levels calls `bigtools`.
- A step that converts a cut of an Ensembl VEP cache builds and runs `tools/vep-storable-to-json`
  through `cargo run`, so the host needs a Rust toolchain for it.

Two kinds of step use `docker run` on `$IMAGE`:

- a step whose divergence lies in a tool of the release itself, the `tabix` an image ships, runs
  that tool there;
- a step that needs a run of Ensembl VEP beside the entry's own makes that run there.

Such a step fails with a message when `IMAGE` is empty, so such an entry needs the image.

### Where a step writes

A step writes only under `$STAGE`, except for the build of `tools/vep-storable-to-json`, which
`cargo` keeps in that tool's `target` directory.

- A step that hard-links a cache into the stage (`cp -al`) needs `--work-dir` on the cache root's
  filesystem.
- A step that rewrites a linked file removes the link first, since a write through it would reach
  the shared cache.

### A pipeline in a step

Where a step's status is a pipeline's, the reader reads its pipe to the end. Under `pipefail`, a
reader that leaves early (`head`, an `awk` that exits, a quiet `grep`) lets the closed pipe end the
writer, and the step fails by timing with exit code 141.

A pipeline that needs such a reader runs in a subshell of its own after `set +o pipefail`. A test
of `tools/vep-divergence-reevaluate` holds every committed step to this.

## What is compared

`compare.kind` names the value read from each engine's run. `expected.ensembl_vep` and
`expected.vep_rs` record it as a list of strings; a single string stands for a list of one.

These keys of `[compare]` adjust the values:

- The two lists are sorted unless `sorted = false`.
- Trailing whitespace is removed from each value unless `strip = false`.
- Absolute paths are replaced by `<path>` unless `mask_paths = false`.
- Each regular expression in `mask` is replaced by `<masked>`.

### What each kind reads

| kind | reads | keys |
| --- | --- | --- |
| `rows` | the default or tab rows matching `where`, each rendered as its `columns` joined by ` \| ` (default Location, Allele, Feature, Consequence) | `where`, `columns` |
| `field` | one column or `Extra` item of the matching rows, `-` when a row lacks it; `with_key = true` prefixes each value with its Feature | `where`, `field`, `with_key` |
| `count` | the number of matching rows | `where` |
| `header` | the output's `#` lines matching `pattern` | `pattern` |
| `lines` | the output's lines matching `pattern` | `pattern` |
| `warnings` | the lines of `<out>_warnings.txt` matching `pattern` | `pattern` |
| `stderr`, `stdout` | the engine's standard streams' lines matching `pattern` | `pattern` |
| `exit` | the exit status | |
| `stats` | the lines of one `[section]` of the `--stats_text` report (`run.stats = true`) | `section` |
| `json` | the values at `path` in the JSON records matching `where`: `a.b[].c` iterates a list, `a[transcript_id=ENST...].c` keeps the members whose key equals the value | `where`, `path` |
| `vcf` | the `field` of the `info` entries (default `CSQ`) of the VCF records matching `where`, or the whole data line with `line = true` | `where`, `field`, `info`, `line` |

### The `where` keys

| Kinds | `where` keys |
| --- | --- |
| `rows`, `field`, `count` | `record` (the first column), `location`, `allele`, `gene`, `feature`, `feature_type`, `consequence` (the set of terms, in any order) and `pattern` (a regular expression over the line). A value may be a list of alternatives. |
| `vcf`, `json` | `record` or `id`, `chrom`, `pos`, `location` (`chrom:pos`) and `pattern`. |

- `json` also takes `input` (the record's own input line).
- A `vcf` `field` is further narrowed by `feature` and `allele`.
- A key the kind does not read, or a `where` on a kind that reads none, is refused.

## Further runs

An entry whose difference shows under more than one flag, where no one run can hold every shape,
records each further shape as a table of the `also` list.

- A table opens with `[[also]]` and gives `[also.input]`, `[also.run]`, `[also.compare]` and
  `[also.expected]` with the keys of the record's own tables. It may carry a `notes` line.
- A table that an `also` table leaves out is the record's own, `expected` excepted, which every
  further run records for itself.
- Every run reads the record's cache and runs the record's `prepare` steps in a stage of its own.

`vep-divergence-reevaluate --check` holds each further run to the schema as it holds the record's
own run. It names a violation by the run's place in the list, `also[1]` for the first.

## The verdict

The two engines' values give the verdict:

| Verdict | When |
| --- | --- |
| `closed` | The two engines' values are equal. |
| `still-present` | They differ and each equals its recorded value. |
| `changed` | Otherwise. |

An entry of several runs is `still-present` or `closed` when every run reads so, and `changed` when
its runs read differently. A run that cannot be made is the entry's `error`.

### What is an `error`

A reproduction that cannot run (a cache the roots lack, a prepare step that fails, an unknown key)
is an `error`. So is an engine run that fails:

- For a kind that reads the output, an engine that exits non-zero or writes no output file is a
  failed run, never a recorded empty value.
- The exception is a record whose `expected.ensembl_vep_exit` or `expected.vep_rs_exit` records the
  exit status the entry's divergence produces (an engine that refuses the input). Any other exit
  status is then the error.
- The kinds `exit`, `stderr` and `stdout` read the failure itself.

### After a newer release

Every entry's file records the release it was last verified against.

- A re-evaluation against a newer release that finds an entry `closed` retires the entry with that
  release's number.
- One that finds it `changed` re-traces the mechanism before the page and the file are updated.
