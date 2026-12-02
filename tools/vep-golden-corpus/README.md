# vep-golden-corpus

Builds and checks the golden corpora under `tests/golden/`: a contributor runs it to select a
corpus, classify its divergences and keep its manifest.

## When to use it

A corpus is a small VCF of exemplar records beside a `manifest.json`. The VCF holds one record or
more for every consequence set an Ensembl VEP reference output holds. The manifest records three
things:

- how the records were selected;
- the runs the golden tests make over them, the manifest's own and its `flag_sets`;
- for each run, the documented divergences between Ensembl VEP's output and vep-rs's.

Each subcommand does one job on a corpus:

| Subcommand | What it does |
| --- | --- |
| `select` | Selects a corpus. |
| `classify` | Classifies a run's divergences. |
| `check` | Checks a corpus against its references. |
| `identifiers` | Replaces the identifiers under restricted redistribution terms in stored files. |
| `covers`, `flag-set` | Keep the manifest's lists. |
| `generated` | Records the files a corpus does not commit. |

Every byte the tool writes is fixed.

## The command

```text
vep-golden-corpus select --release R --assembly A --dataset SID=REFERENCE=INPUT --out DIR [options]
vep-golden-corpus classify --corpus DIR --vep-default FILE --vep-rs-output FILE [options]
vep-golden-corpus check --corpus DIR --dataset SID=REFERENCE=INPUT [options]
vep-golden-corpus identifiers PATH [PATH ...] [--check]
vep-golden-corpus covers DIR [--list] [--add ROW] [--flag-set NAME] [--matrix TSV]
vep-golden-corpus flag-set DIR --name NAME [--flag=FLAG] [options]
vep-golden-corpus flag-set DIR --list
vep-golden-corpus generated --corpus DIR --command WORD [WORD ...]
vep-golden-corpus generated --corpus DIR --check
```

`vep-golden-corpus --help` describes the seven subcommands and the manifest keys each reads and
writes. `vep-golden-corpus <subcommand> --help` lists a subcommand's options, some with their
defaults.

## Inputs and outputs

Each row names the section that states how the file is read or written.

### Inputs

| Input | Named by | Section |
| --- | --- | --- |
| A reference output and its input VCF | `--dataset SID=REFERENCE=INPUT` | Reference outputs and inputs |
| The manifest of a corpus | `<corpus>/manifest.json` | The manifest |
| The cache a row's transcripts are costed in | `--cache DIR` | The cache cost |
| The parity matrix | `--matrix` | covers, flag-set, check |
| The two engines' default-format outputs of one run | `--vep-default FILE`, `--vep-rs-output FILE` | classify |
| The two engines' tab, VCF and JSON outputs | `--vep-tab`, `--vep-vcf`, `--vep-json`, `--vep-rs-tab`, `--vep-rs-vcf`, `--vep-rs-json` | The further formats |
| The score files of the run's SpliceAI plugin | `--spliceai-table FILE` | The class `spliceai_multi_entry_cell` |
| The run's reference sequence | `--reference-fasta FILE` | The class `hgvs_shift_sequence_edge_window` |
| The corpus cache | `json_cache/`, or `cache_root/<species>/<release>_<assembly>` under `cache_layout` `ensembl` | The class of a `divergences` entry |
| Stored files and directories | the `PATH` arguments of `identifiers` | identifiers |

### Outputs

| Output | Written by | Section |
| --- | --- | --- |
| `variants.vcf` and the manifest of a corpus | `select` | select |
| The lists of a run, in the manifest or in a flag set's entry | `classify` | classify |
| The counts of what the corpus covers, on standard output | `check` | check |
| Stored files with fabricated identifiers, and the digests of `provenance.json` | `identifiers` | identifiers |
| The `covers` list of the manifest or of a flag set | `covers` | covers |
| One entry of the manifest's `flag_sets` | `flag-set` | flag-set |
| The manifest's `generated` block | `generated` | generated |

## Contract

Wherever a byte could be written in more than one way it follows a CPython rule, named here by its
CPython name. Those rules are part of the contract. The contract is stated from this section
through the section Outside the contract.

### Command line

The arguments are read as CPython's `argparse` reads them.

- A long option is named whole or by any prefix that fits it alone (`--li` for `--list`).
- A long option takes its value from the next argument or after `=`.
- A repeatable option keeps every value in order, and any other option keeps its last one.
- An argument that starts with `-` is a value only in three cases: it is `-` alone, it starts
  like a negative number (`-` or `-.` and a digit), or it holds a space.
- After a `--` that follows the subcommand's name every argument is a value.
- The corpus of `covers` and `flag-set` stands anywhere among their options.

`generated` differs in two ways:

- It reads no abbreviated option.
- Where `generated` is the first argument, every argument after the first `--command` is a word
  of the command, a `--` and an option of the subcommand among them. So `--command` is the last
  option of a run.

Arguments are acted on from the left. Three things follow:

- The first refusal or `-h` ends the reading.
- A required option that is missing is named once every argument is read.
- A subcommand's refusal comes before the arguments nothing took.

A count (`--k`, `--seed` and the other integer options of `select`) takes what `int()` takes
within 64 bits: blanks around the number, a sign, single underscores between ASCII digits.

### A refused command line and the help

A refused command line writes two things to standard error: the usage of the parser that refuses
it, and `<prog>: error: <message>`. It ends with exit code 2. `-h` and `--help` write the help to
standard output and end with exit code 0.

The help texts under `src/help/` are the ones `argparse` prints at 80 columns, the width it takes
where it finds none. The width of a terminal changes no byte.

### Error lines and exit codes

| Exit code | When |
| --- | --- |
| 0 | A run ends with exit code 0 after its work. |
| 1 | A run the tool refuses ends with exit code 1. |
| 2 | A refused command line ends with exit code 2. |

A run the tool refuses writes `ERROR: [build_golden_corpus] <message>` to standard error. The
name in brackets is a fixed part of the line. A run that goes on after it names what it discards
writes `WARNING: [build_golden_corpus] <message>` there.

Where the message quotes a value, it is the value's `repr()`. The exception is a refused
manifest's reason for `species`, `cache_layout` or `fasta_in_cache`, which quotes the value as
`json.dumps(value)` writes it. Where the message carries the reason a file could not be read, it
is the text of the CPython exception:

| Cause | Text of the reason |
| --- | --- |
| An operating-system error | `[Errno <n>] <strerror>: '<path>'` |
| Bytes outside UTF-8 | The `UnicodeDecodeError` of the `utf-8` codec |
| A text that is not JSON | The `json.JSONDecodeError` with its line, column and character |

## The manifest

### How the manifest is read

`<corpus>/manifest.json` is read as `json.loads(path.read_text(encoding="utf-8"))` reads it:

- `\r\n` and a lone `\r` are newlines;
- any JSON value stands between blanks;
- `NaN`, `Infinity` and `-Infinity` are numbers;
- a control character inside a string is refused;
- a key an object repeats keeps its first place and its last value.

Every object keeps its keys in the order written. An integer keeps its digits at any length. A
number with a fraction or an exponent is a double.

### How the manifest is written

A manifest is written whole as `json.dumps(manifest, indent=1)` and a newline:

- one space an indent level;
- `[]` and `{}` for an empty list and object;
- every character outside ASCII as a `\u` escape (`ensure_ascii`);
- a double as `float.__repr__` writes it.

That text passes through the replacement the identifiers section states before it is written. So
no key a subcommand fills from an input or an output carries an identifier under restricted
redistribution terms.

A manifest a subcommand does not change is therefore written back to its bytes when it was written
that way. That holds for every committed corpus that has a `variants.vcf`.

### The shapes of a manifest

Before a subcommand reads on, the manifest is held to its shapes. One that is refused ends the run
on `<path> <reason>`. The file is a JSON object, and its keys have these shapes:

| Key | Shape |
| --- | --- |
| `covers`, `reference_warnings` | Lists of non-blank strings. |
| `masks` | A list of mask classes: `regulatory_feature_rows`, `order_only`, the four classes the golden harness alone gives a meaning and the corrected-behaviour classes of `src/constants.rs`. |
| `perl_mode` | `offline`, `database`, `gtf` or `gff`. |
| `plugin_files` | Maps plugin names to lists of paths inside the corpus without whitespace. |
| `generated` | Holds a `command`, a non-empty list of non-empty words, and a `sha256`, a non-empty map of relative paths without a `..` part to 64 lower-case hexadecimal digits. |
| `keep_samples`, `samples` | `keep_samples` is a count and `samples` names that many. |
| `required_genotype_classes` | Lists genotype classes. |
| `record_class_key` | Is `regulatory_class`. |
| `flag_sets` | A list of entries under distinct names, each with the shapes `flag-set` writes. |
| `species` | An Ensembl species name. |
| `cache_layout` | `ensembl` beside a `release` and an `assembly`. |
| `included_records` | Maps dataset names to non-empty lists of record names. |
| `fasta_in_cache` | A boolean that is true only beside a `fasta`. |
| `vep_rs_consequence_sets_with_reference_sequence` | Stands on a `divergences` entry alone, as a sorted list of distinct, sorted consequence sets. The list neither repeats the entry's `vep_rs_consequence_sets` nor names Ensembl VEP's set beside another. |

## Reference outputs and inputs

### How a file is read

A reference output and an input VCF are read as CPython reads
`open(path, "rt", encoding="utf-8", errors="replace")`. A name that ends in `.gz` or `.bgz` is read
through `gzip.open`.

- A line ends at `\n`, `\r` or `\r\n` (universal newlines).
- A last line needs no line end.
- Each run of bytes outside UTF-8 reads as U+FFFD.
- A byte order mark stays in the first line.
- A gzip file is every member in turn, the zero bytes between members skipped.
- An empty file has no line.

### The rows of a default-format output

- A row is a line of seven tab-separated columns or more that does not start with `#`.
- A column the line lacks reads as `-`.
- Columns past the fourteenth are not read.
- The fields of the Extra column are its `;`-separated `KEY=VALUE` items. A key given twice holds
  its last value.
- The rows of one input record are the consecutive rows of one Uploaded_variation and Location.

### The records of an input VCF

- A line that starts with `##` is skipped.
- Another line that starts with `#` is a header line.
- A record is a line of eight columns or more.

### A file that cannot be read

A file that cannot be opened or read ends the run on
`<path> is not a readable text file (<reason>)`. The reason is the text of the CPython exception:

- `[Errno <n>] <strerror>: '<path>'`
- `Not a gzipped file (<repr() of the two bytes where a member starts>)`
- `Unknown compression method`
- `Compressed file ended before the end-of-stream marker was reached`, for a gzip file cut short
- `Error -3 while decompressing data: <zlib's reason>`, for deflate data that does not inflate
- `CRC check failed <stored> != <computed>` in `hex()` digits and
  `Incorrect length of data produced`, for a member that fails its trailer

The whole lines before the place a file fails are read first, or the whole blocks of lines
before it where the rows of a reference are read a block at a time.

### The name of a record

A record of an input is found in a reference output under the first `;`-separated element of its
ID. Where that element is `.`, empty or `0`, the record is found under the names Ensembl VEP
writes for a record without one:

- `CHR_POS_REF/ALTS` from the raw line (release 116);
- the same alleles at the start the parser leaves (release 115). That start is POS+1 for an indel
  whose alleles share their first base, moved further over the leading bases a bi-allelic indel
  shares;
- `CHR_POS_ALTS` and `CHR_POS+1_ALTS` for a symbolic or breakend allele;
- for an empty or `0` element, the name built from the alleles as the parser leaves them, in the
  case written.

POS is read as `int()` reads it.

### The classes of a row and of a record

The variant class of a row is read from its Location and Allele. The classes are:

- `snv`, `deletion`, `insertion` and `mnv_or_complex`;
- `breakend`, `breakend_insertion` and `single_breakend`;
- `symbolic_<allele>` for any other allele that is not made of `ACGTNacgtn*-`.

A span of two adjacent positions is `mnv_or_complex` when the input record of the row's name
holds the allele as a substitution at those positions. Otherwise it is `insertion`.

The classes of `--family-columns`, of the genotypes of kept samples and of `--record-classes` are
the ones `vep-golden-corpus --help` defines. A genotype is read as Ensembl VEP reads one for
`--individual`: its bits are ASCII digits that index the record's alleles. A record Ensembl VEP
reads as a structural variant shows no genotype class.

## select

### What `select` reads and keeps

`select` reads the datasets `--dataset SID=REFERENCE=INPUT` in the order given. It reads each
input for its substitutions and then each reference for its rows. It keeps three things of the
rows:

- for every consequence set, a uniform sample of at most 64 rows and the count of its rows;
- with `--family-columns`, for every family stratum (the family classes and the variant class),
  a sample of at most 8;
- every row of the records `--include SID=NAME` names. Under `--keep-records` it also keeps every
  row of the records and `included_records` of the manifest being regenerated.

A sample takes each row until it is full. After that the row of count `n` draws `randrange(n)`
and takes the place drawn when the place is inside the sample. A named record without a row is
one line and exit code 1.

### A regeneration

A regeneration writes a manifest without the keys `classify` wrote into the one it replaces. No
`classify` writes a `vep_rs_consequence_sets_with_reference_sequence`, a key written by hand. A
`divergences` entry of that manifest, its own or a flag set's, that carries the key therefore
ends the run. The run ends before a reference is read, with nothing written, on this line:

`select would discard vep_rs_consequence_sets_with_reference_sequence, a key written by hand, on
<whose> divergences entry on <Location> <Allele> <Feature>[; ...]: pass
--drop-reference-statements to discard it`

Here `<whose>` is `the manifest's` or `flag set <name>`.

Under `--drop-reference-statements` the run goes on. As it writes the manifest, it writes one
line an entry to standard error:

`WARNING: [build_golden_corpus] select discards <key> on <whose> divergences entry on <Location>
<Allele> <Feature>`

A run that is refused for another reason, or whose manifest cannot be written, names no entry.

### How the exemplars are chosen

From the samples `select` chooses the exemplars, in these steps:

1. The consequence sets are taken in sorted order.
2. The sample of each set is shuffled, then sorted by three things in turn: whether the row is
   wider than `--max-span`, its cache cost under `--cache`, and its preference, highest first.
   The preference is the sum of 4 for a row with FLAGS, 3 for a position that holds `?` and 2 for
   a position that is a range.
3. Up to `--k` rows are taken, or `--focus-k` for a set that holds a `--focus-term`. The rows of
   distinct (variant class, strand, family classes) come first, then the others. Every row is
   taken for a count of zero or less.
4. Every variant class no chosen row shows then takes the first row in that order of the whole
   sample. Every family stratum no chosen row shows takes the first of its own sample.
5. The named rows are added.
6. With `--record-classes` the references are read once more, a record at a time. Each class
   short of `--record-class-exemplars` records takes records of its own sample of 16 in the same
   order.

### The scan of the inputs

Each input is then scanned once.

- A record joins the corpus when its first name, among those it can carry, is the
  Uploaded_variation of a chosen row on the row's chromosome. It joins as its first eight
  columns, or with `--keep-samples N` as those, `FORMAT` and the first N samples.
- The line is kept with every identifier under restricted redistribution terms replaced by the
  fabricated one of its shape, read as the identifiers section reads one text.
- A record the replacement would rename, its ID being such an identifier, is passed over by every
  sample. When a chosen reference row names one, the run ends once its input is read, with
  nothing written, on the line below this list.
- Beside them, `--multi-allelic-per-dataset` sequence records are sampled for each dataset and
  multi-allelic stratum. With kept samples, `--genotype-exemplars` records are sampled for each
  genotype class the samples show. A class takes records of its sample until it has that many.
- More records than `--max-records` are cut to three groups in turn: the first record of every
  consequence set, family stratum, genotype class and record class; the named records; then the
  others in sorted order up to the bound.

The line that ends a run whose reference names a record by such an identifier:

`<input> names <n> record[s] the references chose by an identifier under restricted
redistribution terms in the ID column; a corpus carries no such record, since its reference rows
are named by the identifier`

### What `select` writes

`variants.vcf` holds, in this order:

1. `##fileformat=VCFv4.2`;
2. the first header line of the inputs, cut to the kept columns;
3. the records, ordered by chromosome, POS, REF and ALT. Chromosomes are ordered a name of digits
   by its number, then `X`, `Y`, `MT`, then the others as one group, whose records are ordered
   by POS, REF and ALT alone.

The manifest holds, in a fixed order:

1. the options of the run, but for `family_columns`, which stands with the class counts, and
   `multi_allelic_per_dataset`, which follows the records;
2. the keys a regeneration carries from the manifest it replaces: `covers`, `masks`,
   `perl_mode`, `reference_warnings`, `plugin_files`, `generated`, and the `flag_sets` without
   the seven keys `classify` writes;
3. the datasets with the file names, row counts and set counts of their references;
4. every consequence set with its rows and exemplar records;
5. the counts of each class among the chosen rows and records;
6. the records;
7. what stayed uncovered or unresolved.

One line of standard output counts the same. The run ends with exit code 1 when a set, a genotype
class or a record class stays uncovered or an exemplar has no record.

### The draws

Every draw is CPython's `random.Random(seed)` for the integer `--seed`. That is the Mersenne
Twister MT19937, seeded by `init_by_array` from the 32-bit digits of `abs(seed)`, least
significant first.

- `randrange(n)` draws as many bits as `n` has until they spell a number below `n`. The bits come
  from `getrandbits`: the top bits of one 32-bit output, or a whole output as the low half and
  the top bits of a second above it.
- `shuffle` walks from the last place down and changes each item with one drawn among the places
  up to its own.

Four generators start from the seed:

- the samples of the rows;
- the shuffles of the candidates;
- the samples of `--record-classes`;
- the samples of the input scan.

`tests/fixtures/random/draws.tsv` holds CPython's draws for 22 seeds: outputs, `randrange` over
29 ranges, shuffles, samples and mixed runs.

### The cache cost

Under `--cache DIR` a row costs the transcripts of that cache it pulls into the corpus cache.
Those are every record of the shards `DIR/transcripts/<chromosome>/<first>-<last>.json[.gz]`
whose `start` to `end` overlaps the row's Location widened by `--flank`. A record is counted once
in each shard that holds it and whose `<first>` to `<last>` overlaps that widened Location.

- A plain file under `transcripts/` names no sequence and is passed over.
- A bracket breakend allele adds its mate. On the row's chromosome the whole span to the mate is
  costed in place of the row's own. On another chromosome the mate's position is added (`chr`
  before its name dropped).

A record costs
`len(zlib.compress(json.dumps(record, separators=(",", ":"), ensure_ascii=False).encode("utf-8")))`.
The cost has two parts:

- The JSON text is the record's as CPython writes it without blanks: keys in the file's order, a
  repeated key at its first place with its last value, a double as `float.__repr__` writes it,
  characters outside ASCII as they are.
- The length is that of the zlib stream of zlib's deflate at level 6 with a 32 KiB window and
  memory level 8, header and checksum counted.

The deflate library is therefore part of the contract. The tool builds stock zlib from the source
its `libz-sys` crate carries (zlib 1.4 under the lockfile) and links it statically, so the host's
library is not read.

`tests/fixtures/cache_cost/lengths.tsv` holds, for each of 113 caches of the committed corpora,
the count and the sum of the costs of its records and a hash of every cost in order. That is
88,528 records in all, as CPython gives them on zlib 1.3.2. zlib 1.2.11 and zlib 1.4 give the
same lengths. The test that reads the table checks every cache it names. A corpus whose cache the
table does not name owes no row.

## check

### The first read, for identifiers

`check --corpus DIR` first reads every file under the corpus as `identifiers --check` reads a
directory. It refuses a corpus that holds an identifier under restricted redistribution terms in
another form than the fabricated one. The refusal is one line a file on standard error, exit code
1, and no reference read:

`<file below the corpus> holds <n> identifier[s] under restricted redistribution terms in another
form than the fabricated one; the identifiers subcommand replaces them`

### The lines `check` prints

Otherwise `check` reads the references again and prints these lines:

| What is counted | Lines printed |
| --- | --- |
| The consequence sets | `observed N, covered by corpus M, missing K`, then one `  MISSING <set>` line for each of the first 50 missing in sorted order. |
| The family strata, with `--family-columns` | `family strata observed N, covered by corpus M, missing K` and up to 50 `  MISSING family stratum <stratum>` lines. |
| The genotype classes, for a corpus with kept samples | `genotype classes observed N, covered by corpus M, missing K` and a `  MISSING genotype class` line for each class the inputs or `--require-genotype-class` name and no record shows. |
| The record classes, for a manifest with a `record_class_key` | The same for `record classes`. |

A family stratum is covered when a row that shows it is of a corpus record of its dataset and
chromosome.

### The error lines of `check`

Its error lines go to standard error after those:

- a `covers` name that is no row of `--matrix`;
- a `variants.vcf` header that does not name `FORMAT` and the manifest's samples;
- a record of another column count;
- a file without a header line.

The run ends with exit code 1 when anything is missing or any error was written. A refusal that
ends it earlier comes after the error lines found before it in two places only: where an input
is read for the family strata, and where the sample columns and the genotype classes are read.
Even there, a refusal on the `ERROR: [vep-golden-corpus]` line stands alone.

## identifiers

`identifiers PATH...` replaces every identifier under restricted redistribution terms by the
fabricated one of the same shape: its letters and then a zero for each of its digits. It does so
in each named file and in every file under each named directory. This is the step a stored
Ensembl VEP output or an annotated input passes through before it is committed.

Two identifiers of one prefix and length become the same one. A text that holds fabricated ones
alone stays as it is.

### The two shapes

Two shapes are read.

The first is `COS`, a capital letter and digits, wherever it stands as a word. A word has no
letter, digit or `_` of ASCII on either side. The two characters `\t` or `\n` of a JSON string
count as the end of the word before them.

The second is a letter pair and a count of digits. They are the ones that the variation files of
Ensembl VEP's release 116 human caches give a name of that source, on GRCh37 and GRCh38:

| Letters | Digits |
| --- | --- |
| `C` and one of `D`, `G`, `I`, `M`, `R`, `S` and `X` | six or seven |
| `CP` | five or six |
| `BM` | seven |
| `H` and one of `D`, `I`, `M`, `R` and `S` | four or six |
| `HX` | six |

### Where the second shape is read

A public sequence accession can share the second shape, and so it is read in four positions alone:

- as a member of a list: after `&`, `,`, `|` or `;` and before one of those, a tab, a carriage
  return, `"`, `\` or the end of the line;
- as the member that opens a line or a field: after `=`, a tab, `"`, `\t` or `\n` and before `&`,
  `,` or `|`;
- as a JSON `id`: `"id":"<identifier>"` with or without a space after the colon;
- as the whole `Existing_variation` cell of a row of an output table, a column that names known
  variants and never a sequence.

A table is the rows below a header line that names the column. A header line is one `#` and
tab-separated names. A header line that does not name the column ends the table, and a line that
opens with `##` is no header.

A second-shape identifier read in one of those positions in one file of a directory is replaced
wherever it stands as a word in every file of that directory, so that the outputs of one record
agree. It is not replaced after `:` and not before `.` and a digit. One that stands alone in
another table cell in every file is not read.

### The files of a directory

The files of a directory are every file under it. A link to a file is among them, and a link to a
directory is not followed. They come in the order CPython sorts paths: part by part, so that
`a/b` comes before `a.txt`.

A file is read as text when its bytes meet the two conditions below. Where the bytes open as a
gzip member does, whatever the file's name, they are first inflated as `gzip.decompress` inflates
them.

- They hold the first shape's letters before a digit, or the second shape with no letter, digit,
  `_` or version (`.` and a digit) after it.
- They hold no zero byte and UTF-8 alone.

Any other file holds nothing to replace.

### What `--check` writes

`--check` writes no file. For each file that holds one it writes this line:

`ERROR: [build_golden_corpus] <file> holds <n> identifier[s] under restricted redistribution
terms in another form than the fabricated one; the identifiers subcommand replaces them`

Then it writes one line on standard output for each named path:

`<path>: <n> files read, <m> hold an identifier in another form than the fabricated one`

It ends with exit code 1 when a file held one.

### How a file is written back

Without `--check` every named path is read before a file is written, so a refusal leaves each
tree as it was.

- A plain file is written back as its text.
- A gzip file is written back as one member, the bytes of
  `zlib.compress(data, level=9, wbits=31)`. That is zlib's deflate at level 9 under the header
  zlib writes, with no name and no time stamp.
- A block-compressed file that holds an identifier ends the run, since the index beside it
  describes the bytes as they are stored. Such a file is a gzip file whose first member carries
  the extra subfield `BC`, as `bgzip` writes.

The line that ends the run on a block-compressed file:

`<file> holds <n> identifier[s] under restricted redistribution terms and is block-compressed:
decompress it, pass the text through this subcommand, then compress and index it again; nothing
was written`

### The digests of `provenance.json`

Under a named directory the nearest `provenance.json` has every SHA-256 digest of a rewritten
file recorded again. The nearest one stands in the rewritten file's own directory or above it,
and no higher than the named directory.

The digest of the file's bytes and the digest of its uncompressed bytes are replaced by the ones
after the rewrite, wherever their 64 hexadecimal digits stand in the record. The record is read
as text with universal newlines.

Each named path ends on one line of standard output:
`<path>: <n> identifiers replaced in <m> files, <k> digests recorded again`.

### Paths and files that cannot be read

- A path that is neither a file nor a directory ends the run on
  `<path> is neither a file nor a directory`.
- A file that cannot be read ends the run on `<file> is not a readable file (<reason>)`.

The reason is the text of the CPython exception. It is `[Errno <n>] <strerror>: '<path>'`, or for
a gzip file one of these:

- `Not a gzipped file (<repr() of the two bytes where a member starts>)`
- `Unknown compression method`
- `Compressed file ended before the end-of-stream marker was reached`
- `Error -3 while decompressing data: <zlib's reason>`
- `CRC check failed`
- `Incorrect length of data produced`

## Threads

- The rows of a reference are read on the host's cores, a block of whole lines a thread, and
  taken in file order.
- The blocks of a BGZF file, the gzip form `bgzip` writes, are inflated on as many threads and
  read in the file's order. A member that is no such block, and every member behind it, is read
  as any gzip member is.
- The files `check` and `identifiers` read for identifiers are read on as many threads, a file a
  thread, and counted in the order of the walk.

No byte depends on the count of threads. `VEP_GOLDEN_CORPUS_THREADS` bounds it. An empty value
is read as an unset one. Any other value that is no whole number of 1 or more is refused by
`select`, `classify`, `check` and `identifiers`.

The format comparator `classify` asks reads the shards of the corpus cache on threads of its own,
which that tool's `VEP_FORMATS_COMPARE_THREADS` bounds.

## covers

`covers DIR` prints the `covers` list of the manifest, or of the flag set `--flag-set NAME`, one
name a line.

`--add ROW` (repeatable) adds rows of the parity matrix `--matrix` to the list and writes the
manifest. The matrix is `tests/parity/matrix.tsv` by default and is read only when a row is
added. Each name is added once, after the names the list holds. The list is printed afterwards
only with `--list`.

A name that is not a row is refused with one line a name and exit code 1, and nothing is written.

The rows of a matrix are the first tab-separated column of its lines after the header, whose
first column is `item`. Lines end where `str.splitlines()` ends them, and a blank line names no
row.

## flag-set

### The entry `flag-set` writes

`flag-set DIR --name NAME` writes one entry of the manifest's `flag_sets`. The entry holds these
keys, in this order:

1. `name`
2. `flags`: every `--flag`
3. `input`: `--input`, default `variants.vcf`, a file inside the corpus
4. `stdin`
5. `unordered`
6. `formats`: `--format`, a comma-separated subset of `default`, `tab`, `vcf` and `json`; all
   four by default
7. `expected_dir`: `--expected-dir`, default `expected_<name>`
8. `covers`: `--covers`, rows of `--matrix`
9. `perl_mode`, when `--perl-mode` names a mode other than `offline`

A name is a letter or digit followed by letters, digits, `_` and `-`, and is not `default`.

- An entry of that name has those keys rewritten where they sit. It keeps every other key but the
  seven `classify` writes and `perl_mode`.
- Another name goes last.

The run ends on one line of standard output that states what was written.

### A rewrite and the hand-written key

A rewrite of an entry whose `divergences` hold a hand-written
`vep_rs_consequence_sets_with_reference_sequence` is refused as `select` refuses a regeneration.
The line names the run `a flag-set rewrite` and the entry `flag set <name>`'s. Under
`--drop-reference-statements` the run names each such entry on standard error and rewrites. The
manifest's own list and another set's are not the rewrite's and stop nothing.

### What `--list` prints

`--list` prints the entries instead, one tab-separated line each. Its columns, in order:

1. name
2. flags joined by spaces
3. input
4. `true` or `false` for stdin
5. `true` or `false` for unordered
6. formats joined by commas
7. expected directory
8. covers joined by commas

A key an entry lacks is read as its default.

### What `flag-set` refuses

These are refused before anything is written:

- a `--stdin` run whose flags name no `--format`;
- an input that is no file of the corpus;
- a path that leaves the corpus;
- a covers name that is no row.

## generated

A corpus that does not commit a set of files a seeded generator reproduces records them in its
manifest's `generated` block. The block holds the `command` that writes them and the `sha256` of
each file, by its path under the directory written.

### Recording the files

`generated --corpus DIR --command WORD...` runs the words as one command, as the golden harness
runs the block:

- without a shell;
- from the repository root;
- with standard input closed;
- with `{generated}` in a word replaced by a scratch directory;
- with `{corpus}` in a word replaced by the corpus directory with its links resolved.

It then writes the manifest with the block, where one stood or else last. The block holds the
words as given and the digest of every file under the scratch directory in path order. A link to
a file is counted under its own name, and a directory that is a link is not entered. The run ends
on `<corpus>: <n> generated files recorded`.

### Checking the files

`generated --corpus DIR --check` runs the manifest's own command the same way and writes nothing.
One line of standard error names each path, in path order, that:

- `is recorded and not written`;
- `is written and not recorded`;
- `hashes as <digest>, the manifest records <digest>`.

Then `<corpus>: <n> generated files written, <m> differ from the manifest's record` goes to
standard output. The exit code is 1 when a path differs.

### The repository root

The repository root is the tree the executable stands in: the nearest directory above it that
holds `tools/vep-golden-corpus`.

### What `generated` refuses

A command is refused by name, its words joined by spaces between backquotes, in four cases:

- when it `does not start (<reason>)`. The reason is the text of the `OSError` that names the
  program, or `embedded null byte` for a word that holds one.
- when it `failed with status <status>: <line>`. The status is a signal's number below zero for a
  run a signal ended. The line is the last line of its standard error that holds anything, read
  as UTF-8 with a replacement character for bytes outside it, or
  `it wrote nothing on standard error`.
- when it `wrote a file that cannot be read (<reason>)`.
- when it `wrote no file under {generated}`.

These runs are refused before a command runs:

- a run with neither option;
- a run with `--command` and no word or an empty word;
- a run with `--check` beside `--command`;
- a run with `--check` on a manifest without a block.

## classify

`classify --corpus DIR --vep-default FILE --vep-rs-output FILE` compares the default-format
outputs of the two engines for one run. The run is the manifest's own, or with `--flag-set NAME`
that set's. `classify` writes the run's lists into the manifest or into the set's entry, after
its other keys.

### The lists `classify` writes

The lists are written in this order:

| List | What it holds |
| --- | --- |
| `divergences` | One entry for each consequence set Ensembl VEP writes on a key and vep-rs does not write there. The entry holds the key, the set, the sets vep-rs writes on the key and the class that explains the difference. |
| `vep_rs_only_tuples` | One entry for each key vep-rs alone writes. |
| `divergence_summary`, `vep_rs_only_summary` | Count the entries under each class, the classes in the order they first come. |
| `fields_compared` | Under `--field NAME` (repeatable), names the fields. |
| `field_divergences` | Under `--field`, one entry for each named field of the Extra column whose two values differ on a key and consequence set both outputs hold. |
| `field_divergence_summary` | Under `--field`, counts them. |

A key is (Location, Allele, Feature, Feature_type). Three rules hold for the entries:

- The keys come in the order of their four texts, compared by code point.
- Every entry lists `record_indices`, the ordinals of the run's records that its rows name.
- A difference no class explains is an `unexplained_residual`.

### How a named field is read

A named field is read on every row of the key and set, the rows of the two outputs paired in
their order.

- The entry states the first pair whose two values differ, each side's own row. The classes are
  asked beside those two rows.
- Where other pairs hold equal values, the entry's last key `rows_alike` counts them. Those pairs
  are the rows of other records that share the key, the rows the golden harness compares like
  any other.
- A key whose two outputs hold other numbers of rows on the set, or whose pairs that differ hold
  other values than each other, is read on the first row of each output alone. It writes no
  `rows_alike`.

A field difference takes the class of the first class that takes it, of twenty-seven asked in
one order (`src/classify/fields.rs`).

A field named `Amino_acids` or `Codons` is the row's column of that name, which the class
`alternate_codon_past_the_coding_end` reads. The class reads the residues beside both rows'
codons, so a run that names `Amino_acids` names `Codons` too.

### The further formats

`--vep-tab`, `--vep-vcf` and `--vep-json` name Ensembl VEP's output of the run in the tab, VCF
and JSON formats. `--vep-rs-tab`, `--vep-rs-vcf` and `--vep-rs-json` name vep-rs's. A format is
read where both of its outputs are named. One of the two alone, or a format without `--field`,
is refused.

The golden harness compares every field of a documented row in every format. It finds a
documented field under the name the format gives it, in any letter case. So `classify` reads on:

- On a key with an entry under `--field`, the row is read in each format named, in the order
  tab, VCF, JSON.
- Each field of the row whose two values differ, and that no entry of the key names in any
  letter case, is one more entry behind the key's.
- The fields of one format come in the byte order of their names.
- A key without an entry is read in no further format.

### How a row is found in a further format

- A tab row is found by its key and consequence set. A tab output whose columns leave out
  `Feature_type` is read without it. A `GA4GH_VRS` column that holds JSON is compared as the
  object it holds.
- A VCF entry and a JSON consequence object are found by the record they stand on, their Allele,
  their Feature and their consequence set.
- The record is the next of the run's records with the first five columns of the line, or of the
  object's `input`. So identical lines are matched in their order, and a line or an object of no
  record is not read.
- For a flag set over `variants.vcf` re-encoded in another format, a JSON object names its
  record by the input's own line. The lines of the VCF output, which carry no input line, are
  the records in turn. A VCF output of another number of lines is refused.
- The VCF entries are those under `CSQ`, or under the key the run's `--vcf_info_field` names,
  with the fields its last header line names.

### How a value of a further format is written

A value is written in the default format's spelling:

- `-` for an empty VCF value and for a member a JSON object lacks;
- `,` for the `&` the VCF format writes in its place.

A JSON value is written in one of three ways:

- a JSON text as it is;
- a list as its items joined by `,`;
- any other value as the harness prints it: without blanks, the members of an object in the byte
  order of their names, a number that is no 64-bit integer in the shortest digits that read back
  as it.

The class of such a field is asked as that of a compared one. A value that holds a tab or a line
end is no question for the format comparator and takes no class of its.

Under `order_only` the three multiset columns compare as multisets under their names in any
letter case. So do two of the further columns the golden harness compares so: the items of
`NearestExonJB`, in any letter case, and the groups of `5UTR_annotation` under that spelling
alone, each group by its pairs.

### The JSON end keys under `--total_length`

A run holds further entries when its flags hold `--total_length` and it compares the JSON
format. It compares that format when its entry names no `formats`, or names `json` among them.
The entries are written with or without `--field`, after those of the named fields and of the
further formats.

There is one entry for each position column that both outputs print as one range with a total,
`484-487/2674` or `?-435/2674`:

| Part of the entry | Value |
| --- | --- |
| `field` | The JSON end key: `cdna_end`, `cds_end` or `protein_end`. |
| `vep` | The range's first position, `-` where that is `?`. |
| `vep_rs` | The last position with the total. |
| Its class | `total_length_json_range_end` (`src/classify/total_length.rs`). |

An end key that a further format already states on the key is not written a second time. Its
entry takes the class where it holds the column's two values, and keeps its own class where it
holds others. `fields_compared` is written under `--field` alone.

### The records of a run

The records of a run are the manifest's `records`. For a flag set with an `input` of its own,
they are that file's lines that are no header:

- A line that shares its first five columns with a manifest record is that record.
- Another line of a file that holds a VCF record is a record of its own. A VCF record has five
  columns or more, a POS of decimal digits as `str.isdecimal()` reads them, and a REF made of
  `ACGTNacgtn.`.
- A file that holds no VCF record is the manifest's records in another encoding, line for line.

A region line of such a file names its record in both outputs, as Ensembl VEP names a region
record by its line. A region line is `chr:start-end`, a strand where one is written, then `/` or
`:` and the allele. A refusal names that record by the line's position, without its allele.

### A record without a row

A record no Ensembl VEP row names is skipped:

- it carries a `reference_warning`;
- it takes `reference_rows` 0 before the warning, the two as its last two keys;
- the keys vep-rs alone writes for skipped records are `reference_skipped_record`.

A record without a row needs no warning and is not skipped in three cases:

- its ALT is `.`;
- the reference's JSON output holds an object whose `most_severe_consequence` is `?` and whose
  `input` opens with the record's first five columns. That output is `json.jsonl.gz` in the
  run's expected directory, else in `expected/`;
- the run's flags carry `--coding_only`, `--no_intergenic`, `--check_frequency` or
  `--filter_common`, and vep-rs writes no row for it either.

### Masks, the hand-written key and the run's flags

The `masks` of a run are a flag set's own where its entry has the key. They do two things:

- Under `regulatory_feature_rows` they leave the reference's RegulatoryFeature and MotifFeature
  rows out.
- Under `order_only` they compare `DOMAINS`, `FREQS` and `ZYG` as multisets of their
  comma-separated items.

A `vep_rs_consequence_sets_with_reference_sequence` key on an entry of the run's `divergences`
is carried onto the entry written for the same Location, Allele, Feature, records and Ensembl
VEP set, as its last key.

A flag set whose entry holds no `divergences` is held to the manifest's own list by the golden
harness. So `classify --flag-set` carries the keys that list states into the set's first list,
or refuses the run as it refuses one of the manifest's own.

`--flag` and `--fasta-name` describe the manifest's own run and set its `flags` and `fasta`.

### The line a run ends on

The run ends on one line of standard output:

`divergent VEP rows N (SUMMARY); vep-rs-only tuples N (SUMMARY); reference-skipped records
[ORDINALS]`

Under `--field`, or where the run holds entries of the JSON end keys, the line goes on with
`; field divergences N (SUMMARY)`. Each summary is as `str()` writes a `dict`.

### What ends a run with exit code 1

A run that ends with exit code 1 writes nothing. These end a run so:

- a record without a row or a warning, and a warned record with rows, one line each;
- a with-reference key that no written entry carries, or that repeats the sets of the entry it
  is carried onto;
- `--flag` or `--fasta-name` beside `--flag-set`;
- an input that is neither a VCF nor the manifest's records line for line;
- a line of a VCF input that is neither a twin nor a VCF record, named by its ordinal and the
  `repr()` of its first 40 characters;
- an output, an input or a JSON output that cannot be read.

A line of the JSON output that is no JSON object is named by its number. The reason a line is no
JSON is the text of the `json.JSONDecodeError` for the line with its line end.

## The class of a `divergences` entry

The class of a `divergences` entry is asked of each set vep-rs writes on the key, in the order
of the sets. The first of three readings that names one decides. The rules of the first and the
third are the tuple comparator's own (`tools/vep-outputs-compare/src/rules/`). A key whose sets
the three name under no class is asked a fourth, the last of the list.

| Reading | What is asked |
| --- | --- |
| First | The set rules of the tuple comparator. |
| Second | `breakend_mate_local_read`. |
| Third | The row-aware rules of the tuple comparator. |
| Fourth | `refseq_edited_model_intron_span_coding_reference`. |

### The set rules

The set rules of the tuple comparator are asked in that tool's order, on the two sets and the
Allele. The class is the `taxonomy_class` of the first rule that takes them, as that tool's
class file states it (`data/divergence_classes.tsv`): `splice_family_swap` or
`start_cooccurrence_swap`.

A pair whose allele opens with its whole reference allele is put to the row-aware rules also
where a set rule classifies it without setting it aside. It is counted under the row-aware rule
that takes it.

### `breakend_mate_local_read`

The class is asked on a key whose Location is one position and whose Allele names a mate in
brackets. It takes the key where all of these hold:

- The corpus cache files the Feature under the mate's chromosome. The corpus cache is
  `json_cache/`, or `cache_root/<species>/<release>_<assembly>` under `cache_layout` `ensembl`.
- The mate is inside the transcript or within 5,000 positions of it, and the Location is not so
  on that chromosome. A `chr` that leads the mate's or the Location's chromosome is set aside in
  any case.
- Ensembl VEP's set is what a breakend at the Location's position supports on the transcript
  (`src/mate_context.rs`), `intergenic_variant` where that is nothing.
- vep-rs's set is what one at the mate's position supports.
- The two sets differ.

### The row-aware rules

The row-aware rules of the tuple comparator are asked in that tool's order:

- the five classes of a coding end;
- the five stop codon classes;
- `stop_codon_settled_before_unknown_bases`;
- `frameshift_inside_a_held_stop_codon`;
- `splice_term_past_the_record_span`;
- `start_codon_removed_without_five_prime_utr`;
- `start_codon_kept_without_five_prime_utr`.

Every row of Ensembl VEP's output that carries the key and its set is put beside every row of
vep-rs's that carries the key and its set. Each row is read by:

- its Location, its Allele, its set, its `cDNA_position` and its `CDS_position`;
- its `Protein_position`, `Amino_acids` and `Codons`, where the row has all twelve columns;
- its first column as well, for a row of Ensembl VEP's.

A pair of rows takes the class of the first rule that takes it, and the entry takes the class
every pair takes.

### What four row-aware rules hold a pair to

`stop_codon_settled_before_unknown_bases` holds a pair to its `Amino_acids` and its `Codons`:

- the `Codons` cell is the same on both rows and settles a stop codon before its unknown bases;
- Ensembl VEP's row writes no residues;
- vep-rs's residues hold their first stop at that codon's place.

`frameshift_inside_a_held_stop_codon` holds a pair to the two cells as well:

- both rows hold the same residues, a stop first and the unknown residue after the `/`;
- both rows hold the same `Codons` cell, whose halves differ by a number of bases that is no
  multiple of three.

A row that ends before its `Codons` column takes neither class anywhere.

`start_codon_removed_without_five_prime_utr` holds a pair to its positions and its residues:

- the `cDNA_position` and the `CDS_position` each open at 1 and end on one number on both rows;
- both rows hold `inframe_deletion`;
- neither row's `Amino_acids` writes an alternate residue;
- vep-rs's set is Ensembl VEP's with `start_lost` beside it.

A row that ends before its `Amino_acids` column takes the class nowhere.

`start_codon_kept_without_five_prime_utr` holds a pair to its two positions:

- the `cDNA_position` and the `CDS_position` are one span of one number or two on both rows
  whose first number is 1, 2 or 3;
- both rows hold `frameshift_variant`, `inframe_insertion` or `inframe_deletion`;
- vep-rs's set is Ensembl VEP's with `start_retained_variant` added and without its
  `start_lost`, where it holds one.

A row that ends at its `CDS_position` column takes the class as a whole row does.

### The reference bases of a row

Where the first column spells no alleles, both rows are read with the reference bases the Allele
stands in for at the Location, as the records of the run give them by position. Where two or
more records read the row differently, the record whose identifier is the first column decides.
The rows are read without the bases in three cases:

- no record gives them;
- no record carries that identifier;
- more than one record carries it and they read the row differently.

### A row that names no transcript

A row whose Feature_type is `-` is the one row of a record under `--summary` or `--most_severe`.
It is read by its terms alone. In a flag set's run it takes a class when its two sets differ as
the class's do:

- `stop_retained_without_stop_codon_test` or `stop_codon_removed_without_stop_codon_test`, where
  the manifest's own `divergences` name its Location and Allele under one of the two;
- `stop_codon_overlap_insertion_range`, where they name its Location under that class.

It takes `start_codon_removed_without_five_prime_utr` and
`start_codon_kept_without_five_prime_utr` nowhere, since it carries no position. A row of any
other Feature_type than `Transcript` takes none.

### The coding ends the rules ask

Ten of these rules ask the coding ends of the key's transcript, as the tuple comparator asks
them (`tools/vep-outputs-compare/README.md`, Coding ends). `classify` hands them the corpus's
own cache and reference sequence:

- The cache gives the record of the key's Feature in the corpus cache whose span shares a base
  with the key's Location. The transcripts of a sequence are read when a key on it first asks.
- The reference sequence is the reference file the run's `fasta` names (`--fasta-name` names it
  for the manifest's own run). It is read beside the manifest or, under `fasta_in_cache`, in the
  cache directory where none stands beside the manifest. A corpus without the file hands none.

Beside the cache:

- A class of a coding end takes a key where vep-rs's coding terms are the ones derived for the
  row.
- A stop codon class takes one only on a transcript whose record shows the stop codon at the
  allele's place.
- `start_cooccurrence_swap` among the set rules takes one only on a transcript whose record
  shows a start codon.

### Where a rule finds no cache, reference file or transcript

Three cases leave a rule without one of them:

- A corpus whose cache holds no `transcripts` directory hands no cache. No class of a coding end
  takes a key there, and the others read the two rows alone.
- A corpus without the reference file leaves one case an `unexplained_residual`: a deletion that
  runs past the last base of a transcript whose stop codon polyadenylation completes.
- A row whose Feature_type is `-` names no transcript and asks no record. So no class of a
  coding end takes the record-level row of `--summary` or `--most_severe`.

That tool's fourteenth such rule, `pachysolen_nuclear_code_read_as_standard`, is the rule of no
class a corpus documents rows under (`CORRECTED_BEHAVIOUR_CLASSES` of `src/constants.rs`). It is
asked of no pair here, so it takes no entry.

### `refseq_edited_model_intron_span_coding_reference`

The class is asked of each set vep-rs writes on the key, in the order of the sets, once the
three readings above name none of them (`src/classify/intron_span.rs`). Its conditions:

- The key is a Transcript's, and its Allele is a run of bases or `-`.
- The key is read from the first row of each output that carries the key and its set.
- Both sets hold `splice_acceptor_variant`, `splice_donor_variant` and `intron_variant`.
- Ensembl VEP's set less vep-rs's is `stop_lost` and `protein_altering_variant`, and vep-rs's
  less Ensembl VEP's is `inframe_deletion`.
- Both rows carry `BAM_EDIT` `OK`, the same `CDS_position` range with a number at both ends and
  the same `USED_REF`, which spells more bases than the range holds.

### A key several records share

A key several records share can hold every set Ensembl VEP writes on it while the row of one
record writes another. Every `<CNV:TR>` record of one position writes the Allele
`tandem_repeat` at one Location.

Such a key takes one entry for each set Ensembl VEP writes on it that a record writes beside a
set vep-rs alone writes there. A row is named by its `Uploaded_variation`.

- The entry's `record_indices` are the records that write a row of both sets.
- Its `vep_rs_consequence_sets` are every set vep-rs writes on the key, Ensembl VEP's own among
  them.
- Its class is the one every such pair of sets takes.

That class is `cnv_tr_symbolic_loss_named_a_gain`, on a Transcript's key whose Allele is
`tandem_repeat` (`src/classify/tandem_repeat_loss.rs`). Ensembl VEP's set less vep-rs's is
`feature_elongation`, and vep-rs's less Ensembl VEP's is `feature_truncation` or, in a set that
holds no `feature_truncation`, no term.

## The field classes

### The HGVS field classes

Six classes take a difference in `HGVSc`, `HGVS_OFFSET` or a field of the HGVSIntronOffset
plugin (`HGVS_IntronStartOffset`, `HGVS_IntronEndOffset`). One of them also takes a
`REFSEQ_OFFSET`. Each class reads the differing field beside:

- the other compared fields of the two rows;
- their `cDNA_position` and `BAM_EDIT`;
- the reference row's `STRAND` and `DISTANCE`, and its `REFSEQ_OFFSET` where the run compares
  that field.

A field the run does not compare reads as empty on both rows.

A notation is of the row's transcript when the name before its `:` is the row's Feature, each
without its version. Its body is read whole by one of the two patterns of
`src/classify/hgvs/notation.rs`, as CPython's `re.fullmatch` reads a pattern.

The six classes are the next six sections. The doc comments of `src/classify/hgvs/` state every
condition of each class.

### `refseq_edited_model_hgvsc_offset`

The class is an `HGVSc` on a transcript whose record in the corpus cache carries an `_rna_edit`
attribute that inserts or deletes bases. The two values are two notations of one name that
differ in their cDNA coordinates alone. Some integer of the one is an edit distance of the
transcript from some integer of the other.

The edit distances are the running sums of the edits' length changes in start order, as absolute
values other than 0. An attribute's value is `<start> <end> <bases>`, split on single spaces
with its trailing empty fields dropped:

- three fields whose bases count `end - start + 1` substitute and state no edit;
- three fields of another count insert their bases;
- any other count of fields deletes `end - start + 1` bases.

### `refseq_edited_model_hgvs_offset`

The class is an `HGVS_OFFSET` on such a transcript that Ensembl VEP leaves empty and vep-rs
fills with a non-zero integer.

### `hgvs_added_bases_written_outside_the_transcript`

The class is a field of vep-rs's `dup` or `ins` notation on a row whose one term is
`upstream_gene_variant` or `downstream_gene_variant`, where Ensembl VEP prints no `HGVSc` and no
`HGVS_OFFSET`.

- The notation is of as many bases as the allele holds or adds to its span.
- On a downstream row it stands beside no offset.
- On an upstream row it stands beside a non-zero offset, negative on `STRAND` -1 and held to the
  reference row's `DISTANCE`.

### `hgvs_shifted_indel_written_span_gate`

The class is a field Ensembl VEP leaves empty, on a row with no upstream or downstream term,
where vep-rs writes a `del`, `dup` or `ins` of the row's transcript beside a non-zero
`HGVS_OFFSET`.

On such a row whose `BAM_EDIT` is `OK` on both sides, it is also a `REFSEQ_OFFSET` Ensembl VEP
leaves empty where vep-rs writes a non-zero integer.

### `hgvs_shifted_deletion_clamped_span`

The class is an `HGVSc` on a deletion's row to which Ensembl VEP gives a non-zero
`HGVS_OFFSET`. The two values are two `del` notations of the row's transcript that end at one
coordinate, vep-rs's starting earlier.

### `hgvs_clipped_reference_against_whole_alternate`

The class is an `HGVSc` on a row of a sequence allele whose reference `cDNA_position` is open on
a side (`?`). It takes one of three pairs:

- two notations of the row's transcript and one numbering, whose coordinates lie within the
  span's length plus one of each other;
- a vep-rs `del` against no reference notation;
- a reference `ins` or `dup` against no vep-rs notation. On the row of an allele shorter than
  its span, the reference notation is also a `del`, a `delins` or a substitution.

Two readings hold for the first pair, each on a row with `BAM_EDIT` `OK`:

- A reference coordinate whose intron distance is the row's `REFSEQ_OFFSET`, on a row with a
  position open at its end, stands for every base from its exon base to itself.
- A reference substitution that names two or more reference bases is read as one of one base.

The class is also a field of the plugin beside such a notation, where a side's two values are
the intron parts of its own notation's coordinates.

### `shifted_allele_rotation_by_strand`

The class takes an `HGVSp` on a transcript row whose reference `STRAND` is -1 and whose Allele
is two or more of the bases `ACGT`. Its conditions:

- The two values name one protein before their last `:p.`.
- Both rows carry the same `cDNA_position`, `CDS_position` and `HGVSc`.
- Both rows carry one non-zero `HGVS_OFFSET`, larger in size than the Allele's length.
- The Allele as written differs from the Allele with its last base moved to its start once per
  base of the offset.

Ensembl VEP turns a reverse-strand allele by its length less the shift. So past that length it
reads the protein notation from the allele as written (`TranscriptVariationAllele.pm` lines
1337-1339).

A run names the class only where it compares `HGVSc` and `HGVS_OFFSET` beside `HGVSp`, and asks
it before the organelle class.

### `hgvsp_shifted_indel_written_span_start_test`

The class takes an `HGVSp` on the row of an insertion or deletion with these properties:

- both engines give the row one non-zero `HGVS_OFFSET`;
- its terms hold `5_prime_UTR_variant` and neither `start_lost` nor `start_retained_variant`.

The two values name one protein before their first `:p.`. An escaped `=` (`%3D`) is read as
`=`, and a pair of prediction parentheses that both carry is set aside. The class takes three
pairs:

| Row | Ensembl VEP's value | vep-rs's value |
| --- | --- | --- |
| A row with no `CDS_position` | A frameshift at residue 1 with the unknown count | That residue unchanged |
| A row that holds `coding_sequence_variant` and whose `CDS_position` has an end and no start | That frameshift | The lost start named at residue 1, to the residue of the last coding base of vep-rs's `c.` deletion |
| The same row | A deletion from residue 1 to residue n | The lost start over those n residues, each named |

Ensembl VEP reads the residues on the allele moved 3' and the start codon test on the allele as
the record writes it (`TranscriptVariationAllele.pm` lines 1796 and 2161).

The row is an insertion's or a deletion's by its Allele and Location, and two or more bases over
as many positions by vep-rs's `dup` or `ins` notation. The pairs are those of
`tools/vep-formats-compare/src/rules/shifted_start_test.rs`, so the class has one definition for
both tools.

A run names the class only where it compares `HGVS_OFFSET` beside `HGVSp`. It holds a lost start
to its last residue where it compares `HGVSc` too.

### `hgvsp_start_codon_test_past_the_shifted_allele`

The class takes an `HGVSp` on the row of an insertion or deletion with these properties:

- both engines give the row one positive `SHIFT_LENGTH`;
- its terms hold `start_retained_variant` and no `start_lost`;
- its `CDS_position` has a start and an end.

The two values name one protein before their first `:p.`. An escaped `=` (`%3D`) is read as
`=`, and a pair of prediction parentheses that both carry is set aside.

- vep-rs's value is the first residue unchanged.
- Ensembl VEP's value is a frameshift at residue 1 with the unknown count and the same first
  residue, or an insertion between a residue 0 and residue 1 whose two flanks carry one name.

Under `--shift_3prime 1` Ensembl VEP makes the second start codon test of `start_lost` the shift
length past the allele (`Utils/VariationEffect.pm` lines 920 and 928-930). It writes the lost
start only under that term (`TranscriptVariationAllele.pm` line 2161).

The row is an insertion's or a deletion's by its Allele and Location, and two or more bases over
as many positions by vep-rs's `dup` or `ins` notation. The pairs are those of
`tools/vep-formats-compare/src/rules/start_test_past_the_allele.rs`, so the class has one
definition for both tools.

A run names the class only where it compares `SHIFT_LENGTH` beside `HGVSp`. It reads two or more
bases over as many positions as an insertion's where it compares `HGVSc` too.

### The stop codon classes

The stop codon classes take an `HGVSp`, an escaped `=` (`%3D`) read as `=`. Where both engines
write a value, the two values name one protein before their first `:p.`. A residue number is a
decimal number of any length.
The two classes are `hgvsp_stop_codon_protein_comparison` and
`hgvsp_stop_named_on_incomplete_coding_sequence`.

### `hgvsp_stop_codon_protein_comparison`

The class is Ensembl VEP's description read from the codon window against the one the two
proteins give, on a row whose `FLAGS` hold no `cds_end_NF`. It takes these pairs:

- the stop replaced by a stop, against the stop unchanged at the same residue above 1;
- on a `stop_retained_variant` row: one residue and a stop inserted between two neighbouring
  residues, the residue the second neighbour's, against the stop unchanged at the residue after
  that neighbour;
- on a row of any terms: two or more residues and a stop inserted between two neighbouring
  residues, against the stop unchanged, under the two conditions below this list;
- on a `stop_lost` row: a range from a residue to the stop replaced by residues, against a
  frameshift named at that residue;
- against an extension named at the stop: the stop replaced by the residues that follow the
  protein, or residues inserted before the stop;
- on a `stop_lost` row, against an extension named at the stop: the stop unchanged, the stop
  deleted before the extension's count, or the same extension with an unknown count.

The pair of two or more inserted residues holds under two conditions:

- The coding sequence of the row's transcript in the corpus cache spells three things under
  its own genetic code. They are the first neighbour at its number, the inserted residues from
  the next number to the last, and a stop codon after them at the unchanged stop's number.
- Both values stand alone, or both stand inside prediction parentheses.

### A deletion with an extension's count

On a `stop_lost` row of any `FLAGS`, `hgvsp_stop_codon_protein_comparison` also takes one
deletion with an extension's count after it against the same deletion with another count. The
row's `CDS_position` and its transcript in the corpus cache give both counts, where all of
these hold:

- the transcript's peptide holds a stop and is the translation of its coding sequence;
- the coding bases are three for each residue the deletion names;
- with them out, and the 3' UTR read after the coding sequence, the first residue that differs
  is the deletion's first;
- the first stop of the reference at or after it is a stop the peptide holds or the stop codon
  that closes the coding sequence;
- the first stop of the alternate at or after it stands vep-rs's count of places on.

Ensembl VEP's count is the one `_stop_loss_extra_AA` gives on those bases
(`TranscriptVariationAllele.pm` lines 2503, 2513, 2519 and 2483).

### A stop unchanged where Ensembl VEP writes no value

Where Ensembl VEP writes no value, `hgvsp_stop_codon_protein_comparison` takes the stop
unchanged, at the residue after that codon, on a `stop_retained_variant` row:

- whose `Protein_position` names one codon;
- whose `CDS_position` lies inside it;
- whose `Amino_acids` are its residue against that residue and then a stop.

A value inside prediction parentheses is not read there.

### `hgvsp_stop_named_on_incomplete_coding_sequence`

The class is a description that names the stop alone (unchanged, deleted, replaced by one
residue or extended), inside one pair of prediction parentheses or without them, where vep-rs
writes none. The row is one of these:

- a row whose `FLAGS` hold `cds_end_NF`;
- a row whose terms hold `incomplete_terminal_codon_variant`;
- a row whose description is `Ter1=` beside `cds_start_NF`;
- a row whose transcript's `translateable_seq` in the corpus cache is no whole number of codons.

### `hgvsp_frameshift_with_no_changed_residue`

The class takes an `HGVSp` that Ensembl VEP writes and vep-rs leaves empty, on a row whose
terms hold `frameshift_variant`. Ensembl VEP's description is a frameshift with the unknown
count that names one residue, no stop, on both sides of its residue number (`Leu11LeufsTer?`).
It stands inside one pair of prediction parentheses or without them.

The class reads the row alone and is asked after every class but the last, so a row an earlier
class takes keeps that class.

### `hgvsp_frameshift_count_at_the_first_residue`

The class takes an `HGVSp` whose two values name one protein and a frameshift at residue 1, on
a Transcript row of a transcript on which no start codon stands. Ensembl VEP's value has the
unknown count (`fsTer?`) and vep-rs's has a number.

The rule is `frameshift_counted_at_the_first_residue` of
`tools/vep-formats-compare/src/coding_end_terms.rs`, a source this tool compiles. This tool
keeps no copy of it, and that function's doc comment states every condition.

`classify` hands the rule four things:

- the record of the row's Feature in the corpus cache whose span shares a base with the row's
  Location, as the tuple comparator reads a record;
- the key's Allele and consequence set, which holds no `start_lost`;
- the `CDS_position` both rows print;
- the count of reference bases the Allele stands in for, read by position from the run's
  records.

The rule takes a row where that record's start end reads as not shown (`StartEnd::NotShown` of
`tools/vep-formats-compare/src/coding_ends.rs`), with `cds_start_NF` or without it. A row that
two records read with different reference bases is not read.

A deletion whose `CDS_position` is open at its start is read at the span its `HGVS_OFFSET`
moves it to. So a run names the class on such a row only where it compares `HGVS_OFFSET` beside
`HGVSp`.

The class takes the pair where the two values are the two texts derived from the cached coding
sequence. vep-rs's text has the count of residues from residue 1 to the first stop codon
of the new reading frame. Ensembl VEP's is the same text with the unknown count.

The reading of the corpus cache hands the rule no 3' UTR. So the class takes a row of a
transcript that ends at its coding end, and the same pair on a transcript with a 3' UTR is an
`unexplained_residual`.

### The intron classes

The intron classes take an `HGVSp` Ensembl VEP writes and vep-rs leaves empty, on a row whose
two `HGVSc` are one notation of the row's transcript. So a run names them only where it
compares `HGVSc` and `HGVS_OFFSET` beside `HGVSp`.

| Class | Notation | Rows | Gap |
| --- | --- | --- | --- |
| `hgvsp_intron_end_insertion` | `c.N-1dup`, `c.N-K_N-1dup` (`K` at least 2), `c.M+J_N-1dup` (`M` one below `N`) or `c.N-1_Nins` with its bases | Rows without an `HGVS_OFFSET` | A gap in which an intron of more than 13 bases ends before a coding exon base |
| `hgvsp_intron_start_insertion` | `c.N_N+1ins` with its bases | Rows without an `HGVS_OFFSET` or with one non-zero integer on both | A gap in which a coding exon ends before an intron, the Location read as printed and as moved by the offset |

### How a Location names a gap

A gap is the lower of the two positions either side of it. A Location names it in one of two
ways:

- as two adjacent positions;
- as the span of a record that carries another allele beside the insertion.

In the second way the Allele, in the upper case `str.upper()` gives, is one of two things:

- the span's bases with the inserted ones on either strand, which names the gaps its clippings
  leave;
- the insertion alone on either strand, which names every gap of the span. The insertion alone
  is the inserted bases as they stand or turned by the offset, or as many bases as a `dup`
  notation duplicates.

The exons and the coding region are a cache transcript's `exons`, `strand`,
`cdna_coding_start` and `cdna_coding_end`. Each number is read as `int()` reads a number, a
boolean, a double or a text. The chromosome is looked up as the Location writes it and without
a leading `chr`. The Feature is looked up as written and without a trailing version.

### `maxentscan_overlapping_windows`

The class is a `MaxEntScan_` field on a row whose Location is one position in two windows of
the row's transcript:

- the acceptor window of one intron, from the intron's twentieth base from its end to three
  bases after it;
- the donor window of the next, from three bases before it to its sixth base.

The two values are finite numbers as `float()` reads them. For `MaxEntScan_ref_seq` and
`MaxEntScan_alt_seq` they are Ensembl VEP's nine bases against vep-rs's twenty-three. The
positions are read only where a `MaxEntScan_` field is compared.

### `loftee_gerp_walk_without_conservation_database`

The class takes a field of the LoF plugin (`LoF`, `LoF_filter`, `LoF_flags`, `LoF_info`) that
Ensembl VEP leaves unwritten and vep-rs writes. Its conditions:

- The key's consequence set holds `stop_gained` or `frameshift_variant`.
- Ensembl VEP's row carries none of the four.
- vep-rs's row carries `LoF` beside a `LoF_info` that holds a `GERP_DIST` item, or beside
  no `LoF_info`, as a run under `skip_lof_info` writes the row.

The plugin Ensembl VEP runs on GRCh37 reads the GERP total of each whole exon its walk crosses
from a conservation database (`gerp_dist.pl` lines 59-60 and 129 on the `master` branch of the
LOFTEE repository). It dies on the row in a run without one.

The four fields are read of both rows whichever of them the run compares, and the class is
asked before `hgvsp_frameshift_with_no_changed_residue` and before the sequence-edge class,
which is asked last, so that it takes a field no other class takes.

The rule is the format comparator's class of the same name (`src/rules/loftee.rs` and
`src/rules/mod.rs` of `tools/vep-formats-compare`). This tool keeps a copy of it, of one
meaning (`src/classify/loftee.rs`).

### `allele_number_repeated_or_reference_equal_alt`

The class takes an `ALLELE_NUM`, or the `allele_num` the JSON format writes, on a row of a
record that writes an alternate twice, or an alternate equal to the reference allele, before
the row's allele.

Ensembl VEP drops such an entry from the record's allele list and numbers the entries left
(`VariationFeatureOverlap.pm` lines 459-467 and 477-491 at release/116.3). vep-rs numbers
an allele by its place among the written alternates. The `T` of `C/G/G/T` is 2 in Ensembl
VEP's row and 3 in vep-rs's.

The class takes the pair where all of these hold:

- Both default-format rows of the key carry the written list under `UPLOADED_ALLELE`, with one
  text of three or more parts.
- The key's Allele is a written alternate. On an indel record it can also be one without the
  first base Ensembl VEP's VCF parser chops from the record's alleles (`Parser/VCF.pm` lines
  294-335: the `AT` of `CA/C/C/CAT`).
- vep-rs's number is the place of the first such alternate.
- Ensembl VEP's number is the count of the alternates up to that place that equal neither the
  reference allele nor an alternate written before them.

These stay unexplained:

- a row without the list;
- an Allele the list holds under neither spelling;
- an Allele that is a written alternate at one place and the parser's spelling of an alternate
  at another;
- an Allele whose alternate equals the reference allele;
- any other pair of numbers.

The list is read of both rows whichever fields the run compares, and the class is asked
directly before the LOFTEE class.

The rule is the format comparator's own file, `src/rules/allele_number.rs` of
`tools/vep-formats-compare`. `src/lib.rs` compiles it by its path, so this tool keeps no copy
of it (`src/classify/allele_number.rs` asks it).

## The class `spliceai_multi_entry_cell`

The class is asked under `--spliceai-table FILE` alone. The option is repeatable: the `snv=` and
the `indel=` score file of the run's SpliceAI plugin, each a bgzipped VCF with its tabix index
at `FILE.tbi`. Its answers are the format comparator's. The class is a rule of
`tools/vep-formats-compare`, whose `src/rules/spliceai.rs` states every condition, and this tool
keeps no copy of it.

### The question a run writes for the SpliceAI class

A run that names a score file and compares a field writes every differing field that the
eighteen classes asked before this one pass as one question. A question is a line of the 30
tab-separated columns that tool's README states for its `field-class` command:

1. the row's Location, Allele and Feature;
2. the field;
3. Ensembl VEP's value and vep-rs's;
4. `SpliceAI_pred`, the nine `SpliceAI_pred_` fields, `SpliceAI_cutoff` and `SYMBOL` as Ensembl
   VEP's row writes them;
5. the same fields as vep-rs's row writes them.

A field a row lacks is `-`.

### How the SpliceAI command is run

The run starts `vep-formats-compare field-class --class=spliceai_multi_entry_cell` once over all
of them. Each score file is given as `--spliceai-table`, and the corpus cache as `--json-cache`
where it holds a `transcripts` directory. The class takes the fields the command answers `1`.

The command is started for a run without a question as well, since it reads the index and the
header of every score file whatever it is asked.

### What the SpliceAI command accepts

The command accepts a field whose name starts with `SpliceAI_`, in any case, where three things
hold:

- A record line that names the row's gene holds several entries.
- vep-rs's row writes every entry of the last line that names the gene which names it, in that
  line's order. It writes them as `SpliceAI_pred`, or as the nine `SpliceAI_pred_` fields, each
  its values joined by commas.
- Ensembl VEP's row writes the whole value of the last line whose first entry names the gene, or
  nothing where no line's first entry names it. The value stands beside a `SpliceAI_cutoff` that
  is the same, or that one cutoff gives that line's first entry where it gives the gene's
  entries vep-rs's.

The row's gene is the `SYMBOL` either row writes, else the `gene_symbol` of the row's transcript
in the corpus cache.

### The entries the other formats need

In a run that names no output of a further format, `field_divergences` holds the entries the
other formats need. They come after the entries of a key that holds one of the class. Each is a
copy of that entry under another `field`:

- first, one for each `SpliceAI_pred_` member field whose two parts differ and that the run does
  not compare;
- then one for `spliceai`, each side's JSON object as
  `json.dumps(object, sort_keys=True, separators=(",", ":"))` writes it.

The `spliceai` object follows three rules:

- A member other than `SYMBOL` is a number where its text is `-?\d+(\.\d+)?`, an integer where
  its value is whole.
- The row's `SpliceAI_cutoff` is among the members.
- A row without the nine members is `-`.

A run that names the VCF and JSON outputs reads those fields from them and derives none. It
writes the same entries. It writes the member fields of a row in the byte order of their names,
where the derivation writes them in the order of the value's members.

The nine members of each side:

- Ensembl VEP's nine members are the first nine `|`-joined parts of its `SpliceAI_pred`.
- vep-rs's, where its `SpliceAI_pred` holds several comma-joined entries, are each the entries'
  values of that member joined by commas. These are the nine fields vep-rs writes on a row whose
  gene several entries of one record name.

### One more question on a key

A key is one more question of the run where three things hold:

- both engines write one `SpliceAI_pred` text on it;
- no field asked so far is a `SpliceAI_` field;
- those two sets of nine members differ.

The question is the first member field that differs, with the two members as its values.

- Where the command accepts it, the key holds that member field's entry. In a run that names no
  output of a further format, the entries of the other member fields and of `spliceai` stand
  behind it. A run that names one reads no further format on such a key and writes that entry
  alone.
- Where the command does not accept it, the member field is an `unexplained_residual`.

## The class `hgvs_shift_sequence_edge_window`

The class is asked under `--reference-fasta FILE` alone: the run's reference sequence as an
uncompressed FASTA, its index at `FILE.fai`. Its answers are the format comparator's as well.
The class is a rule of `tools/vep-formats-compare`, whose `src/rules/sequence_edges.rs` states
every condition, and this tool keeps no copy of it. The class is asked last.

### The question a run writes for the sequence-edge class

A run that names a reference sequence and compares a field writes every differing field that
the twenty-six classes before it pass as one question. Where the run names score files too,
they pass under the answers of the SpliceAI class. A question is a line of the 24 tab-separated
columns that tool's README states for the class:

1. the row's Location, Allele and Feature;
2. the field;
3. Ensembl VEP's value and vep-rs's;
4. the row's Feature_type, `STRAND`, `HGVSc`, `HGVSp`, `HGVS_OFFSET`, `SHIFT_LENGTH`,
   `cDNA_position`, `CDS_position` and `Protein_position` as Ensembl VEP's row writes them;
5. the same fields as vep-rs's row writes them.

Three rules fill those cells:

- The `STRAND` is Ensembl VEP's row's.
- Each of `HGVSc`, `HGVSp`, `HGVS_OFFSET` and `SHIFT_LENGTH` is `-` on both rows where the run
  does not compare it.
- The three position cells are the row's columns.

### How the sequence-edge command is run

The run starts `vep-formats-compare field-class --class=hgvs_shift_sequence_edge_window` once
over all of them. The file is given as `--reference-fasta` and the corpus cache as
`--json-cache`. The class takes the fields the command answers `1`.

The command is started for a run without a question as well, since it reads the index and the
cache's transcripts whatever it is asked. A corpus cache without a `transcripts` directory is
refused before it starts.

A corpus's own reference is stored bgzipped. The class reads a copy inflated beside a copy of
its `.fai` index, the file the format comparison of the same run reads.

### What the sequence-edge command accepts

| Field | Where the command accepts it |
| --- | --- |
| `HGVSc` or `HGVS_OFFSET` | On a Transcript row of an insertion or a deletion less than 1,000 bases from the edge of its sequence that the transcript's strand runs towards, where each engine's notation and offset are the ones its own shift leaves on the transcript. |
| `HGVSp` | On such a row as well, where the allele shifts the reading frame and each engine's value is the frameshift its own shift gives on the coding sequence the corpus cache states. |
| `SHIFT_LENGTH` | Under `--shift_3prime 1` as well, where Ensembl VEP's value is the length of the shift along its cut flank and vep-rs's the length the sequence admits. |
| A position column | Under `--shift_3prime 1` as well, where each engine's cell is the one the transcript gives the span its own shift moved. |

Ensembl VEP shifts along a flank it cut from a slice clipped at that edge, vep-rs as far as the
sequence admits.

Each side's offset is read beside its notation or its `HGVSp`. So a run names the class only
where it compares `HGVSc` and `HGVS_OFFSET`, and `HGVSp` where a row without a notation writes
one.

## The format comparator

### Which build `classify` asks

`classify` asks a build of `tools/vep-formats-compare`, the first of these:

1. the build `--formats-comparator PROGRAM` names;
2. the one the environment variable `VEP_FORMATS_COMPARATOR` names, the variable
   `scripts/concordance/feature_oracle.sh` reads for the same build;
3. the release build of the tree its own executable stands in. That is
   `tools/vep-formats-compare/target/release/vep-formats-compare` under the nearest directory
   above the executable that holds `tools/vep-formats-compare/`.

A name is a path where it holds a `/` and else a command of `PATH`. An empty name is none.

The build is looked for by a run that names a score file or a reference sequence and compares a
field, before the fields are read. No other run looks for it.

### A build that is not found

A name that is no executable file is refused with no other build tried in its place. So is a
tree without the release build. One line states what was looked for and the command that builds
the tool, and nothing is written. The command is
`cargo build --release --locked --manifest-path tools/vep-formats-compare/Cargo.toml`.

The tool builds nothing. The questions and the answers are files of a directory of the run's
own under the system's temporary directory, which leaves with the run.

## The organelle and Downstream classes

Two of the class modules read the transcripts of the corpus cache as translated sequences.

### The organelle class

The organelle class takes an `HGVSp` on a transcript whose `codon_table` in the cache names a
genetic code under which Ensembl VEP reads some codon unlike the standard code. The
`codon_table` is a number or a text of digits:

- 0 and 1 name the standard code;
- tables 11 and 24 read every codon as it does, and so does code 26 as Ensembl VEP reads it;
- a table no genetic code is held for names no such transcript.

The two values name one protein before their last `:p.`, and the difference lies on a path
Ensembl VEP translates with the standard code:

- any row with `frameshift_variant`;
- a `stop_lost` row whose two descriptions hold `ext`;
- an `inframe_insertion` or `protein_altering_variant` row on which one description ends in
  `dup` and the other holds an `ins` that no `del` stands before.

### The Downstream classes

The Downstream classes take a `DownstreamProtein` or a `ProteinLengthChange` on a row that
meets three conditions:

- its terms hold `frameshift_variant` and no term that names a splice site;
- both engines wrote a value on it and print one `CDS_position` without a gap;
- the transcript's `translateable_seq` and `three_prime_utr` give exactly the two values under
  its `codon_table` (1 where the cache names none or 0).

The two values come from two codons:

- vep-rs's from the codon that holds the first changed base of the row's own span;
- Ensembl VEP's from the plugin's own codon boundary at the span its HGVS shift leaves. That
  span is the record's span moved by the row's `HGVS_OFFSET` through the transcript's `mapper`
  pairs between `cdna_coding_start` and `cdna_coding_end`.

The three classes:

| Class | What it is |
| --- | --- |
| `plugin_hgvs_shifted_cds_coordinates` | A value the shift changes. `second_expected_divergence` names the class of the row's own span where that changes the value as well. |
| `downstream_utr_frame_past_coding_end`, `downstream_start_past_own_codon` | A `DownstreamProtein` on a row whose own span opens on a codon's third base. |

A `ProteinLengthChange` is read against the length of the cached `peptide`. A field of the
plugin that takes none of the three is asked of no further class.

### How sequences and cache numbers are read

- Sequences are translated as `Bio::Tools::CodonTable` translates one, in the upper case
  `str.upper()` gives.
- Their bases are counted as `len()` counts characters.
- A number of the cache is a number, a boolean, a double cut to its whole part or a text `int()`
  reads.
- A transcript with another value for a coordinate is left out.

## Outside the contract

The tool refuses, with one line `ERROR: [vep-golden-corpus] <detail>` and exit code 1, what
CPython reads or ends on a traceback for.

### What the tool refuses

- an argument that is not UTF-8;
- a manifest that holds a surrogate escape without its partner (`\ud83d` alone), nesting past
  1,000 levels or an integer of more than 4,300 digits;
- a manifest file that cannot be written;
- standard output that cannot be written;
- a record line of fewer than five columns;
- a record whose POS is not an integer in ASCII digits that 64 bits hold;
- a multi-allelic record with an empty allele among alleles that do not share their first base;
- a `--cache` whose `transcripts/` cannot be listed or holds a directory that cannot be listed;
- a shard a cost reaches that is no JSON list of records with a `start` and an `end` that are
  whole numbers of 64 bits;
- a corpus directory, `variants.vcf` or manifest that cannot be written.

Further refusals stand under one option or subcommand:

| Under | What is refused |
| --- | --- |
| `--keep-records` | `records` that are not a list of objects with a `dataset` name and a `vcf` line. |
| `check` | A manifest without such a list, a record without `dataset` that a row or a record class asks for, `combinations` that are no list of names, and a `seed` that is a list or an object beside a `record_class_key`. |
| `identifiers` and the first read of `check` | A directory that holds a file whose name is not UTF-8. |
| `identifiers` | A file or a `provenance.json` that cannot be written, and a `provenance.json` that is not UTF-8 text. |
| `generated` | An executable that stands in no tree that holds `tools/vep-golden-corpus`, a scratch directory that cannot be made, a corpus directory that cannot be resolved and a written file whose name is not UTF-8. |

### What `classify` refuses in the same way

- a manifest without a list of `records` or with a record that holds no `vcf` line;
- a manifest's `flags` that is a number;
- a run's `input` that is no text;
- a `divergences` list of the run that holds a number, a boolean or `null`;
- a `divergences` list of the manifest, for a flag set's run, that holds anything but entries;
- an entry of either list whose Location, Allele, Feature, records or Ensembl VEP set is a list
  or an object;
- a line of the reference's JSON output and a shard of the corpus cache with a lone surrogate
  escape or nesting past 1,000 levels, and such a line with an integer of more than 4,300
  digits;
- a shard whose deflate data does not inflate or that keeps a number where the records of a
  chromosome stand;
- a directory or shard of the cache whose name is not UTF-8;
- an output that is a pipe or a socket, which can be read once and not again.

### Readings that differ without a refusal

Eleven readings differ from CPython's without a refusal:

1. A path named to `identifiers` that the system does not let the tool examine is neither a file
   nor a directory.
2. A count with a digit outside ASCII, or one that 64 bits do not hold, is an invalid count.
3. An argument that starts with `-` and a digit outside ASCII is read as an option.
4. `repr()` writes a code point Unicode 16 leaves unassigned as it is.
5. The coordinates of a Location are numbers when they are ASCII digits, and within 64 bits
   where a span's width, a substitution's place or a cache cost is read from them.
6. Letters are compared in the upper case of the Unicode version the tool is built with.
7. A shard name and the position of a breakend's mate are read in ASCII digits, a number past
   64 bits as the largest.
8. A chromosome whose name holds a digit outside ASCII is ordered among the names that are no
   number.
9. A frequency written in digits outside ASCII is no number.
10. A residue number of an `HGVSp` description is a number when its digits are ASCII.
11. Such a number is read at any length, where CPython ends on an error past 4,300 digits.

### The transcripts `breakend_mate_local_read` reads

The transcripts of the corpus cache that `classify` reads for `breakend_mate_local_read` are
read as CPython reads them. A start, an end, a strand, an exon's ends, the mapper's coding
bounds and its pairs are read as `int()` reads the value:

- an integer;
- a float cut at its point;
- `true` as 1;
- a text between blanks with a sign, underscores between digits and the decimal digits of any
  script.

A record without one of the first three, or with another kind of value there, holds no model.
The decimal digits are those of the Unicode version the tool is built with.

The tool refuses, on a line of its own, a record on which CPython ends on a traceback:

- an infinite number;
- `exons`, `attributes` or the mapper's `pairs` that are no list of objects;
- a `variation_effect_feature_cache` or a `mapper` that is no object;
- a `miRNA` attribute whose range has more than 4,300 digits;
- a `stable_id` that is a list or an object.

It also refuses a number 64 bits do not hold, which CPython reads.

Two readings differ without a refusal, where CPython ends on a traceback. A mate position or a
Location of more than 4,300 digits names no mate-side row. Neither does a Location written in
digits `int()` does not read.

### Digits and numbers in the HGVS field classes

The HGVS field classes read a digit as one of the ten ASCII digits, where CPython's `\d`,
`str.isdigit()` and `int()` read every decimal digit of Unicode. They read a number within 64
bits:

- a notation, an offset, a `DISTANCE`, a `cDNA_position` or a Location with a longer number
  names no class;
- neither does a Location whose end is a number and whose start is not, on which CPython ends
  on a traceback.

`classify --field` refuses in the tool's own words:

- a record of the corpus cache whose `attributes` is `true` or a number other than zero, which
  CPython cannot walk;
- an `_rna_edit` value with a coordinate that 64 bits do not hold.

### What the stop codon and intron classes refuse

The stop codon and intron classes refuse in the same way, where CPython reads on or ends on a
traceback: a transcript record of the cache whose `variation_effect_feature_cache` is neither
an object nor empty, or whose `translateable_seq` is a number.

Three readings differ without a refusal:

- Every number these classes read is one in ASCII digits: of a Location, an `HGVS_OFFSET`, a
  notation, a description, a Feature's version. So is a member of a SpliceAI value that the
  JSON object writes as a number.
- A number of a Location or an `HGVS_OFFSET` of more than 38 digits takes no intron class.
- A coordinate of a cache transcript that is infinite or lies past 64 bits is no integer, so
  that the transcript has no gap.

### What `spliceai_multi_entry_cell` refuses

`spliceai_multi_entry_cell` refuses what the format comparator's command refuses, with exit
code 1 and nothing written.

A run on which the command ends with exit code 2 on an error line of its own ends on
`ERROR: [vep-golden-corpus] <detail>`. The command's error line is
`ERROR: [compare_vep_formats] <detail>`: a score file, a cache shard or a question it does not
read. The detail is the command's but for two this tool words:

- An index the command cannot read is
  `--spliceai-table: <index> is not a readable tabix index (<reason>)`. The reason is the one
  this tool's own reading of the index as a gzip file gives, or `not a tabix index` for a file
  that reads.
- A block of a score file that does not inflate is
  `--spliceai-table: <file> holds a block that does not inflate`.

A run on which the command ends in another way ends on
`the format comparator <build> ended with exit code <n>: <line>`. The line is the last the
command wrote, an error line of its own without its opening. The text has
`was ended by a signal` for a run without an exit code and `and wrote no error line` for one
that wrote none.

The tool refuses in the same way:

- a build the system does not start;
- a command that ends with exit code 0 and leaves no answers;
- answers that are not one `0` or `1` a question;
- questions it cannot write under the temporary directory.

### What the Downstream and organelle classes refuse

The Downstream and organelle classes refuse in the same way, where CPython reads on or ends on
a traceback:

- a transcript record of the cache whose `variation_effect_feature_cache` is neither an object
  nor empty;
- a `stable_id` that is a list or an object on a record with a coding sequence or an
  organelle's codon table;
- a `codon_table` text of digits that holds one outside ASCII or more than 4,300 of them;
- a `cdna_coding_start`, a `cdna_coding_end` or a number of a mapper pair that is infinite, lies
  past 64 bits or is written in digits outside ASCII;
- a record whose span lies past 64 bits.

One reading differs without a refusal: a `CDS_position` or an `HGVS_OFFSET` in digits outside
ASCII, or of more than 4,300 digits, takes no class.

## Layout

### Source: the run and the manifest

| Path | What it holds |
| --- | --- |
| `src/main.rs`, `src/lib.rs` | The binary, and the run from the arguments to the exit code. |
| `src/cli.rs`, `src/help/` | The command line as `argparse` reads it, the options of the seven subcommands and their help texts. |
| `src/error.rs` | The failure that ends a run with one line and an exit code, and the lines of standard output and standard error. |
| `src/json.rs` | The JSON value (`Value`, `Object`, `Int`), its reader and its writer. |
| `src/pytext.rs` | The CPython rules of the error lines and of the files read as text, and the SHA-256 digest a `provenance.json` records a file under, computed by the `sha2` crate. |
| `src/constants.rs` | The manifest's fixed values, the mask classes, the keys `classify` writes, the columns of the two file formats, the genotype and record classes. |
| `src/manifest.rs` | The shape check, the manifest's reader and writer, the parity matrix and the readings of a manifest the subcommands share. |
| `src/covers.rs`, `src/flag_set.rs` | The two subcommands that keep the manifest's lists. |
| `src/generated.rs` | The `generated` subcommand, with the run of a command from the executable's tree and the digests of the files it writes. |
| `src/scratch.rs` | A scratch directory, of a test, of the questions `classify` asks the format comparator and of the files a `generated` command writes. |

### Source: modules taken from other tools

`src/lib.rs` takes source files of two other tools as modules of its own:

| Module | Source file | What it holds |
| --- | --- | --- |
| `pyfmt` | `tools/vep-outputs-compare/src/pyfmt.rs` | The rules both tools follow. |
| `input`, `rules` | `tools/vep-outputs-compare/src/input.rs` and `src/rules/` of that tool | Taken under the names those files use for each other, so the rules of a divergence class have one definition for both tools. |
| `genetic_codes` | `tools/vep-formats-compare/src/genetic_codes.rs` | The genetic codes by table id and the codes that read every codon as the standard code does, which the organelle class asks. |
| `allele_number` | `tools/vep-formats-compare/src/rules/allele_number.rs` | The rule of the class `allele_number_repeated_or_reference_equal_alt`, which the field class of that name asks. |
| `shifted_start_test` | `tools/vep-formats-compare/src/rules/shifted_start_test.rs` | The protein notation pairs of an insertion or deletion shifted into the first codon, which the class `hgvsp_shifted_indel_written_span_start_test` asks. |
| `start_test_past_the_allele` | `tools/vep-formats-compare/src/rules/start_test_past_the_allele.rs` | The protein notation pairs of an insertion or deletion shifted onto a start codon it leaves standing, which the class `hgvsp_start_codon_test_past_the_shifted_allele` asks. |

### Source: rows, selection and identifiers

| Path | What it holds |
| --- | --- |
| `src/rows.rs` | The rows of a default-format output and the lines of an input VCF. |
| `src/names.rs` | The names a record carries in an output. |
| `src/classes.rs` | The variant, family, genotype and record classes. |
| `src/rows/text.rs` | A plain or gzip file read as CPython reads it, and the reason one that cannot be read gives. |
| `src/rows/text/bgzf.rs` | The blocks of a BGZF file inflated on several threads. |
| `src/rows/blocks.rs` | A reference read a block of whole lines a thread, the blocks taken in file order. |
| `src/select.rs`, `src/check.rs` | The two subcommands that read reference outputs, with the scan of the inputs for the records of a corpus. |
| `src/identifiers.rs` | The two shapes of identifier under restricted redistribution terms, their read in a text and the fabricated form written in their place. |
| `src/identifiers/stored.rs` | The files of a corpus read for them, and the counts across the files of one directory. |
| `src/identifiers/gzip.rs` | A gzip file held in memory, read as `gzip.decompress` reads one and written as zlib writes one member at level 9. |
| `src/identifiers/command.rs` | The `identifiers` subcommand. |
| `src/sampling.rs` | The pass that samples the rows of the references, the reservoir step and the choice of exemplars. |
| `src/sampling/random.rs` | The generator of `random.Random(seed)`. |
| `src/cache_cost.rs` | The cost of a row's transcripts in the fixture cache. |

### Source: `classify`

The files of `src/classify/`:

| File | What it holds |
| --- | --- |
| `mod.rs` | The subcommand. |
| `outputs.rs`, `records.rs` | The two outputs and the records of a run. |
| `formats.rs` | The rows of the tab, VCF and JSON outputs. |
| `cache.rs` | The corpus cache. |
| `fields.rs` | The question a field class is asked and the dispatch that asks the classes in order. |
| `keys.rs` | The classes of a pair of consequence sets. |
| `intron_span.rs` | The class of a whole intron inside the coding span of an edited model. |
| `tandem_repeat_loss.rs` | The class of a tandem repeat's stated loss or stated run length and the records of a key several records share. |
| `hgvs.rs`, `introns.rs`, `protein.rs`, `spliceai.rs`, `downstream.rs`, `organelle.rs`, `allele_number.rs`, `loftee.rs` | The field classes. |
| `total_length.rs` | The JSON end keys of a run under `--total_length`. |
| `comparator.rs` | The build of the format comparator a run asks and one run of its `field-class` command. |

Its directory `hgvs/` holds what the HGVS classes read and decide:

| File | What it holds |
| --- | --- |
| `notation.rs` | The HGVSc patterns and the place of a cDNA coordinate. |
| `edited.rs` | The edited transcript models of the cache. |
| `shifted.rs` | The classes of a shifted insertion or deletion. |
| `clipped.rs` | The classes of a clipped reference. |
| `outside.rs` | The classes of added bases outside the transcript. |
| `unrotated.rs` | The classes of an inserted allele left unrotated. |

`src/mate_context.rs` holds the mate-side derivation of a breakend's row.

### Unit tests

These files hold unit tests of the module they are named after:

- `src/*_tests.rs`
- `src/rows/*_tests.rs`
- `src/rows/text/bgzf_tests.rs`
- `src/sampling/random_tests.rs`
- `src/identifiers/*_tests.rs`
- `src/classify/*_tests.rs`
- `src/classify/hgvs/*_tests.rs`

### Tests of the command line, the manifest and selection

| Test file | What it tests |
| --- | --- |
| `tests/command_line.rs`, `tests/covers.rs`, `tests/flag_set.rs`, `tests/manifest_shapes.rs` | The binary's exit code and bytes on the fixture corpus. |
| `tests/generated.rs` | `generated` on that corpus, run from a copy of the binary inside a tree of the test's own, with shell scripts for commands. |
| `tests/select.rs`, `tests/genotypes.rs`, `tests/strata.rs`, `tests/check.rs` | `select` and `check` on references and inputs each test writes, with their options, kept samples, family strata and record classes. |
| `tests/stored_manifests.rs` | The committed corpora under `tests/golden/`, each manifest written back to its bytes, held to the shape check and to the mask classes of the golden harness. |
| `tests/stored_corpora.rs` | The same corpora, held to what the next section lists. |
| `tests/cache_cost_lengths.rs` | The caches `tests/fixtures/cache_cost/lengths.tsv` names, every record costed and held to the table. |
| `tests/identifiers.rs` | The read and the replacement of the two identifier shapes on made-up identifiers, `select`, `check` and `identifiers` on inputs and corpora that carry them, and every committed corpus read as `check` reads it. |
| `tests/fixture_manifests.rs` | Every JSON file under `tests/fixtures/`, none of which holds `suite`, `suites` or `multi_allelic_per_suite`, keys no subcommand reads. A record of a made-up corpus names its dataset under `dataset`. |

`tests/common/` holds what the test files share.

### What `tests/stored_corpora.rs` holds the corpora to

`tests/stored_corpora.rs` holds:

- the expected outputs of every run to the digests of the corpus's `provenance.json`;
- the corpus to its assembly and release;
- every coding transcript of its cache to a peptide;
- the shift-length set of `GRCh38-regulatory`, the reference slice of
  `GRCh38-everything-fasta` and the edited-model row of `GRCh38-refseq-intron-span` to what
  their runs are for;
- every table a provenance record lists under `synthetic_tables` to a file of its corpus;
- every plugin corpus that holds a file named `synthetic` to a directory name that ends in
  `-fixture`;
- the manifest and input of `GRCh38-identifiers` to what `select` writes over its committed
  reference and input;
- six corpora whose selection the tree cannot run again to manifests without counts of the rows
  it chose.

The same file holds:

- every transcript of a committed cache that carries a UniProt identifier key to
  `uniprot_isoform`;
- the `info.json` of every committed cache to the regulatory data, the variation columns and
  the sequences its slice holds, one corpus excepted whose record says what its file keeps.

### Tests of `classify`

Each row is the binary's `classify` on what the cell names.

| Test file | What it runs `classify` on |
| --- | --- |
| `tests/classify_keys.rs`, `tests/classify_records.rs`, `tests/classify_fields.rs` | Made-up outputs of a run: the keys that differ, the records without a row, and the fields that differ. |
| `tests/classify_formats.rs` | The same on made-up outputs of every format, the fields a further format gives another name. |
| `tests/classify_total_length.rs` | The JSON end keys of a run under `--total_length`. |
| `tests/classify_allele_number.rs` | The allele numbers of a run under `--allele_number`, in the default format and under the name each further format gives the field. |
| `tests/classify_key_classes.rs` | Rows of the key classes and of their nearest shapes, and the classes it writes held to the tuple comparator's pass over the same rows. |
| `tests/classify_intron_span.rs` | A made-up row of `refseq_edited_model_intron_span_coding_reference`, the nearest rows it leaves unexplained and a key a set rule names, which keeps that rule's class. |
| `tests/classify_tandem_repeat_loss.rs` | Made-up rows of four `<CNV:TR>` records at one position, whose rows share one key. It covers the entry of `cnv_tr_symbolic_loss_named_a_gain` with the records whose rows differ, the nearest keys it leaves unexplained and a key whose rows agree, which writes no entry. |
| `tests/classify_loftee.rs` | The four fields of the LoF plugin on made-up rows of `loftee_gerp_walk_without_conservation_database`, with `LoF_info` and without it, on the nearest rows it leaves unexplained, and in a run that compares one of the four. |
| `tests/classify_hgvs.rs` | The runs of `tests/fixtures/hgvs_classes/`. |
| `tests/classify_introns.rs`, `tests/classify_protein.rs`, `tests/classify_spliceai.rs` | The made-up runs of `tests/fixtures/intron_classes/`, `tests/fixtures/maxentscan/`, `tests/fixtures/stop_codon/`, `tests/fixtures/frameshift/` and `tests/fixtures/spliceai/`. |
| `tests/classify_downstream.rs` | Made-up outputs of runs under the Downstream plugin and rows of organelle transcripts, each over a corpus cache of its own. |

Three directories hold what these tests share:

- `tests/classify_support/` holds what the test files of `classify` share.
- `tests/recorded_runs/` holds what `tests/classify_introns.rs`, `tests/classify_protein.rs`
  and `tests/classify_spliceai.rs` share.
- `tests/score_files/` writes the score files of the SpliceAI runs, which run through a build
  of the format comparator.

### The fixtures of the `classify` tests

| Path | What it holds |
| --- | --- |
| `tests/fixtures/hgvs_classes/` | One directory a run: the corpus `c/` with its manifest and, where a class reads it, its cache, the two outputs `vep.txt` and `rs.txt`, and `expected.json`, the manifest the run writes. |
| `tests/fixtures/hgvs_notations/` | The tables the unit tests of `src/classify/hgvs/notation.rs` read: cDNA coordinates with their places, pairs of coordinates with the bases between them, and HGVSc bodies with what each pattern reads of them. |
| `tests/fixtures/intron_classes/`, `tests/fixtures/maxentscan/`, `tests/fixtures/stop_codon/`, `tests/fixtures/frameshift/`, `tests/fixtures/spliceai/` | Each run is a corpus before its first call, the outputs the calls name and the manifest call `n` writes (`expected.<n>.json`). |
| `tests/fixtures/cache_shards/` | The cache shards the intron and MaxEntScan runs place in a corpus. |
| `tests/fixtures/stop_codon/*.tsv` | The pair tables of the two stop codon classes. |
| `tests/fixtures/frameshift/*.tsv` | The pair table of `hgvsp_frameshift_with_no_changed_residue`. |

### What `tests/formats_comparator.rs` and `tests/comparison_tables.rs` hold

`tests/formats_comparator.rs` holds four things:

- the binary's `classify` under score files with the format comparator named by the option, by
  the variable and by the executable's tree;
- the refusal of a run that finds no build;
- the one run of the command a run makes, with its arguments and its questions;
- the line of a run whose command leaves no answers.

`tests/comparison_tables.rs` holds two files of `tools/vep-formats-compare`, read by their
paths. One test holds the tool's lists of the comparison's class names to the columns of
`data/classes.tsv`:

- the corrected-behaviour classes of `src/constants.rs` are the rows with a place in
  `REGISTRY_CLASSES`, `FIELD_CLASSES`, `PLUGIN_WARNING_CLASSES` or `MANIFEST_CLASSES` whose
  `CORRECTED_IN` cell names no release up to Ensembl VEP 116.3;
- the recoder classes of the tool corpora are the column `RECODER_CORPUS_MASKS`;
- the classes the field dispatch names have a place in `FIELD_CLASSES` but for three that table
  lacks.

The other test holds the tool's own copy of each item of
`tests/data/builder_parity/cases.tsv` to the table's answer over every case, 24 items. The one
item the tool keeps no copy of is named there.

### Other fixtures

| Path | What it holds |
| --- | --- |
| `tests/fixtures/two_record/` | A reference output of two rows, its input VCF, and the corpus `select` writes for them with `--covers symbol`. |
| `tests/fixtures/random/draws.tsv` | CPython's draws, one row a seed, kind of draw and argument. A number of ten digits or more is written with `_` between its groups of three. |
| `tests/fixtures/cache_cost/lengths.tsv` | CPython's costs of the transcript records of the committed corpus caches, one row a cache. |

## Build and test

The tool is its own Cargo root outside the repository workspace, and every command names the
manifest:

```bash
m=tools/vep-golden-corpus/Cargo.toml
cargo build --release --locked --manifest-path $m
cargo test --locked --manifest-path $m
cargo clippy --all-targets --locked --manifest-path $m -- -D warnings
cargo fmt --all --manifest-path $m -- --check
```

The build compiles zlib from the source of the `libz-sys` crate, so it needs a C compiler and
nothing of the host's zlib.

### What `cargo test` reads

`cargo test` reads these beside the package's own fixtures:

- `tests/golden/` and `crates/vep-cli/tests/common/mod.rs` of the repository;
- `data/classes.tsv` and `tests/data/builder_parity/cases.tsv` of `tools/vep-formats-compare`.

The unit tests of the tuple comparator's `input` and `rules` run with this package's as well,
and read what they read there:

- that tool's `data/` and `tests/fixtures/`;
- `docs/concordance-provenance/116.2-divergence-classes.md`;
- `scripts/parity/gvcf_site_rows_fixture.tsv`.

### Tests that ask a build of the format comparator

The tests of `classify` under score files (`tests/classify_spliceai.rs`,
`tests/formats_comparator.rs`) ask a build of `tools/vep-formats-compare`. They take a release
build and else a debug build, under `CARGO_TARGET_DIR` where the variable is set and else in
the tool's own `target/`.

They build nothing, and without a build they fail on a line that names the build command. CI's
Test job runs that tool's tests, which build it, before this package's.

### The contract in bytes

The files under `src/help/` and `tests/fixtures/` are the contract in bytes. Nothing
regenerates them, and a change of the contract changes them in the same commit.
