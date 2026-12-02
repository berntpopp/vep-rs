# vep-outputs-compare

The tuple comparator of the concordance harness, whose scripts run it to compare the
consequence tuples of two directories of VEP default-format outputs.

## When to use it

The tool compares the consequence tuples of the reference's outputs and the scored engine's
in three modes. It writes the report files and its stdout lines (Outputs, below).

The comparison is the longest step of a whole-genome concordance run after the annotation
itself, so it streams its inputs and runs across the host's cores.

### The harness scripts that run it

| Script | What it does with the tool |
|---|---|
| `scripts/concordance/run_clone_measurement.sh` | Scores tuples with this tree's build of the tool. It runs the release build and builds nothing. |
| `scripts/validation/compare_cache_outputs.sh` | Scores tuples with this tree's build of the tool. It runs the release build and builds nothing. |
| `scripts/concordance/run_concordance.sh` | Scores tuples with this tree's build of the tool. It builds it through cargo, as it builds the engine it runs. |
| `scripts/genomes/check_genome.sh` | Compares a genome's two outputs with it as well, and names the converted cache for every genome. |

The release build is `tools/vep-outputs-compare/target/release/vep-outputs-compare`. For the
three scripts that score tuples, no environment variable selects another comparator.

A release build that is not an executable, or a cargo build that fails, stops the script before
its first engine run with one line that names the build command.

`run_clone_measurement.sh` asks for a comparator only where it scores F1: not under
`--walltime-only`, and not for the Ensembl VEP engine.

## The command

```text
vep-outputs-compare --perl-dir DIR --rust-dir DIR --report-dir DIR [options]
vep-outputs-compare --by-consequence-class --perl-dir DIR --discordant-in TSV \
    --dataset NAME --class-csv CSV --sweep-id ID --binary-md5 DIGEST [options]
vep-outputs-compare --pool-consequence-class --class-csv CSV --pooled-csv CSV \
    [--per-term TSV] [options]
```

The three lines are the three modes: the compare mode, `--by-consequence-class` and
`--pool-consequence-class`.

Every option is accepted as `--flag=value` and by an unambiguous prefix as well. The other
options, each with a default:

- `--glob`
- `--assembly`
- `--canonical-contigs` and `--no-canonical-contigs`
- `--json-cache`
- `--reference-fasta`
- `--ensembl-cache`
- `--reference-release {115.2,116.2,116.3}`
- `--input-dir` and `--input-vcf`
- `--summary-json`
- `--summary-md`
- `--discordant-tsv`
- `--fail-below-f1`
- `--engine {vep-rs,fastvep}`
- `--assembly-label`
- `--append`
- `--min-tuples`
- `--vep-totals-cache`
- `--per-term` and `--per-term-engine`

## Inputs and outputs

### Inputs

| Input | Named by | Sections that describe it |
|---|---|---|
| The two directories of VEP default-format outputs | `--perl-dir DIR` (the reference's) and `--rust-dir DIR` (the scored engine's) | Contract |
| The pattern that names entries of the output directory | `--glob` | The `--glob` pattern |
| The input VCF behind an output file | `--input-vcf`, or the file of `--input-dir` with the output's stem | Alleles and their reference bases; Files the replay does not follow; Coding ends |
| The converted cache both engines read | `--json-cache DIR` | What the rules read of a cache; The two classes of the converted cache; Sequence names; Coding ends |
| The Ensembl VEP cache directory the reference run read | `--ensembl-cache DIR` | A name the synonyms give to several sequences |
| The reference sequence, a FASTA | `--reference-fasta FILE` | Coding ends |

### Outputs

| Output | Sections that describe it |
|---|---|
| `summary.json` | The bytes of the reports; Intended-divergence rules; Sequence names |
| `summary.md` | The bytes of the reports; Sequence names |
| `discordant.tsv` | A run that stops |
| `discordant_open.tsv` | Numbers in coordinates and positions |
| The per-class and pooled CSVs | The bytes of the reports |
| The per-term totals cache | Layout |
| The stdout lines | The bytes of the reports; Sequence names; Threads |

## Contract

### The bytes of the reports

The bytes of every report follow the CPython rules this section names, which are part of the
contract.

| What | The CPython rule it follows |
|---|---|
| Records | They end at `\n`, `\r\n` or a lone `\r`, as universal newlines read them. They are decoded as UTF-8 with `errors="replace"`. |
| Fields | They are stripped with `str.strip()`'s whitespace set. |
| Every path option | It goes through `str(pathlib.Path(arg))`. |
| The directories the summary names | They go through `Path.resolve()`. |
| The JSON | It is `json.dumps(indent=2, ensure_ascii=True)` with the insertion order of every object. |
| The JSON's precision, recall and F1 values | They are `float.__repr__`. |
| The markdown and stdout lines | They format with `f"{x:.6f}"`. |
| The per-class CSVs | They round with `Decimal.quantize` under `ROUND_HALF_UP`. They are written as `csv.DictWriter` writes them, `\r\n` rows and minimal quoting. |
| The top consequence sets | They keep `Counter.most_common`'s tie order. |

### A ratio over no tuple

A ratio over no tuple is 0. The adjusted precision, recall and F1 are taken over the tuples
the rules leave. They therefore read 0 where every tuple is set aside or neither output holds
one.

### Key order

The keys of each side are compared in bytewise order, the order `sort -u` gives them under
`LC_ALL=C`. The thread count decides how they are sorted:

| Threads | How the keys are sorted |
|---|---|
| One | A side's keys are sorted in memory, spilled as sorted runs under the report directory past one GiB of keys and merged on finish. |
| More | The keys of both sides are routed by Location into partitions that cover that order end to end, written under the report directory. Each partition is sorted and merged on its own. |

Read in partition order, the keys, the counts and the discordant rows are those of the one
sort.

### A key out of order

The merge holds every key against the one before it on its side, and the first key of each
partition against the last key before it. At the first key that does not sort after the key
it is held against, the run:

- ends with exit code 1;
- writes no summary;
- keeps the key files it stopped on in their directory under the report directory.

Past such a key the merge would count a key both sides hold as missing and as extra at once.

The error names that directory, the side's output file and the lines of that file that first
write the key and the key before it. Those lines are counted from 1 over every line of the
file. The error names no key and no partition, so it reads the same at any thread count.

### A run that stops

A run can stop while it compares the paired files, on such a key or on a file it cannot read.
It leaves the discordant rows written so far under the `--discordant-tsv` name with a
`.partial` suffix, which its error names, and no file under that name itself.

An output or an input VCF that cannot be read again for the row-aware pair rules ends the run
with an error that names that file. In the same way, an error of the pass over
`discordant.tsv` names the report it is about.

### The `--glob` pattern

The `--glob` pattern names entries of the output directory itself (`*`, `?` and `[...]`). A
pattern with a `/` is refused.

### Numbers in coordinates and positions

The tool reads a number in one of two ways:

- The one-sided classes of the 116.2 reference read a Location's coordinates and a breakend
  mate's position, written in the digits `0` to `9`, whole at any length.
- Every other coordinate and position is read as an integer up to 128 bits.

The row-aware pair rules read within that bound the two ends of a row's Location, its two
cDNA positions and the position a generated record name spells. The input records are asked
for a row's reference bases by the start of its Location, read within the bound as well.

A number past 2^127 - 1 reads there as no number: a rule that needs the number refuses the
pair, no record is asked for the row, and the pair's two rows stay in `discordant_open.tsv`.

### Exit codes

| Exit code | When | On stderr |
|---|---|---|
| 2 | A usage error, or an aggregate F1 below `--fail-below-f1`. | |
| 1 | A missing mode argument. | `error: mode <mode> requires ...` |
| 1 | A `--canonical-contigs` value that names no contig. | `error: --canonical-contigs '<value>' names no contig` |
| 1 | Any other failure. | `ERROR: [vep-outputs-compare] <detail>` |
| 0 | Otherwise. | |

## Intended-divergence rules

The intended-divergence rules are:

- the six pair rules in classification order;
- the sixteen row-aware pair rules of the 116.2 registry, after them;
- the 115.2 transcript-selection class over records Ensembl VEP marks `vep_skip`;
- the fourteen 116.2 one-sided classes.

The summary of a run against the 116.2 reference lists its classes in `divergence_classes`,
each with its definition, its taxonomy class, its citation and whether the adjusted F1 sets
it aside.

### What a row-aware pair rule reads

A row-aware pair rule reads the pair's two consequence sets and its allele. Beside them it
reads these cells of the rows that carry the pair's two tuples:

- the first column, the Location, the cDNA_position and the CDS_position;
- the Protein_position, Amino_acids and Codons of a row that has them.

The cells are fetched from the two outputs for the pairs no other rule takes.

Five of the rules differ in what they read of a row:

| Rule | What it reads | The rows it takes |
|---|---|---|
| The eleventh, `stop_codon_settled_before_unknown_bases` | Its Amino_acids and Codons, the eleventh and twelfth columns. | No pair with a row that ends before them. |
| The twelfth, `frameshift_inside_a_held_stop_codon` | Its Amino_acids and Codons, the eleventh and twelfth columns. | No pair with a row that ends before them. |
| The fourteenth, `pachysolen_nuclear_code_read_as_standard` | Its Amino_acids and Codons, the eleventh and twelfth columns. | No pair with a row that ends before them. |
| The fifteenth, `start_codon_removed_without_five_prime_utr` | The Amino_acids alone of the two. | As those three do, no pair with a row that ends before the twelfth column. |
| The sixteenth, `start_codon_kept_without_five_prime_utr` | The two position columns alone. | A pair on rows that end at the ninth column. |

### The eleventh and twelfth rules

The eleventh rule holds a pair to the stop codon its Codons cell settles:

- the cell is the same on both rows;
- a stop codon of the standard genetic code stands among the whole codons of its alternate
  half, before the first codon with a letter other than A, C, G and T;
- the reference's row writes no residues;
- the alternate half of vep-rs's residues holds its first stop at that codon's place.

The twelfth rule reads the terms and its Amino_acids and Codons cells and no other column:

- vep-rs's row holds `frameshift_variant` where the reference's holds
  `coding_sequence_variant` alone, `inframe_deletion` alone, or `inframe_insertion` with
  `coding_sequence_variant`;
- both rows hold one Amino_acids cell, whose half before the `/` opens with `*` and whose
  half after it holds `X`;
- both rows hold one Codons cell, whose two halves differ by a number of bases that is no
  multiple of three.

### The fifteenth and sixteenth rules

The fifteenth rule holds a pair to a removal from the first coding base of a transcript with
no 5' UTR:

- the cDNA_position and the CDS_position each open at 1 and end on one number on both rows;
- both rows hold `inframe_deletion`;
- the Amino_acids of neither writes an alternate residue;
- the terms differ by the `start_lost` vep-rs's row alone holds.

The sixteenth rule holds a pair to a span on the start codon of a transcript with no 5' UTR:

- the cDNA_position and the CDS_position write one span of one number or two on both rows,
  read up to a `/total` suffix, whose first number is 1, 2 or 3;
- a span with an end that maps to no transcript base is none;
- the terms of vep-rs's row are those of the reference's with `start_retained_variant`
  added and without the reference's `start_lost`, where it holds one;
- both rows hold `frameshift_variant`, `inframe_insertion` or `inframe_deletion`.

### Alleles and their reference bases

A pair whose allele opens with its whole reference allele is put to the row-aware rules also
where a set rule classifies it without setting it aside, and is counted under the row-aware
rule that takes it.

A row among them whose first column spells no alleles takes the reference bases its allele
stands in for from the record of the input VCF behind its output file. That file is
`--input-vcf`, or the file of `--input-dir` with the output's stem, and it is read once more
where such a row asks. These rules read no other program.

Where two or more records read such a row differently, the record whose identifier is the
row's first column decides. Where no record carries that identifier, or more than one does
and they read the row differently, the row takes none.

### What the rules read of a cache

Of a `--json-cache` directory these rules read:

- the `info.json`, for the names of the run's sequences (Sequence names, below);
- the transcripts of the sequences on which a pair asks for the coding ends of its
  transcript (Coding ends, below).

Three classes outside the pair rules read a cache as well:

- `merged_same_dbid_collapse` and `merged_same_stable_id_collapse` read the region files of
  that directory (The two classes of the converted cache, below);
- `synonym_of_several_sequences_by_hash_order` reads the sequence directories and the
  `chr_synonyms.txt` of an `--ensembl-cache` directory (A name the synonyms give to several
  sequences, below).

### Adding a class

A divergence class that reaches the whole-genome tuples is added in one change to the rule
tables and to `data/divergence_classes.tsv`. That file states the classes for the programs
that read them (Class table, below). The rule tables:

| Rule table | The class it takes |
|---|---|
| `EXCLUSION_REGISTRY` in `src/rules/mod.rs` | A pair rule. |
| `DIVERGENCE_CLASSES_116_2` in `src/rules/table.rs` | A class of the 116.2 registry. |
| `MERGED_SAME_DBID_COLLAPSE` and `SYNONYM_OF_SEVERAL_SEQUENCES_BY_HASH_ORDER` beside it | A class that reads a cache. |

The test of `src/rules/table.rs` reads `data/divergence_classes.tsv`. It fails while that
file and the rule tables state a class, its place, a flag, a citation or a definition
differently.

## The two classes of the converted cache

A comparison against the 116.2 or the 116.3 reference that names the converted cache both
engines read, with `--json-cache DIR`, also applies the classes `merged_same_dbid_collapse`
and `merged_same_stable_id_collapse`. Without the option neither class is applied and no
report names one.

### Their place among the rules

- They take their rows after the pair rules and before the one-sided classes, the first
  before the second.
- The reports list them in that order in `excluded_categories` and `divergence_classes`,
  after every other class but `synonym_of_several_sequences_by_hash_order`. That class
  stands last in a run that lists all three.

### The two passes of the reference

The two passes of the reference are:

1. Under `--merged` it keeps one transcript per `dbID` among those an input buffer loads.
2. Under `--refseq` or `--merged` it then keeps one per stable id among those left: the
   `ensembl`-sourced one, or else the one of the lowest `dbID`.

The rows alone cannot tell a row lost either way from a row vep-rs writes too many, so the
rules replay the two passes (`src/dbid_replay.rs`). The replay reads:

- the buffers from the reference's own output, in which every record the reference
  annotated has a row in input order and whose header gives `--buffer_size` and `--fork`;
- the transcripts of each buffer from the cache's region files, in the order the reference
  reads them.

### What each class sets aside

The first class, `merged_same_dbid_collapse`, sets aside vep-rs's rows of a transcript the
first pass dropped for a transcript of the other set, at the records within 5,000 bases of
it where the reference wrote no row of that transcript.

The second class, `merged_same_stable_id_collapse`, judges together vep-rs's rows of one
stable id at one Location and allele, since two transcripts of an id share the name their
rows carry. It sets them aside where all of these hold:

- the second pass dropped transcripts of the id within 5,000 bases of the record, at least
  as many as the rows;
- the reference wrote no row of the id there that vep-rs lacks;
- where the reference wrote one, the transcript the pass kept lies within 5,000 bases of
  the record too.

Either class sets aside the reference's `intergenic_variant` row where every row vep-rs
wrote at its Location and allele is set aside so, the second where one of those rows is its
own.

For the rows the replay names, the reference's output is read once more at their Locations,
since a row both engines wrote is not among the discordant rows.

### Runs of neither class, or of one

| The reference | The classes |
|---|---|
| A reference whose header holds no command line, or one that names neither `--refseq` nor `--merged` | It is no run of either class: none of its rows is read for them and nothing is written to standard error. |
| A run under `--refseq` | It is one of the second class alone. |
| The 115.2 reference | Neither class is applied. The cache gives the sequence names and, to `start_cooccurrence_swap`, the coding start of the pair's transcript (Coding ends, below). |

### Files the replay does not follow

The replay follows a run of either class only where it can follow the reference line for
line. For a file of another kind it sets nothing aside. It writes to standard error one line
with the reason for each class the run concerns:

- An option on the reference's command line outside `FOLLOWED_OPTIONS` of
  `src/dbid_replay.rs`, `--pick` and `--distance` among them, or a `--fork` count above
  one, whose chunks depend on which child reports back first.
- An allele that is no run of bases, a record over a span the reference does not annotate,
  or one at a coordinate past which it writes a whole buffer as intergenic.
- No input VCF behind the output (`--input-vcf` or `--input-dir`), or one that holds a
  record the reference wrote no row for. Such a record still sits in its buffer and asks for
  its regions, so the rows give the buffers only where the input holds no record beyond
  theirs.
- An empty line of the input VCF before a record, at which the reference ends a buffer.
- A region the cache holds no file for that one process keeps in memory from the buffer
  before, under which the reference holds the transcripts of the file it read next.
- A sequence name of which the cache files two synonyms.

Where no transcript of a stable id is `ensembl`-sourced and one of them carries a `dbID`
that is no plain number, the reference orders them by Perl's reading of that text. The
replay then names no transcript of that id dropped and writes no line.

A region file the cache holds that is not the converter's JSON ends the run with an error.

## Sequence names

Two rules read the names of the run's sequences:

- The contig filter keys the rows whose Location lies on a sequence of its set and no other.
- The class `bnd_synonym_mate_rows_lost` tells a breakend mate written under the name the
  cache files its sequence under from a mate written under a synonym.

### Under a human assembly

Under `--assembly GRCh37` or `--assembly GRCh38` both read the tool's own human names: `1` to
`22`, `X`, `Y`, `MT` and `M` for the filter, the same without `M` for the cache. The bare
`--canonical-contigs`, the default, is that filter. The `info.json` of a `--json-cache`
directory is not read for them.

### Under any other assembly, or none

The names come from the run:

- `--json-cache DIR` names a converted cache, whose `info.json` lists its sequences under
  `contig_order`. The bare filter takes that list, and so does the class.
- `--canonical-contigs <file or list>` names a set, which the class takes where the run
  names no cache. The set is a file of names separated by commas or white space with `#`
  lines ignored, or a comma-separated list.
- With neither, the bare filter is off, which a `WARNING:` line on stdout says, and the
  class makes no test. The rows that reached the test are counted as `not_evaluated` in the
  class's statistics of `summary.json` and in a `Not evaluated` line of `summary.md`. A
  report with no such row carries neither.

### The filter's own options

`--canonical-contigs <file or list>` names the filter's set under every assembly, and
`--no-canonical-contigs` turns the filter off without the warning.

The summary's `canonical_contigs_filter_active` and `canonical_contigs_set` state the filter
that ran.

### Refusals

| What the tool meets | What it does |
|---|---|
| Under an assembly that is not a human one, a `--json-cache` directory without an `info.json` that lists at least one name | Ends the run with exit code 1. |
| Under every assembly, a `--json-cache` path that is no directory | A usage error. |

## A name the synonyms give to several sequences

A cache's `chr_synonyms.txt` can give one name to two or more of the sequences the cache
holds. Ensembl VEP's dump links names with one level of indirection (`BaseVEP.pm:596-621`),
so a synonym several sequences share links their other names to each other. The file then
does not say which sequence such a name stands for.

The two engines read a record under such a name differently:

- Ensembl VEP reads it on whichever of the sequences comes first in the order `keys` returns
  the name's synonyms (`BaseVEP.pm:711-716`), which changes between runs of one command.
- vep-rs skips the record with a warning.

That is the documented difference `synonym_of_several_sequences_by_hash_order`.

### What the tool reads

`--ensembl-cache DIR` names the Ensembl VEP cache directory the reference run read, the one
that holds a directory a sequence. The tool reads two things there:

- the held sequences, from those directories, as Ensembl VEP lists them (`CacheDir.pm:431`);
- the `chr_synonyms.txt` beside them, as both engines read the file: the first field of a
  line and each later field name each other, one hop.

A name is of the class where the cache holds no sequence by it and two or more of the names
it is paired with are held.

The names come from the reference's own cache, never from vep-rs's converted one. Rows
vep-rs lost on a sequence its conversion dropped are therefore no rows of the class.

### What is set aside

Against the 116.2 or the 116.3 reference the reference's rows at a Location under such a
name are set aside where vep-rs wrote no row at that Location. That means none among the
discordant rows and none in vep-rs's output, which is read once more for those Locations. A
record vep-rs wrote a row for stays open.

### Which runs are of the class

Only a reference run that read the cache's own synonyms file is of the class. The header of
the reference output must state a command line (`## VEP command-line:`) that names no
`--synonyms`. A run given that flag, and an output that states no command line, keep their
rows open. The rule reads no warnings file and no flag of vep-rs's run.

### Where the class stands

The class stands in the registry of the classes that read a cache, after
`merged_same_dbid_collapse` and `merged_same_stable_id_collapse`, outside the one-sided
classes. Its registry, its constant and its rule:

- the registry `cache_116.2` of `data/divergence_classes.tsv`;
- the constant `SYNONYM_OF_SEVERAL_SEQUENCES_BY_HASH_ORDER` of `src/rules/table.rs`;
- the rule in `src/rules/shared_synonym.rs`.

A run whose cache gives such a name lists the class last in `excluded_categories` and
`divergence_classes`. Every other run, one that names no such cache or a cache without such
a name among them, writes its reports as before.

An `--ensembl-cache` path that is no directory is a usage error.

## Coding ends

Of the sixteen row-aware pair rules:

- Ten ask what stands at the two ends of the coding sequence of the pair's transcript.
- The thirteenth, `splice_term_past_the_record_span`, asks it for the rest of a difference
  it shares with one of them.
- Five ask nothing of a cache: the eleventh, `stop_codon_settled_before_unknown_bases`, the
  twelfth, `frameshift_inside_a_held_stop_codon`, the fourteenth,
  `pachysolen_nuclear_code_read_as_standard`, the fifteenth,
  `start_codon_removed_without_five_prime_utr`, and the sixteenth,
  `start_codon_kept_without_five_prime_utr`.

vep-rs writes a stop codon's terms and a start codon's terms only where that codon stands.
The eleven that ask therefore read the candidate's cache, `--json-cache DIR`, under every
assembly.

### The classes and the cache record

The five classes of a coding end take a pair only where vep-rs's coding terms are the ones
derived for the row. The five are:

- `structural_deletion_stop_lost_without_stop_codon`
- `stop_codon_completed_by_polyadenylation`
- `stop_codon_overlap_without_stop_codon`
- `stop_codon_behind_last_residue_without_stop_codon`
- `start_codon_overlap_without_start_codon`

The derivation evaluates Ensembl VEP's own term predicates with the stop codon and start
codon tests answered by the transcript's cache record. It reads the five cells from
cDNA_position to Codons. Both rows must print them equal but for an Amino_acids and a Codons
that differ as `alternate_codon_past_the_coding_end` documents, where it reads the
reference's. On a stop codon that polyadenylation completes it reads the cached coding
sequence as well.

The five stop codon classes and `start_cooccurrence_swap` stood before the cache was read.
Beside a cache each takes a pair only on a transcript whose record shows the codon the class
stands on, at the allele's place.

### How a record is looked up

The record is looked up by the pair's Feature, on the sequence its Location names. A version
after the stable id is dropped where the cache's id has none.

That sequence is a directory under `transcripts/`, found as vep-rs finds a record's sequence
in a cache. It is the directory of one of these names:

- the Location's own name;
- the name with or without a leading `chr`;
- the first name the cache's `chr_synonyms.txt` pairs with one of those spellings that the
  cache holds.

`M` and `MT` are spellings of each other.

A row whose first column spells a record with an empty reference allele is an insertion's,
whatever an input record reads at its Location.

Where one stable id stands on several records of a sequence, the record is the one whose
span shares a base with the Location. A pair that no record or more than one answers has no
record.

### What is read and kept of a cache

The transcripts of a sequence are read when the first pair on it asks: every shard of its
directory under `transcripts/`, on the run's threads. No other sequence is read. A run whose
pairs lie on every sequence of a cache therefore reads the whole of its transcripts once.

A record is kept as the reading of its two ends, its span and its coding length. The model's
coordinates are kept for a transcript with an end that shows no codon, and the coding
sequence for one whose stop codon polyadenylation completes.

`tests/fixtures/coding_ends/verdicts.tsv` at the repository root holds the reading to the
one vep-rs's loader makes on the committed corpus caches.

### What a comparison reads decides what it sets aside

| The comparison | What follows |
|---|---|
| Without `--json-cache` | No class of a coding end takes a pair, and the classes that stood before take a pair by its two rows alone, on any transcript. A row vep-rs writes with a stop term or a start term where no such codon stands can then be set aside under one of them. |
| Beside `--json-cache` | A pair whose transcript the cache answers with no record, or with a record vep-rs does not read, is taken by none of the eleven rules. |
| Without the input records (`--input-vcf` or `--input-dir`) | A row of a sequence allele under an identifier carries no reference bases, and the four classes that read a sequence allele leave it a difference. The structural class reads no record. |
| Without `--reference-fasta FILE` | A deletion that begins in a stop codon polyadenylation completes and runs past the transcript's last base is read at the record's own place, as vep-rs reads it in a run without a reference sequence. |

### Beside the reference sequence

The last row of the table is about a deletion that begins in a stop codon polyadenylation
completes and runs past the transcript's last base. Beside the `--reference-fasta` file, the
bases after the transcript tell where else the same deletion can be written, and whether the
stop codon is kept is read there.

The file is a FASTA read through its `.fai` index where it has one and is not gzipped, and
held whole otherwise. Beside a file that does not name the row's sequence no base is read,
and such a deletion is read as it is without the file.

### A cache or a reference sequence the tool cannot read

| What the tool meets | What it does |
|---|---|
| A `--json-cache` directory without a `transcripts/` directory | Ends the run with exit code 1 when a pair first asks for a record. |
| A `--json-cache` directory with a JSON array or object under a shard's name that is neither an array of transcript objects nor an object of such arrays | The same. |
| A file under a shard's name that cannot be read whole, is not UTF-8 or is no JSON array or object | Passes over it. |
| A `--reference-fasta` path that is no file | A usage error. |
| An index that states a sequence longer than its FASTA holds | Ends the run with an error that names the index. |

## Threads

The comparison runs across the host's available cores. `VEP_OUTPUTS_COMPARE_THREADS=<n>`
bounds the threads at work, `1` keeping the whole comparison to one thread at work. A value
that is neither empty nor a whole number of 1 or more is refused.

The bound is an environment variable and not an option, since the command line names the
comparison and the thread count changes no byte of it. Every thread count writes the same
bytes to every report file and to stdout.

| Work | The threads it runs on |
|---|---|
| Reading an output file in runs of whole records | One thread, while the others key the records. |
| Sorting and merging partitions | Every thread, after that. |
| The pass over `discordant.tsv` that applies the intended-divergence rules | One thread. |
| The read of an input VCF | One thread. |
| The read of the record names behind the skipped-record class | One thread. |
| The read of the rows behind the row-aware pair rules | One thread. |
| The replay over the transcripts of a converted cache | One thread. |
| The `--pool-consequence-class` mode | One thread. |
| The read of the region files of that cache | Across the threads. |

## Class table

`data/divergence_classes.tsv` states every divergence class the rules hold, one line a class
under a header line of column names. It is tab-separated, a field the bytes between two tabs
with no quoting, and it has no comment lines.

The lines of one reference release, read top to bottom, are that release's classes in its
registry's order: the pair rules, the row-aware pair rules, the one-sided classes, then the
classes that read a cache.

### Columns

| Column | What it states |
|---|---|
| `registry` and `order` | The rule list the class stands in and its place there, counted from 1. |
| `bucket` | The name the reports count the class under. |
| `reference_releases` | Of the `--reference-release` values `115.2` and `116.2`, those whose registry holds the class, comma-separated. |
| `reads` | What the rule is asked on. |
| `classifies` | `true` or `false`, whether a pair the rule matches is counted under the bucket. Empty for a one-sided class and for a cache class, whose rules carry no such flag. |
| `excludes` | `true` or `false`, whether the adjusted F1 sets the class's rows aside. |
| `excludes_with_cache` | `true` or `false`, whether the structural-variant comparator, which reads the input records and a cache, sets them aside. Empty for a pair rule and for a cache class, which that comparator does not hold. |
| `taxonomy_class`, `perl_citation` and `definition` | The class's taxonomy class, the Ensembl VEP source lines it cites and its definition, in the words of `divergence_classes`. |

### The values of `registry`

| Value | The rule list it names |
|---|---|
| `pair` | The six rules over the two consequence sets of a pair. |
| `row_pair_116.2` | The sixteen rules that read the pair's two output rows. |
| `one_sided_115.2` and `one_sided_116.2` | The classes over rows one engine wrote and the other did not. |
| `cache_116.2` | The three classes over such rows that a comparison applies only where it names a cache. |

`pair` and `row_pair_116.2` are each in classification order, the first rule that matches
taking the pair. `cache_116.2` holds the two classes of the converted cache (`--json-cache`),
then the class told from the files of an `--ensembl-cache` directory.

### The values of `reads`

| Value | What the rule is asked on |
|---|---|
| `sets` | The two consequence sets of a pair. |
| `sets_and_allele` | Those and the allele of the pair's tuples. |
| `rows` | The pair's two output rows. |
| `rows_and_coding_ends` | Those rows and the coding ends of the pair's transcript in the candidate's cache. |
| `record` | The rows one engine wrote for a record. |
| `cache` | Such rows, told by a replay of the reference's buffers over the converted cache or from the files of the reference's cache. |

## Layout

### Source files

| File | What it holds |
|---|---|
| `src/input.rs` | Records, lossy decoding, the five-column tuple key with its Location normalised and the canonical-contig filter, the record names of the rows it keys, and the reader of an input VCF, plain or gzipped. |
| `src/sort.rs` | The in-memory sort-unique with its spilled runs, and the sorted keys of one partition. |
| `src/partition.rs` | The bounds between partitions sampled from an output file, the scan that routes a side's keys into partition files across threads, and the files themselves. |
| `src/threads.rs` | The thread bound and the indexed fan-out over partitions. |
| `src/merge.rs` | The streaming merge of two sorted key streams, the discordant rows and the per-set counters, feeding the selected release's one-sided collector. |
| `src/dbid_replay.rs` | The replay of the reference's `dbID` pass and of its pass per stable id over a RefSeq or a merged cache: the run read from the reference's header, its buffers read from its rows, the reader of a converted region file and the transcripts each buffer dropped for one of the other set or for another of their stable id. |
| `src/rules/` | The rule files, which The files of `src/rules/`, below, lists. |
| `src/classes.rs` | The per-consequence-class counts, their pooling, the floor, the totals cache and the two CSV schemas. |
| `src/report.rs` | The JSON emitter, the summary markdown and the per-file metrics. |
| `src/compare.rs`, `src/per_class.rs`, `src/main.rs` | The three modes and the command line. |
| `src/pyfmt.rs` and `src/csv.rs` | The CPython formatting and `csv` module rules listed above. |

### The files of `src/rules/`

| File | What it holds |
|---|---|
| `pair.rs` | The pair rules. |
| `row.rs` | What a row-aware pair rule reads of an output row and of its record's alleles. |
| `cache_transcripts.rs` | The transcripts of the candidate's cache. |
| `reference_bases.rs` | The reference sequence. |
| `coding_end.rs` | What a rule of a coding end is asked with. |
| `breakend.rs` | The Location and breakend readers. |
| `scope.rs` | The two collectors. |
| `gvcf.rs` | The gVCF variant-site recognisers. |
| `one_sided.rs` | The 116.2 one-sided pass. |
| `shared_dbid.rs`, `shared_stable_id.rs` | The two classes of a comparison that names the converted cache. |
| `shared_synonym.rs` | The class read from a cache's synonyms file. |
| `table.rs` | The class table. |
| `filter.rs` | The pass over `discordant.tsv`. |

### Source files of the per-column comparator

These source files of the per-column comparator are compiled into this crate:

| Source file | Compiled as |
|---|---|
| `../vep-formats-compare/src/coding_ends.rs` with `coding_end_terms.rs` | `rules::coding_ends` |
| `../vep-formats-compare/src/rules/coding_end.rs` | `coding_end` |
| `../vep-formats-compare/src/genetic_codes.rs` | `genetic_codes` |

They are compiled here so that the coding ends of a cache transcript, the terms derived on a
row there and the shapes of `alternate_codon_past_the_coding_end` have one definition for
the comparison tools.

### Unit tests

`src/*_tests.rs` and `src/rules/*_tests.rs` are the unit tests, each file a test module of
the source file its name opens with.

| Test file | What it tests |
|---|---|
| `src/classes_per_class_counts_tests.rs` | The per-class counts of a key file and of a discordance report, their pooling, the floor, the two CSVs and the totals cache. |
| `src/compare_canonical_contigs_tests.rs` | The contig set a `--canonical-contigs` value names. |
| `src/compare_one_sided_readers_tests.rs` | What the one-sided classes of the 116.2 reference read of an output pair beside its keys. |
| `src/compare_stop_tests.rs` | How a comparison that stops leaves the report directory, and the lines of an output file its error names. |
| `src/dbid_replay_tests.rs` | The run a header states, the buffers and fork chunks, the reader of a region file, the filter at load, and replays over the converted cache of the reproduction `merged_same_dbid_collapse` and over caches written for a test. |
| `src/dbid_replay_stable_id_tests.rs` | The pass per stable id: the transcript kept of those that share an id, what each record sees of the ones dropped, and replays over caches written for a test and over the merged cache of the corpus `GRCh38-merged`. |
| `src/input_location_numbers_tests.rs` and `src/input_ten_digits_tests.rs` | A Location keyed by the numbers of its coordinates, read from the digits `0` to `9` alone. |
| `src/main_mode_arguments_tests.rs` and `src/main_reference_release_tests.rs` | The mode an argument list selects, the reference release option and the two options that name an input VCF. |
| `src/merge_collectors_tests.rs` and `src/merge_key_order_tests.rs` | What each release's collector holds after a merge, and the stop on a key below the key before it. |
| `src/pyfmt_half_up_rounding_tests.rs` | `py_round_half_up` on the values a reader of a per-class CSV rounds. |
| `src/report_ratio_tests.rs` | Precision, recall and F1 where a side holds no tuple. |
| `src/sort_collation_tests.rs` | The sorts order keys by byte. |
| `src/rules/breakend_coordinate_readers_tests.rs` and `src/rules/breakend_ten_digits_tests.rs` | Locations, positions and mate names as the one-sided classes read them. |
| `src/rules/filter_exclusion_bounds_tests.rs`, `src/rules/filter_one_sided_passes_tests.rs` and `src/rules/filter_pair_rule_rows_tests.rs` | The pass over `discordant.tsv` under each reference release and with a fabricated row-aware pair rule. |
| `src/rules/gvcf_variant_sites_tests.rs` | The records that are gVCF variant sites and the Locations an output or an input VCF names them at. |
| `src/rules/mod_registry_tests.rs` | The invariants of the registry. |
| `src/rules/shared_synonym_tests.rs` | The names a synonyms file gives to two or more held sequences, the sequences a cache directory holds, and the cache class's pass with and without vep-rs's output directory. |
| `src/rules/pair_substitution_tests.rs` and `src/rules/pair_swap_shapes_tests.rs` | The swaps each pair rule takes and refuses. |
| `src/rules/row_pair_rule_rows_tests.rs` | The row-aware pair rules on the fabricated rows of `tests/fixtures/row_aware_pair_rules/tables/`. |
| `src/rules/row_number_bound_tests.rs` | The numbers a row-aware pair rule reads within 128 bits, and the pairs that stay differences where a row writes one past them. |
| `src/rules/row_coding_end_tests.rs` | The rules that ask a transcript's coding ends on the made-up cache of `tests/fixtures/coding_ends/cache`. |
| `src/rules/cache_transcripts_tests.rs` | The reader of a cache's transcripts on made-up shards, and held to the committed table of coding ends on the corpus caches. |
| `src/rules/row_settled_stop_codon_tests.rs` | The stop codon a Codons cell settles, the rows the rule of `stop_codon_settled_before_unknown_bases` takes and refuses, its place in the registry, the pairs it leaves to the other row-aware pair rules and the pair of its own that an earlier rule takes first. |
| `src/rules/row_frameshift_inside_a_held_stop_codon_tests.rs` | The bases a Codons cell holds in its two halves, the rows the rule of `frameshift_inside_a_held_stop_codon` takes and refuses, its place in the registry and the pairs it leaves to the other row-aware pair rules. |
| `src/rules/row_removed_start_codon_tests.rs` | The rows the rule of `start_codon_removed_without_five_prime_utr` takes and refuses, its place in the registry, the columns a row is read to and the pairs it leaves to the other row-aware pair rules. |
| `src/rules/row_kept_start_codon_tests.rs` | The two forms of the term difference the rule of `start_codon_kept_without_five_prime_utr` takes on each kind of insertion's or deletion's row, the rows it refuses, its place in the registry, the columns a row is read to and the pairs it leaves to the other row-aware pair rules. |
| `src/rules/shared_dbid_tests.rs` | The class `merged_same_dbid_collapse` over fabricated discordant rows and a collector filled by hand, and what the class states of itself. |
| `src/rules/shared_stable_id_tests.rs` | The class `merged_same_stable_id_collapse` over fabricated discordant rows and a collector filled by hand, and what the class states of itself. |
| `src/rules/table_definitions_tests.rs` and `src/rules/table_reference_classes_tests.rs` | What the class table states of two row-aware pair rules and of the 116.2 reference's classes. |

### Data, fixtures and integration tests

| File | What it holds |
|---|---|
| `data/divergence_classes.tsv` | The class table, held to the rule tables by the test of `src/rules/table.rs`. |
| `tests/golden.rs` and `tests/fixtures/` | Synthetic output directories (`perl/`, `rust/`), an input VCF and the goldens of the three modes, the tool's contract on them. The goldens, below, says how they are held. |
| `tests/both_cache_classes.rs` | The binary over one output pair that holds rows of two of the classes that read a cache, in a comparison that names the converted cache, the Ensembl VEP cache, both or neither. It covers each class's own statistics, and the order the reports state the three classes in. |
| `tests/exclusion_bounds_and_per_class_counts.rs` | The binary over output pairs and saved reports written for each test. The cases of one test file, below, lists what it covers. |
| `tests/merged_cache_shared_dbid.rs` | The binary over the rows both engines write for the three records of the reproduction `merged_same_dbid_collapse`, with and without that reproduction's converted cache (`scripts/divergences/reproductions/inputs/merged_same_dbid_collapse/json_cache`). It covers the rows set aside, the rows that stay open and what the reports state of the class. |
| `tests/pair_rules_and_key_order.rs` | The binary over one small output pair: a side's keys in byte order under any locale, and what a run that stops on keys out of order keeps. |
| `tests/reference_registries_and_one_sided_classes.rs` and `tests/fixtures/reference_registries_and_one_sided_classes/` | The binary under each reference release over a committed output pair. The 115.2 report is held to `expected_115_2/` byte for byte and the 116.2 report to the classes it applies and defines. |
| `tests/coding_end_classes.rs` and `tests/fixtures/coding_ends/` | The binary over one output pair beside the made-up cache, without it, without the input records and beside a cache that holds no transcripts. It also runs over a pair of a deletion past a stop codon polyadenylation completes, beside the reference sequence (`--reference-fasta`). |
| `tests/refseq_cache_shared_stable_id.rs` | The binary over the rows both engines write under `--refseq` for four records of a converted cache written for the test, in which four stable ids each name two transcripts. It covers the rows set aside under `merged_same_stable_id_collapse`, the rows that stay open and what the reports state of the class. |
| `tests/row_aware_pair_rules.rs` and `tests/fixtures/row_aware_pair_rules/` | The compare mode over fabricated output pairs for the row-aware pair rules, and its reports over the pairs of `reports/` held to the committed ones byte for byte. `tables/` holds the fabricated rows of the rules. |
| `tests/synonym_of_several_sequences.rs` | The compare mode over fabricated output pairs beside a fabricated Ensembl VEP cache directory whose synonyms file gives one name to two sequences. It covers the rows the cache class sets aside and the runs that leave them open. |

### The goldens

The goldens of `tests/fixtures/` carry placeholders for the values that depend on the
checkout and the run: `{{PERL_DIR}}`, `{{RUST_DIR}}`, `{{INPUT_DIR}}`, `{{REPORT_DIR}}`,
`{{SCRATCH}}` and `{{GENERATED_AT}}`.

`cargo test` runs the binary over the fixtures on one thread, on two and on the host's
default, substitutes them and compares bytes. It also compares the reports of a generated
pair of directories across thread counts.

Under the same thread bounds it holds these cases:

| The case | What it is held to |
|---|---|
| A stop on keys out of order | One error. |
| A stop while the files are compared | The `.partial` report. |
| An output that is gone when it is read again | Its own name in the error. |
| A pair whose rows write a number past 128 bits | To stay a difference. |

### The cases of one test file

`tests/exclusion_bounds_and_per_class_counts.rs` covers:

- the open rows beside the discordant rows;
- the contig filter of an assembly that is not a human one, from a named set and from a
  cache;
- a breakend mate told from a synonym by the names such a run gives;
- the totals cache of the per-class mode;
- the usage errors.

## Build and test

The tool is its own Cargo root outside the repository workspace. Every command names the
manifest:

```bash
m=tools/vep-outputs-compare/Cargo.toml
cargo build --release --locked --manifest-path $m
cargo test --locked --manifest-path $m
cargo clippy --all-targets --locked --manifest-path $m -- -D warnings
cargo fmt --all --manifest-path $m -- --check
```

CI runs the test, clippy and fmt commands above in its Test, Clippy and Format jobs. It
builds the package on the declared `rust-version` in MSRV and audits its lockfile.

Nothing regenerates the goldens. The files under `tests/fixtures/` are the contract,
`cargo test` holds the binary to them, and a change of the contract changes them in the same
commit.
