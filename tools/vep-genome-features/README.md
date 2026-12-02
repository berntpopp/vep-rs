# vep-genome-features

Reads a converted Ensembl VEP cache and states the features of its genome as JSON. A second
subcommand gathers such files into one table, a row a genome.

## When to use it

Use `extract` on one converted cache to state the features of the genome:

- the genetic code of every coding transcript
- the biotypes
- the coding sequences cut off at an end
- the sequences
- the synonyms
- the variant, SIFT and regulatory data the cache carries

It reads one cache in the JSON layout `tools/vep-storable-to-json` writes, through the cache
reader of [vep-seeded-variants](../vep-seeded-variants/README.md), and writes the features as
JSON.

Use `gather` to gather such files into one table, a row a genome.

## The command

```text
vep-genome-features extract <converted cache> --out <features.json>
    [--sequence-regions <file>] [--genome <key>] [--threads <n>]
vep-genome-features gather <directory> --out <features.tsv>
vep-genome-features --version
```

Build it with
`cargo build --release --locked --manifest-path tools/vep-genome-features/Cargo.toml`.

## extract

### Arguments and options

| Argument or option | What it does |
| --- | --- |
| `<converted cache>` | The one argument is the converted cache directory, the one the `--json_cache` option of `vep` takes. |
| `--out` | Names the features file to write. |
| `--sequence-regions` | Names the side file of sequence lengths. Without the option the file `sequence_regions.tsv` beside `info.json` is read where it exists. |
| `--genome` | Written into the file as the genome's key, for `gather`. |
| `--threads` | The number of reading threads; the default is one a processor. |

The sequences are read side by side, one shard in memory a thread. The same cache gives the
same bytes whatever the number of threads.

### The features file

The file holds these keys:

| Key | What it states |
| --- | --- |
| `features_version` | the number of this file's shape, 2 |
| `genome` | the key `--genome` names, or null |
| `species`, `assembly` | the two values of `info.json` |
| `transcripts`, `coding_transcripts` | every transcript, a record counted once a sequence, and those with a coding sequence |
| `genetic_codes` | the coding transcripts by genetic code, with the sequences that carry each code and the first codon of the coding sequences |
| `biotypes` | the transcripts by biotype |
| `incomplete_coding` | the coding transcripts with the `cds_start_NF` or the `cds_end_NF` attribute: at the start, at the end, either, and their share of the coding transcripts to six decimal places |
| `sequences` | the directories under `transcripts`, how many of them hold a transcript, and from the side file its rows, the longest sequence and the circular ones |
| `synonyms` | whether `chr_synonyms.txt` names a synonym, and how many pairs |
| `variant_data` | a sequence directory under `variations` holds a variation file and `info.json` names the columns |
| `sift_data` | `info.json` carries the `sift` marker |
| `regulatory_data` | `info.json` sets `regulatory` |
| `exons_against_position` | the transcripts whose exons, in the cache's order, run against position on the transcript's strand |

### How a record is counted

A record that several region files of a sequence carry is counted once. Such a record:

- spans two regions,
- ends inside one region and stands again in the next region file, or
- is stored across the origin of a circular sequence, which the cache files in the sequence's
  first and last region file.

A record is told apart by its stable id, start, end and `dbID`, as the cache reader tells it.
A stable id that stands at two places of a sequence, or at one place under two `dbID`s, counts
once for each record. Each record is tallied by its own biotype, coding sequence, exons and
peptide.

### Genetic codes and opening codons

A transcript that names no genetic code, or names 0, counts under code 1.

Under each code, `opening_codons` tallies the first three bases of the cached coding sequence
of every transcript that starts complete. A transcript starts complete with no `cds_start_NF`
attribute and no start phase above zero. The tally comes with how many of those transcripts
carry a cached peptide that opens with methionine and how many carry one that opens with
another residue.

### What a cache may lack

A cache without a side file, without a synonyms file or without variant, SIFT or regulatory data
is no error: `sequences.side_file` is null, and the other keys read false or zero.

## gather

`gather` reads every file named `features.json` under the directory, at any depth. It writes a
tab-separated table: the header line, then a row a genome in bytewise order of the key. A
genome's key is the one its file names, or the name of the directory that holds the file where
it names none.

### The columns

The columns:

```text
genome  species  assembly  transcripts  coding_transcripts  genetic_codes
biotypes  incomplete_coding  incomplete_coding_share
sequences_with_features  sequences_with_transcripts  sequences_listed
longest_sequence  longest_sequence_length  circular_sequences
synonym_pairs  variant_data  sift_data  regulatory_data
exons_against_position
```

Of these columns:

- `genetic_codes` holds `code:count` pairs joined by commas.
- `biotypes` holds the number of biotypes.
- The three data columns hold 1 or 0.

A cell without a value holds `-`:

- the four side-file columns of a genome read without a side file
- a species or an assembly `info.json` does not name
- the code tally of a genome without a coding transcript

## Exit codes

| Exit code | When | What the run prints |
| --- | --- | --- |
| 2 | The run cannot read its command line. | `ERROR: [vep-genome-features] <what>` and the usage |
| 1 | The run fails. | one `ERROR: [vep-genome-features] <what>` line |

A run fails on:

- a cache or a shard that cannot be read
- for `gather`, a directory without a features file
- for `gather`, a key that stands twice
- for `gather`, a file of another `features_version`
