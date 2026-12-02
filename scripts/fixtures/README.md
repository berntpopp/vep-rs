# Plugin fixtures

The data files a plugin corpus under `tests/golden/116/` commits beside its
records, so vep-rs and Ensembl VEP's plugin read one copy of the same bytes.

## What the directory holds

Each script has a test file beside it, and a section below that gives its
detail.

| Script | Purpose | Test file |
| ------ | ------- | --------- |
| [`cut_plugin_regions.py`](#cut_plugin_regionspy) | Cut a reference FASTA, an ancestral-allele FASTA or a GERP bigWig, any of the three, to the regions a corpus reads. | [`test_cut_plugin_regions.py`](#test_cut_plugin_regionspy) |
| [`plugin_score_fixtures.py`](#plugin_score_fixturespy) | Write a corpus's synthetic data file for PrimateAI, ClinPred, BayesDel, SpliceVault, CADD or SpliceAI. | [`test_plugin_score_fixtures.py`](#test_plugin_score_fixturespy) |
| [`loftee_conservation_database.py`](#loftee_conservation_databasepy) | Write a corpus's synthetic conservation database for LoFTEE. | [`test_loftee_conservation_database.py`](#test_loftee_conservation_databasepy) |
| [`make_plugin_fixture.py`](#make_plugin_fixturepy) | Write a corpus's synthetic data file for dbNSFP or dbscSNV, prepared for one assembly as Ensembl VEP's plugin documents (dbNSFP.pm:62-74, dbscSNV.pm:49-59). | [`test_make_plugin_fixture.py`](#test_make_plugin_fixturepy) |
| [`maxentscan_fixture_matrices.py`](#maxentscan_fixture_matricespy) | Write a MaxEntScan matrix directory in the layout the MaxEntScan plugin reads (MaxEntScan.pm:104-105, 824-826) from a seed. | [`test_maxentscan_fixture_matrices.py`](#test_maxentscan_fixture_matricespy) |

## How a corpus uses a fixture

A corpus names these files in its manifest under `plugin_files`, per plugin.
Its flags reach them through two placeholders that both engines, vep-rs and
Ensembl VEP, expand:

| Placeholder | Expands to |
| ----------- | ---------- |
| `{corpus}` | The corpus directory. |
| `{plugins}` | The plugin directory each engine reads: the corpus's `plugin_data/` for vep-rs, the directory of Ensembl VEP's plugin modules in the reference run. |

`generate_reference_output.sh --corpus` checks that every named file exists,
mounts the corpus and records each file's sha256 in `provenance.json`. A
reference is therefore tied to the fixture it was generated over: a
regenerated fixture means a regenerated reference.

## The two kinds of fixture

There are two kinds of fixture, decided by the data's terms.

### A cut of the real file

This kind is for a plugin whose data may be redistributed (LoFTEE's
ancestral-allele FASTA and GERP bigWig, CC0 and Apache-licensed tables).
`cut_plugin_regions.py` writes it from the corpus itself:

- The contigs keep their full length, so every coordinate stays genomic.
- The bases a run never reads are masked to `N` in a FASTA or left out of a
  bigWig.

The regions a corpus reads are:

- the cached transcripts' spans (the run's reference)
- the records (the ancestral alleles the plugin reads at the variant)
- the transcripts' exons (the bases LoFTEE's END_TRUNC walk sums)

The bigWig is written without zoom levels. Ensembl VEP's summary read of an
interval therefore totals the per-base values exactly, as vep-rs's interval
read does. A real bigWig's zoom levels are a lossy summary, and the two
engines' totals differ on it. `docs/plugins/loftee.md` documents that
difference (`loftee_gerp_zoom_level_summary`), and the fixture does not carry
it.

### A synthetic file a generator writes

This kind is for a plugin whose data file is not redistributed here:

- PrimateAI, ClinPred, BayesDel, SpliceVault, the three CADD files, dbNSFP and
  dbscSNV, with SpliceAI taking the same route
- the GERP table of LoFTEE's GRCh37 bundle
- the SQLite database LoFTEE's `master` branch opens under `conservation_file`

The generator writes the synthetic file's preamble lines, header and column
order, with fabricated scores derived from a seed at the corpus's own sites.
The row a plugin must pick for a record carries the record's allele.

Each generator writes its own files:

- `plugin_score_fixtures.py` writes the PrimateAI, ClinPred, BayesDel,
  SpliceVault, CADD and SpliceAI files and LoFTEE's GERP table. That table's
  rows stand at the cached exons' bases instead of the corpus's sites.
- `make_plugin_fixture.py` writes the layouts a plugin prepares per assembly
  (dbNSFP, dbscSNV). It reads the corpus's own VEP-format output for the
  transcripts and amino acid changes a row must carry.
- `maxentscan_fixture_matrices.py` writes a seeded matrix directory in the
  layout the MaxEntScan plugin reads. A corpus names that directory in its
  `generated` block, so both engines read one copy.
- `loftee_conservation_database.py` writes that SQLite database from the
  corpus's `json_cache`. Its two tables hold one row per exon of the cached
  protein-coding transcripts, and some exons are left without one. Under
  `--branch grch38` the file also holds `phylocsf_summary`, the one table the
  plugin's `grch38` branch queries.

A SQLite file's bytes depend on the library that writes it. The database's
test therefore holds the committed file to the rows its recorded seed gives
and to no regenerated bytes.

A layout's header order is the one its generator lists, and these generators
read no data file of the plugins they write for.

### What both kinds share

- Both kinds stay inside the corpus budget `golden.rs` asserts: 15 MiB on
  disk, with the run's reference counted separately.
- A fixture is committed with the tool versions and digests under
  `plugin_fixtures` in `provenance.json`.
- The corpus's `README`-level description of its records lives in
  `provenance.json`'s `input` field, as every corpus's does.

## `cut_plugin_regions.py`

Cuts a reference FASTA, an ancestral-allele FASTA or a GERP bigWig, any of the
three, to the regions a corpus reads. Its arguments:

`--corpus <dir> [--reference <fa>] [--ancestor <fa>] [--gerp <bw>] [--gerp-regions exons|records] [--gerp-name <file>]`

- It writes `reference.fa.gz` and `plugin_data/{human_ancestor.fa.gz,gerp.bw}`
  with their indexes for the files given, and records the digests.
- `--gerp-name` writes the bigWig under the name a plugin derives from its
  directory (LoFTEE's `gerp_conservation_scores.homo_sapiens.GRCh38.bw`).

The section "A cut of the real file" above lists the regions and says how the
bigWig is written.

## `plugin_score_fixtures.py`

Writes a corpus's synthetic data file for PrimateAI, ClinPred, BayesDel,
SpliceVault, CADD or SpliceAI. The file holds the shape's preamble, header and
column layout, with seeded scores at the corpus's sites.

### Shapes

The file has one row per alternate base. The table lists what a shape adds or
writes.

| Shape | What it adds or writes |
| ----- | ---------------------- |
| The BayesDel shape | Adds insertions, deletions and longer substitutions. |
| `cadd_snv` and `cadd_indel` | Write the CADD v1.7 SNV and indel files whose first line names `--assembly` and says the scores are fabricated. |
| `cadd_sv` | Writes the CADD-SV fixture with one row per `<DEL>`, `<INS>` or `<DUP>` record and two decoys. |
| `spliceai_snv` and `spliceai_indel` | Write the SpliceAI score VCFs with one record per gene symbol `--symbols` lists at a site. |
| `loftee_gerp` | Writes the conservation table LoFTEE's `master` branch reads through `tabix <file> chr:start-end`, adding up the third field of every row returned (gerp_dist.pl:92-96). [The `loftee_gerp` shape](#the-loftee_gerp-shape) gives its rows and scores. |

### The `loftee_gerp` shape

- The shape writes one row per base over the exons of the corpus's
  `json_cache` transcripts and `--exon-flank` bases either side (50 by
  default).
- Each score is a function of the seed, the chromosome and the position alone.
  A table over a whole chromosome's exons and a corpus's own table therefore
  agree at every base both hold.

### Options

| Option | What it does |
| ------ | ------------ |
| `--miss` | Leaves a site unscored. |
| `--mitochondrial-name` | Writes the mitochondrial contig's rows under `M`, `MT`, `chrM` or `chrMT` whatever the input spells it, for a table whose files name that contig otherwise than the input does. It moves no score. |
| `--second-stream-at` | Writes the file as two bgzip streams joined, the second opening at the named site. The first stream's end marker, a block that holds no bytes, therefore stands inside the file. |
| `--header-names` | Writes the given column names in the BayesDel or ClinPred header line, for a table whose header spells or names its columns otherwise than the shape's own header. |
| `--dir` | Names the corpus directory written under. |

### Options for SpliceAI records

Each of these options writes a site's SpliceAI records in another form of the
layout:

| Option | Form |
| ------ | ---- |
| `--join-entries` | Several entries in one record. |
| `--no-information` | A missing-value INFO. |
| `--join-alternates` | The alternate bases listed in one record. |
| `--any-base-reference` | `N` as the reference allele. |

Further options for a SpliceAI site:

| Option | What it does |
| ------ | ------------ |
| `--repeat-lines` | Writes every record line of a SpliceAI site N times, next to each other, in the plain form or beside one of those forms. |
| `--rescore-lines` | Writes those lines N times with the scores of every entry of each further copy drawn again. |
| `--entry-order` | Writes a site's records as one record per allele holding the listed entries in that order, one symbol in several of them with equal or with other scores. |

### Compression, index and record

- The file is bgzip-compressed.
- It is indexed with `tabix -s 1 -b 2 -e 2`. The CADD-SV file is indexed with
  `tabix -0 -s 1 -b 2 -e 3`, and the SpliceAI files with `tabix -p vcf`, the
  command SpliceAI.pm:114-122 gives.
- It is recorded under `plugin_fixtures` with its seed, row counts, digests and
  tool versions, with the mitochondrial name and header names when given, and
  with the exon flank of a `loftee_gerp` table.

## `loftee_conservation_database.py`

Writes a corpus's synthetic conservation database for LoFTEE. Its arguments:

`--corpus <dir> --name <file> --seed N [--branch grch38] [--dir plugin_data] [--force]`

### Tables and rows

It writes the SQLite file the `master` branch opens under `conservation_file`
(LoF.pm:126), with the two tables that branch's statements read:

- `phylocsf_data` (LoF.pm:570)
- `gerp_exons` (gerp_dist.pl:129)

Their key columns are declared TEXT and INTEGER, so that the text the plugin
binds matches them. The rows follow these rules:

- There is one row per exon of the `json_cache`'s protein-coding transcripts,
  the exons numbered in the transcript's own order.
- Each value is a function of the seed, the table, the transcript's stable id
  and the exon number alone.
- Three `phylocsf_data` exons in eighteen and one `gerp_exons` exon in eight
  get no row.
- The other PhyloCSF rows fall evenly into the three outcomes the plugin tells
  apart (LoF.pm:293-298), with scores of at most three decimals.
- A GERP total has two decimals.

### Under `--branch grch38`

- The file holds those two tables unchanged and a third, `phylocsf_summary`.
- `phylocsf_summary` is the table the `grch38` branch queries by `exon`
  (LoF.pm:556 there).
- Its rows are drawn apart from those of `phylocsf_data`, in the same shares.
  A run on that layout that read another table would therefore write other
  items.

### Name and record

- The name carries `synthetic`.
- The branch, seed, row counts, digest and SQLite version are recorded under
  `plugin_fixtures`.

## `make_plugin_fixture.py`

Writes a corpus's synthetic data file for dbNSFP or dbscSNV, prepared for one
assembly as Ensembl VEP's plugin documents (dbNSFP.pm:62-74,
dbscSNV.pm:49-59). Its arguments:

`--layout dbnsfp|dbscsnv --assembly GRCh37|GRCh38 --seed N --vcf <variants.vcf> --reference <expected/default.txt.gz> --out <plugin_data/file.gz> [--provenance <provenance.json>] [--miss chr:pos]`

### Headers and indexes

| Layout | Header | GRCh37 file | GRCh38 file |
| ------ | ------ | ----------- | ----------- |
| dbNSFP | The generator's dbNSFP header: 458 names. | Indexed on columns 8 and 9. | Indexed on columns 1 and 2. |
| dbscSNV | The generator's dbscSNV header: 18 names, with no leading `#`. | Indexed on columns 1 and 2. | Indexed on columns 5 and 6. |

The other assembly's coordinate columns carry the position plus 100,000.

### Rows

In the dbNSFP fixture:

- The rows of the input's own allele carry the amino acid changes and
  transcripts the output shows, one row per change.
- A row is planted in `1:1008170-1082927` with two transcripts in every
  per-transcript column. That is the region the plugin reads to find the
  `;`-joined columns (dbNSFP.pm:162).

In the dbscSNV fixture, every line the generator writes ends in CRLF, which
dbscSNV.pm:191 strips.

### Spec and provenance

- `<file>.spec.json` records the layout, preparation, seed, input digests and
  row counts.
- `--provenance` records the fixture under `plugin_fixtures`.

## `maxentscan_fixture_matrices.py`

Writes a MaxEntScan matrix directory from a seed, in the layout the MaxEntScan
plugin reads (MaxEntScan.pm:104-105, 824-826).

- It writes `me2x5`, `splicemodels/splice5sequences` and
  `splicemodels/me2x3acc1..9`, with the line counts the plugin's hashing
  implies (MaxEntScan.pm:803-820, 851-859) and fabricated scores.
- Each number stands in a spelling drawn from the seed: its decimal or an
  exponent of either sign.
- The lines of `me2x5` stand between blanks.
- Files the plugin never opens stand beside the tables.

Its options:

| Option | What it does |
| ------ | ------------ |
| `--plain-lines` | Writes the bare decimals and the eleven tables alone. |
| `--whole-numbers` | Writes every number as a whole number, which Perl multiplies as an integer while a product fits 64 bits. Each 23-mer of `--boundary-kmers` stands at entries whose score prints another third decimal when that product is computed in doubles. |
| `--score` | Prints the plugin's `score5` or `score3` of a k-mer over a written directory. |
| `--check-kmers` | Refuses a directory whose k-mers or paired differences sit at a `%.3f` rounding boundary. |

## What the tests cover

### `test_cut_plugin_regions.py`

Tests for the cut on a hand-built contig, cache and bigWig.

### `test_plugin_score_fixtures.py`

Tests on hand-built inputs:

- the allele representation
- the rows per shape
- determinism
- the PrimateAI columns
- the mitochondrial contig's name
- the header names
- the CADD rows and headers
- the SpliceAI records, their symbols file and their other forms
- the lines written more than once and the copies whose scores are drawn again
- the two joined streams
- the LoFTEE GERP rows over a hand-built cache
- the written files and their records
- the refusals

### `test_loftee_conservation_database.py`

Tests on hand-built caches:

- the values per seed and row, their shares, decimals and zeros
- the transcripts and exons read
- the written tables, their declared types and the plugin's statements over
  them
- the provenance record
- the refusals

The file also tests:

- the `grch38` layout's third table under that branch's statement
- the committed file of each LoFTEE fixture corpus, the GRCh37 one's and the
  GRCh38 one's, against the rows its recorded seed gives

### `test_make_plugin_fixture.py`

Tests on hand-built inputs:

- the header order and preparation per layout
- the sites and output rows read
- the dbNSFP rows per amino acid change and the planted row
- the dbscSNV rows per assembly
- determinism
- the provenance record
- the data terms the help gives
- the refusals

### `test_maxentscan_fixture_matrices.py`

Tests for the generator:

- line counts
- value range
- the spellings of a line and the files beside the tables
- the shuffled 7-mer permutation
- determinism
- the digests
- the scoring arithmetic on hand-built tables
- the boundary guard
- the whole-number spelling
- Perl's multiply and divide over integers
- the boundary k-mers
