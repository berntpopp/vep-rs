# vep-fasta

Indexed random access into a reference genome FASTA for vep-rs, a Rust reimplementation of the Ensembl Variant Effect Predictor (VEP).

The `vep` binary (`vep-cli`) opens the file named by `--fasta` (or chosen through `--fasta_dir`, or found in the cache directory) through this crate. It shares one handle with `vep-effects` and the built-in plugins of `vep-builtins`. `vep-cache-builder` opens the genome named by `--genome-fasta` the same way.

A read returns bases in upper case, or in the file's case from `sequence_as_written`. It returns `None` when the contig or the position is not in the index.

## Use it

A caller opens the genome once and queries it by contig name and 1-based position:

```rust
use vep_fasta::{FastaStorageMode, IndexedFasta};

fn main() -> Result<(), vep_fasta::FastaError> {
    // Expects Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz.fai and .gzi
    // beside the FASTA, as samtools faidx writes them for a bgzipped file.
    let fasta = IndexedFasta::from_path_with_storage(
        "Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz",
        FastaStorageMode::Mmap,
    )?;
    // Coordinates are 1-based; "1" and "chr1" name the same contig.
    let base = fasta.base("1", 1_000_000).map(char::from);
    let window = fasta
        .sequence("chr1", 999_996, 1_000_004)
        .map(|bases| String::from_utf8_lossy(&bases).into_owned());
    println!("{base:?} {window:?}");
    Ok(())
}
```

### Share one handle across threads

`IndexedFasta` has three `&mut self` calls, `add_synonyms`, `set_assembly` and `keep_grch37_mitochondrial_pairs_apart`, made before the handle is shared. After them it is immutable and holds a `memmap2::Mmap` (of the plain or the compressed bytes) or an `Arc<[u8]>`. Callers therefore share one handle across threads behind an `Arc`.

The `vep` binary shares its handle this way:

1. It opens the FASTA once.
2. It adds the cache's synonyms.
3. It arms the run's assembly.
4. It hands the same `Arc` to the effects engine and to the built-in plugins that read the reference (LoFTEE, MaxEntScan and UTRAnnotator).

The memory-mapped mode requires that the file is not modified while the handle is alive.

### Build and test

```bash
cargo build -p vep-fasta
cargo test -p vep-fasta
```

[CONTRIBUTING.md](../../CONTRIBUTING.md) has the workspace-wide build, lint and test commands. [What the unit tests check](#what-the-unit-tests-check) describes the tests of this crate.

## Modules

| Module | Role | Holds |
| --- | --- | --- |
| `src/lib.rs` | The reader | `FastaError`, `FastaStorageMode` and `IndexedFasta`; the pseudoautosomal tables `Par` and `pars_for_assembly`; the private `FaiRecord`, `FastaStorage`, `BgzfStorage` and `RazfStorage` types and the per-thread block cache; the encoding sniff `encoding_of`; the `.fai` loader `load_fai`; the alias generator `contig_aliases` and the map `built_in_spellings` builds from it; the directory scans `indexed_fasta_files`, `first_indexed_fasta` and `fasta_dir_match`; the unit tests |
| `src/index.rs` | The index writers | `index_if_missing` and `open_indexed`, with the lock file and the leftover-lock clean-up; `write_fai` and its line counter `fai_records`; `write_gzi`, a walk of the block headers and trailers; `write_new`, which writes a file under a name of its own and renames it into place; the unit tests |

## Public API

The tables group the public items by what a caller does with them.

### Open a handle

| Item | Role |
| --- | --- |
| `IndexedFasta::from_path(path)` | Opens `path` with its sibling `<path>.fai` (and `<path>.gzi` for a BGZF file), or every indexed FASTA of a directory. The storage mode comes from `VEP_FASTA_STORAGE`, memory-mapped when the variable is unset |
| `IndexedFasta::from_path_mmap(path)` | Same, forcing the memory-mapped storage (blocks inflated on demand for a BGZF file) |
| `IndexedFasta::from_path_in_memory(path)` | Same, reading the whole file, inflated, into owned memory |
| `IndexedFasta::from_path_with_storage(path, mode)` | Same, with an explicit `FastaStorageMode` |

### Read bases

| Item | Role |
| --- | --- |
| `IndexedFasta::base(chr, pos)` | One reference base at a 1-based position, as `Option<u8>` |
| `IndexedFasta::sequence(chr, start, end)` | The bases of a 1-based inclusive range, as `Option<Vec<u8>>`. It makes one contig lookup and one span read for the whole range, or one span per piece (the bases before the region, the region's from `X`, the bases after) for a `Y` read the pseudoautosomal redirect splits |
| `IndexedFasta::sequence_as_written(chr, start, end)` | `sequence` with every base in the case the file spells it, for a file whose case carries meaning: an ancestral-sequence FASTA marks a low-confidence call in lower case |

### Set the assembly and the synonyms

| Item | Role |
| --- | --- |
| `IndexedFasta::set_assembly(assembly)` | Arms the pseudoautosomal redirect of `GRCh37` or `GRCh38` (any other name arms nothing): a `base` or `sequence` read on the record `Y` inside a region is served from `X`, `N` when the FASTA has no `X`. On `GRCh37` it also applies `keep_grch37_mitochondrial_pairs_apart` |
| `IndexedFasta::keep_grch37_mitochondrial_pairs_apart()` | Keeps the two pairs of GRCh37 mitochondrial names apart, by the rules of [The GRCh37 mitochondrial pairs](#the-grch37-mitochondrial-pairs). For a FASTA of a GRCh37 run that is not its reference, the call arms no redirect |
| `IndexedFasta::add_synonyms(synonyms)` | Registers, for each record, the names a `vep_core` `ChromosomeSynonyms` table gives it, so a FASTA named by accession is read under the cache's chromosome names. A record's own name and a spelling the handle builds in win over a synonym, and of two records a table gives one synonym the first by name is read |

### Look up records

| Item | Role |
| --- | --- |
| `IndexedFasta::record_name(chr)` | The name the FASTA gives the record `chr` reaches, by its own name, a `chr` spelling or a synonym; `None` when it reaches none |
| `IndexedFasta::sequence_length(chr)` | The number of bases of the record `chr` reaches, as its `.fai` line states it; `None` when it reaches none |
| `IndexedFasta::mitochondrial_record_of_another_sequence(name)` | On a handle whose mitochondrial pairs are kept apart, the name and the number of bases of the record that `chrM` or `M`, in any letter case, reaches, when that number is not `GRCH37_MITOCHONDRIAL_LENGTH`. [The GRCh37 mitochondrial pairs](#the-grch37-mitochondrial-pairs) says what that record is and when the call gives `None` |
| `IndexedFasta::record_names()` | The records' names in `.fai` order, a directory's files in the order of `files()` |
| `IndexedFasta::sequence_names()` | Every record's name, as its `.fai` line spells it, sorted by byte |
| `IndexedFasta::records()` | Every record's name with the number of bases its `.fai` line states, in the order of `sequence_names()`: the chromosome lengths Ensembl VEP reads from a FASTA for its run statistics |

### Inspect the handle

| Item | Role |
| --- | --- |
| `IndexedFasta::fasta_path()` | The path the handle was opened from, a file or a directory, for log lines |
| `IndexedFasta::files()` | The FASTA files the handle reads, by name: one for a file, every indexed one for a directory |
| `IndexedFasta::storage_mode()` | Which `FastaStorageMode` the handle uses |
| `IndexedFasta::corruption()` | The `FastaError` a compressed file's reads have earned, if any: a BGZF block that did not inflate as its `.gzi` says, or a RAZF block that did not inflate to its length. The `vep` binary checks it when its reads are done and ends the run with that error |

### Write the indexes

| Item | Role |
| --- | --- |
| `index::index_if_missing(fasta)` | Writes the indexes the FASTA file lacks beside it, the `.fai` and, for a BGZF file, the `.gzi`. [Missing indexes](#missing-indexes) gives the rules of its lock and the files it leaves as they are |
| `index::open_indexed(fasta)` | `index_if_missing`, then `IndexedFasta::from_path`. An index another run removed in between is written again and the file opened again, up to 32 times in all, so runs that index one file at once each read it or end with a refusal of their own |
| `index::write_fai(fasta)` | Writes `<fasta>.fai` for a plain or BGZF FASTA, byte for byte the file `samtools faidx` writes; a layout no index describes is refused with the line or the sequence at fault where there is one |
| `index::write_gzi(fasta)` | Writes `<fasta>.gzi` for a BGZF file from its block headers and trailers, byte for byte the file `samtools faidx` writes: every block that holds data but the first of them |

### Scan a directory

| Item | Role |
| --- | --- |
| `indexed_fasta_files(dir)` | The indexed `.fa` and `.fa.gz` files of a directory, by name |
| `first_indexed_fasta(dir)` | The first of those: what a cache directory without `--fasta` offers as the reference |
| `unindexed_fasta_files(dir)` | The `.fa` and `.fa.gz` files of a directory that `indexed_fasta_files` passes over, by name, each with the refusal `IndexedFasta::from_path` gives it: the index it lacks, or that it is gzip and not BGZF |
| `fasta_dir_match(dir, species, assembly)` | The file `--fasta_dir` selects: among the `.fa` and `.fa.gz` files whose names carry the species and, when one is given, the assembly, case-insensitively, the first by preference for `toplevel`, then for `.gz`, then by name. `Ok(None)` when none qualifies, `Err` when the directory cannot be read |

### Types and constants

| Item | Role |
| --- | --- |
| `Par`, `pars_for_assembly(assembly)` | A pseudoautosomal region of `Y` (`start`, `end`, and the `adj` added to reach `X`) and the table of an assembly, Ensembl VEP's `%PARS` |
| `FastaStorageMode` | `Mmap` (file-backed pages, lower resident memory, page faults possible at query time) or `Memory` (owned heap bytes, no file reads after opening). `FromStr` accepts `mmap`, `map`, `mapped`, `memory`, `mem`, `ram` and `owned`, case-insensitively |
| `FastaError` | Each message is the text the `vep` binary prints after `ERROR: [fasta] ` when it refuses the run's FASTA. [What `FastaError` reports](#what-fastaerror-reports) lists the cases and the rule for a `match` on the type |
| `MAX_LINE_BYTES` | The longest `.fai` line read, 64 MiB; a longer line is reported as an invalid index line |

### The GRCh37 mitochondrial pairs

On GRCh37 `MT` and `chrMT` name the assembly's mitochondrial sequence, of `GRCH37_MITOCHONDRIAL_LENGTH` bases, and `chrM` and `M` another one. After `keep_grch37_mitochondrial_pairs_apart` these rules hold:

- A record under one pair is reached under the other through the handle's own spellings only when it has that length.
- A record of another length takes a synonym `add_synonyms` registers, before the call or after it, from a name of its own pair alone.
- Where the FASTA holds a record under each pair, `MT` reads the one of that length, `chrMT` before `chrM` where both have it, in whichever order the index lists them.

`mitochondrial_record_of_another_sequence` reports the record that `chrM` or `M` reaches when its number of bases is not `GRCH37_MITOCHONDRIAL_LENGTH`. That record is the mitochondrial sequence of the UCSC hg19 naming, on which an input record written under such a name lies. The call gives `None` for any other name, for a record of the assembly's length and on any other handle.

### What `FastaError` reports

A `FastaError` is one of these:

- A missing FASTA, `.fai` or `.gzi`
- A gzip file that is neither BGZF nor RAZF
- A RAZF file whose header, index or first block does not read, with the first thing found wrong
- A `.gzi` that does not describe the file beside it, with the first disagreement named when the open finds it and no block named when a read does
- A BGZF block that declares more uncompressed bytes than a block holds, with its byte offset
- A directory without an indexed FASTA, or whose files name one sequence twice
- An open, map or read failure naming the file
- A failure to write an index, naming the index
- A malformed `.fai` line, reported with its line number
- A `.fai` that lists one sequence twice
- A `.fai` record naming more bases than the file holds, with their count
- An unrecognised `VEP_FASTA_STORAGE` value, or a string the `FromStr` of `FastaStorageMode` refuses, reported as one
- A lock file that cannot be written beside a FASTA without an index, in Ensembl VEP's words, then the cause and the two ways on
- A FASTA that cannot be indexed, with the line, the sequence or the block at fault where the message names one

The type is `non_exhaustive`: a `match` on it outside the crate needs a wildcard arm.

## How it works

### One read, step by step

A query such as `fasta.sequence("chr1", 2, 5)` enters `IndexedFasta::sequence` and goes through these steps:

1. **Range check.** `IndexedFasta::sequence` checks the range: `start` at least 1, `end` not before `start`.
2. **Contig lookup.** It resolves the contig through `record`: an exact match in the `.fai` record map first, then a case-insensitive alias lookup. The lookup yields the record with the name the FASTA gives it. [Contig aliases](#contig-aliases) gives the spellings the alias lookup maps.
3. **Pseudoautosomal redirect.** This step applies when that name is `Y`, the handle was armed with `set_assembly("GRCh37")` or `set_assembly("GRCh38")`, and the range overlaps one of the assembly's pseudoautosomal regions (`pars_for_assembly`). The bases of the region are read from the record `X` at the region's offset and the bases outside it from `Y`, as Ensembl VEP's reference reader serves a `Y` read.
4. **Index record.** The matched `FaiRecord` holds the four numbers of a `samtools faidx` line: sequence length, byte offset of the first base, bases per line, bytes per line including the line terminator.
5. **One span.** The byte offsets of the first and last base bound one span of the uncompressed file. Each offset is `offset + (pos - 1) / line_bases * line_width + (pos - 1) % line_bases`. The crate reads that span from the storage. It drops every byte inside it that is no printing character (the line ends, and white space before one) and upper-cases the rest, so no FASTA line is parsed at query time.
6. **Result.** A span whose base count disagrees with the index, or that runs past the end of the data, turns the whole result into `None`. Otherwise the caller receives `Some(b"CACA")`.

### Contig aliases

The case-insensitive alias lookup maps:

- `chr1` to `1` (or `1` to `chr1`)
- the four spellings of the mitochondrial contig (`MT`, `M`, `chrM`, `chrMT`) to the one the index carries
- where the index carries two, a spelling to the record of the spelling's own pair (`MT` with `chrMT`, `M` with `chrM`), whichever is listed first

### The index format

The index is the format `samtools faidx` writes: one line per contig, five or more tab-separated fields, of which the crate reads the first five. For a bgzipped file the offsets are those of the uncompressed sequence, as `samtools faidx` writes them. The `.gzi` beside that file is the one `bgzip -r` or `samtools faidx` writes.

```text
name	length	offset	line_bases	line_width
1	6	3	6	7
```

Blank lines are skipped. A line with fewer than five fields, a non-numeric field or zero bases per line is reported as `FastaError::InvalidFaiLine` with its line number.

### Storage

The storage is one of four. A plain FASTA is memory-mapped (the default) or read into owned memory (`VEP_FASTA_STORAGE=memory`). A FASTA compressed with `bgzip` is mapped compressed, as [BGZF files](#bgzf-files) describes. A FASTA compressed with `razip`, the RAZF container of samtools 0.1, is mapped compressed as well and needs its `.fai` alone, as [RAZF files](#razf-files) describes.

### BGZF files

A read of the mapped file works as follows:

- The `.gzi` index names the block holding an uncompressed offset. The index holds the compressed and uncompressed offset of every block that holds data after the first of them.
- The crate inflates that one block of at most 64 KiB with `noodles-bgzf`.
- Each thread keeps the sixteen blocks it inflated last, since a transcript's exons and its variants' bases sit in a handful of blocks that queries revisit.

In the `memory` mode the whole file is inflated once instead.

When a BGZF file is opened its `.gzi` is checked against the block layout the file itself gives. One pass reads the header and the stored uncompressed size of every block. Each index entry must sit where the block before it ends, past any block that holds no data (the end-of-file block of a BGZF file another was joined to has no entry). So an index of another file, or of an earlier compression of the same sequence, is refused.

A block that declares more than 64 KiB of uncompressed bytes is refused at open as malformed. A block that later inflates to a length the index does not give it is reported once and reads as `None`.

### RAZF files

A read of the mapped file works as follows:

- The index at the file's end gives the compressed offset of every block of 32,768 uncompressed bytes.
- The crate inflates the one block a read needs with `flate2`.
- The blocks share the per-thread cache.

In the `memory` mode every block is inflated once and the gzip checksum is checked.

When a RAZF file is opened its header, its closing lengths and its index must agree with the file's length and its first block must inflate, or the file is refused. A block that later fails to inflate to its length is reported once and reads as `None`.

### How the encoding is read

The encoding is read from the file's first bytes, not its name:

- A gzip member whose extra field is exactly the `BC` subfield of the BGZF specification is BGZF.
- One whose extra field starts with `RAZF` is RAZF.
- Any other gzip stream is refused, since its `.fai` offsets cannot be reached without inflating the whole file.

### Missing indexes

A file given without its indexes gets them from `index::index_if_missing`. It writes the `.fai` and, for a BGZF file, the `.gzi` beside it as `samtools faidx` writes them, under a `<fasta>.vep.lock` file as Ensembl VEP's reader does. A directory, a gzip file that is not BGZF, a RAZF file and a file with both indexes are left as they are.

The lock follows these rules:

- It is written when none of `.fai`, `.index` and `.gzi` is there.
- A lock found beside the file removes the indexes there first, before they are written again.
- No removal that fails ends a run.
- A file that cannot be indexed is left with no lock beside it but one that could not be removed or is another run's.

The `.fai` is counted as htslib's `fai_build_core` counts it: a sequence's bases are its printing characters and a line's bytes every byte through its line feed. So:

- white space ending a line is no base
- blank lines may follow a sequence
- a name given twice keeps its first sequence

Each index is written into a file of its own name, `<index>.<token>.tmp`, and renamed into place, so no reader sees part of one.

`vep-cache-builder` writes the two indexes of the genome FASTA it installs with `index::write_fai` and `index::write_gzi`.

### Runs that meet on one file

`vep` opens a single file through `index::open_indexed`, which writes the missing indexes, opens the file, and does both again when a run started meanwhile removed an index. Runs that meet on one file wait for no lock, and each reads it or ends with a refusal of its own.

### A directory as the reference

A directory given as the path is read whole. Every FASTA in it that has its indexes (a `.fa` with its `.fai`, or a `.fa.gz` with its `.fai` and `.gzi`) is opened and the sequences are served together, so a directory of one file per chromosome is one reference. Two files naming the same sequence are refused.

## What the unit tests check

The unit tests write small FASTA files into a temporary directory: plain, BGZF-compressed in several blocks and RAZF-compressed across block boundaries, with the indexes of each. They check:

- base lookup
- the `chr` alias
- that the in-memory and memory-mapped modes return the same bases
- that the compressed file reads as the plain one across block boundaries
- the refusals: a plain gzip, a truncated RAZF file, a missing index, an index of another compression of the file, an empty or shifted index, a sequence named in two files of a directory
- that a `.fai` naming more bases than the file holds is refused when the file opens
- the directory read as a whole
- the `--fasta_dir` preference order
- that a synonym table reaches a record under the cache's name
- the pseudoautosomal redirect:
  - the tables are Ensembl VEP's
  - a `Y` read under the armed assembly comes from `X` (from `Y` for the bases outside the region, as `N` when the FASTA has no `X`)
  - an unarmed handle or a `chrY` record reads as written

## Related

### Dependent crates

Crates that depend on this one, and what they read:

| Crate | Use |
| --- | --- |
| [vep-cli](../vep-cli/README.md) | Opens the run's FASTA, refuses `--hgvs`, `--hgvsg` and `--shift_3prime 1` without one, and shares the handle with the crates below |
| [vep-effects](../vep-effects/README.md) | Reads single bases to walk an indel to its 3'-most position, and sequence ranges for Human Genome Variation Society (HGVS) notation and the untranslated regions of a transcript |
| [vep-builtins](../vep-builtins/README.md), the LoFTEE plugin | Reads the splice-site dinucleotides of an intron, a nine-base window around a splice-acceptor variant covering one reference base, and the ancestral base from its own `human_ancestor_fa` file |
| [vep-builtins](../vep-builtins/README.md), MaxEntScan | Reads the windows at the transcript's splice sites and around the variant that it scores |
| [vep-builtins](../vep-builtins/README.md), UTRAnnotator | Reads the 5' untranslated region and the coding sequence it splices the allele into |
| [vep-builtins](../vep-builtins/README.md), AncestralAllele | Opens its own ancestral-sequence FASTA and reads the variant's span as the file spells it |
| [vep-cache-builder](../vep-cache-builder/README.md) | Reads each exon of a coding transcript from the `--genome-fasta` genome and splices them into the transcript sequence from which its translateable sequence and untranslated regions are cut |

### Crates this one uses

`vep-fasta` itself uses `memmap2`, `noodles` (its `bgzf` module), `flate2` (the RAZF blocks), `thiserror`, `tracing` and `vep-core` (the `ChromosomeSynonyms` table `add_synonyms` reads). It uses `tracing` for the report of a BGZF block that does not inflate as its `.gzi` says and the report of a RAZF block that does not inflate to its length. It also uses `tracing` for the debug line that a file is being indexed and the warning of a sequence name a file gives again.

### Documentation

- [docs/cli/cache-species-runtime.md](../../docs/cli/cache-species-runtime.md): the `--fasta`, `--fasta_dir`, `--no_fasta` and `--shift_3prime` flags.
- [docs/cli/compatibility.md](../../docs/cli/compatibility.md): the `VEP_FASTA_STORAGE` variable.
- [docs/cache-setup.md](../../docs/cache-setup.md): the reference FASTA section (formats, directories, the HGVS refusal) and the `--genome-fasta` input of `vep-cache-builder`.
- [docs/plugins/transcript-model.md](../../docs/plugins/transcript-model.md): what the MaxEntScan and UTRAnnotator plugins read from `--fasta`.
- [docs/plugins/loftee.md](../../docs/plugins/loftee.md): the LoFTEE splice motifs read from `--fasta` and the ancestral base from `human_ancestor_fa`.
- [docs/plugins/ancestral-allele.md](../../docs/plugins/ancestral-allele.md): the ancestral-sequence FASTA the AncestralAllele plugin reads in the case the file gives.
- [Root README](../../README.md): the Crates table, one row per crate.
