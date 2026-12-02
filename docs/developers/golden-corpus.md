# Golden corpora and output parity

What a golden corpus under `tests/golden/` holds, how its manifest describes each run, and how to add a corpus for a release or assembly.

A golden corpus is a small set of input records stored with Ensembl VEP's output for them. The golden tests annotate the same records with vep-rs and compare the two outputs.

## Run the tests

```sh
cargo test -p vep-cli --test golden --test format_parity
```

The command annotates each corpus once per run and compares every column of every format. The Parquet round trip reads the file back through the `parquet` crate, with no other tool. A failure lists every mismatch grouped by column and consequence set.

## What a corpus holds

`tests/golden/<release>/<assembly>/` holds, per Ensembl release and assembly:

- a corpus of input records covering every consequence-set combination observed on the benchmark datasets;
- Ensembl VEP's output for them in all four formats (`expected/`, gzipped);
- a pruned JSON cache that reproduces vep-rs's full-cache output on those records;
- a `manifest.json` that describes the records and every run over them.

The subcommands this page names (`select`, `classify`, `check`, `identifiers`, `covers` and `flag-set`) are those of `vep-golden-corpus`, the tool that builds a corpus. Its [README](../../tools/vep-golden-corpus/README.md) states the tool's contract, and `vep-golden-corpus <subcommand> --help` lists a subcommand's options with their defaults.

## The manifest

`manifest.json` lists:

- the exemplars per combination, an exemplar being a record kept as an example of one combination;
- the consequence keys whose terms are documented to differ;
- `covers`, the parity-matrix rows the corpus exercises;
- `flag_sets`, the further runs of the same records under other flags;
- `masks`, the mask classes applied to every run of the corpus before the comparison.

`covers` is written by `select --covers` or `covers --add`. `covers --add`, `flag-set --covers` and `select --matrix` refuse a name that is not a row of `tests/parity/matrix.tsv`.

## Flag sets

Each entry under `flag_sets` carries its own `flags`, input, formats, expected directory and `covers`. It may also carry:

- `unordered`, when Ensembl VEP emits the record's rows in hash order;
- `perl_mode` (`database`), when its reference came from Ensembl VEP connected to a database rather than reading the cache, so its default and tab headers compare by their column descriptions alone (`flag-set`, `flag-set --perl-mode`);
- `perl_mode` (`gtf`, `gff`), when Ensembl VEP read its transcripts from the file given to `--gtf` or `--gff` while vep-rs reads the cache `vep-cache-builder` built from that file. The headers compare the same way, and the source's `SOURCE` column and header lines, which no cache carries, are set aside.

A manifest may name its own run's `perl_mode` the same way, and a flag set naming none inherits it.

A word of `flags` may name a file in one of three ways:

- `{corpus}` stands for the corpus directory, so a flag names a file beside the manifest, such as the `--custom` sources `scripts/golden/make_custom_fixtures.py` writes under `custom/`. Both engines read the same file: vep-rs the directory itself, Ensembl VEP a read-only mount of it.
- A relative path names a corpus file, as in `file=data/scores.tsv.gz`, since both engines run in the corpus directory. A plugin whose header text repeats the path it was given then writes the same header line on both sides.
- `{generated}` stands for the directory the manifest's `generated` block writes before the run through `python3`. The block names its `command` and the `sha256` of every file it writes. It serves a fixture a corpus reproduces from a seed instead of committing, such as the MaxEntScan matrices `scripts/fixtures/maxentscan_fixture_matrices.py` writes.

## Masks

`masks` lists the mask classes applied to every run of the corpus before the comparison. The first two:

- `regulatory_feature_rows` sets aside the reference's `RegulatoryFeature` and `MotifFeature` rows. It is for a corpus run under `--regulatory` or `--everything` against a cache converted without its regulatory tree, where vep-rs writes none.
- `order_only` compares the `DOMAINS`, `FREQS`, `ZYG` and `NearestExonJB` items and the `CLIN_SIG` lists of both sides as multisets, and the `5UTR_annotation` groups by their pairs. It is for a native cache that lists a transcript's protein features in another order than the Ensembl cache. It is also for the orders Ensembl VEP prints from a hash: the samples of `--individual_zyg`, the exon items of NearestExonJB, the pairs of UTRAnnotator and the `CLIN_SIG` lists.

`tools/vep-formats-compare --masks` applies the same two classes, its `order_only` over the same columns.

Three further classes give `classify` nothing to apply and belong to the golden harness:

- `unloaded_module_plugin` sets aside the reference's warnings about a plugin module vep-rs cannot load;
- `conservation_short_name_spelling` reads the reference's `phlyoP<N>way` key as `phyloP<N>way`;
- `pc_description_text` reads the reference's `PC` header line with vep-rs's description.

The comparator applies the last two as well; both are on the [intended divergences](../intended-divergences.md) page.

The list follows four rules:

- A flag set may carry its own `masks` for its run alone, kept when `flag-set` rewrites the set's entry.
- The list is written into the manifest by hand: no `select` option writes it, and `select` keeps it when it regenerates the corpus.
- Every subcommand refuses a class outside `MASK_CLASSES`: those five and the classes of the corrected behaviours, each on the intended divergences page. The golden harness and the format comparator carry the same list.
- `classify` applies the regulatory class to the reference and compares `DOMAINS`, `FREQS` and `ZYG` as multisets under `order_only`. The harness and the format comparator read `NearestExonJB`, `CLIN_SIG` and the `5UTR_annotation` groups that way as well.

## Records the reference dropped

- A record Ensembl VEP dropped before annotation carries `reference_warning`: VEP's reason, from its warnings file, recorded when the corpus is built. `classify` writes `reference_rows` 0 on it and classes the keys only vep-rs emits for it `reference_skipped_record`. That is the one class under which the harness accepts a record-level VCF line or JSON object with no reference counterpart.
- A record Ensembl VEP's frequency filter dropped (`--check_frequency`, `--filter_common`) carries no warning: `classify` reads one neither engine wrote a row for as rowless by the run's nature.

## Warnings about the whole run

A manifest may also carry `reference_warnings`, the texts Ensembl VEP wrote to its warnings file about the run rather than about one record (the notice a `<CNV:TR>` record draws without a FASTA, for one). The harness expects them in the run's warnings file beside the numbered reasons.

- A flag set may carry its own list for its run alone; one without inherits the manifest's.
- Like `masks`, the list is written by hand, kept by `select` and by a `flag-set` rewrite of the set, and refused by `vep-golden-corpus` and the golden tests alike when a text is empty.

## Statistics reports

A `runs` entry that passes `--stats_text` may expect a `stats_file`. It is Ensembl VEP's statistics report for the same records (`expected/<format>.summary.log`), which the harness compares with the run's as `tools/vep-stats-compare` does, its rules for the two documented differences excepted: the volatile rows by key alone, the paths masked, every chart section as a set.

## Add a release or assembly

Run the generator where the VEP reference outputs, their inputs and the JSON cache are:

```sh
cargo build --release --locked \
    --manifest-path tools/vep-golden-corpus/Cargo.toml
tools/vep-golden-corpus/target/release/vep-golden-corpus select
scripts/golden/prune_json_cache.py --gzip --drop sorted_exons \
    --drop protein_features --drop protein_function_predictions \
    --perl-info <cache>/info.txt
scripts/concordance/generate_reference_output.sh --corpus <dir> \
    --perl-cache-dir <perl cache>
tools/vep-golden-corpus/target/release/vep-golden-corpus identifiers <dir>
tools/vep-golden-corpus/target/release/vep-golden-corpus classify
```

After the build, the commands:

1. select the exemplars;
2. prune the cache;
3. write the four expected outputs with `generate_reference_output.sh --corpus`;
4. replace identifiers under restricted redistribution terms in the stored files;
5. classify against the pinned vep-rs binary.

Commit the new directory; older directories stay until their release is dropped.

- **Identifiers.** `vep-golden-corpus identifiers <dir>` replaces an identifier under restricted redistribution terms that a source record or the annotation's cache brought into a stored file with the fabricated one of the same shape, and records the changed digests in `provenance.json` again. `select` does the same to every record it keeps, and `check` refuses a corpus in which it reads one in any other form.
- **Reference outputs.** `generate_reference_output.sh --corpus` runs one Ensembl VEP container per format from the manifest's `assembly`, `flags` and `fasta`. It records the image digest, the vep command and the expected files' sha256 in `provenance.json` for you, and `--force` regenerates an existing corpus.
- **Regulatory rows.** A manifest listing `regulatory_feature_rows` under `masks` has its reference's `RegulatoryFeature` and `MotifFeature` rows left out of the classification, as the golden test leaves them out of the comparison.
- **Per-sample flags.** A corpus for Ensembl VEP's per-sample flags (`--individual`, `--individual_zyg`, `--process_ref_homs`) is selected with `--keep-samples N`. It keeps `FORMAT` and the first N sample columns and adds records until every genotype class those samples show in the source has exemplars (`check` refuses a corpus missing one). A class the corpus must carry whether or not the source shows it is named with `--require-genotype-class`, which `select` and `check` both enforce.
- **Chosen records.** `--include sid=name` carries the record of dataset `sid` that `name` names, by its ID or by Ensembl VEP's auto-name, whatever the sampling chooses. `--keep-records` keeps every record of the manifest being regenerated.
- **Size.** Each corpus must stay under 15 MB on disk (`each_corpus_fits_its_size_budget`), every flag set's expected directory included. Prefer narrower exemplars (`--max-span`) and, with `select --cache <json cache>`, the exemplars whose transcripts add the fewest bytes to the pruned cache, over a larger cache.
