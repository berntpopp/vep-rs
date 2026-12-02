# Contributing to vep-rs

How to contribute to vep-rs, a Rust reimplementation of Ensembl VEP: building and testing, concordance checks, signed commits and pull requests.

## Building and Testing

```bash
# Build a release binary (target/release/vep)
cargo build --release

# Run every test (the per-crate test counts are in
# manuscript/data/code_metrics.csv)
cargo test --workspace --locked

# Lint (CI enforces -D warnings; the feature brings in the bench_plugins binary)
cargo clippy --workspace --features vep-cli/bench -- -D warnings

# Check formatting
cargo fmt --all -- --check

# Build the API documentation as CI does, with rustdoc's warnings denied
scripts/check_api_docs.sh workspace
```

For faster iteration during development:

```bash
# Consequence changes
cargo test -p vep-effects consequences && cargo test -p vep-cli

# Plugin changes
cargo test -p vep-builtins
```

## Pre-Commit Hooks

The repo includes a `.pre-commit-config.yaml` that runs `cargo fmt` and `cargo clippy` before each commit. Install with:

```bash
pre-commit install
```

## Concordance Testing

Concordance testing compares vep-rs output against Ensembl VEP release 116.3 (`ensemblorg/ensembl-vep:release_116.3`, the image `run_concordance.sh` pins; `--perl-vep-docker-image` selects another) to verify semantic parity. Requires Docker and an Ensembl VEP cache of that release.

```bash
scripts/concordance/run_concordance.sh --mode smoke --smoke-variants 5000 \
    --perl-cache-dir /path/to/vep_cache --json-cache-dir /path/to/json_cache \
    --fasta /path/to/Homo_sapiens.GRCh37.75.dna.primary_assembly.fa
```

`--perl-cache-dir` (the directory above `homo_sapiens/`), `--json-cache-dir` and `--fasta` (or an explicit `--no-fasta`) are required; the harness exits before annotating without them. [scripts/concordance/README.md](scripts/concordance/README.md) covers the harness's other modes and what it writes.

When a release moves the Ensembl VEP reference:

- every entry of `docs/intended-divergences.md` is run again on the new release with `tools/vep-divergence-reevaluate`;
- an entry the release closes is retired with that release's number;
- the page's `Verified against` column names the release last run.

The data tree and the measurement entrypoint behind the published concordance figures are in [scripts/README.md](scripts/README.md#reproducing-the-published-concordance).

## Golden corpora and output parity

```bash
cargo test -p vep-cli --test golden --test format_parity
```

`tests/golden/<release>/<assembly>/` holds, per Ensembl release and assembly, a corpus of input records, Ensembl VEP's output for them in all four formats and a pruned JSON cache. The command annotates each corpus once per run and compares every column of every format. [Golden corpora and output parity](docs/developers/golden-corpus.md) covers the corpus manifest, its masks, the size budget and how to add a release or assembly.

## Sign your commits

Every commit must carry a `Signed-off-by` trailer. Pass `-s` to `git commit`, which appends `Signed-off-by: Your Name <your.email@example.com>` from your git identity:

```bash
git commit -s -m "Add CADD plugin support"
```

The sign-off asserts, under the [Developer Certificate of Origin](https://developercertificate.org), that you have the right to submit the code under this project's Apache-2.0 license. A `DCO` workflow (`.github/workflows/dco.yml`) checks every commit of a pull request for the trailer and fails the check if one is missing.

- **Before the branch is pushed.** Add a missing sign-off with `git commit --amend -s` for the last commit or `git rebase --signoff origin/main` for several.
- **After it is pushed.** A pushed branch with an unsigned commit is signed the same way on a new branch and opened as a new pull request. Never rebase or force-push a pushed branch, since maintainers may push fixes onto it.
- **Bringing `main` in.** Use `git fetch origin && git merge --signoff origin/main`. From a fork clone, add this repository as the `upstream` remote, then `git fetch upstream && git merge --signoff upstream/main`.

**Declare the model.** One commit of every pull request also declares the model that wrote the change, as a second trailer beside the sign-off; the squash merge carries both trailers onto `main`. The declaration takes one of two forms. The first names the model, any vendor's model the same way: the first line below is the one a coding tool appends by default and the second is its pattern. The second form, the last line, is for a change written without a model:

```text
Co-Authored-By: Claude Fable 5.1 <noreply@anthropic.com>
Co-Authored-By: <model name> <the vendor's noreply address>
Co-Authored-By: No LLM
```

The admission check reads a `Co-Authored-By` line as the declaration only when its name is `No LLM`, or when it ends in an address whose mailbox is `noreply` or `no-reply` on a domain other than `users.noreply.github.com`, where every address is a GitHub account's. Every other such line credits a co-author and declares nothing.

## Branch and Commit Conventions

- Create feature branches off `main`.
- Write commit messages in imperative mood, focusing on what and why ("Add CADD plugin support", not "Added some plugin stuff").
- Keep the summary line under 72 characters.

## Changelog entries

`CHANGELOG.md` follows Keep a Changelog. A pull request states its entry in a file of its own under `changelog.d/` and leaves `CHANGELOG.md` as `main` has it. [changelog.d/README.md](changelog.d/README.md) gives the file's shape and the entry's grammar: one line for each user-visible change, under its kind, with no pull request number. A release assembles the files into its section by kind and area and adds each entry's number (`scripts/ci/changelog_entries.py`).

Refactors, CI and dependency bumps appear only when behaviour changes; the admission check asks every crate code or manifest change for an entry file, and a maintainer's `admission-override` label holds the close for a refactor.

## Pull Requests

Before submitting a PR:

1. All CI checks pass on the toolchain `.github/workflows/ci.yml` pins:
   - The workspace runs `cargo test --workspace --locked`, `cargo clippy --workspace --features vep-cli/bench -- -D warnings`, `cargo fmt --all -- --check` and `scripts/check_api_docs.sh workspace`.
   - Each tool under `tools/`, its own Cargo root, runs them with `--manifest-path`, the last as `scripts/check_api_docs.sh tools`.
   - The Python tests under `scripts/` run with `python3 -m pytest -q <file>` after the Comparator Tests job's `pip install` line.
   - The Advisory Reachability job runs `scripts/check_advisory_reachability.sh` on the workspace's `Cargo.lock`. It fails on an advisory reachable from the `vep` binary unless `scripts/advisory-reachability-allow.txt` holds an unexpired entry for it.
   - The same job runs `cargo audit --deny warnings --file tools/<name>/Cargo.lock` on each tool's whole lockfile. It fails on any advisory but an allowlisted one its row names with `--ignore`.
2. Add tests for new features or defect fixes; the admission check below asks for a test change beside every code change. A test added to a file under `scripts/` raises that file's collected-count floor in `ci.yml`: name the new count under Verification for a maintainer to set.
3. Update the affected page under `docs/`. [Documentation](#documentation) says which page a change belongs on and how a generated page is written again.
4. For consequence or plugin changes, run concordance smoke to confirm no regressions.

**The description.** It has the template's four sections: Summary, Verification, Upgrade impact and Intended divergences. The last certifies the check of [Issues](#issues) for the change, against the entries of the index of intended divergences, `docs/intended-divergences.md`. One of its three statements is checked:

1. The first says the change touches none of the entries. It excludes the other two.
2. The second lists the entries touched, one line each. A line names the entry in backticks as the index's first column names it (the text of its row's first cell, inner backticks dropped) or by the path of its page. It then says what the change does to the entry and why the index's reasoning is wrong for this case.
3. The third describes a proposed entry.

Two rules bound the choice:

- A change to the index's own text or order names `docs/intended-divergences.md` itself under the second statement, a form only a change that edits the index may use.
- A change cannot claim the first statement when it edits `docs/intended-divergences.md`, a page it links or the reproduction registry under `scripts/divergences/reproductions/` (its README excepted), or changes an item a record's `implementation` table lists.

The section is the author's attestation, read by a maintainer: no check proves a change outside those items leaves every recorded behaviour alone.

**The admission check.** The `Admission` workflow runs on every pull request. It closes one that:

- is behind `main`;
- changes code without a test that gains a line (a benchmark or an example asks for none);
- carries no model declaration;
- lacks a template section;
- leaves the Intended divergences section in one of these states:
  - unchecked or inconsistent;
  - naming an entry the index lacks;
  - naming the index itself while the change leaves the index alone;
  - claiming none while the change edits the index, a page it links, the reproduction registry or an item a record's `implementation` table lists;
- changes a crate without a changelog entry file, or carries an entry file that does not parse;
- edits `CHANGELOG.md` or a file under `.github/workflows/`;
- fails the parity matrix or a required CI check.

Its comment names each miss and its fix; push the fixes to the same branch and reopen it. `python3 scripts/ci/admission.py --local --body-file <file>` applies the same rules to a saved description before you open the pull request.

**Exceptions.** The check does not close a pull request in these cases:

- An unsigned commit is reported but never closes: the DCO check holds the merge. Sign a pushed branch by opening a new pull request from a signed branch.
- Maintainers' and bots' pull requests, drafts and those opened before the first commit on the base branch that carries the `Admission` workflow are commented but stay open.
- So is one opened before the first commit there that carries the Intended divergences rule, for that miss alone.
- A `CHANGELOG.md` edit is not judged on a pull request opened before `changelog.d/` reached that branch.

A maintainer's `tests-not-needed` label waives the test requirement, and `admission-override` holds the close for a justified exception. The check judges a pull request by its author, so a maintainer sets `admission-override` before pushing a workflow edit (a test floor in `ci.yml`) onto a contributor's branch.

`python3 scripts/ci/admission.py --local` applies the static rules to your branch before you push (`--base upstream/main` from a fork clone).

## Sending several changes

- Open an issue for each change, before its code or with it.
- Several changes come as one pull request, or as one each. The maintainers may take the single ones together into one pull request of their own that names you as co-author, closing each single one with a pointer to it.
- Where a change builds on another, its description says on which.
- A commit message cites this repository's issues alone, as `#N`, and a fork's issue by its full name, `owner/repository#N`.
- A changelog entry states what the tool does.
- A merged change ships with the release that follows it.

## Issues

Every issue form carries a required choice about the intended divergences. [docs/intended-divergences.md](docs/intended-divergences.md) lists every behaviour where vep-rs deliberately differs from Ensembl VEP: Ensembl VEP defects it does not reproduce and differences in what it writes or reads. Before reporting a difference, search the index for the flag, field or shape.

A report or request touches an entry when it:

- asks for a recorded behaviour to change or go;
- argues against the entry's reasoning; or
- asks vep-rs to match Ensembl VEP where the index says it deliberately does not.

State one of these:

- **None.** Say that the report touches none of the entries.
- **Existing entries.** Name the entries it touches, each as the index's first column names it: the text of its row's first cell, inner backticks dropped. Add what should change and why the index's reasoning is wrong for this case, or how a proposed change touches an entry it keeps. A proposed change touches an entry and keeps it when it changes the code, the tests or the comparison rules that implement the entry and leaves the recorded behaviour as it is.
- **A new intended divergence.** Propose it with the input, what Ensembl VEP and vep-rs each write, and why vep-rs's output is the one to keep.

Further rules:

- A proposal also states the input's class with its basis, as `scripts/divergences/reproductions/README.md` defines the three: `observed` in real data, `unobserved` there though well-formed, or `malformed`, with the rule of the format's specification or of the documentation that the input breaks.
- Asking for an entry to go needs the newer Ensembl VEP behaviour stated in plain words, with the record that shows it.
- Additions are welcome; the maintainers write or review the entry's page.

An issue gets the `needs-divergence-check` label and one comment when it is opened or edited:

- without the choice;
- naming an entry the index lacks;
- naming existing entries with no entry line or a line that says nothing after the entry; or
- proposing a divergence with an empty field.

An edit of the description that supplies what was missing removes the label, and the comment reports the pass. An issue opened before the first commit on `main` that carries this rule is not asked.

## Parity matrix

`tests/parity/matrix.tsv` lists every Ensembl VEP parameter, feature, plugin and cache field with the behaviour vep-rs targets for it and, once landed, the tests that prove it. [tests/parity/README.md](tests/parity/README.md) explains the columns and how a row closes.

A pull request keeps the matrix in step with the code:

- one that adds a flag of vep-rs's own to `crates/vep-cli/src/args.rs` adds its row;
- one that adds an Ensembl VEP flag lands the row the maintainers opened;
- one that lands a row names its tests.

CI holds a pull request to this with two checks:

- `python3 scripts/parity/check_parity_matrix.py` fails on a flag without a row, a landed row without its tests, or a named test or corpus that does not resolve. The plugin support table of `docs/plugins.md` is held to the matrix's plugin rows, so a port's table status turns supported in the pull request that lands its row.
- `crates/vep-cli/tests/parity_matrix.rs` checks that every long flag clap reports has a row.

## Documentation

Write documentation, a README included, to one standard:

- **Limits.** Keep a page to 4,000 words, a paragraph to 120 words, a sentence to 45 words, a table to 4 columns and a line of a code block to 80 characters. Wrap a command where it can be wrapped; an output or record line stays whole.
- **Opening.** Open a page with a paragraph of one sentence, 80 to 160 characters long, that says what the page covers.
- **Example first.** Put a command or an example before its explanation.
- **Two heading levels.** Give a page its title and `##` sections, and a deeper heading only where a section cannot be read without one.
- **Terms.** Define a term where it first appears.

`python3 scripts/docs/site_metrics.py --gate` holds the pages under `docs/` and every `README.md` of the repository to the limits, and the top-level `README.md` to 2,000 words over the whole file. The script lists the few files with a limit of their own: the pages exempt from one, and four long reference READMEs and one page with a word ceiling above the 4,000 words. A line of a code block over 80 characters fails a page of the site and does not fail a README.

A change updates the affected page under `docs/`:

- the format's page under `output/` for output layouts;
- the mechanism's page under `plugins/` and the plugin table in `plugins.md` for plugins;
- `cache-setup.md` for the cache builder and `cache-conversion.md` for the converter.

Some pages are generated:

- **Flags.** A flag is documented by its help text in `crates/vep-cli/src/args.rs` and by the option tables, from which the CLI reference (`cli-reference.md` and the group pages under `cli/`) is generated. Regenerate it with `VEP_UPDATE_CLI_REFERENCE=1 cargo test -p vep-cli --test cli_reference` and commit the result.
- **The home page.** `docs/index.md` is written by `scripts/docs/render_home_page.py` from `scripts/docs/home_page.template.md` and the current release's records: edit the template, run the script and commit both.
- **Plugin wall time.** The plugin wall-time section under `docs/benchmarks/` is written by `scripts/docs/render_plugin_wall_time.py` from its record under `docs/concordance-provenance/`: run the script and commit the page.

A page added under `docs/` is listed in `docs/SUMMARY.md` under a title no other page has and opens with a paragraph that says what the page covers.

## Comment and write-up discipline

- A comment is one or two present-tense sentences stating a fact the code cannot: a contradicting engine or domain behaviour, a constant's derivation, a rejected alternative, or the reference behaviour being matched, cited (`Pick order follows Bio/EnsEMBL/VEP/Config.pm:306`).
- Plain `//` comments default to none.
- Doc comments (`///`, `//!`) are the callable's contract as it renders on docs.rs and carry no dates or history; a measured figure stays only where it explains a constant.
- Comments name nothing outside the code: no organisation, infrastructure, account, issue key, person, date, or work-in-progress state; a comment that cannot be reworded into a fact about the code is removed.
- Commented-out code is deleted.
- Keep the two-line license header and the blank line after it on every source file.

## Code Conventions

- **Error handling**: `anyhow::Result` with `.context()` naming the file path in CLI and runner code; `thiserror` derives for typed errors in library crates.
- **Logging**: `tracing` for every diagnostic (`info!` for user-facing status, `debug!` behind `--verbose`, `warn!` for a recoverable condition).
  - In the `vep` binary every `warn!` event reaches the warning sink (`crates/vep-cli/src/warnings.rs`), which writes it to the warnings file as `WARNING: <text>` and echoes it on stderr unless `--quiet`.
  - A record the run skips goes through the sink's `skipped_variant`, never through `warn!`, so it is counted for `--skipped_variants_file`.
- **Direct writes**: the only direct writes are these.
  - The sink's.
  - The `vep` banner, the `INFO:` lines of the setup checks, the progress line and the end-of-run summary on stderr (in `main.rs`, `runner.rs` and `pipeline.rs`, suppressed by `--quiet`).
  - The repeated `-o` warning the `vep` script prints before any option is read (`main.rs`, whatever `--quiet` says).
  - The lines a plugin prints as its Ensembl VEP module's bare `warn` prints them, the transcript-set warning under `--refseq` or `--merged` and dbNSFP's column warning, file-name version warning and per-row `ERROR:` lines (`print_on_stderr` and `warn_on_stderr` in `crates/vep-builtins/src/traits.rs`, whatever `--quiet` says, never in the warnings file).
  - The one-line `ERROR: [<component>] <message>` a refusal or a failed run ends with.
  - `vep-cache-converter`'s mismatch listing.
  - The `bench_plugins` tool's progress and report output.
- **Refused writes**: a write that standard error refuses is dropped, so an unwritable stream never ends a run or changes its exit status.
  - The direct writes above, `bench_plugins`' excepted, go through `crates/vep-core/src/stderr.rs` (re-exported as `vep_cli::stderr`), whose switch the `vep` binary, `vep-cache-builder` and `vep-cache-converter` set at their start. The two cache tools log through its `Stream`.
  - `vep filter` writes its `ERROR:` line itself, as the bytes of the input it quotes, and drops it the same way.
  - `eprintln!` panics on such a stream.
- **Output ordering**:
  - Consequence terms within a `TranscriptConsequence` are ordered by SO rank.
  - Extra field keys follow VEP's flag-field order (`@FLAG_FIELDS`, the fields each active flag adds, in VEP's group order; IMPACT, DISTANCE, STRAND and FLAGS are always active), then every other key, plugin keys included, alphabetically.
  - Within a record, rows are ordered by feature kind (transcript, regulatory, motif; the transcript rows last on a record `--per_gene` or `--pick_allele_gene` reduced, `InputVariant::per_gene_pick`).
  - They are then ordered by Ensembl VEP's feature key (`TranscriptConsequence::ensembl_vep_key`: a transcript's stable id with `_` and its database id, a regulatory feature's stable id, a motif's database id). A structural variant's regulatory and motif rows are instead in the order their features were met (`TranscriptConsequence::structural_feature_order`: the met rank, then the start and the stable id).
  - They are then ordered by ALT allele index, with one intergenic row per allele that overlapped no transcript last.
- **Naming**:
  - The `vep` binary resolves each input chromosome name to the cache's before any lookup, as Ensembl VEP's `get_source_chr_name` does. It takes the name itself when the cache holds it, else a synonym from `--synonyms` or the cache's `chr_synonyms.txt`, else the `chr` prefix removed or added: `chr21` -> `21`; `chrM` reaches `MT` through a synonym.
  - `original_chr` keeps the input spelling for the Location column, as VEP does.
  - Struct fields follow Ensembl VEP's names where possible (`transcript_id`, `gene_symbol`).
  - SO terms are Ensembl VEP's exact strings (`5_prime_UTR_variant`, `NMD_transcript_variant`).
- **Plugin data**: `IndexMap<String, String>` keyed by field name, variant-level in `InputVariant.plugin_data` and transcript-level in `TranscriptConsequence.plugin_data` (dylib plugin results merge there, one Extra field per key of the returned JSON object). Output order does not depend on the map: the default-format Extra column and the JSON writer list plugin keys alphabetically after the flag fields, and the tab, VCF and Parquet writers take their column order from the plugins' declared field lists.
- **Shared strings**: `Arc<str>` for frequently cloned string fields (stable ids, gene symbols); a clone is a refcount increment.

## Code of Conduct

This project follows the [Contributor Covenant](CODE_OF_CONDUCT.md). By participating, you are expected to uphold it.

## Security

Please report security vulnerabilities privately per [SECURITY.md](SECURITY.md), not via a public issue.
