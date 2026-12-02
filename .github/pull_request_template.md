<!-- Title: imperative, plain English, no type prefix. Example: "Inflate bgzip input through libdeflate". -->
<!-- The body is these four sections and nothing else. A question for the maintainers goes on the issue; an idea beyond this change opens its own issue. -->

## Summary
<!-- One or two sentences: what changes for a user and why. Link an issue with "Closes #N" when one exists. Docs or data: which files change and what they now say or show. -->

## Verification
<!-- What was run and what it showed. Code: tests, clippy, fmt, and the concordance smoke whenever annotation output can change (state "byte-identical" or the F1). Docs or data: the source the text or figures were checked against (the script, the record). -->
<!-- A figure comes with its command, the image digest, the cache and the input. A speed claim names the machine, the input, the run count, the median and the spread, and shows output byte-identical to `main` in every format. -->
<!-- Without Docker and an Ensembl VEP 116 cache, say the smoke was not run and why; a maintainer runs it. -->

## Upgrade impact
<!-- "None", or the breaking change or changed default and what a user must do; on the release page this becomes the leading Breaking: entry of its area. -->

- [ ] Every commit is signed off (`git commit -s`); the DCO check fails without it.
- [ ] One commit declares the model that wrote the change, in a trailer in the form CONTRIBUTING.md's Sign your commits gives, or declares that none did.
- [ ] The branch contains `main`'s tip, brought in by a merge (never a rebase once pushed), and `python3 scripts/ci/admission.py --local --body-file <this description, saved to a file>` passes.
- [ ] Verification names each check of the CI gate that ran on this head, on the toolchain `ci.yml` pins, with its output, and names each one that did not run, with the reason; or no code changed.
  <!--
  The checks of the CI gate:
  - `cargo test --workspace --locked --no-fail-fast`
  - clippy with `-D warnings`
  - fmt
  - `check_parity_matrix.py`
  - `check_module_docs.sh`
  - `check_api_docs.sh`
  - the MSRV build
  -->
- [ ] A file of its own under `changelog.d/` carries the changelog entry in the shape and the grammar `changelog.d/README.md` gives, and `CHANGELOG.md` is left as `main` has it, or no crate code or manifest under `crates/` changed. The admission check asks every crate change for an entry file.
  <!--
  The entry carries:
  - the kind and the area
  - one line with the subject first, at most 30 words
  - no PR number
  -->
- [ ] Tests cover the change, added or updated in this PR (a `tests/` file, a `#[test]`, a `test_*.py` or `test_*.sh`, or the golden expectation or corpus `manifest.json` the change moves), or it changes no code.
- [ ] A test file under `scripts/` that gained or lost tests has its new collected count named under Verification for a maintainer to set as the floor in `.github/workflows/ci.yml`, or no such file changed.
- [ ] The affected page under `docs/` is updated and `python3 scripts/docs/site_metrics.py --gate` passes, or no page and no `README.md` is affected.
- [ ] Consequence or plugin change: concordance smoke passes (summary under Verification), or Verification says it was not run and why, or this PR does not touch consequences or plugins.

## Intended divergences
<!--
docs/intended-divergences.md lists every behaviour where vep-rs deliberately differs from Ensembl VEP.
A change touches an entry when it:
- alters, removes or re-argues a behaviour the index records as deliberate; or
- makes vep-rs match Ensembl VEP where the index says it does not.
Check what applies: the first statement excludes the other two; the second and third may both stand.
The admission check reads this section.
-->
- [ ] This change touches none of the intended divergences.
- [ ] This change touches these existing entries, one line each: the entry, then what the change does to it (keeps, changes or removes it) and why the index's reasoning is wrong for this case.
  <!--
  Name the entry one of three ways:
  - in backticks, as the index's first column names it (the text of its row's first cell, inner backticks dropped);
  - by the path of its page;
  - as `docs/intended-divergences.md` itself, for a change to the index's own text or order.
  An example line:
  - `<entry>`: changes it, because the index's reasoning assumes a start codon the record does not carry.
  -->
- [ ] This change proposes a new intended divergence, described below in a line or two: the input, what Ensembl VEP and vep-rs each write, and why vep-rs's output is the one to keep (an Ensembl VEP defect vep-rs should not replicate, or a deliberate difference).
  <!-- The input, both outputs and the reasoning. -->
