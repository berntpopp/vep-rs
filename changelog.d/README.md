# Changelog entries

A pull request states its changelog entry in this directory, in a file of its own, and leaves
`CHANGELOG.md` as `main` has it, so two pull requests never edit the same lines. A release
assembles the files into its section of `CHANGELOG.md` and deletes them.

## The file

Name the file `<name>.md` after the change, in lower-case words joined by hyphens, such as
`cadd-header-case.md`; a name takes letters, digits, `_`, `.` and `-`, and nothing else reads it.
The file holds the entry's kind, its area, a blank line and the entry on one line:

```text
kind: Fixed
area: Plugins

`--plugin CADD` reads a score file whose header names its columns in lower case.
```

- `kind` is one of `Added`, `Changed`, `Deprecated`, `Removed`, `Fixed` and `Security`, the kinds
  of [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).
- `area` names the group the entry stands under, in at most 60 characters. Take an area
  `CHANGELOG.md` names, spelled as its bullet spells it: `Plugins`,
  `Output formats, columns and headers` and `Command line, configuration and errors` are three.
  The line is optional, and an entry without it stands under its kind alone.
- The entry is one physical line with no list marker and no pull request number, which the
  release adds.

A change that needs two entries adds two files.

## The entry

The release page either copies the version's section word for word or restates its entries
grouped by area, so each entry is written for the page:

- one entry per user-visible change;
- the subject first (the flag, format, input or behaviour, identifiers in backticks), then what
  it does, in the present tense: the entry states what the tool does and compares it with no
  earlier behaviour;
- one sentence, a second only for a consequence the user must act on;
- the measured effect inline where the change claims speed or memory;
- no type prefix, bold lead-in or author handle;
- at most 30 words.

Refactors, CI and dependency bumps appear only when behaviour changes.

## What the admission check asks

A pull request that changes crate code or a crate manifest adds an entry file; a maintainer's
`admission-override` label holds the close for a refactor. The check also closes a pull request
whose entry file does not parse, one that adds any other file here, and one from outside the
maintainers that edits `CHANGELOG.md`.
`python3 scripts/ci/admission.py --local` applies the same rules to a branch before it is pushed.

## At a release

```bash
# print the section as it would stand
python3 scripts/ci/changelog_entries.py --dry-run
# write it and delete the entry files
python3 scripts/ci/changelog_entries.py
```

The command writes each entry under the heading of its kind in the `## [Unreleased]` section of
`CHANGELOG.md`. An entry with an area is nested under the area's bullet: `- <Area name>` at the
margin, its entries under it as `-` bullets indented two spaces. An entry without one stands at the
margin, before the kind's first area. The text the section holds stays as it stands.

Each entry ends with the number of its pull request, `(#N)`. The command reads it from the subject
of the commit that added the file, where a squash merge writes it. `--number <file name>=<N>`
gives the number of one file, and `--pull-request <N>` the number of every file whose commit names
none. An area that no section of `CHANGELOG.md` names is noted on standard error, in a dry run
too, where a misspelt one shows before the section is written. A release's section may merge
bullets into a longer one.
