# vep-genome-table

Reads, writes and checks the genome table under `tests/genomes` and computes the digest its rows
carry, for anyone who reads or changes that table.

[docs/genome-checks.md](../../docs/genome-checks.md) describes the four files of a table
directory, their columns and the genome key.

## When to use it

Use it for any of these tasks:

- to check the four files of a table directory
- to print the row of one genome key, or the keys of a table
- to put rows into a table
- to compute the digest a row carries

The library `vep_genome_table` carries the same operations for a Rust caller.

## The command

```text
vep-genome-table check <dir> [--complete]
vep-genome-table row <dir> <genome key> [--field <column>]
vep-genome-table keys <dir> [--set <set>] [--outcome <prefix>]
vep-genome-table put <dir> <row file>...
vep-genome-table digest <output file>
```

Build it with this command:

```bash
cargo build --release --locked --manifest-path tools/vep-genome-table/Cargo.toml
```

## Inputs and outputs

`<dir>` is a table directory. The table gives what each subcommand takes and what it prints. The
sections after it give each subcommand's rules.

| Subcommand | Takes                                  | Prints                                                                    |
| ---------- | -------------------------------------- | ------------------------------------------------------------------------- |
| `check`    | a table directory                      | on a pass, `<n> rows in <m> sets: ok`                                     |
| `row`      | a table directory and one genome key   | the header line and the row, or one field of it                           |
| `keys`     | a table directory                      | one key a line in key order                                               |
| `put`      | a table directory and row files        | `<n> rows in <m> sets: <a> added, <r> replaced`                           |
| `digest`   | a default-format output, plain or gzip | the SHA-256 of the output, with every line that starts with `##` left out |

## What `check` holds

`check` holds each of the four files to its header and to the grammar of every field. It also
holds the table to these rules:

- No key stands twice.
- Each row is in the file its set names.
- The rows stand in bytewise key order.
- Every `differs:` and `excluded:` value is declared in `outcomes.tsv`.
- An `exact` row carries a digest and records above zero.

With `--complete`, two further rules hold:

- Every set of `sets.tsv` has exactly its `caches` rows.
- Every row names a set of `sets.tsv`.

A pass prints `<n> rows in <m> sets: ok`.

## What `row` and `keys` print

`row` prints the header line and the row of one genome key or, with `--field`, one field of it.

`keys` prints one key a line in key order. Two options choose the rows whose keys it prints:

- `--set` keeps the rows of one set.
- `--outcome` keeps the rows whose outcome starts with the prefix (`exact`, `differs`,
  `excluded:`).

`row` and `keys` refuse a table whose row files fail `check`'s rules for them.

## What `put` writes

`put` reads row files, each the table's header line and rows, plain or gzip. It follows these
rules:

- A row takes the place of the row with its key, the last one given winning.
- Both row files of the table are rewritten in key order.
- The compressed file, `bacteria.tsv.gz`, is written with no name and a zero time in its gzip
  header, so equal rows give equal bytes.
- A row that fails the field rules refuses the whole command and nothing is written.

It prints `<n> rows in <m> sets: <a> added, <r> replaced`.

## What `digest` hashes

`digest` prints the SHA-256 of a default-format output, plain or gzip. Every line that starts
with `##` is left out.

## Exit codes

| Code | Meaning                                                          |
| ---- | ---------------------------------------------------------------- |
| 0    | the command did what it says                                     |
| 1    | a refusal: a failed check, a key no row has, an unreadable file  |
| 2    | a command line the tool cannot read; the usage follows the error |

## Errors

Every error is one line on standard error, `ERROR: [vep-genome-table] <what>`.

A failure of a table file reads `ERROR: [vep-genome-table] <file>:<line>: <what>`. Three rules
hold for such failures:

- Each failure is one line, and the lines come in file order and then line order.
- Lines count from 1 in the file's text, decompressed for `bacteria.tsv.gz`.
- Line 0 marks a file that cannot be read or written.
