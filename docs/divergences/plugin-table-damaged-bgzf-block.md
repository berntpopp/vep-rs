# A damaged BGZF block between the rows a plugin reads

A plugin table's block that does not inflate, between the rows a record queries: Ensembl VEP drops the record's values, and vep-rs keeps them.

A difference in which plugin values are written, on a table shape no measured dataset has; nothing is set aside. A BGZF table is a series of gzip members, each holding deflate data and the CRC-32 of the text it inflates to, and a block whose deflate data is damaged cannot be inflated.

Ensembl VEP's tabix-backed plugins read their table record by record through `Bio::DB::HTS::Tabix`, on htslib 1.9 (`BaseVepTabixPlugin.pm` lines 586-612). htslib starts a query at the first row of the record's 16 kb linear-index window, which can lie blocks before the record's own rows. When the iterator reaches a block it cannot inflate, `tbx_itr_next` returns below zero and the iterator ends (`HTS.xs` lines 1453-1455). The rows after that block are never read, so a record whose own rows are intact loses the plugin's values, and the run exits 0.

htslib reports `[E::bgzf_uncompress] Inflate operation failed: invalid block type` on standard error. Under `--fork` the line is lost, since the child that annotates closes its standard error (`Runner.pm` lines 658-662).

vep-rs reads a batch's records on a start-column index in BGZF blocks, and inflates only the blocks a queried row can start in. A table's rows are sorted by start, so the whole rows of two inflated blocks bound the starts of every row between them. The blocks between are passed over when no queried window falls in that range. A damaged block passed over is never inflated, and the rows of the readable blocks get the intact table's values.

A damaged block that holds a queried row, or that the read must inflate to bound the rows around it, fails the batch's read. vep-rs then reads the records one by one, each from where the index places its window, as htslib does. A record whose read reaches the block loses the plugin's values in both engines. vep-rs exits 0 and reports the failure once in its warnings file:

```
WARNING: Plugin 'REVEL' went wrong: failed to read <file>: <reason>;
the plugin annotated nothing on the variants it failed on, the first at
21:36369767; 1 variant affected
```

The warning is one line, broken here to fit. `<reason>` is the inflater's message for the damaged block.

## The example

The record is the GRCh38 REVEL corpus's `4552610`, a missense substitution in ENST00000400485:

```
21	36369767	4552610	G	A	.	.	.
```

The table is the corpus's `revel.tsv.gz`, rebuilt as four blocks cut on its `grch38_pos` column: the rows before 36369760, the rows 36369760 to 36369762, the rows 36369763 to 36369767, and the rest. It is indexed whole, and the first byte of the second block's deflate data is then set to `0xff`, a deflate block of the reserved type. No queried row lies in the second block, and the record's own rows lie in the third.

Ensembl VEP 116.3's query for the record starts at 36369757, in the first block, and ends in the second. Its ENST00000400485 row carries no `REVEL`, its standard error is empty under `--fork 1`, and it exits 0. vep-rs passes over the second block and writes the intact table's row:

```
IMPACT=MODERATE;STRAND=1;REVEL=0.099
```

With the third block damaged instead, both engines write the row without `REVEL`, and vep-rs writes the warning above. The reproduction is `scripts/divergences/reproductions/plugin_table_damaged_bgzf_block_between_rows.toml`.
