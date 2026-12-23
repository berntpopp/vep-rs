### vep-rs version

vep 1.1.0, built from `main` at c0067b64

### How you installed it

Built from source

### Platform

Linux x86_64, the generic build

### Command

```shell
vep -i in.vcf -o STDOUT --offline --json_cache cache --refseq --no_stats
```

### Cache and reference

A cache `vep-cache-builder` writes from a RefSeq-shaped GFF3 (the script below). A cache converted from Ensembl VEP's is not affected, since its records carry a `dbID`.

### What happened

A record inside a long RefSeq transcript is written `intergenic_variant` under `--refseq`:

| Position | Expected | Written |
|---|---|---|
| 21:2560000 | `NR_000001.1` | `NR_000001.1` |
| 21:3550000 | `NR_000001.1` | `intergenic_variant` |

With `--all_refseq` added, both positions get `NR_000001.1`. No warning is printed.

A cache built from a gene-model file stores a transcript once, in the file of the megabase it starts in, so a batch over it must load the whole chromosome. `load_window` in `crates/vep-cli/src/transcript_index.rs` recognises such a cache by a transcript without a `dbID`, but looks for one after the transcript set has been applied. Here the file of 21:3550000 holds only a model `--refseq` leaves out, so the test sees nothing, the window is kept, and the transcript in the file below is never read.

It takes a chromosome of more than 8 region files, `--refseq` without `--all_refseq`, and a record whose own files hold only models outside the set.

A fix with a test is ready on a branch, one commit: <https://github.com/berntpopp/vep-rs/tree/fix/refseq-window>. May I send it as a pull request?

### Intended divergences

Touches none of the intended divergences

### Input that reproduces it

```bash
row() { printf '21\tRefSeq\t%s\t%s\t%s\t.\t+\t.\t%s\n' "$@"; }
model() { # name start end [transcript_id]
  local id="${4:+;transcript_id=$4}"
  row gene "$2" "$3" "ID=gene-$1;Name=$1;gbkey=Gene;gene=$1"
  row lnc_RNA "$2" "$3" "ID=rna-$1;Parent=gene-$1;gbkey=ncRNA;gene=$1$id"
  row exon "$2" "$3" "ID=exon-$1;Parent=rna-$1;gbkey=ncRNA;gene=$1$id"
}
{ echo '##gff-version 3'
  for k in $(seq 0 11); do
    model "T$k" $((k * 1000000 + 400001)) $((k * 1000000 + 500001))
    [ "$k" = 2 ] && model LONG 2550000 3600000 NR_000001.1
  done; true; } > model.gff3
{ echo '>21'; yes "$(printf 'A%.0s' $(seq 60))" | head -200000; } > genome.fa
printf '21\t12000000\t4\t60\t61\n' > genome.fa.fai
vep-cache-builder --release 116 --assembly EXAMPLE1 --species example \
  --gff3 model.gff3 --genome-fasta genome.fa --output-dir cache
for p in 2560000 3550000; do
  printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n21\t%s\tv\tA\tG\t.\t.\t.\n' $p > in.vcf
  vep -i in.vcf -o STDOUT --offline --json_cache cache --refseq --no_stats --quiet | grep -v '^#'
done
```
