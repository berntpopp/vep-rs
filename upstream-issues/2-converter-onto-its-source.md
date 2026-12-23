### vep-rs version

vep 1.1.0, built from `main` at c0067b64

### Tool

vep-cache-converter

### Species and assembly

homo_sapiens, GRCh38

### Inputs

Ensembl 116, a flat JSON cache of one made-up transcript (the commands below).

### Command

```shell
mkdir -p src/transcripts src/variations
echo '{"species":"homo_sapiens","assembly":"GRCh38"}' > src/info.json
echo '[]' > src/transcripts/21_1-1000000.json
vep-cache-converter --json-dir src --output-dir src/new/..
ls src
```

### First error line

```text
ERROR: [cache-converter] Failed to read src/info.json: No such file or directory (os error 2)
```

The converter has deleted `src/info.json` itself, and has written `src/CHECKSUMS.sha256` and `src/transcripts/21/` into its own source.

`--output-dir src` is refused, as it should be ("the conversion would overwrite its own source"). `src/new/..` names the same directory, but does not resolve before `new` exists, so `is_same_file` in `convert_cache` answers no. The directory is then created and the conversion runs onto its source.

It takes an unusual path, for example one a script puts together, but it costs a file of the source cache.

A fix with a test is ready on a branch, one commit: <https://github.com/berntpopp/vep-rs/tree/fix/converter-own-source>. It repeats the check once the directory is created, before any file is touched. May I send it as a pull request?

### Platform

Linux x86_64

### Intended divergences

Touches none of the intended divergences
