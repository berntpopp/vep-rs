# vep-rs

[![CI](https://github.com/natera-open-source/vep-rs/actions/workflows/ci.yml/badge.svg)](https://github.com/natera-open-source/vep-rs/actions/workflows/ci.yml)
[![License](https://img.shields.io/badge/license-Apache--2.0-blue.svg)](LICENSE)
[![MSRV](https://img.shields.io/badge/MSRV-1.89-orange.svg)](#installation)

Documentation: https://natera-open-source.github.io/vep-rs/

vep-rs is a fast, memory-efficient Rust reimplementation of Ensembl VEP, the Variant Effect Predictor, for VCF variant annotation. It is a drop-in replacement for Ensembl VEP: it takes VEP's inputs and flags, writes VEP's consequence vocabulary in VEP's output formats, and annotates population-scale callsets up to 637 times faster than Ensembl VEP.

In this README, "Ensembl VEP" is the reference implementation, `ensemblorg/ensembl-vep`, written in Perl; unqualified, it means release 116.3. The accompanying paper calls the same engine "VEP".

![Five panels comparing vep-rs v1.1.0 and fastVEP v0.6.2 against Ensembl VEP 116.3: raw F1 per dataset, wall time per dataset and architecture, raw F1 per plugin, the plugins each tool reads and the ready-made Ensembl VEP caches checked.](docs/assets/comparison.png)

*vep-rs v1.1.0 against Ensembl VEP 116.3, with fastVEP v0.6.2 as comparator. [What each panel shows](docs/benchmarks/current-release.md#the-figure).*

## Why vep-rs instead of Ensembl VEP or fastVEP

vep-rs is measured on whole genomes against Ensembl VEP and against the comparator, fastVEP, whose documentation describes it as "A high-performance Variant Effect Predictor written in Rust". F1 is the agreement of a tool's annotations with Ensembl VEP's, 1 being every annotation alike.

|                                  | vep-rs v1.1.0                                                                                                                                                                                                |
| -------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| **Speed vs Ensembl VEP 116.3**   | Up to 637x faster on gnomAD v4.1 with compressed output on ARM (Graviton5), 396x on x86; with plain output, 488x on ARM and 361x on x86 over the four population datasets together, 300x to 630x per dataset |
| **Speed vs fastVEP v0.6.2**      | 12.0x faster on ARM, 9.8x on x86; 5.6x to 21.4x per population dataset                                                                                                                                       |
| **All of gnomAD v4.1**           | 759,336,320 variants, 24 chromosomes: 537 s on one ARM machine, 691 s on x86                                                                                                                                 |
| **Peak memory**                  | At most 4.0 GB RSS on any chromosome                                                                                                                                                                         |
| **Concordance with Ensembl VEP** | Adjusted F1 1.000000000 on all six whole-genome datasets, raw F1 0.999996637 pooled                                                                                                                          |
| **Plugins**                      | 31 of the 87 Ensembl VEP plugins built in ([support table](docs/plugins.md#support-table)); your own plugins load as dynamic libraries                                                                       |
| **Output formats**               | VEP default, VCF, JSON, Tab, typed Parquet                                                                                                                                                                   |
| **Threading**                    | `--fork N`; every logical CPU up to 32 by default                                                                                                                                                            |

- **Concordance.** vep-rs matches Ensembl VEP exactly except for the documented divergences, which the adjusted F1 sets aside; each is traced to Ensembl VEP's source and reproducible from the variant that shows it ([intended divergences](docs/intended-divergences.md)).
- **Measured on whole genomes.** Speed is measured on four population datasets against Ensembl VEP 116.3's wall times, and concordance on those plus two ClinVar releases against 116.3, 1,188,425,523 variants in all ([results](docs/benchmarks/current-release.md), [method](docs/benchmarks/method.md)).
- **Beyond human.** vep-rs is verified by concordance against Ensembl VEP 116.3 on human GRCh37 and GRCh38 and on 35 other species, among them mouse, fruit fly, Arabidopsis thaliana and yeast ([other species](docs/cache-species.md), [supported genomes](docs/supported-genomes.md)).

### What "drop-in" means

vep-rs takes the same input files and flag names as Ensembl VEP and writes the same output layouts. Four things differ:

- **The transcript cache.** vep-rs reads a cache directory built by `vep-cache-builder` or converted from an Ensembl VEP cache, found under `--dir_cache` in Ensembl VEP's own layout or named with `--json_cache` ([cache setup](docs/cache-setup.md)).
- **No database.** vep-rs never contacts a database: a run with no cache stops with an error, and `--database` and the other connection flags are refused with an error naming the flag.
- **Flags without effect.** A few flags, `--debug` among them, are accepted and change nothing; [the CLI reference](docs/cli-reference.md) lists every flag and what it does.
- **Features left out.** [What vep-rs does not do](docs/getting-started/what-vep-rs-does-not-do.md) lists the Ensembl VEP features vep-rs lacks.

## Installation

Pre-built binaries for Linux x86_64, Linux aarch64, macOS aarch64 and macOS x86_64 are on the [Releases](https://github.com/natera-open-source/vep-rs/releases) page. From 1.1.0 each Linux architecture has three downloads, each named for what a machine must have: `generic`, `avx2` and `avx512` on x86_64, and `generic`, `sve` and `sve2` on aarch64. All run on glibc 2.17 or later; the `generic` ones run on any 64-bit Arm machine and any x86 machine with SSE4.2. Building from source needs Rust 1.89+ ([rustup](https://rustup.rs/)):

```bash
git clone https://github.com/natera-open-source/vep-rs.git
cd vep-rs
cargo build --release
# Binary at target/release/vep
```

Each release from 0.2.0 on is also a container image, `ghcr.io/natera-open-source/vep-rs`, multi-platform from 0.5.0:

- the `X.Y.Z`, `X.Y` and `latest` tags carry the `generic` Linux builds for linux/amd64 and linux/arm64 and run on Apple silicon and Graviton2 without a platform flag;
- from 1.1.0 `X.Y.Z-avx2`, `X.Y.Z-avx512`, `X.Y.Z-sve` and `X.Y.Z-sve2` carry one build each.

The [Installation](docs/getting-started/installation.md) page says who each download is for, what it needs and what it does on a processor without it, which builds the release measurement times, how to build for the machine at hand, and the image's tags, platforms and attestation.

The Bioconda channel carries vep-rs as the package `vep-rs`, built for Linux and macOS on x86_64 and arm64: `conda install -c conda-forge -c bioconda vep-rs`.

For the memory a run needs, [Installation](docs/getting-started/installation.md#memory) states what a run holds in memory and how the Peak memory figure grows.

## Quick start

`vep` reads a VCF file and writes, for each variant, the genes and transcripts it affects and the consequence on each.

### 1. Try the bundled example

From a clone built as above, this needs no download. It annotates `examples/homo_sapiens_GRCh37.vcf`, 175 records cut from the GRCh37 golden corpus, against the pruned cache that ships beside that corpus in `tests/golden/` ([examples/README.md](examples/README.md) describes both example files):

```bash
target/release/vep \
  --json_cache tests/golden/116/GRCh37/json_cache \
  --assembly GRCh37 \
  -i examples/homo_sapiens_GRCh37.vcf -o output.txt
```

The run writes `output.txt` in Ensembl VEP's default format, one line for each variant and feature it affects.

For a run on another genome, [Other species](docs/cache-species.md) gives a worked example for each set of ready-made caches.

### 2. Annotate your own data

Real data needs a JSON transcript cache, built natively with `vep-cache-builder` or converted from an Ensembl VEP cache. Then run the VEP command you already use, with `--json_cache` naming the cache directory. The [Quick start](docs/getting-started/quick-start.md) page gives the cache-builder command, the annotation command and the plugin and HGVS options. [Cache setup](docs/cache-setup.md) explains each input of the cache build.

## Current release: v1.1.0

- **Agreement:** adjusted F1 1.000000000 against Ensembl VEP 116.3 on all six whole-genome datasets ([tables](docs/benchmarks/current-release.md#agreement-with-ensembl-vep)).
- **Speed:** up to 637 times faster than Ensembl VEP 116.3 on gnomAD v4.1 with compressed output on ARM ([tables](docs/benchmarks/current-release.md#wall-time)).
- **Against fastVEP v0.6.2:** 5.6 to 21.4 times faster per population dataset ([tables](docs/benchmarks/current-release.md#wall-time)).
- **Plugins:** adjusted F1 1.000000000 on each of the 31 supported plugins ([plugin results](docs/benchmarks/plugins.md)).
- **How it was measured:** machines, datasets and protocol ([method](docs/benchmarks/method.md)); the record behind each number ([provenance](docs/benchmarks/provenance.md)).

The figures the paper reports stay as published ([docs/published-figures.md](docs/published-figures.md)).

## Documentation

The documentation site, https://natera-open-source.github.io/vep-rs/, describes the latest release; its pages are the `docs/` tree of this repository, in six sections.

- **Getting started**: [Installation](docs/getting-started/installation.md), the transcript cache and [the move from Ensembl VEP](docs/getting-started/coming-from-ensembl-vep.md); [Examples](docs/examples.md), the common shapes of a run.
- **Reference**: [every flag](docs/cli-reference.md), with the option rules, the flags refused or accepted without effect and the exit-status contract; [every output format](docs/output-formats.md); [every plugin](docs/plugins.md).
- **Concordance with Ensembl VEP**: [the divergence classes](docs/intended-divergences.md) the adjusted F1 sets aside.
- **Benchmarks**: the current release's [results](docs/benchmarks/current-release.md) and [plugin results](docs/benchmarks/plugins.md), [how they were measured](docs/benchmarks/method.md) and [where each number comes from](docs/benchmarks/provenance.md), beside [the paper's figures](docs/published-figures.md).
- **Developers**: [Writing a plugin](docs/developers/writing-a-plugin.md).
- **Project**: [Citing vep-rs](docs/project/citing.md), [versioning and compatibility](docs/project/versioning.md) and the [changelog](CHANGELOG.md).

## Crates

One row per crate under `crates/`, in directory order; each links the crate's own README.

| Crate | Purpose | Kind |
| --- | --- | --- |
| [vep-builtins](crates/vep-builtins/README.md) | The built-in plugins and the `--custom` annotation sources: the tabix annotation engine, allele matching and the clinical plugins such as LoFTEE | library |
| [vep-cache-builder](crates/vep-cache-builder/README.md) | Builds the JSON transcript cache from an Ensembl GFF3, protein FASTA and variation VCF release | binary |
| [vep-cache-converter](crates/vep-cache-converter/README.md) | Copies a flat JSON transcript cache into the per-chromosome runtime layout, validating each region, and converts tabix plugin data to the binary annotation format | binary |
| [vep-cli](crates/vep-cli/README.md) | The `vep` command line: argument parsing, the runner and the output pipeline | library and binary |
| [vep-core](crates/vep-core/README.md) | The shared types: variants, transcripts, consequences and coordinates | library |
| [vep-effects](crates/vep-effects/README.md) | The consequence-calculation engine, with coordinate mapping, codon translation and HGVS notation | library |
| [vep-fasta](crates/vep-fasta/README.md) | Indexed FASTA access for the reference genome | library |
| [vep-io](crates/vep-io/README.md) | Input parsers (Ensembl default, HGVS, SPDI, region, variant identifier) with format detection, the tab, VCF, JSON and Parquet output formatters, and the field table `vep-cli` renders the default format from | library |
| [vep-plugin](crates/vep-plugin/README.md) | The C ABI a plugin library exports, the dynamic-library loader and the registry | library |

## Contributing

Contributions are welcome. See [CONTRIBUTING.md](CONTRIBUTING.md) for build, test and pull-request guidelines, and [CODE_OF_CONDUCT.md](CODE_OF_CONDUCT.md) for community expectations. To report a security vulnerability, follow [SECURITY.md](SECURITY.md) rather than filing a public issue.

## Authors

vep-rs was created and is maintained by:

- **Matthew Porter**, Natera, Inc.
- **Robert Borkowski**, Natera, Inc.

## Citing vep-rs

If you use vep-rs in published work, cite the paper:

> Porter M, Borkowski R. _vep-rs: high-throughput Rust variant annotation with population-scale concordance to Ensembl VEP._ bioRxiv (2026). [doi:10.64898/2026.09.22.753614](https://doi.org/10.64898/2026.09.22.753614).

The paper's figures are in [docs/published-figures.md](docs/published-figures.md) and re-derive from `manuscript/data/*.csv` in this tree ([manuscript/data/README.md](manuscript/data/README.md)). The current release's own measurements are on [the results page](docs/benchmarks/current-release.md).

The software itself is archived at Zenodo, and that archive is the citation for the code and the released data files:

> Porter M, Borkowski R. _vep-rs_, version 0.1.0. Zenodo (2026). [doi:10.5281/zenodo.22837897](https://doi.org/10.5281/zenodo.22837897)

`CITATION.cff` at the repository root carries the software citation in machine-readable form, with the all-versions DOI ([10.5281/zenodo.22837896](https://doi.org/10.5281/zenodo.22837896)) and the archived version's own. GitHub's "Cite this repository" button and citation managers pick it up directly.

## Acknowledgments

vep-rs is an independent Rust implementation of the variant effect prediction algorithm. It is not affiliated with or endorsed by EMBL-EBI or the Ensembl project.

The algorithm is described in:

> McLaren W, Gil L, Hunt SE, et al. _The Ensembl Variant Effect Predictor._ Genome Biology 17, 122 (2016). [doi:10.1186/s13059-016-0974-4](https://doi.org/10.1186/s13059-016-0974-4)

## License

Apache-2.0. See [LICENSE](LICENSE).

## Disclaimer

vep-rs is distributed under the Apache License 2.0 on an "AS IS" BASIS, WITHOUT WARRANTIES OR
CONDITIONS OF ANY KIND, either express or implied, including, without limitation, any warranties
or conditions of TITLE, NON-INFRINGEMENT, MERCHANTABILITY, or FITNESS FOR A PARTICULAR PURPOSE.
You are solely responsible for determining the appropriateness of using vep-rs and assume any
risks associated with that use. See sections 7 and 8 of the LICENSE for the complete disclaimer
of warranty and limitation of liability.

vep-rs is released for research and informational use. It has not been validated, cleared, or
approved by any regulatory authority for clinical use, and its output must not be relied upon
for patient care. Any clinical or diagnostic application of this software is the sole
responsibility of the party undertaking it.
