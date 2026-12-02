# Installation

Install vep-rs in one of four ways: a pre-built `vep` binary for Linux or macOS, a build from source, the container image, or the Bioconda package.

## Pre-built binaries

Binaries for Linux x86_64, Linux aarch64, macOS aarch64 and macOS x86_64 are on the [Releases](https://github.com/natera-open-source/vep-rs/releases) page. From 1.1.0 each Linux architecture has three downloads, each named for what a machine must have: `generic`, `avx2` and `avx512` on x86_64, and `generic`, `sve` and `sve2` on aarch64. All six run on glibc 2.17 or later. Each macOS architecture has one download. [CPU floor](#cpu-floor) says who each download is for, what it needs and what it does on a processor without it.

## Build from source

Building needs Rust 1.89+ ([rustup](https://rustup.rs/)):

```bash
git clone https://github.com/natera-open-source/vep-rs.git
cd vep-rs
cargo build --release
# Binary at target/release/vep
```

The same build writes `target/release/vep-cache-builder`, which installs a release's transcript cache and its indexed genome FASTA in one command. That command is `vep-cache-builder --auto homo_sapiens GRCh38 --release 116` ([Cache setup](../cache-setup.md)). On Linux the builder links OpenSSL, so the build needs the OpenSSL development package.

### From crates.io

The workspace's crates are on crates.io from 0.6.0 on, each under the release's version. For a release after 0.6.0 the `crates.io` workflow (`.github/workflows/crates-io.yml`) publishes them when a maintainer publishes the release page, so a version is there once a run of that workflow for the release has finished. `vep-cli` is the crate of the `vep` command, and `cargo install` then builds that release's `vep` from source with Rust 1.89+:

```bash
cargo install vep-cli --locked
```

The install puts the `vep` binary alone into Cargo's bin directory (`~/.cargo/bin`). The crate named `vep` on crates.io is an unrelated crate: `cargo install vep` does not install vep-rs. `vep-cache-builder` and `vep-cache-converter` are crates of their own, installed the same way; the builder links OpenSSL on Linux, as in a build from a checkout.

A published crate does not carry the repository's release profile, so the install compiles under Cargo's default release profile, not the one the release archives are built with. Like a Linux build from a checkout, it compiles for the generic CPU of its target, and neither build uses a release's training profiles. `RUSTFLAGS="-C target-cpu=native"` before the command builds for the machine it runs on ([CPU floor](#cpu-floor)).

## CPU floor

On Linux, a build from a checkout compiles for the generic CPU of its target, which every machine of the architecture meets: `x86-64` on x86_64 and `generic` on aarch64. On macOS, `.cargo/config.toml` sets `apple-m1` on Apple silicon and `x86-64-v3` on an Intel Mac, floors every Mac macOS 26 supports meets. Cargo reads that file from the directory a build is started in and its parents, so a Mac build is started inside the checkout.

From 1.1.0 a release's downloads are the eight files below, `vep-X.Y.Z-<download>.tar.gz`. A Linux download ends in the name of its build, the instruction set a machine must have. The release workflow sets each Linux build's CPU with `RUSTFLAGS`, and the value of `-C target-cpu` stands in parentheses beside what the build needs:

| Download | For | Needs | On a processor without it |
| --- | --- | --- | --- |
| `x86_64-unknown-linux-gnu-generic` | Any x86 machine with SSE4.2: laptops, desktops, older servers, virtual machines that hide newer instructions | SSE4.2 and POPCNT (`x86-64-v2`): Intel from Nehalem (2008), AMD from Bulldozer (2011) | Stops with one line that names a build from source; no download runs there |
| `x86_64-unknown-linux-gnu-avx2` | Machines with AVX2 | AVX2, BMI2 and FMA (`x86-64-v3`): Intel from Haswell (2013), AMD from Zen; AWS c6a | Stops with one line that names the `generic` download |
| `x86_64-unknown-linux-gnu-avx512` | Servers with AVX-512; a measured build | AVX-512 F, BW, CD, DQ and VL (`x86-64-v4`): Intel Xeon from Skylake-SP (2017), AMD from Zen 4; AWS c5, c6i, c7a and c8a | Stops with one line that names the `avx2` download and the `generic` build |
| `aarch64-unknown-linux-gnu-generic` | Any 64-bit Arm machine: Linux containers on Apple-silicon Macs, older Arm servers, small boards | NEON (`generic`): AWS Graviton2, Ampere Altra and AmpereOne, Raspberry Pi | No such processor: every 64-bit Arm processor has NEON |
| `aarch64-unknown-linux-gnu-sve` | Arm servers with SVE | SVE (`neoverse-v1`): AWS Graviton3 and newer | Stops with one line that names the `generic` download |
| `aarch64-unknown-linux-gnu-sve2` | Arm servers with SVE2; a measured build | SVE2 (`neoverse-v2`): AWS Graviton4 and newer, Google Axion, Azure Cobalt 200; Azure Cobalt 100 by its published feature list and a start under emulation, not a run on one | Stops with one line that names the `sve` download and the `generic` build |
| `aarch64-apple-darwin` | Apple-silicon Macs | Any Apple M-series (`apple-m1`) | No such Mac: every Apple-silicon Mac runs it |
| `x86_64-apple-darwin` | Intel Macs | AVX2, BMI2 and FMA (`x86-64-v3`): every Intel Mac macOS 26 supports | An Intel Mac without AVX2 is not supported |

- Not sure which to take: the `generic` download runs on every 64-bit Arm machine and on every x86 machine with SSE4.2.
- Among the processors without AVX-512 are Intel laptop and desktop chips from Alder Lake on, Intel's E-core Xeons (Sierra Forest, Clearwater Forest) and AMD Zen 1 to 3. AWS Graviton2, Ampere Altra, AmpereOne and Apple M1 to M4 have no SVE, and AWS Graviton3 has SVE and no SVE2.
- On Linux, a build started on a processor that lacks what it needs stops before it starts, with exit status 1 and one `ERROR:` line. The `avx512` build of 1.1.0 on a processor without AVX-512 prints `ERROR: [vep] this is the avx512 build and this processor has no AVX-512; use vep-1.1.0-x86_64-unknown-linux-gnu-avx2.tar.gz or the generic build`.
- The line says which build it is, what the processor lacks and what to use instead: another download or, for the x86_64 `generic` build, a build from source. A processor that has the named instruction set and lacks another feature of the build's target gets a line that says so. A build from source compiled for one of those targets stops the same way, and the two macOS downloads have no such check.
- `vep --version` prints the build on its second line, as in `build: avx512 (x86-64-v4), for servers with AVX-512`; `vep-cache-builder` and `vep-cache-converter` print the same line.
- The `avx512` and `sve2` builds are the measured builds: the release measurement times them, and every other build writes the same bytes. Each release page states the wall time of the other Linux builds against the measured build of their architecture, or that the release did not time them.
- From 1.1.0 the six Linux downloads are compiled with profile-guided optimisation, each from its own profile of training runs on public inputs. The release carries the six profiles as `vep-X.Y.Z-training-profiles.tar.zst`, which no run of `vep` needs. The macOS downloads are compiled without a profile, as are the Bioconda package, `cargo install` and a build from a checkout.
- In 1.0.0 the `avx2` build is `vep-1.0.0-x86_64-unknown-linux-gnu.tar.gz` and the `sve` build `vep-1.0.0-aarch64-unknown-linux-gnu.tar.gz`. Its x86_64 `generic` build is `vep-1.0.0-x86_64-unknown-linux-gnu-v2.tar.gz`, and it has no `avx512` or `sve2` build. A script that downloads by name takes the names of the release it downloads.
- To build for the machine you are on, set the CPU for that build:

```bash
RUSTFLAGS="-C target-cpu=native" cargo build --release
```

## Container image

Each published release from 0.2.0 on is also an image on the GitHub Container Registry; from 0.5.0 it is a multi-platform image. The `X.Y.Z`, `X.Y` and `latest` tags carry the `generic` Linux builds (`x86-64-v2` on linux/amd64, generic aarch64 on linux/arm64), so `docker run` works on any 64-bit Arm host and almost every 64-bit x86 host, Apple silicon and Graviton2 included, with no `--platform` flag. From 1.1.0 four single-platform tags carry one build each, for hosts that have its instruction set: `X.Y.Z-avx2`, `X.Y.Z-avx512`, `X.Y.Z-sve` and `X.Y.Z-sve2`.

Every image holds the release's own `vep`, `vep-cache-builder` and `vep-cache-converter`; Parquet output needs no other tool. Images from 0.5.0 add `bgzip` and `tabix` from Debian's `tabix` package, so `--compress_output bgzip` VCF output can be indexed in the container. Images from 0.6.0 add `ps` from Debian's `procps` package, which Nextflow's task wrapper calls inside the container.

The command below runs from a checkout of the repository, whose `tests/golden/116/GRCh37` directory holds the pruned cache and the VCF it reads:

```bash
docker run --rm --user "$(id -u):$(id -g)" \
  -v "$PWD/tests/golden/116/GRCh37:/corpus:ro" -v "$PWD:/data" \
  ghcr.io/natera-open-source/vep-rs:1.1.0 \
  vep --json_cache /corpus/json_cache --assembly GRCh37 \
  -i /corpus/variants.vcf -o /data/output.txt
```

- Tags are `X.Y.Z`, `X.Y` (the newest patch of that line) and `latest`, each a manifest list over linux/amd64 and linux/arm64, plus the single-platform `X.Y.Z-avx2` and `X.Y.Z-avx512` (linux/amd64) and `X.Y.Z-sve` and `X.Y.Z-sve2` (linux/arm64).
- A single-platform tag needs what its build needs ([CPU floor](#cpu-floor)); on a host without it, `vep` stops with the one line of its build.
- The releases from 0.5.0 to 1.0.0 have two single-platform tags, `X.Y.Z-x86-64-v3` (the `avx2` build) and `X.Y.Z-neoverse-v1` (the `sve` build), which stay as published.
- On Apple silicon the multi-platform tags run natively as linux/arm64. Their speed there is not measured, so don't cite it for timing.

Each image carries a build-provenance attestation:

```bash
gh attestation verify oci://ghcr.io/natera-open-source/vep-rs:1.1.0 \
  --repo natera-open-source/vep-rs
```

### Singularity and Apptainer

Apptainer and Singularity run the same image from a single file. `apptainer pull docker://ghcr.io/natera-open-source/vep-rs:X.Y.Z` writes `vep-rs_X.Y.Z.sif` from the image for the host's architecture: the `generic` build under the multi-platform tags, another build under its own tag, such as `X.Y.Z-avx512` or `X.Y.Z-sve2`, on a host that has its instruction set. The container runs as the invoking user with the host's current directory, home directory and `/tmp` mounted, so the image's own user and `/data` working directory do not apply. A cache or output directory anywhere else is mounted with `--bind`:

```bash
apptainer pull docker://ghcr.io/natera-open-source/vep-rs:1.1.0
apptainer exec --bind /shared/vep-cache:/cache:ro --bind "$PWD/results:/out" \
  vep-rs_1.1.0.sif \
  vep --json_cache /cache/json_cache --assembly GRCh37 \
  -i variants.vcf -o /out/output.txt
```

`singularity pull` and `singularity exec` take the same arguments.

## Bioconda

The Bioconda channel carries vep-rs as the package `vep-rs`, built for Linux and macOS on x86_64 and arm64. It installs `vep`, `vep-cache-builder` and `vep-cache-converter`:

```bash
conda install -c conda-forge -c bioconda vep-rs
```

The channel builds a release from its own copy of the recipe, `recipes/vep-rs` in [bioconda-recipes](https://github.com/bioconda/bioconda-recipes), once that copy names the release, so the version it serves can trail the newest release. `conda search -c bioconda vep-rs` lists the versions the channel holds. `vep --version` prints the installed one.

The repository holds a Bioconda recipe, [`bioconda/vep-rs`](../../bioconda/vep-rs/meta.yaml). It builds `vep`, `vep-cache-builder` and `vep-cache-converter` from the source tarball of the published release its `version` names (`vep-rs-X.Y.Z.tar.gz`, the `git archive` the release workflow cuts) with `cargo build --release --locked`.

Linux x86_64 compiles for `x86-64-v2` and Linux aarch64 for a generic CPU, the floors of the `generic` release downloads; macOS x86_64 compiles for `x86-64-v2` and macOS arm64 for `apple-m1`. The package is built from source without a release's training profiles ([CPU floor](#cpu-floor)). On Linux the build links conda-forge OpenSSL, the same library the release binaries link.

[What vep-rs does not do](what-vep-rs-does-not-do.md#bioconda) says what a pipeline that installs Ensembl VEP from Bioconda changes.

## Operating systems and architectures

vep-rs runs where a release download or the container image runs. Every download holds the same three binaries; the `avx512` and `sve2` builds are the ones the release measurement times, and the others need less of a processor ([CPU floor](#cpu-floor)).

| Platform | Archive or image | Runs on |
| --- | --- | --- |
| Linux x86_64 | `x86_64-unknown-linux-gnu-generic` (`x86-64-v2`), `-avx2` (`x86-64-v3`) and `-avx512` (`x86-64-v4`, measured) | glibc 2.17 or later |
| Linux aarch64 | `aarch64-unknown-linux-gnu-generic` (Armv8.0-A), `-sve` (`neoverse-v1`) and `-sve2` (`neoverse-v2`, measured) | glibc 2.17 or later |
| macOS on Apple silicon | `aarch64-apple-darwin` | macOS 11 or later |
| macOS on Intel | `x86_64-apple-darwin` (`x86-64-v3`) | an Intel Mac with AVX2 (every Intel Mac macOS 26 supports) |
| Container image | `ghcr.io/natera-open-source/vep-rs` on linux/amd64 and linux/arm64 | Docker, Podman, Singularity or Apptainer |
| Windows | none | the container image under Docker, or the Linux x86_64 archive under WSL2; neither is tested on Windows |
| FreeBSD, Linux with musl | none | not built |

There is no Homebrew formula: macOS users install from the release archive or the Bioconda package, or build from source. The two macOS archives are not timed by the release measurement, so no page states their speed.

## Memory

The transcript cache is read in shards, the region files of a chromosome. On a VCF input, a batch loads the shards its records reach. It loads the whole chromosome instead when they are half its shards or more, when the chromosome has eight shards or fewer, and for a structural variant or `--nearest`. Any other input format loads each record's chromosome whole. A run without `--sift` or `--polyphen` skips the SIFT and PolyPhen matrices of the shards.

A VCF input with 256 records in a row on one chromosome loads that chromosome whole. A chromosome's transcripts are released once a batch holds none of its records, while a batch in flight keeps what it loaded until it is written. An input that returns to a chromosome it has left loads it again and, once that load is the whole chromosome, keeps it until the run ends, so an unsorted input can hold every chromosome it touches.

A bgzipped input with an index beside it is loaded ahead of its records, and how far depends on the size of its file. A file of at least the size the help of `--prewarm_ahead` states loads every chromosome its index names whole, one after another from the start of the run, and each stays loaded until the input has reached and left it. A smaller file, one of a few hundred records at most, loads ahead only the chromosome after one it loads whole. The flag overrides the choice ([Runtime](../cli/cache-species-runtime.md#runtime)).

Variation files are read per chromosome as needed, and an identifier input holds every name of the list while it reads the variation files once. So a coordinate-sorted input without an index peaks at the transcripts of the chromosome it is reading, plus the batches in flight (`--buffer_size` records each, 5,000 by default). An indexed input of at least that size peaks at up to the transcripts of every chromosome its index names.

For a lower peak on an indexed input above that size, `--prewarm_ahead 1` loads only the next chromosome ahead, as a smaller file does: a coordinate-sorted input then holds the chromosome it is reading and the next one. `--prewarm_ahead 0` loads none ahead, and under either count the run can be slower ([Runtime](../cli/cache-species-runtime.md#runtime)).

A run with many plugins at once lowers its peak memory by about 2 GiB under `--pipeline_depth 2`: a pipeline stage then holds 2 batches ahead of the next one, where the built-in depth is 8 ([Runtime](../cli/cache-species-runtime.md#runtime)).

The README's Peak memory row is the largest per-chromosome median of the release measurement, one chromosome per input file at 16 threads. A coordinate-sorted whole genome in one input file releases each chromosome as the input leaves it. The release page states the measured peak of gnomAD v4.1 GRCh38 as a single file per architecture, beside the per-dataset peaks of its wall-time table; the [provenance records](../benchmarks/provenance.md#records) carry each cell's peak.

The allocator keeps the memory a run frees and reuses it, returning none to the operating system before the run ends, so resident memory does not fall when a chromosome is released. The environment variable `MIMALLOC_PURGE_DELAY` sets the milliseconds the allocator waits before it returns freed memory instead. A build without the default `mimalloc` feature runs on the system allocator, which the variable does not reach.

The next step is the [Quick start](quick-start.md), which runs the bundled example and then builds a transcript cache.
