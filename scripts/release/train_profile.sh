#!/usr/bin/env bash
# Trains the profile of one Linux archive's `vep` and proves it against the
# build .github/workflows/release.yml makes of that archive. That workflow
# builds each Linux archive's `vep` with `-Cprofile-use` and the profile
# trained for the archive. A profile covers the Rust code and the C libraries
# the build compiles, whose build scripts hand the profile flags to the C
# compiler. A profile is specific to the source commit, the toolchain, the
# build command and the flags it was trained with. Two trainings give
# different profiles, so the release pins the profiles it was built with by
# checksum, and a profile trained elsewhere builds a different binary.
#
# The recipe, in the order it runs:
#   1. The tools are held to the recipe scripts/docker/release_recipe.sh reads
#      for <archive>, the archive's suffix after `vep-X.Y.Z-`: the Rust
#      toolchain, zig, cargo-zigbuild and the target's OpenSSL, on a host of
#      the archive's architecture.
#   2. The instrumented `vep` is built from <tree> by the release's build
#      command, through cargo-zigbuild, with `-Cprofile-generate` in place of
#      `-Cprofile-use`. cargo-zigbuild starts <work-dir>/shim/cargo in place
#      of cargo, which puts <work-dir>/shim/linker in front of the linker
#      cargo-zigbuild chose; that wrapper hands the link line on with the
#      profile runtime's symbol in the one word zig cc reads.
#   3. The instrumented `vep` runs on each input, a triple of a VCF, the JSON
#      cache directory it is annotated against and the reference FASTA, and
#      on the corpus runs, every run under MIMALLOC_SHOW_STATS=1, the one
#      setting under which the binary writes its profile. The corpus runs are
#      the ones the golden tests make (crates/vep-cli/tests/common/mod.rs):
#      for each `tests/golden/<release>/<corpus>/` the manifest's own run and
#      one per `flag_sets` entry, in every format the run compares. A run the
#      manifest alone does not state is left out and counted: one whose flags
#      name `{generated}`, and every run of a `fasta_in_cache` corpus. An
#      input run that leaves under 1,000,000 bytes of raw profile is refused.
#   4. The raw profiles are merged. A merged profile under 4,000,000 bytes or
#      of fewer than 10,000 functions is refused.
#   5. The proof: `vep` is built once more with the merged profile, by the
#      command of the workflow's step "Build vep with its training profile",
#      and its warnings of a function the profile lacks and of a function
#      whose control flow differs are counted as that step counts them.
#      Either count above 0 is refused.
#   6. The merged profile moves to <profile>.
# Both builds run under the tree's `release` profile alone: a `CARGO_PROFILE_`
# variable in the environment is refused, and CARGO_ENCODED_RUSTFLAGS, CFLAGS,
# CC, CARGO, CARGO_TARGET_DIR, CARGO_BUILD_TARGET, RUSTC_WRAPPER,
# RUSTC_WORKSPACE_WRAPPER and the target's CARGO_TARGET_<TRIPLE>_LINKER are
# taken out of their environment.
#
# <work-dir> must not exist: the script creates it and leaves there the two
# shim files (shim/), the raw profiles (raw/), the training outputs (out/),
# the proof build's log (proof-build.log) and the build (target/), which holds
# the proof build once step 5 has run. That `vep` is not a release binary: a
# release reads the profile at the path release.yml states, and the path is a
# build input. <profile> must not exist and is written only when every step
# passed. Any failed step exits 1.
#
# Usage: scripts/release/train_profile.sh <tree> <archive> <work-dir> <profile>
#            <vcf> <cache> <fasta> [<vcf> <cache> <fasta> ...]
# Environment: THREADS (default 16) is the `--fork` of every input run and the
# number of corpus runs made at a time; LLVM_PROFDATA names the merge tool in
# place of the toolchain's own.
# Needs the recipe's Rust toolchain with its `llvm-tools` component, git,
# python3, a host of the archive's architecture and the recipe's build tools
# at its versions: `zig` and `cargo-zigbuild` on PATH and the target's OpenSSL
# in `<TRIPLE>_OPENSSL_DIR`, the triple in upper case with `_` for `-`.
# scripts/docker/stage_tree.sh installs all three under its tools directory
# (<tools>/zig, <tools>/cargo/bin, <tools>/openssl).
set -euo pipefail

usage="usage: train_profile.sh <tree> <archive> <work-dir> <profile> <vcf> <cache> <fasta> [<vcf> <cache> <fasta> ...]"

fail() {
    echo "ERROR: [train_profile] $*" >&2
    exit 1
}

[[ $# -ge 4 ]] || fail "$usage"
tree="$1"
archive="$2"
work="$3"
profile="$4"
shift 4
threads="${THREADS:-16}"

[[ -d "$tree" ]] || fail "the tree $tree is not a directory"
[[ "$tree" == /* ]] || tree="$PWD/$tree"
[[ -f "$tree/scripts/docker/release_recipe.sh" ]] || fail "the tree $tree holds no scripts/docker/release_recipe.sh"
recipe="$(bash "$tree/scripts/docker/release_recipe.sh" "$archive")" || fail "release.yml states no build recipe for '$archive'"
value() { sed -n "s/^$1=//p" <<<"$recipe"; }
GLIBC_FLOOR="$(value glibc_floor)"
ZIG_VERSION="$(value zig_version)"
CARGO_ZIGBUILD_VERSION="$(value cargo_zigbuild_version)"
TARGET="$(value target)"
CPU="$(value cpu)"
PROFILE="$(value profile)"
TOOLCHAIN="$(value toolchain)"

[[ "$threads" =~ ^[1-9][0-9]*$ ]] || fail "THREADS is '$threads', not a count of threads"
overrides="$(compgen -e | grep '^CARGO_PROFILE_' | tr '\n' ' ' || true)"
[[ -z "$overrides" ]] ||
    fail "the environment holds ${overrides% }: the recipe builds under the tree's release profile alone, and a profile override changes the crate hashes or the code"
# The instrumented `vep` counts every block of the binary, so a run leaves
# megabytes of raw profile whatever its input, and a merged profile names
# every function: a profile under these floors is of something less than `vep`.
raw_floor=1000000
merged_floor=4000000
functions_floor=10000
[[ "$work" == /* ]] || work="$PWD/$work"
[[ "$profile" == /* ]] || profile="$PWD/$profile"
[[ ! -e "$work" ]] || fail "$work already exists"
[[ ! -e "$profile" ]] || fail "$profile already exists"
# RUSTFLAGS separates its flags at white space, so `-Cprofile-generate` cannot
# name a directory whose path holds any.
[[ "$work" != *[[:space:]]* ]] || fail "the work directory's path holds white space: $work"

[[ $# -ge 3 && $(($# % 3)) -eq 0 ]] ||
    fail "$# input paths do not make one or more triples of <vcf> <cache> <fasta>"
inputs=()
while [[ $# -gt 0 ]]; do
    [[ -f "$1" ]] || fail "the VCF $1 is not a file"
    [[ -d "$2" ]] || fail "the cache $2 is not a directory"
    [[ -f "$3" ]] || fail "the FASTA $3 is not a file"
    for path in "$1" "$2" "$3"; do
        [[ "$path" == /* ]] || path="$PWD/$path"
        inputs+=("$path")
    done
    shift 3
done

arch="$(uname -m)"
[[ "$arch" == "${TARGET%%-*}" ]] || fail "$archive needs a host of architecture ${TARGET%%-*}, not $arch"
for tool in git python3 cargo rustc; do
    command -v "$tool" >/dev/null || fail "$tool is not on PATH"
done
cargo="$(command -v cargo)"
[[ "$cargo" == /* ]] || cargo="$PWD/$cargo"

# The cargo-zigbuild checked here is run by its path: `cargo zigbuild` runs the
# first one cargo finds, its own home's before PATH's.
installs="scripts/docker/stage_tree.sh installs zig, cargo-zigbuild and the target's OpenSSL"
installs+=" under its tools directory (<tools>/zig, <tools>/cargo/bin, <tools>/openssl)"
command -v zig >/dev/null || fail "the recipe of $archive wants zig $ZIG_VERSION, and PATH holds no zig: $installs"
zig_found="$(zig version 2>/dev/null)" || zig_found=""
[[ "$zig_found" == "$ZIG_VERSION" ]] ||
    fail "the recipe of $archive wants zig $ZIG_VERSION, and the zig on PATH is '$zig_found': $installs"
zigbuild="$(command -v cargo-zigbuild)" ||
    fail "the recipe of $archive wants cargo-zigbuild $CARGO_ZIGBUILD_VERSION, and PATH holds no cargo-zigbuild: $installs"
[[ "$zigbuild" == /* ]] || zigbuild="$PWD/$zigbuild"
zigbuild_found="$("$zigbuild" --version 2>/dev/null)" || zigbuild_found=""
[[ "$zigbuild_found" == "cargo-zigbuild $CARGO_ZIGBUILD_VERSION" ]] ||
    fail "the recipe of $archive wants cargo-zigbuild $CARGO_ZIGBUILD_VERSION, and the one on PATH is '$zigbuild_found': $installs"
openssl_var="$(echo "$TARGET" | tr 'a-z-' 'A-Z_')_OPENSSL_DIR"
openssl_dir="${!openssl_var:-}"
[[ -n "$openssl_dir" ]] ||
    fail "the recipe of $archive links the target's OpenSSL, and $openssl_var is not set: $installs"
[[ -d "$openssl_dir" ]] ||
    fail "the recipe of $archive links the target's OpenSSL, and $openssl_var names no directory, $openssl_dir: $installs"

rustc_says="$(cd "$tree" && rustc -vV)" || rustc_says=""
toolchain_host="$(sed -n 's/^host: //p' <<<"$rustc_says")"
[[ -n "$toolchain_host" ]] || fail "rustc names no host triple"
toolchain_found="$(sed -n 's/^release: //p' <<<"$rustc_says")"
[[ "$toolchain_found" == "$TOOLCHAIN" ]] ||
    fail "the recipe of $archive wants Rust $TOOLCHAIN, and the rustc started in $tree is '$toolchain_found': a profile is specific to the toolchain"
sysroot="$(cd "$tree" && rustc --print sysroot)" || sysroot=""
profdata="${LLVM_PROFDATA:-$sysroot/lib/rustlib/$toolchain_host/bin/llvm-profdata}"
command -v "$profdata" >/dev/null ||
    fail "no merge tool at $profdata: add it with 'rustup component add llvm-tools', or name one in LLVM_PROFDATA"

# The build clock is the time of the tree's own commit, read as
# scripts/docker/stage_tree.sh reads it.
clock="$(git -C "$tree" -c log.showSignature=false log -1 --format=%ct 2>/dev/null)" || clock=""
[[ "$(git -C "$tree" rev-parse --show-toplevel 2>/dev/null)" -ef "$tree" && "$clock" =~ ^[0-9]+$ ]] ||
    fail "the tree at $tree has no commit of its own to take the build clock from"

mkdir -p "$work/raw" "$work/out/corpora" "$work/home/.vep/Plugins" "$work/shim" || fail "could not create $work"

# Both builds start without these variables of the caller's, each of which
# would make them another build than the release's.
linker_var="CARGO_TARGET_$(echo "$TARGET" | tr 'a-z-' 'A-Z_')_LINKER"
cleared=()
for name in CARGO_ENCODED_RUSTFLAGS CFLAGS CC CARGO CARGO_TARGET_DIR CARGO_BUILD_TARGET RUSTC_WRAPPER RUSTC_WORKSPACE_WRAPPER "$linker_var"; do
    cleared+=(-u "$name")
done

# A profile names each function with cargo's hash of its crate, and where host
# and target are one triple cargo-zigbuild's cargo gives every crate downstream
# of a build script another hash than a plain `cargo build` does: the
# instrumented build goes through cargo-zigbuild as the release's does, or its
# profile matches none of those crates' functions. rustc ends the link line of
# an instrumented build with the profile runtime's symbol as two words,
# `-u __llvm_profile_runtime`, and zig cc reads the second as a file: the cargo
# shim puts the wrapper that joins the two in front of cargo-zigbuild's linker.
cat >"$work/shim/cargo" <<SHIM || fail "could not write $work/shim/cargo"
#!/bin/bash
if [ -n "\${$linker_var:-}" ] && [ -z "\${TRAIN_PROFILE_ZIG_LINKER:-}" ]; then
    export TRAIN_PROFILE_ZIG_LINKER="\$$linker_var"
    export $linker_var=$(printf '%q' "$work/shim/linker")
fi
exec $(printf '%q' "$cargo") "\$@"
SHIM
cat >"$work/shim/linker" <<'SHIM' || fail "could not write $work/shim/linker"
#!/bin/bash
args=()
while [ $# -gt 0 ]; do
    if [ "$1" = "-u" ] && [ $# -ge 2 ]; then
        args+=("-Wl,-u,$2")
        shift 2
    else
        args+=("$1")
        shift
    fi
done
exec "$TRAIN_PROFILE_ZIG_LINKER" "${args[@]}"
SHIM
chmod 755 "$work/shim/cargo" "$work/shim/linker" || fail "could not write the shim files of $work/shim"
SECONDS=0
(cd "$tree" && env "${cleared[@]}" \
    RUSTFLAGS="-C target-cpu=$CPU -Cprofile-generate=$work/raw" SOURCE_DATE_EPOCH="$clock" \
    CARGO="$work/shim/cargo" PATH="$work/shim:$PATH" \
    "$zigbuild" zigbuild --release --locked --target "$TARGET.$GLIBC_FLOOR" --bin vep \
    --target-dir "$work/target") ||
    fail "cargo-zigbuild could not build the instrumented vep for $archive"
vep="$work/target/$TARGET/release/vep"
[[ -x "$vep" ]] || fail "the build left no vep at $vep"
echo "built the instrumented vep for $archive (target-cpu $CPU, glibc floor $GLIBC_FLOOR) ($SECONDS s)"

# `vep` ends through `_exit`, which runs no exit handler, unless its allocator
# reports at exit (crates/vep-cli/src/main.rs), and the instrumented binary
# writes its raw profile from an exit handler: MIMALLOC_SHOW_STATS=1 turns that
# report on, and the report goes to standard error. A run that ends without
# its exit handlers leaves an empty raw profile.
#
# No `VEP_*` variable and no `vep.ini` of the caller's home reaches an input
# run, as none reaches a corpus run.
isolate=()
while IFS= read -r name; do
    isolate+=(-u "$name")
done < <(compgen -e | grep '^VEP_' || true)
count=$((${#inputs[@]} / 3))
for ((n = 1; n <= count; n++)); do
    vcf="${inputs[$(((n - 1) * 3))]}"
    cache="${inputs[$(((n - 1) * 3 + 1))]}"
    fasta="${inputs[$(((n - 1) * 3 + 2))]}"
    started=$SECONDS
    env ${isolate[@]+"${isolate[@]}"} HOME="$work/home" MIMALLOC_SHOW_STATS=1 LLVM_PROFILE_FILE="$work/raw/input-$n-%p.profraw" "$vep" \
        -i "$vcf" -o "$work/out/input-$n.txt" --offline --json_cache "$cache" --fasta "$fasta" \
        --fork "$threads" --buffer_size 5000 --force --no_stats --quiet 2>"$work/out/input-$n.stderr" || {
        cat "$work/out/input-$n.stderr" >&2
        fail "vep failed on input $n, $vcf"
    }
    raw_bytes="$(find "$work/raw" -name "input-$n-*.profraw" -exec cat {} + | wc -c | tr -d ' ')" || raw_bytes=0
    [[ "$raw_bytes" -ge "$raw_floor" ]] ||
        fail "the instrumented vep left $raw_bytes bytes of raw profile on input $n, $vcf, under the floor of $raw_floor"
    echo "ran input $n, $vcf ($((SECONDS - started)) s)"
done

# The corpus runs, assembled as crates/vep-cli/tests/common/mod.rs assembles
# them (`corpora`, `runs`, `base_args`, `vep_command`, `run_vep`,
# `isolated_vep`).
python3 - "$tree" "$work" "$vep" "$threads" <<'PY' || exit 1
import json
import os
import subprocess
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor

TREE, WORK, VEP = sys.argv[1:4]
THREADS = int(sys.argv[4])
FORMATS = ["default", "tab", "vcf", "json"]
FIXED = ["--buffer_size", "5000", "--force_overwrite", "--no_stats", "--quiet"]
GENERATED = "{generated}"
STDERR_TAIL = 60


def fail(message):
    print(f"ERROR: [train_profile] {message}", file=sys.stderr)
    sys.exit(1)


def words(label, key, value):
    """A manifest list of flag or format words; an absent key is an empty list."""
    if value is None:
        return []
    if not isinstance(value, list) or not all(isinstance(word, str) for word in value):
        fail(f"{label}: {key} is not a list of words")
    return value


def plain_name(name):
    return (
        isinstance(name, str)
        and name != "default"
        and name[:1].isalnum()
        and name.isascii()
        and all(c.isalnum() or c in "_-" for c in name)
    )


def inside_corpus(path):
    return isinstance(path, str) and path != "" and not os.path.isabs(path) and ".." not in path.split("/")


def corpora():
    """(release, name, directory, manifest) of every corpus, sorted by release and name."""
    root = os.path.join(TREE, "tests", "golden")
    found = []
    for release in sorted(os.listdir(root)) if os.path.isdir(root) else []:
        if not os.path.isdir(os.path.join(root, release)):
            continue
        for name in sorted(os.listdir(os.path.join(root, release))):
            directory = os.path.join(root, release, name)
            if not os.path.isfile(os.path.join(directory, "variants.vcf")):
                continue
            try:
                with open(os.path.join(directory, "manifest.json"), encoding="utf-8") as text:
                    manifest = json.load(text)
            except (OSError, ValueError) as error:
                fail(f"{release}/{name}: manifest.json cannot be read: {error}")
            if not isinstance(manifest, dict):
                fail(f"{release}/{name}: manifest.json is not an object")
            found.append((release, name, directory, manifest))
    return found


def runs(label, manifest):
    """(name, flags, input, stdin, formats) of the manifest's own run and of each flag set."""
    found = [("default", words(label, "flags", manifest.get("flags")), "variants.vcf", False, FORMATS)]
    sets = manifest.get("flag_sets")
    if sets is not None and not isinstance(sets, list):
        fail(f"{label}: flag_sets is not a list")
    for entry in sets or []:
        name = entry.get("name") if isinstance(entry, dict) else None
        if not plain_name(name) or any(name == other[0] for other in found):
            fail(f"{label}: flag set name {name!r} is not a plain word of its own")
        formats = words(f"{label} [{name}]", "formats", entry.get("formats")) if "formats" in entry else FORMATS
        if not formats or any(fmt not in FORMATS for fmt in formats):
            fail(f"{label} [{name}]: formats {formats!r} are not among {', '.join(FORMATS)}")
        source = entry.get("input", "variants.vcf")
        if not inside_corpus(source):
            fail(f"{label} [{name}]: input {source!r} is not a path inside the corpus")
        stdin = entry.get("stdin", False)
        if not isinstance(stdin, bool):
            fail(f"{label} [{name}]: stdin is not true or false")
        found.append((name, words(f"{label} [{name}]", "flags", entry.get("flags")), source, stdin, formats))
    return found


def jobs():
    """Every corpus process to start, with the count of corpora, of runs made and of runs left out by reason."""
    environment = {key: value for key, value in os.environ.items() if not key.startswith("VEP_")}
    environment["HOME"] = os.path.join(WORK, "home")
    environment["MIMALLOC_SHOW_STATS"] = "1"
    environment["LLVM_PROFILE_FILE"] = os.path.join(WORK, "raw", "corpora-%p.profraw")
    listed, made, left = [], 0, {"fasta_in_cache": 0, "generated": 0}
    found = corpora()
    for release, name, directory, manifest in found:
        label = f"{release}/{name}"
        layout = manifest.get("cache_layout")
        if layout not in (None, "ensembl"):
            fail(f"{label}: cache_layout is {layout!r}, not \"ensembl\"")
        if layout == "ensembl":
            cache = ["--cache", "--dir_cache", os.path.join(directory, "cache_root"), "--cache_version", release]
        else:
            cache = ["--json_cache", os.path.join(directory, "json_cache")]
        species = manifest.get("species") if isinstance(manifest.get("species"), str) else "homo_sapiens"
        assembly = manifest.get("assembly") if isinstance(manifest.get("assembly"), str) else name
        fasta = manifest.get("fasta") if isinstance(manifest.get("fasta"), str) else None
        for run, flags, source, stdin, formats in runs(label, manifest):
            if manifest.get("fasta_in_cache") is True:
                left["fasta_in_cache"] += 1
                continue
            if any(GENERATED in flag for flag in flags):
                left["generated"] += 1
                continue
            made += 1
            flags = [
                flag.replace("{corpus}", directory).replace("{plugins}", os.path.join(directory, "plugin_data"))
                for flag in flags
            ]
            base = ["-i", "STDIN" if stdin else os.path.join(directory, source), "--offline"] + cache
            base += ["--species", species]
            # A run under `--grch37` names its assembly through that flag alone.
            if "--grch37" not in flags:
                base += ["--assembly", assembly]
            base += FIXED + flags
            if fasta is not None:
                base += ["--fasta", os.path.join(directory, fasta)]
            for fmt in formats:
                stem = f"{release}-{name}-{run}-{fmt}"
                out = os.path.join(WORK, "out", "corpora", stem)
                listed.append(
                    {
                        "label": f"corpus {label}, run {run}, format {fmt}",
                        "argv": [VEP] + base + ["-o", f"{out}.out"] + ([] if fmt == "default" else [f"--{fmt}"]),
                        "cwd": directory,
                        "env": dict(environment, VEP_DIR_PLUGINS=directory),
                        "stdin": os.path.join(directory, source) if stdin else os.devnull,
                        "stderr": f"{out}.stderr",
                        "raw": os.path.join(WORK, "raw", f"corpora-{stem}.profraw"),
                    }
                )
    return listed, len(found), made, left


stop = threading.Event()


def run(job):
    """Runs one corpus process; the job and what went wrong when it failed, else None."""
    if stop.is_set():
        return None
    with open(job["stdin"], "rb") as stdin, open(job["stderr"], "wb") as stderr:
        process = subprocess.Popen(
            job["argv"], cwd=job["cwd"], env=job["env"], stdin=stdin, stdout=subprocess.DEVNULL, stderr=stderr
        )
        status = process.wait()
    written = os.path.join(WORK, "raw", f"corpora-{process.pid}.profraw")
    if status != 0:
        problem = f"vep exited {status}"
    elif not (os.path.isfile(written) and os.path.getsize(written) > 0):
        problem = "the instrumented vep wrote no raw profile"
    else:
        # `%p` is the process id, which a later run can be given again: the raw
        # profile takes a name of its own, so no later run writes into it.
        os.replace(written, job["raw"])
        return None
    stop.set()
    return job, problem


def main():
    started = time.monotonic()
    listed, corpus_count, made, left = jobs()
    with ThreadPoolExecutor(max_workers=THREADS) as pool:
        failed = [outcome for outcome in pool.map(run, listed) if outcome is not None]
    if failed:
        job, problem = failed[0]
        with open(job["stderr"], encoding="utf-8", errors="replace") as text:
            sys.stderr.writelines(text.readlines()[-STDERR_TAIL:])
        fail(f"{problem} on {job['label']}")
    print(
        f"ran the committed corpora: {corpus_count} corpora, {made} runs made in {len(listed)} processes, "
        f"{sum(left.values())} left out ({left['fasta_in_cache']} of a fasta_in_cache corpus, "
        f"{left['generated']} naming {GENERATED}) ({round(time.monotonic() - started)} s)"
    )


try:
    main()
except (OSError, ValueError) as error:
    fail(f"the corpus runs stopped: {error}")
PY

raws=()
while IFS= read -r -d '' raw; do
    raws+=("$raw")
done < <(find "$work/raw" -name '*.profraw' -print0 | LC_ALL=C sort -z)
merged="$work/merged.profdata"
started=$SECONDS
"$profdata" merge -o "$merged" "${raws[@]}" || fail "$profdata could not merge the ${#raws[@]} raw profiles"
[[ -s "$merged" ]] || fail "$profdata wrote no profile from the ${#raws[@]} raw profiles"
size="$(wc -c <"$merged" | tr -d ' ')" && digest="$(sha256sum "$merged" | cut -d' ' -f1)" ||
    fail "could not measure the merged profile"
[[ "$size" -ge "$merged_floor" ]] || fail "the merged profile holds $size bytes, under the floor of $merged_floor"
functions="$("$profdata" show "$merged" 2>/dev/null | sed -n 's/^Total functions: \([0-9][0-9]*\)$/\1/p')" || functions=""
[[ "$functions" =~ ^[0-9]+$ ]] || fail "$profdata show states no count of the merged profile's functions"
[[ "$functions" -ge "$functions_floor" ]] ||
    fail "the merged profile names $functions functions, under the floor of $functions_floor"
echo "merged ${#raws[@]} raw profiles: $size bytes, $functions functions ($((SECONDS - started)) s)"

# The release's own build of `vep`, with the merged profile. cargo shows the
# two warnings counted here for the workspace's own crates and silences every
# other crate's, so the counts cover the workspace's crates, as the release's do.
started=$SECONDS
(cd "$tree" && env "${cleared[@]}" \
    RUSTFLAGS="-C target-cpu=$CPU -Cprofile-use=$merged -Cllvm-args=-pgo-warn-missing-function" \
    SOURCE_DATE_EPOCH="$clock" \
    "$zigbuild" zigbuild --release --locked --target "$TARGET.$GLIBC_FLOOR" --bin vep \
    --target-dir "$work/target") 2>&1 | tee "$work/proof-build.log" ||
    fail "cargo-zigbuild could not build vep with the merged profile for $archive"
missing="$(grep -c 'no profile data available for function' "$work/proof-build.log")" || missing=0
changed="$(grep -c 'function control flow change detected' "$work/proof-build.log")" || changed=0
echo "built vep with the merged profile: $missing functions the profile lacks, $changed whose control flow differs from the profile ($((SECONDS - started)) s)"
[[ "$missing" -eq 0 && "$changed" -eq 0 ]] ||
    fail "the merged profile is not a profile of this build: $missing functions missing, $changed changed"

mkdir -p "$(dirname "$profile")" && mv "$merged" "$profile" || fail "could not write $profile"
echo "wrote $profile, the $PROFILE of $archive (target-cpu $CPU): $size bytes, sha256 $digest, $functions functions, ${#raws[@]} raw profiles merged, proof build: $missing functions the profile lacks, $changed whose control flow differs"
