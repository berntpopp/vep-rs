#!/usr/bin/env bash
# Tests for train_profile.sh: on a fabricated tree of one commit whose release
# workflow states a recipe and that holds three fabricated corpora and a
# directory that is none, stub `zig`, `cargo-zigbuild`, `rustc`, `vep` and
# `llvm-profdata` record the instrumented build, the input runs, the corpus
# runs, the merge and the proof build the script asks for. The archive
# argument picks the row whose recipe the builds follow. Held: both builds'
# commands, flags, clock and cleared variables; the cargo shim and the linker
# wrapper, each by running it; each input run's command and their order; the
# command, directory and environment of the corpus runs (a default run, a
# flag set, a stdin run, an Ensembl-layout cache); the runs left out and
# their counts; the merge's sorted inputs; the proof build's two counts. Each
# fail-closed gate (arguments, archive, host architecture, a cargo profile
# override, input paths, an existing work directory or profile, a build tool
# that is absent or of another version, the merge tool, a tree with no commit
# of its own, a failed build, a missing binary, a failed run, a run whose raw
# profile is under its floor, a manifest the harness refuses, a failed merge,
# a merged profile under its floors, a proof build that fails or warns) is
# shown to stop the run with no profile written. Four checks read the tree's
# own files: the golden-test harness for the fixed arguments and the formats
# the script repeats, and the release workflow for the build command and the
# proof it shares.
#
# Bash, git, python3 and coreutils (truncate, timeout). No compiler, no
# network. The script runs on a fabricated tree, so nothing is written into
# this one.
# Run: bash scripts/release/test_train_profile.sh
set -uo pipefail

PASS=0
FAIL=0
ok() {
    PASS=$((PASS + 1))
    echo "  ok   $1"
}
bad() {
    FAIL=$((FAIL + 1))
    echo "  FAIL $1"
}

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
ROOT=$(cd "$HERE/../.." && pwd)
SCRIPT="$HERE/train_profile.sh"
HARNESS="$ROOT/crates/vep-cli/tests/common/mod.rs"
RELEASE_YML="$ROOT/.github/workflows/release.yml"
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

TREE="$TMP/tree"
STUBS="$TMP/bin"
LOG="$TMP/calls.log"
LINKS="$TMP/links.log"
ARCHIVE=aarch64-unknown-linux-gnu-sve2
TARGET=aarch64-unknown-linux-gnu
TOOLCHAIN_HOST=stub-arch-unknown-linux-gnu
GOLDEN="$TREE/tests/golden"
PLAIN="$GOLDEN/116/GRCh38"
ENSEMBL="$GOLDEN/116/GRCm39-ensembl"
STAGED="$GOLDEN/116/GRCh37-staged"
mkdir -p "$PLAIN" "$ENSEMBL" "$STAGED" "$GOLDEN/116/GRCh38-tool" "$STUBS" "$TMP/cwd/in/cache" "$TMP/inputs/cache" \
    "$TMP/sysroot/lib/rustlib/$TOOLCHAIN_HOST/bin" "$TMP/other" "$TMP/home" "$TMP/base" "$TMP/openssl" "$TMP/openssl-x86" \
    "$TREE/scripts/docker" "$TREE/.github/workflows"

# The fabricated workflow states the recipe in the shape release_recipe.sh
# reads, one checksum standing for every download it records.
cp "$ROOT/scripts/docker/release_recipe.sh" "$TREE/scripts/docker/" 2>/dev/null
SUM=$(echo "fabricated download" | sha256sum | cut -d' ' -f1)
{
    printf '%s\n' 'env:' '  RUST_TOOLCHAIN: 1.2.3' '  GLIBC_FLOOR: "2.99"' '  ZIG_VERSION: 0.1.2' \
        "  ZIG_SHA256_X86_64_LINUX: $SUM" "  ZIG_SHA256_AARCH64_LINUX: $SUM" '  CARGO_ZIGBUILD_VERSION: 4.5.6' \
        "  TRAINING_PROFILES_SHA256: \"$SUM\"" '  TRAINING_PROFILES_DIR: /fabricated/profiles' \
        '  LINUX_CARGO_HOME: /fabricated/cargo-home' \
        'jobs:' '  build:' '    strategy:' '      matrix:' '        include:'
    while read -r name target cpu zig package; do
        printf '%s\n' "          - target: $target" "            name: $name" "            cpu: $cpu" \
            "            profile: $name.profdata" "            zig: $zig" \
            "            openssl: $package/openssl-9.9.9-habc_0.conda" "            openssl_sha256: $SUM"
    done <<'ROWS'
x86_64-unknown-linux-gnu-generic x86_64-unknown-linux-gnu x86-64-v2 x86_64-linux linux-64
x86_64-unknown-linux-gnu-avx2 x86_64-unknown-linux-gnu x86-64-v3 x86_64-linux linux-64
x86_64-unknown-linux-gnu-avx512 x86_64-unknown-linux-gnu x86-64-v4 x86_64-linux linux-64
aarch64-unknown-linux-gnu-generic aarch64-unknown-linux-gnu generic aarch64-linux linux-aarch64
aarch64-unknown-linux-gnu-sve aarch64-unknown-linux-gnu neoverse-v1 aarch64-linux linux-aarch64
aarch64-unknown-linux-gnu-sve2 aarch64-unknown-linux-gnu neoverse-v2 aarch64-linux linux-aarch64
ROWS
    printf '%s\n' '          - target: aarch64-apple-darwin' '            name: aarch64-apple-darwin'
} >"$TREE/.github/workflows/release.yml"

# The plain corpus names neither assembly nor species. Its `seeded` flag set
# names {generated}, and its `runs` list holds a process expectation.
echo "##fileformat=VCFv4.2" >"$PLAIN/variants.vcf"
echo "an input of another format" >"$PLAIN/other.txt"
echo "piped-input" >"$PLAIN/piped.vcf"
cat >"$PLAIN/manifest.json" <<'JSON'
{
  "fasta": "reference.fa.gz",
  "flags": ["--hgvs", "--custom", "file={corpus}/extra.bed.gz,short_name=extra", "--dir_plugins", "{plugins}"],
  "flag_sets": [
    {"name": "picked", "flags": ["--pick", "--plugin", "Made,{plugins}/made.tsv"], "input": "other.txt", "formats": ["tab", "json"]},
    {"name": "piped", "flags": ["--format", "vcf"], "input": "piped.vcf", "stdin": true, "formats": ["vcf"]},
    {"name": "older", "flags": ["--grch37", "--symbol"], "formats": ["default"]},
    {"name": "seeded", "flags": ["--plugin", "Seeded,{generated}/seeded.txt"]}
  ],
  "runs": [{"name": "process", "argv": ["--process-expectation"], "expect": {"exit": 0}}]
}
JSON
echo "##fileformat=VCFv4.2" >"$ENSEMBL/variants.vcf"
cat >"$ENSEMBL/manifest.json" <<'JSON'
{
  "species": "mus_musculus",
  "assembly": "GRCm39",
  "cache_layout": "ensembl",
  "flag_sets": [{"name": "symbols", "flags": ["--symbol"]}]
}
JSON
echo "##fileformat=VCFv4.2" >"$STAGED/variants.vcf"
cat >"$STAGED/manifest.json" <<'JSON'
{
  "assembly": "GRCh37",
  "fasta": "reference.fa.gz",
  "fasta_in_cache": true,
  "flags": ["--staged-run"],
  "flag_sets": [{"name": "shifted", "flags": ["--staged-run", "--shift_hgvs", "1"]}]
}
JSON
echo '{"flags": ["--tool-run"]}' >"$GOLDEN/116/GRCh38-tool/manifest.json"
echo "no release directory" >"$GOLDEN/notes.txt"

# The two input triples: the first by absolute paths, the second by paths
# relative to the directory the script is started in.
echo "first input" >"$TMP/inputs/first.vcf"
echo "first reference" >"$TMP/inputs/first.fa"
echo "second input" >"$TMP/cwd/in/second.vcf"
echo "second reference" >"$TMP/cwd/in/second.fa"
INPUTS=("$TMP/inputs/first.vcf" "$TMP/inputs/cache" "$TMP/inputs/first.fa" in/second.vcf in/cache in/second.fa)

# A fabricated tree is a checkout with one commit at a constant time, the time
# train_profile.sh reads. The blank LFS filters keep `git add` storing the files
# themselves on a host where git-lfs is installed.
COMMIT_TIME=1700000000
init_tree() { # init_tree <dir>: a checkout with no commit
    git -C "$1" init -q >/dev/null 2>&1 &&
        git -C "$1" config user.name "train profile test" && git -C "$1" config user.email train-profile-test@example.invalid &&
        git -C "$1" config commit.gpgsign false && git -C "$1" config filter.lfs.clean "" &&
        git -C "$1" config filter.lfs.process "" && git -C "$1" config filter.lfs.required false
}
commit_tree() { # commit_tree <dir>: every file of <dir> in one commit at COMMIT_TIME
    init_tree "$1" && git -C "$1" add -A &&
        GIT_AUTHOR_DATE="$COMMIT_TIME +0000" GIT_COMMITTER_DATE="$COMMIT_TIME +0000" \
            git -C "$1" commit -q -m "fabricated tree" >/dev/null 2>&1
}
commit_tree "$TREE" || bad "git could not commit the fabricated tree"

# rustc: logs where it ran and answers the two questions the script asks.
cat >"$STUBS/rustc" <<'STUB'
#!/usr/bin/env bash
echo "rustc cwd=$PWD args=$*" >>"$STUB_LOG"
case "$*" in
    -vV) printf '%s\n' 'rustc 1.2.3 (fabricated)' 'binary: rustc' "host: $STUB_HOST" "release: ${STUB_RELEASE:-1.2.3}" ;;
    "--print sysroot") echo "$STUB_SYSROOT" ;;
    *) exit 2 ;;
esac
STUB
# cargo: the cargo of the caller's PATH, which the cargo shim runs and a build
# through the stub cargo-zigbuild never reaches. It logs the linker variables
# of cargo's it holds, the shim's own variable and its arguments, one a field,
# and exits as STUB_CARGO_RC says.
cat >"$STUBS/cargo" <<'STUB'
#!/usr/bin/env bash
linkers=$(env | grep -E '^CARGO_TARGET_[A-Z0-9_]+_LINKER=' | sort | tr '\n' ' ')
(IFS='|' && echo "cargo linkers=${linkers}zig=${TRAIN_PROFILE_ZIG_LINKER:-unset} args=$*") >>"$STUB_LOG"
exit "${STUB_CARGO_RC:-2}"
STUB
cat >"$STUBS/zig" <<'STUB'
#!/usr/bin/env bash
[[ "$*" == version ]] || exit 2
echo "${STUB_ZIG_VERSION:-0.1.2}"
STUB
# cargo-zigbuild: answers --version as the tool does. A build logs itself,
# where it ran, the environment a build reads (CARGO, the first entry of PATH,
# RUSTFLAGS, the clock, the linker variables of cargo's, each variable the
# script clears) and its arguments, under `zigbuild` for an instrumented build
# and under `proof` for one that uses a profile. The instrumented build leaves
# the stub vep where a build for --target under --target-dir does, unless
# STUB_BUILD_SKIP is set; the proof build writes to both standard streams,
# STUB_PROOF_MISSING lines of the missing-function warning and
# STUB_PROOF_CHANGED of the changed-function one among them, and leaves a file
# that says what it is in the binary's place. STUB_BUILD_RC and STUB_PROOF_RC
# are the builds' exit statuses.
cat >"$STUBS/cargo-zigbuild" <<'STUB'
#!/usr/bin/env bash
if [[ "$*" == --version ]]; then
    echo "cargo-zigbuild ${STUB_ZIGBUILD_VERSION:-4.5.6}"
    exit 0
fi
tag=zigbuild
[[ "${RUSTFLAGS:-}" == *-Cprofile-use=* ]] && tag=proof
cleared=""
for name in CARGO_ENCODED_RUSTFLAGS CFLAGS CC CARGO_TARGET_DIR CARGO_BUILD_TARGET RUSTC_WRAPPER RUSTC_WORKSPACE_WRAPPER; do
    cleared+="$name:${!name:-unset} "
done
printf '%s\n' "$tag self=$0" "$tag cwd=$PWD" "$tag cargo=${CARGO:-unset}" "$tag path=${PATH%%:*}" \
    "$tag rustflags=${RUSTFLAGS:-unset}" "$tag clock=${SOURCE_DATE_EPOCH:-unset}" \
    "$tag linkers=$(env | grep -E '^CARGO_TARGET_[A-Z0-9_]+_LINKER=' | sort | tr '\n' ' ')" \
    "$tag cleared=$cleared" "$tag args=$*" >>"$STUB_LOG"
[[ "$1 ${2:-}" == "zigbuild --release" ]] || exit 2
triple=""
dir=""
while [[ $# -gt 0 ]]; do
    [[ "$1" == --target ]] && triple="${2%.*.*}"
    [[ "$1" == --target-dir ]] && dir="$2"
    shift
done
if [[ "$tag" == proof ]]; then
    echo "Compiling a fabricated crate" >&2
    for ((i = 0; i < ${STUB_PROOF_MISSING:-0}; i++)); do
        echo "warning: no profile data available for function fabricated_$i Hash = 1" >&2
    done
    for ((i = 0; i < ${STUB_PROOF_CHANGED:-0}; i++)); do
        echo "warning: Profile data for function fabricated_$i is invalid: function control flow change detected (hash mismatch)"
    done
    [[ "${STUB_PROOF_RC:-0}" -eq 0 ]] || exit "$STUB_PROOF_RC"
    echo "Finished a fabricated proof build"
    echo "proof build" >"$dir/$triple/release/vep"
    exit 0
fi
[[ "${STUB_BUILD_RC:-0}" -eq 0 ]] || exit "$STUB_BUILD_RC"
[[ -n "${STUB_BUILD_SKIP:-}" ]] && exit 0
mkdir -p "$dir/$triple/release" && cp "$STUB_VEP" "$dir/$triple/release/vep"
STUB
cat >"$STUBS/uname" <<'STUB'
#!/usr/bin/env bash
[[ "$1" == -m ]] && echo "${STUB_ARCH:-aarch64}"
STUB
# The linker cargo-zigbuild gives cargo: logs its arguments, one a field, and
# exits as STUB_LINK_RC says.
cat >"$TMP/linker" <<'STUB'
#!/usr/bin/env bash
(IFS='|' && echo "linker args=$*") >>"$STUB_LOG"
exit "${STUB_LINK_RC:-0}"
STUB
# vep: logs one line per process (its directory, the environment a run reads,
# the standard input of a stdin run and its arguments), writes to standard
# error as the allocator's report does, and leaves a raw profile at the
# LLVM_PROFILE_FILE path, `%p` its process id: STUB_RAW_BYTES bytes for an
# input run, and for a corpus run a line that names the run. A run whose
# arguments hold STUB_VEP_FAIL exits 3, one that holds STUB_VEP_EMPTY_PROFILE
# leaves an empty raw profile and one that holds STUB_VEP_NO_PROFILE leaves
# none; STUB_VEP_RC is the exit status of every run.
cat >"$TMP/vep" <<'STUB'
#!/usr/bin/env bash
piped=none
[[ "$1 $2" == "-i STDIN" ]] && piped=$(cat)
printf '%s\n' "vep cwd=$PWD home=${HOME:-unset} plugins=${VEP_DIR_PLUGINS:-unset} stray=${VEP_STRAY:-unset} stats=${MIMALLOC_SHOW_STATS:-unset} profile=${LLVM_PROFILE_FILE:-unset} stdin=$piped args=$*" >>"$STUB_LOG"
echo "allocator report of $$" >&2
if [[ -n "${STUB_VEP_FAIL:-}" && "$*" == *"$STUB_VEP_FAIL"* ]]; then
    echo "stub vep fails" >&2
    exit 3
fi
raw="${LLVM_PROFILE_FILE//%p/$$}"
if [[ -n "${STUB_VEP_EMPTY_PROFILE:-}" && "$*" == *"$STUB_VEP_EMPTY_PROFILE"* ]]; then
    : >"$raw"
elif [[ -z "${STUB_VEP_NO_PROFILE:-}" || "$*" != *"$STUB_VEP_NO_PROFILE"* ]]; then
    out=""
    while [[ $# -gt 0 ]]; do
        [[ "$1" == -o ]] && out="$2"
        shift
    done
    if [[ "$raw" == */raw/input-* ]]; then
        truncate -s "${STUB_RAW_BYTES:-1000000}" "$raw"
    else
        echo "raw profile of $out" >"$raw"
    fi
fi
exit "${STUB_VEP_RC:-0}"
STUB
# llvm-profdata: logs itself and its arguments. `merge` writes a merged
# profile of STUB_MERGED_BYTES bytes, or none under STUB_MERGE_EMPTY; `show`
# prints the tool's summary, STUB_FUNCTIONS its count of functions.
cat >"$TMP/sysroot/lib/rustlib/$TOOLCHAIN_HOST/bin/llvm-profdata" <<'STUB'
#!/usr/bin/env bash
echo "profdata self=$0 args=$*" >>"$STUB_LOG"
case "$1" in
    merge)
        [[ "$2" == -o ]] || exit 2
        [[ "${STUB_MERGE_RC:-0}" -eq 0 ]] || exit "$STUB_MERGE_RC"
        [[ -n "${STUB_MERGE_EMPTY:-}" ]] || truncate -s "${STUB_MERGED_BYTES:-4000000}" "$3"
        ;;
    show)
        [[ "${STUB_SHOW_RC:-0}" -eq 0 ]] || exit "$STUB_SHOW_RC"
        printf '%s\n' 'Instrumentation level: IR  entry_first = 0  instrument_loop_entries = 0' \
            "Total functions: ${STUB_FUNCTIONS-10000}" 'Maximum function count: 7' 'Total number of blocks: 11' \
            'Total count: 13'
        ;;
    *) exit 2 ;;
esac
STUB
cp "$TMP/sysroot/lib/rustlib/$TOOLCHAIN_HOST/bin/llvm-profdata" "$TMP/other/llvm-profdata"
chmod +x "$STUBS"/* "$TMP/vep" "$TMP/linker" "$TMP/sysroot/lib/rustlib/$TOOLCHAIN_HOST/bin/llvm-profdata" "$TMP/other/llvm-profdata"

# A PATH that holds no zig, and one that holds no cargo-zigbuild, whatever the
# host has installed: the other stubs and the commands the script runs before
# it asks for its build tools.
for tool in bash env sed tr dirname grep git python3; do
    ln -s "$(command -v "$tool")" "$TMP/base/$tool"
done
for absent in zig cargo-zigbuild; do
    mkdir -p "$TMP/no-$absent"
    cp "$STUBS"/* "$TMP/no-$absent/"
    rm "$TMP/no-$absent/$absent"
done

# The caller's environment holds the target's OpenSSL for both architectures,
# every variable the script clears from its builds (a linker of the caller's
# for each target among them), a RUSTFLAGS and a clock of the caller's, and
# what must not reach a run (HOME, VEP_DIR_PLUGINS and another VEP_ variable).
export AARCH64_UNKNOWN_LINUX_GNU_OPENSSL_DIR="$TMP/openssl" X86_64_UNKNOWN_LINUX_GNU_OPENSSL_DIR="$TMP/openssl-x86"
export CARGO_TARGET_AARCH64_UNKNOWN_LINUX_GNU_LINKER="$TMP/callers-arm64-linker"
export CARGO_TARGET_X86_64_UNKNOWN_LINUX_GNU_LINKER="$TMP/callers-x86-linker"
train() { # train [VAR=value | -VAR ...] -- <argument> ...: the script, started in $TMP/cwd; -VAR leaves VAR unset
    local vars=() drop=()
    while [[ "$1" != -- ]]; do
        if [[ "$1" == -* ]]; then
            drop+=(-u "${1#-}")
        else
            vars+=("$1")
        fi
        shift
    done
    shift
    : >"$LOG"
    (cd "$TMP/cwd" && env -u THREADS -u LLVM_PROFDATA ${drop[@]+"${drop[@]}"} PATH="$STUBS:$PATH" STUB_LOG="$LOG" STUB_VEP="$TMP/vep" \
        STUB_HOST="$TOOLCHAIN_HOST" STUB_SYSROOT="$TMP/sysroot" HOME="$TMP/home" VEP_STRAY=set VEP_DIR_PLUGINS="$TMP/elsewhere" \
        RUSTFLAGS="-C debuginfo=2" CARGO_ENCODED_RUSTFLAGS="-Cdebuginfo=2" CFLAGS=-O0 CC=callers-cc CARGO=callers-cargo \
        CARGO_TARGET_DIR="$TMP/callers-target" CARGO_BUILD_TARGET=callers-triple RUSTC_WRAPPER=callers-wrapper \
        RUSTC_WORKSPACE_WRAPPER=callers-workspace-wrapper SOURCE_DATE_EPOCH=1 \
        ${vars[@]+"${vars[@]}"} bash "$SCRIPT" "$@")
}
# What the stub cargo-zigbuild logs of the variables the script clears when a
# build holds none of them.
CLEARED="CARGO_ENCODED_RUSTFLAGS:unset CFLAGS:unset CC:unset CARGO_TARGET_DIR:unset CARGO_BUILD_TARGET:unset"
CLEARED+=" RUSTC_WRAPPER:unset RUSTC_WORKSPACE_WRAPPER:unset "

# The furthest step the log shows: none, build, input, corpora, merge or proof.
reached() {
    local step=none
    grep -q '^zigbuild args=zigbuild --release ' "$LOG" && step=build
    grep -q '^vep .*/out/input-' "$LOG" && step=input
    grep -q '^vep .*/out/corpora/' "$LOG" && step=corpora
    grep -q '^profdata ' "$LOG" && step=merge
    grep -q '^proof args=zigbuild --release ' "$LOG" && step=proof
    echo "$step"
}

logged() { # logged <line>: the log holds the line whole
    grep -qxF -- "$1" "$LOG"
}
logged_end() { # logged_end <text>: a log line ends with the text
    awk -v want="$1" 'length($0) >= length(want) && substr($0, length($0) - length(want) + 1) == want { found = 1 } END { exit !found }' "$LOG"
}
linked() { # linked <line>: the log of the shim files' own runs holds the line whole
    grep -qxF -- "$1" "$LINKS"
}

# The runs below take numbered directories, since train_profile.sh refuses a
# work directory or a profile that exists.
SEQ=0

# The standard error of the last expect_fail run.
ERR=""

# expect_fail <name> <stderr substring> <furthest step reached> [VAR=value | -VAR ...]
# ARCHIVE in the caller's env overrides the sve2 archive.
expect_fail() {
    local name="$1" want="$2" step="$3" work profile rc
    shift 3
    SEQ=$((SEQ + 1))
    work="$TMP/work-$SEQ"
    profile="$TMP/profile-$SEQ.profdata"
    ERR=$(train "$@" -- "$TREE" "$ARCHIVE" "$work" "$profile" "${INPUTS[@]}" 2>&1 >/dev/null)
    rc=$?
    if [[ "$rc" -eq 1 && "$ERR" == *"ERROR: [train_profile] "*"$want"* && ! -e "$profile" && "$(reached)" == "$step" &&
        "$(grep -c '^ERROR: \[train_profile\] ' <<<"$ERR")" -eq 1 ]]; then
        ok "$name"
    else
        bad "$name (rc=$rc, profile=$([[ -e "$profile" ]] && echo yes || echo no), reached=$(reached), stderr: $ERR)"
    fi
}

expect_refusal() { # expect_refusal <name> <stderr substring> <argument> ...: refused before any tool is asked
    local name="$1" want="$2" err rc
    shift 2
    err=$(train -- "$@" 2>&1 >/dev/null)
    rc=$?
    if [[ "$rc" -eq 1 && "$err" == "ERROR: [train_profile] "*"$want"* && "$(wc -l <<<"$err")" -eq 1 && ! -s "$LOG" ]]; then
        ok "$name"
    else
        bad "$name (rc=$rc, calls: $(cat "$LOG"), stderr: $err)"
    fi
}

bash -n "$SCRIPT" && ok "train_profile.sh parses" || bad "train_profile.sh has a syntax error"

WORK="$TMP/work-good"
PROFILE="$TMP/profiles/good.profdata"
out=$(train -- "$TREE" "$ARCHIVE" "$WORK" "$PROFILE" "${INPUTS[@]}" 2>"$TMP/good.stderr")
rc=$?
[[ "$rc" -eq 0 && "$(wc -c <"$PROFILE" 2>/dev/null)" -eq 4000000 && ! -e "$WORK/merged.profdata" ]] &&
    ok "a training writes the merged profile at the path asked for" ||
    bad "a training wrote no profile (rc=$rc, stderr: $(cat "$TMP/good.stderr"))"
[[ -d "$WORK/target" && -d "$WORK/shim" && -d "$WORK/raw" && -d "$WORK/out/corpora" && -f "$WORK/proof-build.log" ]] &&
    ok "the work directory keeps the build, the shim files, the raw profiles, the training outputs and the proof build's log" ||
    bad "the work directory: $(ls "$WORK" 2>&1)"

# The instrumented build.
logged "zigbuild args=zigbuild --release --locked --target $TARGET.2.99 --bin vep --target-dir $WORK/target" &&
    ok "the instrumented vep is the release's locked build of vep for the row's target and glibc floor, under the work directory" ||
    bad "the build command: $(grep '^zigbuild args=' "$LOG")"
logged "zigbuild self=$STUBS/cargo-zigbuild" && ! grep -q '^cargo ' "$LOG" &&
    ok "the build runs the cargo-zigbuild of PATH by its path, and the script itself starts no cargo" ||
    bad "the build's tool: $(grep -E '^(zigbuild self=|cargo )' "$LOG")"
logged "zigbuild cwd=$TREE" && logged "rustc cwd=$TREE args=-vV" && logged "rustc cwd=$TREE args=--print sysroot" &&
    ok "cargo-zigbuild and rustc are started inside the tree" ||
    bad "cargo-zigbuild or rustc ran elsewhere: $(grep -E '^(zigbuild|rustc) cwd=' "$LOG")"
logged "zigbuild rustflags=-C target-cpu=neoverse-v2 -Cprofile-generate=$WORK/raw" &&
    ok "the instrumented build's flags are the row's target-cpu and the instrumentation alone: no linker, and nothing of the caller's RUSTFLAGS" ||
    bad "the instrumented build's flags: $(grep '^zigbuild rustflags=' "$LOG")"
logged "zigbuild cargo=$WORK/shim/cargo" && logged "zigbuild path=$WORK/shim" &&
    ok "the instrumented build gives cargo-zigbuild the cargo shim, as CARGO and as the first entry of PATH" ||
    bad "the instrumented build's cargo: $(grep -E '^zigbuild (cargo|path)=' "$LOG")"
logged "zigbuild cleared=$CLEARED" && logged "zigbuild linkers=CARGO_TARGET_X86_64_UNKNOWN_LINUX_GNU_LINKER=$TMP/callers-x86-linker " &&
    ok "the instrumented build holds none of the variables the recipe clears, the caller's linker for the target among them" ||
    bad "the variables the instrumented build holds: $(grep -E '^zigbuild (cleared|linkers)=' "$LOG")"
logged "zigbuild clock=$COMMIT_TIME" &&
    ok "the build's clock is the time of the tree's commit, whatever SOURCE_DATE_EPOCH the caller holds" ||
    bad "the build's clock, $COMMIT_TIME expected: $(grep '^zigbuild clock=' "$LOG")"
grep -qE "^built the instrumented vep for $ARCHIVE \(target-cpu neoverse-v2, glibc floor 2\.99\) \([0-9]+ s\)\$" <<<"$out" &&
    ok "the build's line names the archive, its target-cpu and the glibc floor" ||
    bad "the build's line: $(head -n 1 <<<"$out")"

# The two shim files, each run as the build runs it.
[[ "$(ls "$WORK/shim" | tr '\n' ' ')" == "cargo linker " && "$(ls -l "$WORK/shim/cargo" | cut -c1-10)" == "-rwxr-xr-x" &&
    "$(ls -l "$WORK/shim/linker" | cut -c1-10)" == "-rwxr-xr-x" &&
    "$(head -n 1 "$WORK/shim/cargo")" == '#!/bin/bash' && "$(head -n 1 "$WORK/shim/linker")" == '#!/bin/bash' ]] &&
    ok "the shim directory holds the cargo shim and the linker wrapper alone, both mode 755 and run by /bin/bash" ||
    bad "the shim directory: $(ls -l "$WORK/shim" 2>&1)"
: >"$LINKS"
timeout 10 env -u CARGO_TARGET_X86_64_UNKNOWN_LINUX_GNU_LINKER -u TRAIN_PROFILE_ZIG_LINKER CARGO_TARGET_AARCH64_UNKNOWN_LINUX_GNU_LINKER="$TMP/linker" \
    STUB_LOG="$LINKS" STUB_CARGO_RC=5 "$WORK/shim/cargo" build --release "a b"
[[ $? -eq 5 ]] && linked "cargo linkers=CARGO_TARGET_AARCH64_UNKNOWN_LINUX_GNU_LINKER=$WORK/shim/linker zig=$TMP/linker args=build|--release|a b" &&
    ok "the cargo shim keeps the linker cargo-zigbuild chose, puts the wrapper in its place and runs the cargo of the caller's PATH with its arguments, ending as it ends" ||
    bad "the cargo shim: $(cat "$LINKS")"
: >"$LINKS"
timeout 10 env -u CARGO_TARGET_X86_64_UNKNOWN_LINUX_GNU_LINKER CARGO_TARGET_AARCH64_UNKNOWN_LINUX_GNU_LINKER="$TMP/a-later-linker" \
    TRAIN_PROFILE_ZIG_LINKER="$TMP/linker" STUB_LOG="$LINKS" "$WORK/shim/cargo" metadata
linked "cargo linkers=CARGO_TARGET_AARCH64_UNKNOWN_LINUX_GNU_LINKER=$TMP/a-later-linker zig=$TMP/linker args=metadata" &&
    ok "called again with its own variable set, the cargo shim swaps nothing" || bad "the cargo shim called again: $(cat "$LINKS")"
: >"$LINKS"
timeout 10 env -u CARGO_TARGET_X86_64_UNKNOWN_LINUX_GNU_LINKER -u CARGO_TARGET_AARCH64_UNKNOWN_LINUX_GNU_LINKER -u TRAIN_PROFILE_ZIG_LINKER \
    STUB_LOG="$LINKS" "$WORK/shim/cargo" --version
linked "cargo linkers=zig=unset args=--version" &&
    ok "a call that holds no linker of cargo-zigbuild's passes through the cargo shim as it is" || bad "the cargo shim without a linker: $(cat "$LINKS")"
: >"$LINKS"
timeout 10 env TRAIN_PROFILE_ZIG_LINKER="$TMP/linker" STUB_LOG="$LINKS" \
    "$WORK/shim/linker" vep.o -u first -Wl,--as-needed "a b.rlib" -o vep -u __llvm_profile_runtime &&
    linked "linker args=vep.o|-Wl,-u,first|-Wl,--as-needed|a b.rlib|-o|vep|-Wl,-u,__llvm_profile_runtime" &&
    ok "the linker wrapper joins a pair in the middle of the link line and one at its end, every other word in its place, and runs the linker the cargo shim kept" ||
    bad "the linker wrapper: $(cat "$LINKS")"
: >"$LINKS"
timeout 10 env TRAIN_PROFILE_ZIG_LINKER="$TMP/linker" STUB_LOG="$LINKS" "$WORK/shim/linker" vep.o "a b.rlib" -o vep -u &&
    linked "linker args=vep.o|a b.rlib|-o|vep|-u" &&
    ok "a link line without a pair passes through the linker wrapper as it is" || bad "the linker wrapper without a pair: $(cat "$LINKS")"
timeout 10 env TRAIN_PROFILE_ZIG_LINKER="$TMP/linker" STUB_LOG="$LINKS" STUB_LINK_RC=7 "$WORK/shim/linker" vep.o >/dev/null 2>&1
[[ $? -eq 7 ]] && ok "the linker wrapper ends as the linker does" || bad "the linker wrapper did not pass the linker's exit status on"

shared=""
while IFS= read -r fragment; do
    grep -qF -- "$fragment" "$SCRIPT" && grep -qF -- "$fragment" "$ROOT/scripts/docker/stage_tree.sh" || shared+=" [$fragment]"
done <<'FRAGMENTS'
value() { sed -n "s/^$1=//p" <<<"$recipe"; }
|| fail "release.yml states no build recipe for '$archive'"
needs a host of architecture ${TARGET%%-*}, not $
| tr 'a-z-' 'A-Z_')_OPENSSL_DIR
-c log.showSignature=false log -1 --format=%ct 2>/dev/null)" || clock=""
rev-parse --show-toplevel 2>/dev/null)" -ef "$
&& "$clock" =~ ^[0-9]+$ ]] ||
has no commit of its own to take the build clock from"
SOURCE_DATE_EPOCH="$clock"
zigbuild --release --locked --target "$TARGET.$GLIBC_FLOOR"
FRAGMENTS
[[ -z "$shared" ]] &&
    ok "the recipe, the host check, the OpenSSL variable, the build clock and the build are read with the commands of scripts/docker/stage_tree.sh" ||
    bad "a command train_profile.sh and stage_tree.sh do not share:$shared"

# release.yml's step that builds `vep` with its profile, and the two builds of
# train_profile.sh: one command, the generate flag in the instrumented build
# where the workflow and the proof build have the use flag.
trained=$(awk '
    /^      - / { if (step ~ /-Cprofile-use=/) printf "%s", step; step = "" }
    { step = step $0 "\n" }
    END { if (step ~ /-Cprofile-use=/) printf "%s", step }' "$RELEASE_YML")
build_of() { # build_of <n>: the n-th build command of train_profile.sh
    awk -v want="$1" '
        /^\(cd "\$tree" && env / { n++; on = 1 }
        on && n == want { print }
        on && /--target-dir "\$work\/target"\)/ { on = 0 }' "$SCRIPT"
}
build=$(build_of 1)
proof=$(build_of 2)
differ=""
for fragment in "zigbuild --release --locked --target" " --bin vep "; do
    grep -qF -- "$fragment" <<<"$trained" && grep -qF -- "$fragment" <<<"$build" && grep -qF -- "$fragment" <<<"$proof" || differ+=" [$fragment]"
done
grep -qF -- "-Cprofile-generate=" <<<"$build" && ! grep -qF -- "-Cprofile-use=" <<<"$build" && ! grep -qF -- "-Cprofile-generate=" "$RELEASE_YML" ||
    differ+=" [-Cprofile-generate= in the instrumented build alone]"
[[ -z "$differ" && -z "$(build_of 3)" ]] &&
    ok "both builds are the command of release.yml's trained step for vep, the instrumented one with -Cprofile-generate= where the workflow has -Cprofile-use=" ||
    bad "release.yml's trained step and train_profile.sh's builds differ in:$differ"
differ=""
for fragment in "-Cprofile-use=" ' -Cllvm-args=-pgo-warn-missing-function" \'; do
    grep -qF -- "$fragment" <<<"$trained" && grep -qF -- "$fragment" <<<"$proof" || differ+=" [$fragment]"
done
grep -qF -- "-Cprofile-generate=" <<<"$proof" && differ+=" [-Cprofile-generate= in the proof build]"
while IFS= read -r fragment; do
    grep -qF -- "$fragment" <<<"$trained" && grep -qF -- "$fragment" "$SCRIPT" || differ+=" [$fragment]"
done <<'FRAGMENTS'
2>&1 | tee "$
missing="$(grep -c 'no profile data available for function' "$
changed="$(grep -c 'function control flow change detected' "$
)" || missing=0
)" || changed=0
FRAGMENTS
[[ -z "$differ" ]] &&
    ok "the proof build's flags, its log and the two counts are the ones release.yml's trained step writes" ||
    bad "release.yml's trained step and train_profile.sh's proof differ in:$differ"

# The input runs.
input_run() { # input_run <n> <vcf> <cache> <fasta>: the end of the line an input run logs
    echo "stats=1 profile=$WORK/raw/input-$1-%p.profraw stdin=none args=-i $2 -o $WORK/out/input-$1.txt --offline --json_cache $3 --fasta $4" \
        "--fork 16 --buffer_size 5000 --force --no_stats --quiet"
}
logged_end "$(input_run 1 "$TMP/inputs/first.vcf" "$TMP/inputs/cache" "$TMP/inputs/first.fa")" &&
    ok "the first input run is the stated command on the first triple, with the allocator's report on and a raw profile of its own" ||
    bad "the first input run: $(grep '/out/input-1' "$LOG")"
logged_end "$(input_run 2 "$TMP/cwd/in/second.vcf" "$TMP/cwd/in/cache" "$TMP/cwd/in/second.fa")" &&
    ok "the second input run is the same command on the second triple, its relative paths made absolute" ||
    bad "the second input run: $(grep '/out/input-2' "$LOG")"
[[ "$(grep -c "^vep cwd=.* home=$WORK/home plugins=unset stray=unset stats=1 profile=$WORK/raw/input-" "$LOG")" -eq 2 ]] &&
    ok "no VEP_ variable and no home of the caller reaches an input run" ||
    bad "the input runs' environment: $(grep '/raw/input-' "$LOG" | cut -c1-200)"
order=$(grep -nE '^(zigbuild args=|vep |profdata |proof args=)' "$LOG" |
    sed -E 's/^([0-9]+):(zigbuild|profdata|proof).*/\1 \2/; s/^([0-9]+):vep .*\/out\/(input-[0-9]+|corpora)[./].*/\1 \2/' |
    awk '{ if ($2 != last) printf "%s ", $2; last = $2 }')
[[ "$order" == "zigbuild input-1 input-2 corpora profdata proof " ]] &&
    ok "the instrumented build, the input runs in the order given, the corpus runs, the merge and the proof build follow one another" ||
    bad "the order of the steps: $order"
grep -q "^allocator report of " "$WORK/out/input-1.stderr" && grep -q "^allocator report of " "$WORK/out/input-2.stderr" &&
    ! grep -q "allocator report" "$TMP/good.stderr" &&
    ok "each input run's standard error is kept beside its output and off the terminal" ||
    bad "the input runs' standard error: $(cat "$TMP/good.stderr")"

# A corpus run's line opens with its directory and environment, the same for
# every run of the corpus.
started() { # started <corpus directory>
    echo "vep cwd=$1 home=$WORK/home plugins=$1 stray=unset stats=1 profile=$WORK/raw/corpora-%p.profraw"
}
plain=$(started "$PLAIN")
ensembl=$(started "$ENSEMBL")
cache="--offline --json_cache $PLAIN/json_cache --species homo_sapiens"
fixed="--buffer_size 5000 --force_overwrite --no_stats --quiet"
flags="--hgvs --custom file=$PLAIN/extra.bed.gz,short_name=extra --dir_plugins $PLAIN/plugin_data"
fasta="--fasta $PLAIN/reference.fa.gz"
outs="$WORK/out/corpora/116"
logged "$plain stdin=none args=-i $PLAIN/variants.vcf $cache --assembly GRCh38 $fixed $flags $fasta -o $outs-GRCh38-default-default.out" &&
    ok "a manifest's own run is the harness's command: its input, cache, species, assembly, fixed arguments, flags, fasta and output" ||
    bad "the default run: $(grep 'GRCh38-default-default' "$LOG")"
logged "$plain stdin=none args=-i $PLAIN/other.txt $cache --assembly GRCh38 $fixed --pick --plugin Made,$PLAIN/plugin_data/made.tsv $fasta -o $outs-GRCh38-picked-tab.out --tab" &&
    ok "a flag set runs its own flags on its own input" || bad "the flag set run: $(grep 'GRCh38-picked-tab' "$LOG")"
logged "$plain stdin=piped-input args=-i STDIN $cache --assembly GRCh38 $fixed --format vcf $fasta -o $outs-GRCh38-piped-vcf.out --vcf" &&
    ok "a stdin run names STDIN and reads its input file on standard input" || bad "the stdin run: $(grep 'GRCh38-piped-vcf' "$LOG")"
logged "$plain stdin=none args=-i $PLAIN/variants.vcf $cache $fixed --grch37 --symbol $fasta -o $outs-GRCh38-older-default.out" &&
    ok "a run under --grch37 passes no --assembly" || bad "the --grch37 run: $(grep 'GRCh38-older-default' "$LOG")"
cache="--offline --cache --dir_cache $ENSEMBL/cache_root --cache_version 116 --species mus_musculus"
logged "$ensembl stdin=none args=-i $ENSEMBL/variants.vcf $cache --assembly GRCm39 $fixed -o $outs-GRCm39-ensembl-default-json.out --json" &&
    ok "an Ensembl-layout corpus names its cache root and release, its species and assembly, and no fasta where the manifest names none" ||
    bad "the Ensembl-layout run: $(grep 'GRCm39-ensembl-default-json' "$LOG")"
[[ "$(grep -c "^$plain " "$LOG")" -eq 8 && "$(grep -c "^$ensembl " "$LOG")" -eq 8 ]] &&
    ok "every corpus run starts in its corpus directory, with VEP_DIR_PLUGINS naming it and no other VEP_ variable of the caller's" ||
    bad "the corpus runs' directory and environment: $(grep -c '/out/corpora/' "$LOG") runs logged"
[[ -d "$WORK/home/.vep/Plugins" && -z "$(ls -A "$WORK/home/.vep/Plugins")" ]] &&
    ok "the corpus runs' HOME is a directory of the work directory that holds an empty .vep/Plugins" ||
    bad "the corpus runs' HOME: $(ls -A "$WORK/home" 2>&1)"
formats=""
for run in GRCh38-default GRCh38-picked GRCh38-piped GRCh38-older GRCm39-ensembl-default GRCm39-ensembl-symbols; do
    formats+="$run:"
    for format in default tab vcf json; do
        flag=" --$format"
        [[ "$format" == default ]] && flag=""
        grep -q -- "-o $WORK/out/corpora/116-$run-$format.out$flag\$" "$LOG" && formats+="$format,"
    done
    formats+=" "
done
want="GRCh38-default:default,tab,vcf,json, GRCh38-picked:tab,json, GRCh38-piped:vcf, GRCh38-older:default, "
want+="GRCm39-ensembl-default:default,tab,vcf,json, GRCm39-ensembl-symbols:default,tab,vcf,json, "
[[ "$formats" == "$want" ]] &&
    ok "a run is made once per format it compares, all four where it names none, each with its format flag last and none for the default format" ||
    bad "the formats run: $formats"
[[ "$(grep -c '^vep ' "$LOG")" -eq 18 ]] && ! grep -qE 'staged|seeded|generated|process-expectation|tool-run' "$LOG" &&
    ok "a fasta_in_cache corpus, a run naming {generated}, a manifest's process expectations and a directory without variants.vcf are not run" ||
    bad "the runs made, 18 expected: $(grep -c '^vep ' "$LOG"); $(grep -E 'staged|seeded|generated|process-expectation|tool-run' "$LOG")"
grep -qE '^ran the committed corpora: 3 corpora, 6 runs made in 16 processes, 3 left out \(2 of a fasta_in_cache corpus, 1 naming \{generated\}\) \([0-9]+ s\)$' <<<"$out" &&
    ok "the corpora, the runs made and the runs left out are counted by reason in one line" ||
    bad "the closing line of the corpus runs: $out"
[[ "$(cat "$WORK/raw/corpora-116-GRCh38-picked-tab.profraw" 2>/dev/null)" == "raw profile of $WORK/out/corpora/116-GRCh38-picked-tab.out" &&
    "$(find "$WORK/raw" -name 'corpora-116-*.profraw' | wc -l)" -eq 16 && "$(find "$WORK/raw" -name 'corpora-*.profraw' | wc -l)" -eq 16 ]] &&
    ok "each corpus run's raw profile is kept under the run's own name" ||
    bad "the corpus runs' raw profiles: $(ls "$WORK/raw")"
grep -q "^allocator report of " "$WORK/out/corpora/116-GRCh38-piped-vcf.stderr" &&
    ok "each corpus run's standard error is kept beside its output" || bad "no standard error kept for a corpus run: $(ls "$WORK/out/corpora")"

# The merge.
profdata="profdata self=$TMP/sysroot/lib/rustlib/$TOOLCHAIN_HOST/bin/llvm-profdata"
sorted=$(find "$WORK/raw" -name '*.profraw' | LC_ALL=C sort | tr '\n' ' ')
logged "$profdata args=merge -o $WORK/merged.profdata ${sorted% }" && [[ "$(wc -w <<<"$sorted")" -eq 18 ]] &&
    ok "the toolchain's own llvm-profdata merges every raw profile, sorted, into a file of the work directory" ||
    bad "the merge: $(grep '^profdata ' "$LOG")"
logged "$profdata args=show $WORK/merged.profdata" &&
    grep -qE '^merged 18 raw profiles: 4000000 bytes, 10000 functions \([0-9]+ s\)$' <<<"$out" &&
    ok "the merged profile's functions are read from the same tool's summary, and the merge's line states the raw profiles, the bytes and the functions" ||
    bad "the merged profile's summary: $(grep '^profdata .*args=show' "$LOG"); $(grep '^merged ' <<<"$out")"

# The proof build.
logged "proof args=zigbuild --release --locked --target $TARGET.2.99 --bin vep --target-dir $WORK/target" &&
    logged "proof self=$STUBS/cargo-zigbuild" && logged "proof cwd=$TREE" &&
    ok "the proof build is the release's locked build of vep for the row's target and glibc floor, started inside the tree" ||
    bad "the proof build's command: $(grep -E '^proof (args|self|cwd)=' "$LOG")"
logged "proof rustflags=-C target-cpu=neoverse-v2 -Cprofile-use=$WORK/merged.profdata -Cllvm-args=-pgo-warn-missing-function" &&
    ok "the proof build's flags are the row's target-cpu, the merged profile and the missing-function warning" ||
    bad "the proof build's flags: $(grep '^proof rustflags=' "$LOG")"
logged "proof cargo=unset" && logged "proof path=$STUBS" &&
    ok "the proof build runs with no CARGO, the caller's taken out, and without the shim directory on PATH" ||
    bad "the proof build's cargo: $(grep -E '^proof (cargo|path)=' "$LOG")"
logged "proof cleared=$CLEARED" && logged "proof linkers=CARGO_TARGET_X86_64_UNKNOWN_LINUX_GNU_LINKER=$TMP/callers-x86-linker " &&
    logged "proof clock=$COMMIT_TIME" &&
    ok "the proof build holds none of the variables the recipe clears, and its clock is the commit's" ||
    bad "the variables the proof build holds: $(grep -E '^proof (cleared|linkers|clock)=' "$LOG")"
grep -qxF "Compiling a fabricated crate" "$WORK/proof-build.log" && grep -qxF "Finished a fabricated proof build" "$WORK/proof-build.log" &&
    [[ "$(cat "$WORK/target/$TARGET/release/vep")" == "proof build" ]] &&
    ok "the proof build's two standard streams are kept in the work directory's log, and the work directory's vep is the proof build" ||
    bad "the proof build's log: $(cat "$WORK/proof-build.log" 2>&1)"
grep -qE '^built vep with the merged profile: 0 functions the profile lacks, 0 whose control flow differs from the profile \([0-9]+ s\)$' <<<"$out" &&
    ok "the proof build's line states the two counts" || bad "the proof build's line: $(grep '^built vep ' <<<"$out")"
sum=$(sha256sum <"$PROFILE" | cut -d' ' -f1)
last="wrote $PROFILE, the $ARCHIVE.profdata of $ARCHIVE (target-cpu neoverse-v2): 4000000 bytes, sha256 $sum, 10000 functions,"
last+=" 18 raw profiles merged, proof build: 0 functions the profile lacks, 0 whose control flow differs"
[[ "$(tail -n 1 <<<"$out")" == "$last" ]] &&
    ok "the last line states the profile's path, the name the release gives it, the archive, its target-cpu, the size, the sha256, the functions, the raw profiles merged and the proof build's two counts" ||
    bad "the last line: $(tail -n 1 <<<"$out")"

WORK="$TMP/work-env"
PROFILE="$TMP/env.profdata"
out=$(train THREADS=3 LLVM_PROFDATA="$TMP/other/llvm-profdata" STUB_ARCH=x86_64 -- \
    "$TREE" x86_64-unknown-linux-gnu-avx2 "$WORK" "$PROFILE" "$TMP/inputs/first.vcf" "$TMP/inputs/cache" "$TMP/inputs/first.fa" 2>/dev/null)
rc=$?
[[ "$rc" -eq 0 ]] && logged "zigbuild args=zigbuild --release --locked --target x86_64-unknown-linux-gnu.2.99 --bin vep --target-dir $WORK/target" &&
    logged "zigbuild rustflags=-C target-cpu=x86-64-v3 -Cprofile-generate=$WORK/raw" &&
    logged "zigbuild linkers=CARGO_TARGET_AARCH64_UNKNOWN_LINUX_GNU_LINKER=$TMP/callers-arm64-linker " &&
    logged "proof args=zigbuild --release --locked --target x86_64-unknown-linux-gnu.2.99 --bin vep --target-dir $WORK/target" &&
    logged "proof rustflags=-C target-cpu=x86-64-v3 -Cprofile-use=$WORK/merged.profdata -Cllvm-args=-pgo-warn-missing-function" &&
    logged "proof linkers=CARGO_TARGET_AARCH64_UNKNOWN_LINUX_GNU_LINKER=$TMP/callers-arm64-linker " &&
    [[ "$(cat "$WORK/target/x86_64-unknown-linux-gnu/release/vep")" == "proof build" ]] &&
    [[ "$(tail -n 1 <<<"$out")" == "wrote $PROFILE, the x86_64-unknown-linux-gnu-avx2.profdata of x86_64-unknown-linux-gnu-avx2 (target-cpu x86-64-v3):"* ]] &&
    ok "the archive picks the row: an x86_64 archive builds twice for its own target and target-cpu, drops the caller's linker for it and names its own profile" ||
    bad "the x86_64 archive (rc=$rc): $(grep -E '^(zigbuild|proof) (args|rustflags|linkers)=' "$LOG"); $(tail -n 1 <<<"$out")"
logged_end " --fork 3 --buffer_size 5000 --force --no_stats --quiet" && ! grep -q -- '--fork 16' "$LOG" &&
    grep -q "^profdata self=$TMP/other/llvm-profdata args=merge -o $WORK/merged.profdata " "$LOG" &&
    logged "profdata self=$TMP/other/llvm-profdata args=show $WORK/merged.profdata" && [[ -s "$PROFILE" ]] &&
    ok "THREADS sets the input runs' --fork and LLVM_PROFDATA names the tool that merges and that reads the merged profile" ||
    bad "THREADS or LLVM_PROFDATA: $(grep -E '^profdata ' "$LOG")"
: >"$LINKS"
timeout 10 env -u CARGO_TARGET_AARCH64_UNKNOWN_LINUX_GNU_LINKER -u TRAIN_PROFILE_ZIG_LINKER CARGO_TARGET_X86_64_UNKNOWN_LINUX_GNU_LINKER="$TMP/linker" \
    STUB_LOG="$LINKS" "$WORK/shim/cargo" build
linked "cargo linkers=CARGO_TARGET_X86_64_UNKNOWN_LINUX_GNU_LINKER=$WORK/shim/linker zig=$TMP/linker args=build" &&
    ok "the cargo shim of an x86_64 archive swaps the linker of the x86_64 target" || bad "the x86_64 cargo shim: $(cat "$LINKS")"

# The instrumented build starts inside the tree, where a relative entry of
# PATH names another directory.
mkdir -p "$TMP/cwd/tools"
cp "$STUBS/cargo-zigbuild" "$STUBS/cargo" "$TMP/cwd/tools/"
train PATH="tools:$STUBS:$PATH" -- "$TREE" "$ARCHIVE" "$TMP/work-relative" "$TMP/relative.profdata" "${INPUTS[@]:0:3}" >/dev/null 2>&1 &&
    logged "zigbuild self=$TMP/cwd/tools/cargo-zigbuild" && logged "proof self=$TMP/cwd/tools/cargo-zigbuild" &&
    grep -qxF "exec $TMP/cwd/tools/cargo \"\$@\"" "$TMP/work-relative/shim/cargo" &&
    ok "a cargo-zigbuild and a cargo found through a relative entry of PATH are run by their whole paths" ||
    bad "the tools of a relative PATH entry: $(grep -E '^(zigbuild|proof) self=' "$LOG"); $(tail -n 1 "$TMP/work-relative/shim/cargo" 2>&1)"

# The fixed arguments and the formats the script repeats from the golden-test
# harness.
squeezed() { tr -d ' \n' <"$1"; }
fixed_words='"--buffer_size","5000","--force_overwrite","--no_stats","--quiet"'
[[ "$(squeezed "$HARNESS")" == *"$fixed_words"* && "$(squeezed "$SCRIPT")" == *"$fixed_words"* ]] &&
    ok "the fixed arguments --buffer_size 5000 --force_overwrite --no_stats --quiet stand in that order in crates/vep-cli/tests/common/mod.rs and in the script" ||
    bad "crates/vep-cli/tests/common/mod.rs or train_profile.sh does not hold the fixed arguments in the order $fixed_words"
all_formats='["default","tab","vcf","json"]'
[[ "$(squeezed "$HARNESS")" == *"constALL_FORMATS:[&str;4]=$all_formats;"* && "$(squeezed "$SCRIPT")" == *"FORMATS=$all_formats"* ]] &&
    ok "the formats of a run that names none are the four of crates/vep-cli/tests/common/mod.rs, in its order" ||
    bad "crates/vep-cli/tests/common/mod.rs or train_profile.sh does not hold the formats $all_formats"

expect_refusal "no argument prints the usage" "usage: train_profile.sh <tree> <archive> <work-dir> <profile> <vcf> <cache> <fasta>"
expect_refusal "three arguments print the usage" "usage: train_profile.sh" "$TREE" "$ARCHIVE" "$TMP/work-args"
expect_refusal "a tree that is no directory fails" "the tree $TMP/absent is not a directory" "$TMP/absent" "$ARCHIVE" "$TMP/work-args" "$TMP/args.profdata" "${INPUTS[@]}"
expect_refusal "a tree without the recipe reader fails" "the tree $TMP/inputs holds no scripts/docker/release_recipe.sh" \
    "$TMP/inputs" "$ARCHIVE" "$TMP/work-args" "$TMP/args.profdata" "${INPUTS[@]}"
expect_refusal "no input triple fails" "0 input paths do not make one or more triples" "$TREE" "$ARCHIVE" "$TMP/work-args" "$TMP/args.profdata"
expect_refusal "a count of input paths not divisible by three fails" "5 input paths do not make one or more triples" \
    "$TREE" "$ARCHIVE" "$TMP/work-args" "$TMP/args.profdata" "${INPUTS[@]:0:5}"
expect_refusal "a VCF that is no file fails" "the VCF in/absent.vcf is not a file" "$TREE" "$ARCHIVE" "$TMP/work-args" "$TMP/args.profdata" in/absent.vcf in/cache in/second.fa
expect_refusal "a cache that is no directory fails" "the cache in/second.fa is not a directory" "$TREE" "$ARCHIVE" "$TMP/work-args" "$TMP/args.profdata" in/second.vcf in/second.fa in/second.fa
expect_refusal "a FASTA that is no file fails, in a later triple too" "the FASTA in/cache is not a file" \
    "$TREE" "$ARCHIVE" "$TMP/work-args" "$TMP/args.profdata" "${INPUTS[@]:0:3}" in/second.vcf in/cache in/cache
expect_refusal "a work directory whose path holds white space fails" "the work directory's path holds white space" \
    "$TREE" "$ARCHIVE" "$TMP/work args" "$TMP/args.profdata" "${INPUTS[@]}"
[[ ! -e "$TMP/work-args" && ! -e "$TMP/work args" && ! -e "$TMP/args.profdata" ]] && ok "a refused command line creates neither the work directory nor the profile" ||
    bad "a refused command line left a work directory or a profile"
mkdir -p "$TMP/work-kept"
expect_refusal "an existing work directory is never reused" "$TMP/work-kept already exists" "$TREE" "$ARCHIVE" "$TMP/work-kept" "$TMP/args.profdata" "${INPUTS[@]}"
[[ -z "$(ls -A "$TMP/work-kept")" ]] && ok "an existing work directory is left as it was" || bad "the existing work directory gained $(ls -A "$TMP/work-kept")"
echo "an earlier profile" >"$TMP/kept.profdata"
expect_refusal "an existing profile is never overwritten" "$TMP/kept.profdata already exists" "$TREE" "$ARCHIVE" "$TMP/work-args" "$TMP/kept.profdata" "${INPUTS[@]}"
[[ "$(cat "$TMP/kept.profdata")" == "an earlier profile" && ! -e "$TMP/work-args" ]] && ok "an existing profile is left as it was" ||
    bad "the existing profile reads: $(cat "$TMP/kept.profdata")"
expect_fail "a THREADS that is no count fails before anything is built" "THREADS is 'many', not a count of threads" none THREADS=many
expect_fail "a cargo profile override in the environment is refused by its name" \
    "the environment holds CARGO_PROFILE_RELEASE_STRIP: the recipe builds under the tree's release profile alone" none CARGO_PROFILE_RELEASE_STRIP=none
[[ ! -s "$LOG" && "$(wc -l <<<"$ERR")" -eq 1 ]] && ok "a cargo profile override stops the run before any tool is asked" ||
    bad "tools asked under a cargo profile override: $(cat "$LOG"); stderr: $ERR"

# The archive and the host: a refused recipe adds release_recipe.sh's own line.
ARCHIVE=aarch64-unknown-linux-gnu-sve3 expect_fail "an archive the workflow does not build fails" \
    "release.yml states no build recipe for 'aarch64-unknown-linux-gnu-sve3'" none
[[ ! -s "$LOG" ]] && ok "an archive the workflow does not build stops the run before any tool is asked" ||
    bad "tools asked for a refused archive: $(cat "$LOG")"
ARCHIVE=aarch64-apple-darwin expect_fail "a macOS archive fails" "release.yml states no build recipe for 'aarch64-apple-darwin'" none
ARCHIVE=aarch64-unknown-linux-gnu-sve2/../x expect_fail "an archive with a path in it fails" "release.yml states no build recipe for" none
expect_fail "a host of another architecture fails" "$ARCHIVE needs a host of architecture aarch64, not x86_64" none STUB_ARCH=x86_64
ARCHIVE=x86_64-unknown-linux-gnu-generic expect_fail "an x86_64 archive on an arm64 host fails" \
    "x86_64-unknown-linux-gnu-generic needs a host of architecture x86_64, not aarch64" none

# The build tools: each refusal says what the recipe wants and where
# stage_tree.sh installs the three.
installs="scripts/docker/stage_tree.sh installs zig, cargo-zigbuild and the target's OpenSSL under its tools directory"
installs+=" (<tools>/zig, <tools>/cargo/bin, <tools>/openssl)"
expect_fail "a PATH without zig stops the run before anything is built" \
    "the recipe of $ARCHIVE wants zig 0.1.2, and PATH holds no zig: $installs" none PATH="$TMP/no-zig:$TMP/base"
expect_fail "a zig of another version stops the run before anything is built" \
    "the recipe of $ARCHIVE wants zig 0.1.2, and the zig on PATH is '0.1.3': $installs" none STUB_ZIG_VERSION=0.1.3
expect_fail "a PATH without cargo-zigbuild stops the run before anything is built" \
    "the recipe of $ARCHIVE wants cargo-zigbuild 4.5.6, and PATH holds no cargo-zigbuild: $installs" none PATH="$TMP/no-cargo-zigbuild:$TMP/base"
expect_fail "a cargo-zigbuild of another version stops the run before anything is built" \
    "the recipe of $ARCHIVE wants cargo-zigbuild 4.5.6, and the one on PATH is 'cargo-zigbuild 4.5.7': $installs" none STUB_ZIGBUILD_VERSION=4.5.7
expect_fail "a cargo-zigbuild whose version only begins as the recipe's stops the run before anything is built" \
    "and the one on PATH is 'cargo-zigbuild 4.5.60': $installs" none STUB_ZIGBUILD_VERSION=4.5.60
expect_fail "an unset OpenSSL variable stops the run before anything is built" \
    "the recipe of $ARCHIVE links the target's OpenSSL, and AARCH64_UNKNOWN_LINUX_GNU_OPENSSL_DIR is not set: $installs" none \
    -AARCH64_UNKNOWN_LINUX_GNU_OPENSSL_DIR
expect_fail "an OpenSSL variable that names no directory stops the run before anything is built" \
    "and AARCH64_UNKNOWN_LINUX_GNU_OPENSSL_DIR names no directory, $TMP/inputs/first.fa: $installs" none \
    AARCH64_UNKNOWN_LINUX_GNU_OPENSSL_DIR="$TMP/inputs/first.fa"
ARCHIVE=x86_64-unknown-linux-gnu-avx512 expect_fail "the OpenSSL variable read is the target's own" \
    "the recipe of x86_64-unknown-linux-gnu-avx512 links the target's OpenSSL, and X86_64_UNKNOWN_LINUX_GNU_OPENSSL_DIR is not set" none \
    STUB_ARCH=x86_64 -X86_64_UNKNOWN_LINUX_GNU_OPENSSL_DIR

expect_fail "a toolchain without llvm-profdata stops the run before anything is built, and says how to add it" \
    "no merge tool at $TMP/bare/lib/rustlib/$TOOLCHAIN_HOST/bin/llvm-profdata: add it with 'rustup component add llvm-tools'" none STUB_SYSROOT="$TMP/bare"
expect_fail "a rustc of another release than the recipe's stops the run before anything is built" \
    "the recipe of $ARCHIVE wants Rust 1.2.3, and the rustc started in $TREE is '9.9.9': a profile is specific to the toolchain" none STUB_RELEASE=9.9.9
expect_fail "an LLVM_PROFDATA that names no tool stops the run before anything is built" "no merge tool at $TMP/absent-profdata" none \
    LLVM_PROFDATA="$TMP/absent-profdata"

no_commit() { # no_commit <name> <tree> [init]: train_profile.sh on a tree with no commit of its own
    local name="$1" tree="$2" err rc
    SEQ=$((SEQ + 1))
    mkdir -p "$tree"
    cp -R "$TREE/tests" "$TREE/scripts" "$TREE/.github" "$tree/"
    [[ "${3:-}" != init ]] || init_tree "$tree"
    err=$(train -- "$tree" "$ARCHIVE" "$TMP/work-$SEQ" "$TMP/profile-$SEQ.profdata" "${INPUTS[@]}" 2>&1 >/dev/null)
    rc=$?
    if [[ "$rc" -eq 1 && "$err" == "ERROR: [train_profile] the tree at $tree has no commit of its own to take the build clock from" &&
        ! -e "$TMP/work-$SEQ" && ! -e "$TMP/profile-$SEQ.profdata" && "$(reached)" == none ]]; then
        ok "$name"
    else
        bad "$name (rc=$rc, reached=$(reached), stderr: $err)"
    fi
}
no_commit "a tree that is no git checkout stops before anything is built, with no work directory" "$TMP/unpacked"
no_commit "a checkout with no commit stops before anything is built, with no work directory" "$TMP/uncommitted" init
no_commit "a tree unpacked inside another checkout does not take that checkout's commit time" "$TREE/unpacked"

expect_fail "a failed build fails" "cargo-zigbuild could not build the instrumented vep for $ARCHIVE" build STUB_BUILD_RC=101
expect_fail "a build that leaves no vep fails" "the build left no vep at $TMP/work-$((SEQ + 1))/target/$TARGET/release/vep" build STUB_BUILD_SKIP=1
expect_fail "a failed input run fails and names the input" "vep failed on input 2, $TMP/cwd/in/second.vcf" input STUB_VEP_FAIL=/out/input-2.txt
grep -q "^stub vep fails$" <<<"$ERR" && [[ "$(grep -c '^vep ' "$LOG")" -eq 2 ]] &&
    ok "a failed input run prints its standard error and stops the run before the corpus runs" ||
    bad "the failed input run's standard error: $ERR"
expect_fail "an input run that leaves no raw profile fails" \
    "the instrumented vep left 0 bytes of raw profile on input 1, $TMP/inputs/first.vcf, under the floor of 1000000" input \
    STUB_VEP_NO_PROFILE=/out/input-1.txt
expect_fail "an input run that leaves an empty raw profile fails" \
    "the instrumented vep left 0 bytes of raw profile on input 2, $TMP/cwd/in/second.vcf, under the floor of 1000000" input \
    STUB_VEP_EMPTY_PROFILE=/out/input-2.txt
expect_fail "an input run that leaves a raw profile one byte under its floor fails, with the bytes found" \
    "the instrumented vep left 999999 bytes of raw profile on input 1, $TMP/inputs/first.vcf, under the floor of 1000000" input \
    STUB_RAW_BYTES=999999
expect_fail "a failed corpus run fails and names the corpus, the run and the format" \
    "vep exited 3 on corpus 116/GRCh38, run picked, format json" corpora STUB_VEP_FAIL=/116-GRCh38-picked-json.out
grep -q "^stub vep fails$" <<<"$ERR" && ok "a failed corpus run prints the end of its standard error" ||
    bad "the failed corpus run's standard error: $ERR"
expect_fail "every run failing fails at the first input" "vep failed on input 1, $TMP/inputs/first.vcf" input STUB_VEP_RC=1
expect_fail "a corpus run that leaves no raw profile fails" \
    "the instrumented vep wrote no raw profile on corpus 116/GRCm39-ensembl, run symbols, format vcf" corpora \
    STUB_VEP_NO_PROFILE=/116-GRCm39-ensembl-symbols-vcf.out
expect_fail "a corpus run that leaves an empty raw profile fails" \
    "the instrumented vep wrote no raw profile on corpus 116/GRCh38, run piped, format vcf" corpora \
    STUB_VEP_EMPTY_PROFILE=/116-GRCh38-piped-vcf.out
expect_fail "a failed merge fails" "llvm-profdata could not merge the 18 raw profiles" merge STUB_MERGE_RC=1
expect_fail "a merge that writes nothing fails" "llvm-profdata wrote no profile from the 18 raw profiles" merge STUB_MERGE_EMPTY=1
expect_fail "a merged profile one byte under its floor fails, with the bytes found" \
    "the merged profile holds 3999999 bytes, under the floor of 4000000" merge STUB_MERGED_BYTES=3999999
expect_fail "a merged profile one function under its floor fails, with the functions found" \
    "the merged profile names 9999 functions, under the floor of 10000" merge STUB_FUNCTIONS=9999
expect_fail "a merged profile whose summary states no count of functions fails" \
    "llvm-profdata show states no count of the merged profile's functions" merge STUB_FUNCTIONS=
expect_fail "a merged profile the tool cannot read fails" \
    "llvm-profdata show states no count of the merged profile's functions" merge STUB_SHOW_RC=1

expect_fail "a proof build that warns of one function the profile lacks fails, with the count" \
    "the merged profile is not a profile of this build: 1 functions missing, 0 changed" proof STUB_PROOF_MISSING=1
expect_fail "a proof build that warns of functions whose control flow differs fails, with the count" \
    "the merged profile is not a profile of this build: 0 functions missing, 2 changed" proof STUB_PROOF_CHANGED=2
expect_fail "a failed proof build fails" "cargo-zigbuild could not build vep with the merged profile for $ARCHIVE" proof STUB_PROOF_RC=101
[[ -s "$TMP/work-$SEQ/merged.profdata" ]] && ok "a refused proof leaves the merged profile in the work directory" ||
    bad "the work directory of a refused proof: $(ls "$TMP/work-$SEQ" 2>&1)"

# A manifest the harness refuses stops the run with one line that names it.
BROKEN="$TMP/broken"
mkdir -p "$BROKEN"
broken() { # broken <name> <stderr substring> <manifest of 116/GRCh38>
    local name="$1" want="$2" err rc
    SEQ=$((SEQ + 1))
    rm -rf "$BROKEN/tests" "$BROKEN/scripts" "$BROKEN/.github" "$BROKEN/.git"
    cp -R "$TREE/tests" "$TREE/scripts" "$TREE/.github" "$BROKEN/"
    printf '%s\n' "$3" >"$BROKEN/tests/golden/116/GRCh38/manifest.json"
    commit_tree "$BROKEN" || bad "git could not commit the tree of a refused manifest"
    err=$(train -- "$BROKEN" "$ARCHIVE" "$TMP/work-$SEQ" "$TMP/profile-$SEQ.profdata" "${INPUTS[@]}" 2>&1 >/dev/null)
    rc=$?
    if [[ "$rc" -eq 1 && "$err" == "ERROR: [train_profile] 116/GRCh38"*"$want"* && "$(wc -l <<<"$err")" -eq 1 &&
        ! -e "$TMP/profile-$SEQ.profdata" && "$(reached)" == input ]]; then
        ok "$name"
    else
        bad "$name (rc=$rc, reached=$(reached), stderr: $err)"
    fi
}
broken "a manifest that is no JSON stops the run before any corpus run" "manifest.json cannot be read" '{"flags": ['
broken "a cache layout other than ensembl stops the run before any corpus run" "cache_layout is 'flat', not \"ensembl\"" '{"cache_layout": "flat"}'
broken "a flag set of an unknown format stops the run before any corpus run" "[wide]: formats ['tab', 'parquet'] are not among default, tab, vcf, json" \
    '{"flag_sets": [{"name": "wide", "flags": [], "formats": ["tab", "parquet"]}]}'
broken "a flag set whose name is no plain word stops the run before any corpus run" "flag set name '../wide' is not a plain word of its own" \
    '{"flag_sets": [{"name": "../wide", "flags": []}]}'
broken "a flag set whose input lies outside the corpus stops the run before any corpus run" "[wide]: input '../other.txt' is not a path inside the corpus" \
    '{"flag_sets": [{"name": "wide", "flags": [], "input": "../other.txt"}]}'

echo
echo "passed: $PASS   failed: $FAIL"
[[ "$FAIL" -eq 0 ]] || exit 1
