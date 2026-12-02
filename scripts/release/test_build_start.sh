#!/usr/bin/env bash
# Tests for build_start.sh: on fabricated /proc/cpuinfo files `meets` answers
# for each build what the processor's flags decide, a build or a file it
# cannot read is refused by name, `refuses` passes only a command that ends
# with status 1, no standard output and one `ERROR: [` line, and the release
# workflow starts every Linux row through both.
#
# Pure bash. No network, no GitHub.
# Run: bash scripts/release/test_build_start.sh
# shellcheck disable=SC2016  # the workflow's text is matched as written, unexpanded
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
START="$HERE/build_start.sh"
RELEASE_YML="$ROOT/.github/workflows/release.yml"
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

V2="fpu sse sse2 pni ssse3 cx16 sse4_1 sse4_2 popcnt lahf_lm"
V3="$V2 avx avx2 bmi1 bmi2 f16c fma abm movbe xsave"
V4="$V3 avx512f avx512bw avx512cd avx512dq avx512vl"
x86() { printf 'processor\t: 0\nmodel name\t: fabricated\nflags\t\t: %s\n\nprocessor\t: 1\nflags\t\t: fpu\n' "$1" >"$TMP/$2"; }
arm() { printf 'processor\t: 0\nBogoMIPS\t: 100.00\nFeatures\t: %s\nCPU part\t: 0x000\n' "$1" >"$TMP/$2"; }
x86 "$V2" x86-v2
x86 "$V3" x86-v3
x86 "$V4" x86-v4
x86 "${V3/ movbe/}" x86-v3-no-movbe
UNASKED="atomics lrcpc ilrcpc asimddp fcma fphp asimdhp i8mm svei8mm"
arm "fp asimd aes" arm-neon
arm "fp asimd sve $UNASKED sha3 sha512" arm-sve
arm "fp asimd sve sve2 $UNASKED svebitperm" arm-sve2
arm "fp asimd sve sve2 $UNASKED sha3 sha512" arm-both
arm "fp asimd sve2 $UNASKED" arm-sve2-alone
arm "fp asimd sve sve2 ${UNASKED/ ilrcpc/} sha3 sha512" arm-no-ilrcpc
arm "fp asimd sve sve2" arm-sve-bare

# A machine of many processors: one line of flags for each, more than a pipe holds.
{
    printf 'processor\t: 0\nFeatures\t: fp asimd sve sve2 %s sha3 sha512\n' "$UNASKED"
    for i in $(seq 1 4000); do printf 'processor\t: %s\nFeatures\t: fp asimd\n' "$i"; done
} >"$TMP/arm-many"

meets() { # meets <cpuinfo> <archive>: standard output, then `rc=<status>`
    local out rc
    out=$(env -i PATH="$PATH" CPUINFO="$TMP/$1" bash "$START" meets "$2" 2>"$TMP/stderr")
    rc=$?
    echo "$out rc=$rc"
}
table() { # table <name> <archive> <cpuinfo>=<answer> ...
    local name="$1" archive="$2" wrong="" pair got
    shift 2
    for pair in "$@"; do
        got=$(meets "${pair%%=*}" "$archive")
        [[ "$got" == "${pair##*=} rc=0" ]] || wrong+=" [${pair%%=*}: $got]"
    done
    [[ -z "$wrong" ]] && ok "$name" || bad "$name:$wrong"
}

bash -n "$START" 2>/dev/null && ok "build_start.sh parses" || bad "build_start.sh is missing or has a syntax error"

table "the avx2 build starts where the processor has the x86-64-v3 flags" x86_64-unknown-linux-gnu-avx2 \
    x86-v2=false x86-v3=true x86-v4=true x86-v3-no-movbe=false
table "the avx512 build starts where the processor has the x86-64-v4 flags as well" x86_64-unknown-linux-gnu-avx512 \
    x86-v2=false x86-v3=false x86-v4=true
table "the sve build starts where the processor has sve and the neoverse-v1 features the compiler uses unasked" aarch64-unknown-linux-gnu-sve \
    arm-neon=false arm-sve=true arm-both=true arm-sve2=false arm-no-ilrcpc=false arm-sve-bare=false
table "the sve2 build starts where the processor has sve, sve2 and the neoverse-v2 features the compiler uses unasked" aarch64-unknown-linux-gnu-sve2 \
    arm-neon=false arm-sve=false arm-sve2=true arm-both=true arm-sve2-alone=false arm-no-ilrcpc=false arm-sve-bare=false
table "the flags are the first processor's, read whole on a machine of thousands of processors" aarch64-unknown-linux-gnu-sve2 \
    arm-many=true arm-many=true arm-many=true arm-many=true arm-many=true
table "a generic build starts on any processor, and no flag is read for it" x86_64-unknown-linux-gnu-generic \
    x86-v2=true absent=true
table "the generic arm64 build starts on a processor without sve" aarch64-unknown-linux-gnu-generic arm-neon=true

meets x86-v2 x86_64-unknown-linux-gnu-avx512 >/dev/null
[[ "$(<"$TMP/stderr")" == "the processor lacks avx avx2 bmi1 bmi2 f16c fma abm movbe xsave avx512f avx512bw avx512cd avx512dq avx512vl, which the avx512 build needs" ]] &&
    ok "a processor below the build has the flags it lacks named on standard error" ||
    bad "the flags a processor lacks: $(<"$TMP/stderr")"
got=$(env -i PATH="$PATH" CPUINFO="$TMP/x86-v3" bash "$START" meets x86_64-unknown-linux-gnu-avx2 2>&1)
[[ "$got" == true ]] && ok "a processor that meets the build prints true and nothing else" || bad "a met build printed [$got]"

expect_fail() { # expect_fail <name> <stderr substring> <cpuinfo> <argument> ...
    local name="$1" want="$2" cpuinfo="$3" out err rc
    shift 3
    out=$(env -i PATH="$PATH" CPUINFO="$TMP/$cpuinfo" bash "$START" "$@" 2>"$TMP/stderr")
    rc=$?
    err=$(<"$TMP/stderr")
    if [[ "$rc" -eq 1 && "$err" == "ERROR: [build_start] "*"$want"* && -z "$out" ]]; then ok "$name"; else bad "$name (rc=$rc, stdout: $out, stderr: $err)"; fi
}
expect_fail "a build the architecture does not have is refused" "x86_64 has no build named 'sve2'" x86-v4 meets x86_64-unknown-linux-gnu-sve2
expect_fail "an archive name without a build is refused" "is not a Linux archive name that ends in a build" x86-v4 meets x86_64-unknown-linux-gnu
expect_fail "a macOS archive is refused" "is not a Linux archive name that ends in a build" x86-v4 meets aarch64-apple-darwin
expect_fail "a missing flags file is refused" "cannot read $TMP/absent" absent meets x86_64-unknown-linux-gnu-avx2
expect_fail "the flags of another architecture are refused" "has no 'Features' line" x86-v4 meets aarch64-unknown-linux-gnu-sve
expect_fail "meets takes one archive" "usage: build_start.sh" x86-v4 meets
expect_fail "a mode other than meets and refuses is refused" "usage: build_start.sh" x86-v4 starts x86_64-unknown-linux-gnu-avx2

# A stand-in for a binary: prints its standard output and error and ends as told.
cat >"$TMP/binary" <<'STUB'
#!/usr/bin/env bash
printf '%s' "${STUB_OUT:-}"
printf '%s' "${STUB_ERR:-}" >&2
[[ -z "${STUB_SIGNAL:-}" ]] || { ulimit -c 0; kill -s "$STUB_SIGNAL" $$; }
exit "${STUB_RC:-0}"
STUB
chmod +x "$TMP/binary"
refuses() { # refuses [VAR=value ...]: build_start.sh refuses on the stand-in
    env -i PATH="$PATH" "$@" bash "$START" refuses "$TMP/binary" --version 2>"$TMP/stderr"
}
LINE='ERROR: [cpu] this processor is below the build'
got=$(refuses STUB_RC=1 STUB_ERR="$LINE"$'\n')
[[ $? -eq 0 && "$got" == "refused as owed: $LINE" && ! -s "$TMP/stderr" ]] &&
    ok "status 1, no standard output and one ERROR line is the refusal owed, and the line is printed" ||
    bad "a refusal was not accepted: [$got] $(<"$TMP/stderr")"
not_refused() { # not_refused <name> <stderr substring> [VAR=value ...]
    local name="$1" want="$2" out rc
    shift 2
    out=$(refuses "$@")
    rc=$?
    if [[ "$rc" -eq 1 && "$(<"$TMP/stderr")" == "ERROR: [build_start] "*"$want"* && -z "$out" ]]; then ok "$name"; else bad "$name (rc=$rc, stdout: $out, stderr: $(<"$TMP/stderr"))"; fi
}
not_refused "a binary that starts is not a refusal" "ended with status 0, not the 1 of a refusal" STUB_RC=0 STUB_OUT=$'vep 9.9.9\n'
not_refused "a binary the processor faults is not a refusal" "ended with status 132, not the 1 of a refusal" STUB_SIGNAL=ILL
not_refused "another exit status is not a refusal" "ended with status 2, not the 1 of a refusal" STUB_RC=2 STUB_ERR="$LINE"$'\n'
not_refused "a refusal after standard output is not one" "wrote to standard output before it refused" STUB_RC=1 STUB_OUT=x STUB_ERR="$LINE"$'\n'
not_refused "a refusal of two lines is not one" "refused in 2 lines" STUB_RC=1 STUB_ERR="$LINE"$'\n'"$LINE"$'\n'
not_refused "a silent exit 1 is not a refusal" "refused in 0 lines" STUB_RC=1
not_refused "a line outside the ERROR form is not a refusal" "not in one that begins 'ERROR: ['" STUB_RC=1 STUB_ERR=$'illegal instruction\n'
expect_fail "refuses takes a command" "usage: build_start.sh" x86-v4 refuses

# The tree's release workflow: every Linux row is a build `meets` knows, and
# the step that runs the binaries asks first and holds the three to a refusal
# where the answer is not true.
names=$(awk '/^            name: / { name = $2 } /^            zig: / { print name }' "$RELEASE_YML")
count=0
wrong=""
for name in $names; do
    count=$((count + 1))
    [[ "$(meets x86-v4 "$name")" == "true rc=0" || "$(meets arm-both "$name")" == "true rc=0" ]] || wrong+=" $name"
done
[[ "$count" -eq 6 && -z "$wrong" ]] && ok "every Linux row of release.yml names a build whose flags are known" ||
    bad "$count Linux rows read from release.yml, 6 expected; no build known for:$wrong"
step=$(awk '/^      - name: Smoke-test the Linux binaries on the glibc floor$/ { inside = 1; next } inside && /^      - / { inside = 0 } inside' "$RELEASE_YML")
order=$(grep -n -o -E 'check_glibc_floor\.py|build_start\.sh meets "\$\{\{ matrix\.name \}\}"|build_start\.sh refuses "\$dir/vep(-cache-builder|-cache-converter)?" --(version|help)|exit 0|"\$dir/vep" --version|docker run' <<<"$step" |
    cut -d: -f2- | paste -sd'|' -)
want='check_glibc_floor.py|build_start.sh meets "${{ matrix.name }}"|build_start.sh refuses "$dir/vep" --version|build_start.sh refuses "$dir/vep-cache-builder" --help|build_start.sh refuses "$dir/vep-cache-converter" --help|exit 0|"$dir/vep" --version|docker run'
[[ "$order" == "$want" ]] && grep -qxF '          if [ "$meets" != true ]; then' <<<"$step" &&
    ok "release.yml reads the ELF needs, asks whether the processor meets the row's build, and runs the binaries only where it does" ||
    bad "release.yml's start step runs, in order: [$order]"

echo
echo "passed: $PASS   failed: $FAIL"
[[ "$FAIL" -eq 0 ]] || exit 1
