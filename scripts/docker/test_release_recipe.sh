#!/usr/bin/env bash
# Tests for release_recipe.sh: the recipe of a row of a fabricated release
# workflow is read whole, a constant the workflow does not state once in its
# shape is refused by its name, and on the tree's own workflows every constant
# read is the one .github/workflows/release.yml states while
# .github/workflows/docker.yml states none of them. The last checks read
# release.yml's own steps: the training profiles are fetched once and held to
# their checksum, each Linux row builds `vep` with its own profile and counts
# the compiler's profile warnings to 0, and the profiles go out with the
# archives.
#
# Pure bash. No network, no GitHub.
# Run: bash scripts/docker/test_release_recipe.sh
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
RECIPE="$HERE/release_recipe.sh"
ROOT=$(cd "$HERE/../.." && pwd)
RELEASE_YML="$ROOT/.github/workflows/release.yml"
DOCKER_YML="$ROOT/.github/workflows/docker.yml"
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

A=$(printf 'a%.0s' {1..64})
B=$(printf 'b%.0s' {1..64})
C=$(printf 'c%.0s' {1..64})
D=$(printf 'd%.0s' {1..64})
E=$(printf 'e%.0s' {1..64})
cat >"$TMP/release.yml" <<EOF
name: Release

env:
  RUST_TOOLCHAIN: 1.2.3
  # The oldest glibc the archives run on.
  GLIBC_FLOOR: "2.99"
  ZIG_VERSION: 0.1.2
  ZIG_SHA256_X86_64_LINUX: $A
  ZIG_SHA256_AARCH64_LINUX: $B
  CARGO_ZIGBUILD_VERSION: 4.5.6
  # The sha256 of the training profiles.
  TRAINING_PROFILES_SHA256: "$E"
  TRAINING_PROFILES_DIR: /fabricated/profiles
  LINUX_CARGO_HOME: /fabricated/cargo-home

jobs:
  build:
    strategy:
      matrix:
        include:
          - target: x86_64-unknown-linux-gnu
            name: x86_64-unknown-linux-gnu-generic
            cpu: x86-64-v2
            profile: x86_64-unknown-linux-gnu-generic.profdata
            os: ubuntu-latest
            zig: x86_64-linux
            openssl: linux-64/openssl-9.9.9-habc_0.conda
            openssl_sha256: $C
          - target: aarch64-unknown-linux-gnu
            name: aarch64-unknown-linux-gnu-generic
            cpu: generic
            profile: aarch64-unknown-linux-gnu-generic.profdata
            os: ubuntu-24.04-arm
            zig: aarch64-linux
            openssl: linux-aarch64/openssl-9.9.9-hdef_1.conda
            openssl_sha256: $D
          - target: aarch64-apple-darwin
            name: aarch64-apple-darwin
            os: macos-latest
    steps:
      - uses: actions/checkout@v1
        with:
          toolchain: \${{ env.RUST_TOOLCHAIN }}
EOF

run() { # run <workflow> <archive>
    env -i PATH="$PATH" WORKFLOW="$1" bash "$RECIPE" "$2"
}

edited() { # edited <sed expression>: a copy of the fabricated workflow with one edit
    sed -E "$1" "$TMP/release.yml" >"$TMP/edited.yml"
    echo "$TMP/edited.yml"
}

expect_fail() { # expect_fail <name> <stderr substring> <workflow> <archive>: exits non-zero with no output line
    local name="$1" want="$2" out err rc
    out=$(run "$3" "$4" 2>"$TMP/stderr")
    rc=$?
    err=$(<"$TMP/stderr")
    if [[ "$rc" -ne 0 && "$err" == "ERROR: [release_recipe] "*"$want"* && -z "$out" ]]; then ok "$name"; else bad "$name (rc=$rc, stdout: $out, stderr: $err)"; fi
}

bash -n "$RECIPE" 2>/dev/null && ok "release_recipe.sh parses" || bad "release_recipe.sh is missing or has a syntax error"

want="toolchain=1.2.3
glibc_floor=2.99
zig_version=0.1.2
zig_sha256=$A
cargo_zigbuild_version=4.5.6
target=x86_64-unknown-linux-gnu
cpu=x86-64-v2
zig=x86_64-linux
openssl=linux-64/openssl-9.9.9-habc_0.conda
openssl_sha256=$C
profile=x86_64-unknown-linux-gnu-generic.profdata
training_profiles_sha256=$E
training_profiles_dir=/fabricated/profiles
cargo_home=/fabricated/cargo-home"
got=$(run "$TMP/release.yml" x86_64-unknown-linux-gnu-generic 2>&1)
[[ "$got" == "$want" ]] && ok "the recipe of a row is its fourteen constants, the workflow's and the row's" ||
    bad "the x86_64 row's recipe: got [$got]"
got=$(run "$TMP/release.yml" aarch64-unknown-linux-gnu-generic 2>&1)
[[ "$got" == *"zig_sha256=$B"* && "$got" == *"openssl_sha256=$D"* && "$got" == *"cpu=generic"* &&
    "$got" == *"profile=aarch64-unknown-linux-gnu-generic.profdata"* ]] &&
    ok "the zig checksum is the one of the row's zig, the rest the row's own" ||
    bad "the arm64 row's recipe: got [$got]"

expect_fail "an archive the workflow does not build is refused" "builds 0 archives named 'x86_64-unknown-linux-gnu-avx512'" \
    "$TMP/release.yml" x86_64-unknown-linux-gnu-avx512
expect_fail "an archive the workflow builds twice is refused" "builds 2 archives named 'aarch64-unknown-linux-gnu-generic'" \
    "$(edited 's/^(            name: )x86_64-unknown-linux-gnu-generic$/\1aarch64-unknown-linux-gnu-generic/')" aarch64-unknown-linux-gnu-generic
expect_fail "a row that names another archive's profile is refused" \
    "names the profile 'x86_64-unknown-linux-gnu-generic.profdata', not its own, 'aarch64-unknown-linux-gnu-generic.profdata'" \
    "$(edited 's/^(            profile: )aarch64-unknown-linux-gnu-generic\.profdata$/\1x86_64-unknown-linux-gnu-generic.profdata/')" aarch64-unknown-linux-gnu-generic
expect_fail "a macOS archive, which has no zig recipe, is refused" "does not state target once in the shape the recipe reads: 'aarch64-apple-darwin'" \
    "$TMP/release.yml" aarch64-apple-darwin
expect_fail "a missing workflow is refused" "no workflow at $TMP/absent.yml" "$TMP/absent.yml" x86_64-unknown-linux-gnu-generic

# Each constant, taken out of the workflow or out of its shape, is refused by its name.
refused=0
wrong=""
refuse() { # refuse <name the error carries> <sed expression> [archive]
    local out rc
    out=$(run "$(edited "$2")" "${3:-aarch64-unknown-linux-gnu-generic}" 2>&1)
    rc=$?
    if [[ "$rc" -ne 0 && "$out" == "ERROR: [release_recipe] "*"does not state $1 once in the shape the recipe reads"* ]]; then
        refused=$((refused + 1))
    else
        wrong+=" [$1: $2]"
    fi
}
refuse RUST_TOOLCHAIN '/^  RUST_TOOLCHAIN: /d'
refuse RUST_TOOLCHAIN 's/^(  RUST_TOOLCHAIN: ).*/\1stable/'
refuse GLIBC_FLOOR '/^  GLIBC_FLOOR: /d'
refuse GLIBC_FLOOR 's/^(  GLIBC_FLOOR: .*)$/\1\n  GLIBC_FLOOR: "2.98"/'
refuse ZIG_VERSION 's/^(  ZIG_VERSION: ).*/\1master/'
refuse CARGO_ZIGBUILD_VERSION '/^  CARGO_ZIGBUILD_VERSION: /d'
refuse ZIG_SHA256_AARCH64_LINUX '/^  ZIG_SHA256_AARCH64_LINUX: /d'
refuse ZIG_SHA256_X86_64_LINUX 's/^(  ZIG_SHA256_X86_64_LINUX: ).*/\1abc/' x86_64-unknown-linux-gnu-generic
refuse cpu '/^            cpu: generic$/d'
refuse zig 's/^(            zig: )aarch64-linux$/\1aarch64-macos/'
refuse openssl 's/^(            openssl: )linux-aarch64.*/\1openssl/'
refuse openssl_sha256 "s/^(            openssl_sha256: )$D\$/\\1${D:0:63}/"
refuse profile '/^            profile: aarch64-unknown-linux-gnu-generic\.profdata$/d'
refuse profile 's/^(            profile: aarch64-unknown-linux-gnu-generic)\.profdata$/\1.profraw/'
refuse TRAINING_PROFILES_SHA256 '/^  TRAINING_PROFILES_SHA256: /d'
refuse TRAINING_PROFILES_SHA256 "s/^(  TRAINING_PROFILES_SHA256: ).*/\\1\"${E:0:63}\"/"
refuse TRAINING_PROFILES_DIR '/^  TRAINING_PROFILES_DIR: /d'
refuse TRAINING_PROFILES_DIR 's/^(  TRAINING_PROFILES_DIR: ).*/\1profiles/'
refuse LINUX_CARGO_HOME '/^  LINUX_CARGO_HOME: /d'
refuse LINUX_CARGO_HOME 's/^(  LINUX_CARGO_HOME: ).*/\1~\/.cargo/'
[[ "$refused" -eq 20 && -z "$wrong" ]] && ok "a constant the workflow lacks, repeats or misshapes is refused by its name" ||
    bad "$refused of 20 edits refused by the constant's name; not refused:$wrong"

# The tree's own workflows. release.yml is read here a second way, line by
# line, and each constant the recipe answers must be the one it states.
archives=$(sed -nE 's/^  ARCHIVES: (.+)$/\1/p' "$DOCKER_YML")
rows=$(awk '
    /^          - target: / { target = $3; name = ""; cpu = ""; zig = ""; openssl = ""; profile = "" }
    /^            name: / { name = $2 }
    /^            cpu: / { cpu = $2 }
    /^            profile: / { profile = $2 }
    /^            zig: / { zig = $2 }
    /^            openssl: / { openssl = $2 }
    /^            openssl_sha256: / && name != "" { print name, target, cpu, zig, openssl, $2, profile }' "$RELEASE_YML")
stated() { sed -nE "s/^  $1: \"?([^\" ]+)\"?\$/\1/p" "$RELEASE_YML"; }
answer() { sed -n "s/^$1=//p" <<<"$2"; }
count=0
differs=""
for name in $archives; do
    count=$((count + 1))
    got=$(env -i PATH="$PATH" bash "$RECIPE" "$name" 2>/dev/null) || { differs+=" $name:unread"; continue; }
    read -r _ target cpu zig openssl openssl_sha256 profile <<<"$(grep "^$name " <<<"$rows")"
    [[ "$(answer toolchain "$got")" == "$(stated RUST_TOOLCHAIN)" ]] || differs+=" $name:RUST_TOOLCHAIN"
    [[ "$(answer glibc_floor "$got")" == "$(stated GLIBC_FLOOR)" ]] || differs+=" $name:GLIBC_FLOOR"
    [[ "$(answer zig_version "$got")" == "$(stated ZIG_VERSION)" ]] || differs+=" $name:ZIG_VERSION"
    [[ "$(answer cargo_zigbuild_version "$got")" == "$(stated CARGO_ZIGBUILD_VERSION)" ]] || differs+=" $name:CARGO_ZIGBUILD_VERSION"
    case "$zig" in
        x86_64-linux) sum=$(stated ZIG_SHA256_X86_64_LINUX) ;;
        aarch64-linux) sum=$(stated ZIG_SHA256_AARCH64_LINUX) ;;
        *) sum="" ;;
    esac
    [[ -n "$sum" && "$(answer zig_sha256 "$got")" == "$sum" ]] || differs+=" $name:ZIG_SHA256"
    [[ -n "$target" && "$(answer target "$got")" == "$target" ]] || differs+=" $name:target"
    [[ -n "$cpu" && "$(answer cpu "$got")" == "$cpu" ]] || differs+=" $name:cpu"
    [[ -n "$zig" && "$(answer zig "$got")" == "$zig" ]] || differs+=" $name:zig"
    [[ -n "$openssl" && "$(answer openssl "$got")" == "$openssl" ]] || differs+=" $name:openssl"
    [[ -n "$openssl_sha256" && "$(answer openssl_sha256 "$got")" == "$openssl_sha256" ]] || differs+=" $name:openssl_sha256"
    [[ "$profile" == "$name.profdata" && "$(answer profile "$got")" == "$profile" ]] || differs+=" $name:profile"
    [[ "$(answer training_profiles_sha256 "$got")" == "$(stated TRAINING_PROFILES_SHA256)" ]] || differs+=" $name:TRAINING_PROFILES_SHA256"
    [[ -n "$(stated TRAINING_PROFILES_DIR)" && "$(answer training_profiles_dir "$got")" == "$(stated TRAINING_PROFILES_DIR)" ]] || differs+=" $name:TRAINING_PROFILES_DIR"
    [[ -n "$(stated LINUX_CARGO_HOME)" && "$(answer cargo_home "$got")" == "$(stated LINUX_CARGO_HOME)" ]] || differs+=" $name:LINUX_CARGO_HOME"
done
[[ "$count" -eq 6 && -z "$differs" ]] && ok "every archive docker.yml packages has the recipe release.yml states for it" ||
    bad "$count archives read from docker.yml, 6 expected; the recipe differs from release.yml in:$differs"

# docker.yml holds no second statement of a recipe constant: its toolchain
# step and its build take them from the recipe.
second=""
for constant in RUST_TOOLCHAIN GLIBC_FLOOR ZIG_VERSION ZIG_SHA256_X86_64_LINUX ZIG_SHA256_AARCH64_LINUX CARGO_ZIGBUILD_VERSION \
    TRAINING_PROFILES_SHA256 TRAINING_PROFILES_DIR LINUX_CARGO_HOME; do
    value=$(stated "$constant")
    [[ -n "$value" ]] || { second+=" $constant:unread"; continue; }
    ! grep -qF -e "$constant" -e "$value" "$DOCKER_YML" || second+=" $constant"
done
while read -r name _ _ _ openssl openssl_sha256 profile; do
    [[ -n "$name" ]] || continue
    ! grep -qF -e "$openssl" -e "$openssl_sha256" "$DOCKER_YML" || second+=" $name:openssl"
    ! grep -qF -e "$profile" "$DOCKER_YML" || second+=" $name:profile"
done <<<"$rows"
[[ -n "$rows" && -z "$second" ]] && ok "docker.yml states no constant of the release recipe" ||
    bad "docker.yml states a constant release.yml states:$second"
grep -qxF '        run: scripts/docker/release_recipe.sh "${{ matrix.archive }}" >> "$GITHUB_OUTPUT"' "$DOCKER_YML" &&
    grep -qxF '          toolchain: ${{ steps.recipe.outputs.toolchain }}' "$DOCKER_YML" &&
    grep -qxF '          targets: ${{ steps.recipe.outputs.target }}' "$DOCKER_YML" &&
    [[ "$(grep -c '^          toolchain: ' "$DOCKER_YML")" -eq 1 ]] &&
    ok "docker.yml installs the toolchain and target the recipe names" ||
    bad "docker.yml's toolchain step does not take its toolchain and target from release_recipe.sh"

# release.yml's own steps for the training profiles, read as text.
job() { # job <id>: the lines of the job of release.yml, comments left out
    awk -v id="$1" '
        /^jobs:$/ { jobs = 1; next }
        jobs && /^  [a-z_-]+:$/ { inside = ($0 == "  " id ":") }
        inside && !/^ *#/' "$RELEASE_YML"
}
has() { grep -qxF -- "$2" <<<"$1"; } # has <text> <line>: the text holds the line whole
PROFILES=$(job profiles)
BUILD=$(job build)
RELEASE=$(job release)

profiled=$(awk '
    /^          - target: / { target = $3; next }
    /^            profile: / { if (target ~ /-linux-gnu$/) linux++; else other++; next }
    /^            [a-z_0-9]+: / { next }
    { target = "" }
    END { print linux + 0, other + 0 }' "$RELEASE_YML")
[[ "$profiled" == "6 0" && "$(grep -c '^            zig: ' "$RELEASE_YML")" -eq 6 ]] &&
    ok "the six Linux rows each name a profile and the macOS rows name none" ||
    bad "release.yml's rows that name a profile (Linux, other): $profiled"

# Cargo's home is stated once and set for the Linux rows alone, ahead of every
# step of the job that starts cargo.
home=$(awk '/^      - name: Set cargo'"'"'s home for the archive$/ { inside = 1; next } inside && /^      - / { inside = 0 } inside' <<<"$BUILD")
at() { grep -n -F -- "$1" <<<"$BUILD" | head -n 1 | cut -d: -f1; }
set_at=$(at '          echo "CARGO_HOME=$LINUX_CARGO_HOME" >> "$GITHUB_ENV"')
first_cargo=$(grep -n -E '^ +(cargo |RUSTFLAGS=.*\\$)' <<<"$BUILD" | head -n 1 | cut -d: -f1)
has "$home" '        if: matrix.zig' && has "$home" '          mkdir -p "$LINUX_CARGO_HOME"' &&
    [[ "$(grep -c 'CARGO_HOME=' <<<"$BUILD")" -eq 1 && "$(grep -c '^  LINUX_CARGO_HOME: /' "$RELEASE_YML")" -eq 1 ]] &&
    [[ -n "$set_at" && -n "$first_cargo" && "$set_at" -lt "$first_cargo" ]] &&
    ok "cargo's home is the one path the workflow states, set for the Linux rows alone and ahead of every step that starts cargo" ||
    bad "release.yml's build job does not set CARGO_HOME from LINUX_CARGO_HOME once, for the Linux rows, ahead of cargo (set at line ${set_at:-none}, cargo first at ${first_cargo:-none}): $home"

found=""
for needle in cargo rustup scripts/ actions/attest softprops; do
    ! grep -qF -- "$needle" <<<"$PROFILES" || found+=" [$needle]"
done
permissions() { # permissions <job text>: the job's own permissions, one `scope: access` per line
    awk '/^    permissions:$/ { inside = 1; next } inside && /^      [a-z-]+: / { sub(/^      /, ""); print; next } { inside = 0 }' <<<"$1"
}
[[ -n "$PROFILES" && -z "$found" && "$(permissions "$PROFILES")" == "contents: write" ]] &&
    [[ "$(awk '/^permissions:$/ { getline; print }' "$RELEASE_YML")" == "  contents: read" ]] &&
    [[ -z "$(permissions "$BUILD")" ]] && ! grep -q -e 'github.token' -e 'GH_TOKEN' -e 'secrets\.' <<<"$BUILD" &&
    [[ "$(grep -c '^          persist-credentials: false$' <<<"$PROFILES")" -eq 1 ]] &&
    ok "the job that fetches the profiles alone may write the repository's contents to read a draft, keeps no credential and runs nothing of the tree, and the build rows hold no write access and name no token" ||
    bad "the job profiles is missing, holds [$(permissions "$PROFILES" | paste -sd, -)], keeps the checkout's credential or runs:$found; the job build holds [$(permissions "$BUILD" | paste -sd, -)]"

order=$(grep -n -o -F -e 'gh release download "v$VERSION" --repo "$GITHUB_REPOSITORY" --pattern "$bundle"' \
    -e 'gh api "repos/$GITHUB_REPOSITORY/releases/$DRAFT_RELEASE_ID"' \
    -e 'gh api "repos/$GITHUB_REPOSITORY/releases/assets/$asset"' \
    -e 'echo "$TRAINING_PROFILES_SHA256  $bundle" | sha256sum --check --strict -' <<<"$PROFILES" | cut -d: -f2- | cut -c1-22 | paste -sd'|' -)
[[ "$order" == 'gh release download "v|gh api "repos/$GITHUB_|gh api "repos/$GITHUB_|echo "$TRAINING_PROFIL' ]] &&
    has "$PROFILES" '          if ! gh release download "v$VERSION" --repo "$GITHUB_REPOSITORY" --pattern "$bundle"; then' &&
    [[ "$(grep -A1 -xF '          fi' <<<"$PROFILES" | tail -n 1)" == '          echo "$TRAINING_PROFILES_SHA256  $bundle" | sha256sum --check --strict -' ]] &&
    [[ "$(grep -c -xF '          fi' <<<"$PROFILES")" -eq 2 ]] &&
    has "$PROFILES" '          DRAFT_RELEASE_ID: ${{ inputs.draft_release_id }}' &&
    has "$PROFILES" '          bundle="vep-$VERSION-training-profiles.tar.zst"' &&
    grep -qxF '      draft_release_id:' "$RELEASE_YML" &&
    ok "the profiles are looked up under the tag's name first, under draft_release_id second, and held to the workflow's checksum" ||
    bad "the job profiles downloads and checks, in order: [$order]"

has "$BUILD" '    needs: profiles' &&
    [[ "$(grep -c '^        if: matrix.profile$' <<<"$BUILD")" -eq 2 ]] &&
    has "$BUILD" '          name: vep-${{ steps.version.outputs.version }}-training-profiles' &&
    has "$BUILD" '          PROFILE: ${{ matrix.profile }}' &&
    has "$BUILD" '          echo "$TRAINING_PROFILES_SHA256  $RUNNER_TEMP/profiles/$bundle.tar.zst" | sha256sum --check --strict -' &&
    has "$BUILD" '          dir="$TRAINING_PROFILES_DIR/$TRAINING_PROFILES_SHA256"' &&
    has "$BUILD" '          tar --zstd -xf "$RUNNER_TEMP/profiles/$bundle.tar.zst" -C "$dir" --strip-components=1 "$bundle/$PROFILE" ||' &&
    has "$BUILD" '          echo "TRAINING_PROFILE=$dir/$PROFILE" >> "$GITHUB_ENV"' &&
    ! grep -F 'TRAINING_PROFILE=' <<<"$BUILD" | grep -e RUNNER_TEMP -e GITHUB_WORKSPACE -e HOME >/dev/null &&
    ok "every row waits for the profiles, and a row that names one holds the file to the checksum again and unpacks its own member to the one path the workflow states, under no runner directory" ||
    bad "release.yml's rows do not take their profile from the job profiles as the recipe states"

trained=$(awk '/^      - name: Build vep with its training profile \(zig, glibc floor\)$/ { inside = 1; next } inside && /^      - / { inside = 0 } inside' <<<"$BUILD")
position() { grep -n -F -- "$1" <<<"$BUILD" | head -n 1 | cut -d: -f1; }
tools=$(position '          --bin vep-cache-builder --bin vep-cache-converter')
vep=$(position '      - name: Build vep with its training profile (zig, glibc floor)')
has "$BUILD" '        run: echo "RUSTFLAGS=-C target-cpu=${{ matrix.cpu }}" >> "$GITHUB_ENV"' &&
    has "$trained" '        if: matrix.zig' && has "$trained" '        shell: bash' &&
    has "$trained" '          RUSTFLAGS="$RUSTFLAGS -Cprofile-use=$TRAINING_PROFILE -Cllvm-args=-pgo-warn-missing-function" \' &&
    has "$trained" '            cargo zigbuild --release --locked --target ${{ matrix.target }}.${{ env.GLIBC_FLOOR }} --bin vep \' &&
    has "$trained" '            2>&1 | tee "$RUNNER_TEMP/trained-build.log"' &&
    [[ "$(grep -c 'profile-use' <<<"$BUILD")" -eq 1 && -n "$tools" && -n "$vep" && "$tools" -lt "$vep" ]] &&
    ok "vep alone builds with -Cprofile-use, beside the row's target-cpu and after the cache tools, in a shell that fails with cargo" ||
    bad "release.yml's trained build is not the one step that names -Cprofile-use: $trained"

has "$trained" '          missing="$(grep -c '"'no profile data available for function'"' "$RUNNER_TEMP/trained-build.log")" || missing=0' &&
    has "$trained" '          changed="$(grep -c '"'function control flow change detected'"' "$RUNNER_TEMP/trained-build.log")" || changed=0' &&
    has "$trained" '          [ "$missing" -eq 0 ] && [ "$changed" -eq 0 ] ||' &&
    ok "the compiler's warnings of a function the profile lacks and of one that changed are counted, and either count above 0 fails the row" ||
    bad "release.yml does not hold the trained build's profile warnings to 0"

has "$RELEASE" '          profiles="vep-${{ steps.meta.outputs.version }}-training-profiles.tar.zst"' &&
    has "$RELEASE" '          echo "$TRAINING_PROFILES_SHA256  $profiles" | sha256sum --check --strict -' &&
    has "$RELEASE" '          sha256sum -- vep-*.tar.gz "$profiles" > SHA256SUMS' &&
    has "$RELEASE" '          subject-checksums: SHA256SUMS' &&
    [[ "$(grep -c '^            vep-\*-training-profiles\.tar\.zst$' <<<"$RELEASE")" -eq 2 ]] &&
    has "$RELEASE" '          draft: true' &&
    ok "the profiles stand in SHA256SUMS, which the attestation covers, in the dry run's files and on the draft the workflow fills" ||
    bad "release.yml does not publish the training profiles with the archives"

echo
echo "passed: $PASS   failed: $FAIL"
[[ "$FAIL" -eq 0 ]] || exit 1
