#!/usr/bin/env bash
# Tests for check_advisory_reachability.sh on made-up audit documents: an entry
# cargo audit reports with no advisory (a yanked crate version) is listed and
# decides nothing, an advisory on a crate of the production binary fails unless
# a dated allowlist entry covers it, an advisory on a crate outside the binary
# is reported and passes, and the inputs the gate cannot check exit 2.
#
# A stub `cargo` answers the gate's commands from files, so the tests need bash
# and python3 and no network. Run: bash scripts/test_check_advisory_reachability.sh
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
GATE="$HERE/check_advisory_reachability.sh"
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

# The stub prints the tree and the audit document the test names and exits with the
# status the test gives the audit, as cargo audit exits 1 on a vulnerability.
mkdir -p "$WORK/bin"
cat > "$WORK/bin/cargo" << 'STUB'
#!/usr/bin/env bash
case "${1:-}" in
    audit)
        if [[ "${2:-}" == --version ]]; then
            echo "cargo-audit 0.0.0"
            exit 0
        fi
        cat "$STUB_AUDIT"
        exit "$STUB_AUDIT_RC"
        ;;
    tree)
        for argument in "$@"; do
            [[ "$argument" != --help ]] || exit 0
        done
        cat "$STUB_TREE"
        ;;
    *)
        exit 64
        ;;
esac
STUB
chmod +x "$WORK/bin/cargo"

# The production binary of the made-up tree: vep-cli and eleven crates under it.
TREE="$WORK/tree.txt"
{
    echo "vep-cli v0.0.0 ($WORK/crates/vep-cli)"
    for crate in inside-one inside-two inside-three inside-four inside-five inside-six \
        inside-seven inside-eight inside-nine inside-ten inside-eleven; do
        echo "$crate v1.0.0"
    done
} > "$TREE"

yanked() { # yanked <crate> <version>: the entry cargo audit writes for a yanked version
    printf '{"kind":"yanked","package":{"name":"%s","version":"%s"},"advisory":null,"affected":null,"versions":null}' \
        "$1" "$2"
}
advised() { # advised <kind> <advisory> <crate> <version>: an entry that carries an advisory
    printf '{"kind":"%s","package":{"name":"%s","version":"%s"},"advisory":{"id":"%s","package":"%s"},"affected":null,"versions":{"patched":[],"unaffected":[]}}' \
        "$1" "$3" "$4" "$2" "$3"
}
document() { # document <vulnerability entries> <warnings object>: one audit document
    printf '{"database":{},"lockfile":{"dependency-count":12},"settings":{},"vulnerabilities":{"list":[%s]},"warnings":%s}\n' \
        "$1" "$2"
}
note() { # note <kind> <crate> <version>: the gate's row for an entry with no advisory
    printf '  note  %-20s %-22s %s' "$1" "$2" "$3"
}
run() { # run <audit document> <audit status> [allowlist text] [tree file]: the gate's output and status
    printf '%s' "$1" > "$WORK/audit.json"
    printf '%s' "${3:-}" > "$WORK/allow.txt"
    OUT=$(cd "$WORK" && PATH="$WORK/bin:$PATH" STUB_AUDIT="$WORK/audit.json" STUB_AUDIT_RC="$2" \
        STUB_TREE="${4:-$TREE}" ALLOWLIST="$WORK/allow.txt" bash "$GATE" 2>&1)
    RC=$?
}
expect() { # expect <name> <status> [substring the output holds]...
    local name=$1 want=$2 text
    shift 2
    if [[ "$RC" -ne "$want" ]]; then
        bad "$name (rc=$RC, want $want): $OUT"
        return
    fi
    for text in "$@"; do
        if [[ "$OUT" != *"$text"* ]]; then
            bad "$name: the output lacks [$text]: $OUT"
            return
        fi
    done
    ok "$name"
}
refuse() { # refuse <name> <substring the output must not hold>
    if [[ "$OUT" != *"$2"* ]]; then
        ok "$1"
    else
        bad "$1: the output holds [$2]: $OUT"
    fi
}

HEADING='Reported by cargo audit with no advisory'
PASSED='PASS: no advisory is reachable from the production binary.'

if bash -n "$GATE"; then
    ok "check_advisory_reachability.sh parses"
else
    bad "check_advisory_reachability.sh has a syntax error"
fi

# A yanked version of a crate of the production binary and nothing else.
run "$(document '' "{\"yanked\":[$(yanked inside-one 1.2.3)]}")" 0
expect "a yanked crate of the binary is listed under its own heading and the run passes" 0 \
    "$HEADING (1), listed for the record:" "$(note yanked inside-one 1.2.3)" "$PASSED"
expect "a yanked crate is not counted as an advisory" 0 '12 reachable crates; 0 advisories'
refuse "a yanked crate is not reported as a failure" 'FAIL'
refuse "a yanked crate ends the walk on no error" 'Traceback'

# The same entry on a crate outside the binary, and two versions of one crate.
run "$(document '' "{\"yanked\":[$(yanked outside-one 4.5.6)]}")" 0
expect "a yanked crate outside the binary is listed and the run passes" 0 \
    "$HEADING (1), listed for the record:" "$(note yanked outside-one 4.5.6)" "$PASSED"
run "$(document '' "{\"yanked\":[$(yanked inside-one 1.2.3),$(yanked inside-one 1.2.4)]}")" 0
expect "two yanked versions of one crate are two rows" 0 \
    "$HEADING (2), listed for the record:" "$(note yanked inside-one 1.2.3)" "$(note yanked inside-one 1.2.4)"

# A yanked crate beside a vulnerability of the binary: the advisory alone decides.
run "$(document "$(advised vulnerability RUSTSEC-0000-0001 inside-two 2.0.0)" \
    "{\"yanked\":[$(yanked inside-one 1.2.3)]}")" 1
expect "a reachable vulnerability beside a yanked crate fails by its advisory" 1 \
    '1 advisory/advisories are reachable from vep-cli' 'FAIL  RUSTSEC-0000-0001' 'not allowlisted'
expect "the yanked crate is still listed on a failing run" 1 \
    "$HEADING (1), listed for the record:" "$(note yanked inside-one 1.2.3)"
expect "the failing run counts the advisory alone" 1 '12 reachable crates; 1 advisories'
refuse "a failing run does not print the pass line" "$PASSED"

# A yanked crate beside an allowlisted warning of the binary and a vulnerability outside it.
run "$(document "$(advised vulnerability RUSTSEC-0000-0002 outside-two 3.0.0)" \
    "{\"unmaintained\":[$(advised unmaintained RUSTSEC-0000-0003 inside-three 1.0.0)],\"yanked\":[$(yanked inside-one 1.2.3)]}")" 1 \
    'RUSTSEC-0000-0003 | 2999-12-31 | a made-up reason'
expect "advisories outside the binary and allowlisted ones pass beside a yanked crate" 0 \
    '12 reachable crates; 2 advisories' \
    'Not reachable from the production binary (1), reported for the record:' \
    'Reachable but allowlisted (1):' "$HEADING (1), listed for the record:" "$PASSED"
refuse "an allowlist entry in use is not reported as stale" 'allowlist entries matching nothing'

# A warning that carries an advisory is judged by its advisory.
WARNED=$(document '' "{\"unsound\":[$(advised unsound RUSTSEC-0000-0004 inside-four 1.0.0)]}")
run "$WARNED" 0
expect "a reachable warning that carries an advisory fails" 1 'FAIL  RUSTSEC-0000-0004' 'not allowlisted'
refuse "a run with no entry that lacks an advisory prints no such heading" "$HEADING"
run "$WARNED" 0 'RUSTSEC-0000-0004 | 2000-01-01 | a made-up reason'
expect "an expired allowlist entry fails the advisory it covers" 1 'allowlist entry EXPIRED 2000-01-01'

# Nothing reported: the allowlist's unused entry is named.
run "$(document '' '{}')" 0 'RUSTSEC-0000-0005 | 2999-12-31 | a made-up reason'
expect "an audit that reports nothing passes" 0 '12 reachable crates; 0 advisories' "$PASSED"
expect "an allowlist entry matching nothing is named" 0 \
    'WARNING: allowlist entries matching nothing (1)' 'stale RUSTSEC-0000-0005'
refuse "an audit that reports nothing prints no heading for entries without an advisory" "$HEADING"

# Inputs the gate cannot check.
printf 'vep-cli v0.0.0\ninside-one v1.0.0\n' > "$WORK/short-tree.txt"
run "$(document '' '{}')" 0 '' "$WORK/short-tree.txt"
expect "a production binary of fewer than ten crates exits 2" 2 'implausible reachability set (2 crates)'
run '' 0
expect "an audit that prints no document exits 2" 2 'cargo audit produced no JSON'
run "$(document '' '{}')" 0 'RUSTSEC-0000-0006 | someday | a made-up reason'
expect "an allowlist line with no date exits 2" 2 'allowlist line 1 has a bad date: someday'

echo
echo "passed: $PASS   failed: $FAIL"
[[ "$FAIL" -eq 0 ]] || exit 1
