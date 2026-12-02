#!/usr/bin/env bash
# Holds a Linux release build to the processor of the machine it stands on:
# .github/workflows/release.yml and .github/workflows/docker.yml start a
# build's binaries only where `meets` answers `true`, and hold them to
# `refuses` everywhere else.
#
#   build_start.sh meets <archive>
#       Prints `true` when the processor has every flag the archive's build
#       needs, and `false`, with the flags it lacks on standard error, when
#       one is absent. <archive> is the archive's suffix after `vep-X.Y.Z-`,
#       and its last word names the build:
#         generic  no flag
#         avx2     the flags x86-64-v3 adds to x86-64-v2
#         avx512   those and the flags x86-64-v4 adds
#         sve      sve and the flags of the neoverse-v1 features the compiler
#                  uses unasked
#         sve2     sve, sve2 and the flags of the neoverse-v2 features the
#                  compiler uses unasked
#       The flags are words of the `flags` (x86_64) or `Features` (aarch64)
#       line of /proc/cpuinfo, the kernel's names for the features the
#       build's code uses without being asked: a processor that lacks one
#       cannot run the build.
#   build_start.sh refuses <command> [<argument> ...]
#       Runs the command and passes when it ends as a binary started on a
#       processor below its build ends: exit status 1, nothing on standard
#       output, and one line on standard error that begins `ERROR: [`.
#
# CPUINFO overrides the file the flags are read from.
set -euo pipefail

usage="usage: build_start.sh meets <archive> | refuses <command> [<argument> ...]"
mode="${1:?$usage}"
shift

fail() {
    echo "ERROR: [build_start] $*" >&2
    exit 1
}

case "$mode" in
    meets)
        [[ $# -eq 1 ]] || fail "$usage"
        [[ "$1" =~ ^(x86_64|aarch64)-unknown-linux-gnu-([a-z0-9]+)$ ]] || fail "'$1' is not a Linux archive name that ends in a build"
        arch="${BASH_REMATCH[1]}"
        build="${BASH_REMATCH[2]}"
        v3="avx avx2 bmi1 bmi2 f16c fma abm movbe xsave"
        # lse, rcpc, rcpc2, dotprod, fcma, fp16 and i8mm, each by its kernel names.
        unasked="atomics lrcpc ilrcpc asimddp fcma fphp asimdhp i8mm svei8mm"
        case "$arch $build" in
            "x86_64 generic" | "aarch64 generic") needs="" ;;
            "x86_64 avx2") needs="$v3" ;;
            "x86_64 avx512") needs="$v3 avx512f avx512bw avx512cd avx512dq avx512vl" ;;
            "aarch64 sve") needs="sve $unasked sha3 sha512" ;;
            "aarch64 sve2") needs="sve sve2 $unasked" ;;
            *) fail "$arch has no build named '$build'" ;;
        esac
        if [[ -z "$needs" ]]; then
            echo true
            exit 0
        fi
        cpuinfo="${CPUINFO:-/proc/cpuinfo}"
        [[ -r "$cpuinfo" ]] || fail "cannot read $cpuinfo"
        key=flags
        [[ "$arch" == x86_64 ]] || key=Features
        # The first processor's line, read by one command: a pipe into `head`
        # ends the writer with SIGPIPE on a machine of many processors.
        has="$(sed -nE "/^${key}[[:space:]]*:/{s/^${key}[[:space:]]*:[[:space:]]*//p;q}" "$cpuinfo")"
        [[ -n "$has" ]] || fail "$cpuinfo has no '$key' line, the line an $arch processor's flags stand on"
        lacks=""
        for flag in $needs; do
            [[ " $has " == *" $flag "* ]] || lacks+=" $flag"
        done
        if [[ -z "$lacks" ]]; then
            echo true
        else
            echo "the processor lacks$lacks, which the $build build needs" >&2
            echo false
        fi
        ;;
    refuses)
        [[ $# -ge 1 ]] || fail "$usage"
        out="$(mktemp)"
        err="$(mktemp)"
        trap 'rm -f "$out" "$err"' EXIT
        rc=0
        # The group's standard error takes the shell's own line about a command a signal ended.
        { "$@" >"$out" 2>"$err" || rc=$?; } 2>/dev/null
        [[ "$rc" -eq 1 ]] || fail "'$*' ended with status $rc, not the 1 of a refusal: $(head -n 3 "$err" | tr '\n' ' ')"
        [[ ! -s "$out" ]] || fail "'$*' wrote to standard output before it refused"
        lines="$(grep -c '' "$err")" || lines=0
        line="$(head -n 1 "$err")"
        [[ "$lines" -eq 1 && "$line" == "ERROR: ["* ]] ||
            fail "'$*' refused in $lines lines, the first '$line', not in one that begins 'ERROR: ['"
        echo "refused as owed: $line"
        ;;
    *) fail "$usage" ;;
esac
