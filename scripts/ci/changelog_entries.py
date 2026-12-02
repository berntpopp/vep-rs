#!/usr/bin/env python3
"""Read the changelog entry files and assemble them into the Unreleased section of CHANGELOG.md.

usage: changelog_entries.py [--repo-dir DIR] [--pull-request N] [--number NAME=N ...] [--dry-run]

A pull request states its changelog entry in a file of its own, `changelog.d/<name>.md`, so two
pull requests never edit the same lines of CHANGELOG.md. The file holds its header lines, a blank
line and the entry on one line:

    kind: Fixed
    area: Plugins

    `--plugin CADD` reads a score file whose header names its columns in lower case.

`kind` is one of Keep a Changelog's kinds (Added, Changed, Deprecated, Removed, Fixed, Security).
`area` is optional and names the group the entry stands under, in at most 60 characters. The entry
carries neither a list marker nor a pull request number. `parse_entry` reads one file's text and
says what is wrong with it; the admission check holds a pull request's entry files to it.

The command writes every entry under the `### ` heading of its kind in the `## [Unreleased]`
section: an entry with an area nested under the area's `- <area>` bullet, one without an area at
the margin before the kind's first area. The text the section holds stays as it stands; a kind the
section lacks takes its place in the order above, and an area the kind lacks follows the kind's
other areas. The entry files are then deleted, the directory's README kept. Each entry ends with the
number of its pull request, `(#N)`: the one `--number <file name>=N` gives the file, else the one
that ends the subject of the commit that added the file (a squash merge's `Title (#N)`), else the
one `--pull-request N` gives. A shallow checkout, whose oldest commit reads as adding every file it
holds, is refused where a commit's subject is read. An area that no section of the changelog
names is noted on standard error. `--dry-run` prints the section as it would stand and changes
nothing.

Exit 0 when the section is written or no entry file waits, 1 on an entry file that does not parse
or is not UTF-8 text, a file in the directory that is no entry file or an entry without a number,
2 on a usage or environment error.
"""

from __future__ import annotations

import argparse
import itertools
import re
import subprocess
import sys
from pathlib import Path
from typing import NamedTuple

ENTRY_DIR = "changelog.d"
README_NAME = "README.md"
CHANGELOG_NAME = "CHANGELOG.md"
UNRELEASED = "## [Unreleased]"
RELEASE_HEADING = "## ["
KIND_HEADING = "### "
KINDS = ("Added", "Changed", "Deprecated", "Removed", "Fixed", "Security")
AREA_MAX = 60
# An entry file: `<name>.md` directly in the directory, the name in characters every file system
# and a batch read take.
ENTRY_PATH_RE = re.compile(re.escape(ENTRY_DIR) + r"/[A-Za-z0-9][A-Za-z0-9_.-]*\.md")
HEADER_RE = re.compile(r"([A-Za-z]+)[^\S\n]*:[^\S\n]*(.*)")
LIST_MARKER_RE = re.compile(r"(?:[-*+]|\d+[.)])\s")
TRAILING_NUMBER_RE = re.compile(r"\(#\d+\)[\s.]*$")
SUBJECT_NUMBER_RE = re.compile(r"\(#(\d+)\)\s*$")
NESTED = "  "


class ChangelogError(Exception):
    """A usage or environment failure: the run stops, writes nothing and exits 2."""


class Entry(NamedTuple):
    kind: str
    area: str | None
    line: str


def is_entry_path(path: str) -> bool:
    """Whether a repository path names an entry file: the README of the directory is its page."""
    return ENTRY_PATH_RE.fullmatch(path) is not None and path != f"{ENTRY_DIR}/{README_NAME}"


def parse_entry(text: str) -> tuple[Entry | None, list[str]]:
    """(the entry a file states, what is wrong with the file); a file with a problem gives no
    entry. The header lines run to the first blank line, one `kind:` line and at most one `area:`
    line, and one line of text follows them. A byte order mark before the first line is no part of
    it. No problem quotes the file's own text."""
    lines = text.removeprefix("\ufeff").splitlines()
    problems: list[str] = []
    headers: dict[str, str] = {}
    at = 0
    while at < len(lines) and lines[at].strip():
        header = HEADER_RE.fullmatch(lines[at].strip())
        key = header.group(1).lower() if header else None
        if key not in ("kind", "area"):
            problems.append(
                f"line {at + 1} is neither a `kind:` nor an `area:` line; those lines come first "
                "and a blank line parts them from the entry"
            )
            break
        if key in headers:
            problems.append(f"the file carries two `{key}:` lines")
        headers[key] = header.group(2).strip()
        at += 1
    listed = ", ".join(KINDS)
    kind = next((name for name in KINDS if name.lower() == headers.get("kind", "").lower()), None)
    if "kind" not in headers:
        problems.append(f"the file has no `kind:` line; the kind is one of {listed}")
    elif kind is None:
        problems.append(f"the `kind:` line names none of {listed}")
    area = headers.get("area")
    if area is not None and not area:
        problems.append("the `area:` line names no area; name one or leave the line out")
    elif area is not None and len(area) > AREA_MAX:
        problems.append(f"the area is {len(area)} characters; at most {AREA_MAX}")
    body = [line.strip() for line in lines[at:] if line.strip()]
    if not body:
        problems.append("the file holds no entry: one line of text after the blank line")
    elif len(body) > 1:
        problems.append(f"the entry is one line; the file holds {len(body)} lines of text")
    else:
        if LIST_MARKER_RE.match(body[0]):
            problems.append("the entry opens with a list marker; write the line without one")
        if TRAILING_NUMBER_RE.search(body[0]):
            problems.append("the entry ends with a pull request number; leave it out")
    if problems or kind is None:
        return None, problems
    return Entry(kind, area, body[0]), []


def named_areas(changelog: str) -> set[str]:
    """The areas the changelog's sections name: each bullet at the margin with a nested bullet
    under it."""
    lines = changelog.splitlines()
    return {
        line[2:].strip()
        for line, following in itertools.pairwise(lines)
        if line.startswith("- ") and following.startswith(NESTED + "- ")
    }


def add_entries(body: list[str], entries: list[tuple[Entry, int]]) -> None:
    """Write one kind's entries into the lines under its heading: an entry without an area at the
    margin before the first area, the others after the last line nested under their area, a
    missing area appended in the order the entries first name it."""
    areas: list[str | None] = []
    for entry, _number in entries:
        if entry.area not in areas:
            areas.append(entry.area)
    for area in sorted(areas, key=lambda name: name is not None):
        chosen = [(entry, number) for entry, number in entries if entry.area == area]
        if area is None:
            at = next(
                (
                    n
                    for n, line in enumerate(body[:-1])
                    if line.startswith("- ") and body[n + 1].startswith(NESTED + "- ")
                ),
                len(body),
            )
            body[at:at] = [f"- {entry.line} (#{number})" for entry, number in chosen]
            continue
        nested = [f"{NESTED}- {entry.line} (#{number})" for entry, number in chosen]
        head = next((n for n, line in enumerate(body) if line.rstrip() == f"- {area}"), None)
        if head is None:
            body.extend([f"- {area}", *nested])
            continue
        at = head + 1
        while at < len(body) and body[at].startswith(NESTED):
            at += 1
        body[at:at] = nested


def strip_blank_edges(lines: list[str]) -> list[str]:
    first = next((n for n, line in enumerate(lines) if line.strip()), len(lines))
    last = next((n for n in range(len(lines), first, -1) if lines[n - 1].strip()), first)
    return lines[first:last]


def assemble(changelog: str, entries: list[tuple[Entry, int]]) -> str:
    """The changelog with the entries written into its Unreleased section. The section is read as
    the text before its first kind heading and one block per kind heading; every line of a block
    stays as it stands, and one blank line parts a heading from what precedes and follows it."""
    lines = changelog.split("\n")
    start = next((n for n, line in enumerate(lines) if line.startswith(UNRELEASED)), None)
    if start is None:
        raise ChangelogError(f"{CHANGELOG_NAME} has no `{UNRELEASED}` section")
    end = next(
        (n for n in range(start + 1, len(lines)) if lines[n].startswith(RELEASE_HEADING)),
        len(lines),
    )
    blocks: list[tuple[str | None, list[str]]] = [(None, [])]
    for line in lines[start + 1 : end]:
        if line.startswith(KIND_HEADING):
            blocks.append((line[len(KIND_HEADING) :].strip(), []))
        else:
            blocks[-1][1].append(line)
    blocks = [(heading, strip_blank_edges(body)) for heading, body in blocks]
    for rank, kind in enumerate(KINDS):
        chosen = [(entry, number) for entry, number in entries if entry.kind == kind]
        if not chosen:
            continue
        body = next((body for heading, body in blocks if heading == kind), None)
        if body is None:
            body = []
            later = next(
                (
                    n
                    for n, (heading, _body) in enumerate(blocks)
                    if heading in KINDS and KINDS.index(heading) > rank
                ),
                len(blocks),
            )
            blocks.insert(later, (kind, body))
        add_entries(body, chosen)
    section = [lines[start], ""]
    for heading, body in blocks:
        if heading is not None:
            section.extend([f"{KIND_HEADING}{heading}", ""])
        if body:
            section.extend([*body, ""])
    return "\n".join(lines[:start] + section + lines[end:])


def unreleased_section(changelog: str) -> str:
    """The Unreleased section's own lines, its heading first."""
    lines = changelog.split("\n")
    start = next(n for n, line in enumerate(lines) if line.startswith(UNRELEASED))
    end = next(
        (n for n in range(start + 1, len(lines)) if lines[n].startswith(RELEASE_HEADING)),
        len(lines),
    )
    return "\n".join(strip_blank_edges(lines[start:end]))


def entry_files(repo_dir: Path) -> tuple[list[Path], list[Path]]:
    """(the entry files, every other file of the directory but its README), each sorted by name."""
    directory = repo_dir / ENTRY_DIR
    if not directory.is_dir():
        return [], []
    files = sorted(path for path in directory.iterdir() if path.name != README_NAME)
    entries = [
        path for path in files if path.is_file() and is_entry_path(f"{ENTRY_DIR}/{path.name}")
    ]
    return entries, [path for path in files if path not in entries]


def adding_subject(repo_dir: Path, path: str) -> str | None:
    """The subject of the newest commit that added `path`, or None for a file no commit holds. A
    shallow checkout is refused: its oldest commit reads as adding every file it holds."""
    shallow = subprocess.run(
        ["git", "-C", str(repo_dir), "rev-parse", "--is-shallow-repository"],
        capture_output=True,
        text=True,
        errors="replace",
        check=False,
    )
    if shallow.stdout.strip() == "true":
        raise ChangelogError(
            f"the checkout is shallow, so the commit that added {path} is not read: fetch the "
            f"whole history (`git fetch --unshallow`) or pass --number {path}=<N>"
        )
    proc = subprocess.run(
        ["git", "-C", str(repo_dir), "log", "-1", "--diff-filter=A", "--format=%s", "--", path],
        capture_output=True,
        text=True,
        errors="replace",
        check=False,
    )
    if proc.returncode != 0:
        last = next((line for line in reversed(proc.stderr.splitlines()) if line.strip()), "")
        raise ChangelogError(f"git log did not read {path}: {last or 'no output'}")
    return proc.stdout.strip() or None


def given_numbers(values: list[str], names: set[str]) -> dict[str, int]:
    """The `--number NAME=N` values by file name; a name may carry the directory."""
    numbers: dict[str, int] = {}
    for value in values:
        name, _, number = value.rpartition("=")
        name = name.removeprefix(f"{ENTRY_DIR}/")
        if not number.isdigit() or int(number) < 1:
            raise ChangelogError(f"--number {value}: write <file name>=<pull request number>")
        if name not in names:
            raise ChangelogError(f"--number {value}: {ENTRY_DIR}/ holds no entry file of that name")
        numbers[name] = int(number)
    return numbers


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument(
        "--repo-dir", default=".", help="the checkout to read and write (default: .)"
    )
    parser.add_argument(
        "--pull-request",
        metavar="N",
        type=int,
        help="the number for an entry whose adding commit names none",
    )
    parser.add_argument(
        "--number",
        metavar="NAME=N",
        action="append",
        default=[],
        help="the pull request number of one entry file, by its file name; may repeat",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="print the section as it would stand and change nothing",
    )
    args = parser.parse_args(argv)
    repo_dir = Path(args.repo_dir).resolve()
    try:
        if args.pull_request is not None and args.pull_request < 1:
            raise ChangelogError(
                f"--pull-request {args.pull_request}: write a pull request number"
            )
        paths, strays = entry_files(repo_dir)
        given = given_numbers(args.number, {path.name for path in paths})
        problems = [
            f"{ENTRY_DIR}/{path.name}: not an entry file; an entry file is `<name>.md`, directly "
            "in the directory, its name in letters, digits, `_`, `.` and `-`"
            for path in strays
        ]
        entries: list[tuple[Entry, int]] = []
        for path in paths:
            name = f"{ENTRY_DIR}/{path.name}"
            try:
                text = path.read_text(encoding="utf-8")
            except UnicodeDecodeError:
                problems.append(f"{name}: the file is not UTF-8 text")
                continue
            entry, wrong = parse_entry(text)
            problems.extend(f"{name}: {problem}" for problem in wrong)
            if entry is None:
                continue
            number = given.get(path.name)
            if number is None:
                subject = SUBJECT_NUMBER_RE.search(adding_subject(repo_dir, name) or "")
                number = int(subject.group(1)) if subject else args.pull_request
            if number is None:
                problems.append(
                    f"{name}: the commit that added the file names no pull request in its "
                    f"subject; pass --number {path.name}=<N> or --pull-request <N>"
                )
                continue
            entries.append((entry, number))
        if problems:
            for problem in problems:
                print(f"ERROR: [changelog] {problem}", file=sys.stderr)
            return 1
        if not entries:
            print(f"changelog: {ENTRY_DIR}/ holds no entry file; nothing to assemble")
            return 0
        changelog_path = repo_dir / CHANGELOG_NAME
        if not changelog_path.is_file():
            raise ChangelogError(f"{changelog_path} is not a file")
        before = changelog_path.read_text(encoding="utf-8")
        after = assemble(before, entries)
        known = named_areas(before)
        new_areas = sorted({entry.area for entry, _n in entries if entry.area} - known)
        for area in new_areas:
            print(f"changelog: no section names the area `{area}`", file=sys.stderr)
        if args.dry_run:
            print(unreleased_section(after))
            return 0
        changelog_path.write_text(after, encoding="utf-8")
        for path in paths:
            path.unlink()
        print(
            f"changelog: {len(entries)} entries written under `{UNRELEASED}` of {CHANGELOG_NAME}; "
            f"{len(paths)} entry files deleted"
        )
        return 0
    except ChangelogError as exc:
        print(f"ERROR: [changelog] {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
