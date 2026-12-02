#!/usr/bin/env python3
"""Render the GitHub release body for a vep-rs version from the repository's own files.

The page, every header `##`, in this order: `## Highlights` of `.github/release-notes/vX.Y.Z.md`, a short
list in plain words that every page from 1.1.0 opens with, nothing above it, each bullet under a bold
lead-in and its only numbers version numbers and whole percentages in parentheses, as `(+12%)`, each such
figure the one the release record's `highlight_figures` block states after the words it follows (a version
before 1.1.0 opens with its notes file's opener paragraph, then `## Highlights` when the file carries it;
the notes file's lines are the only hand-written ones); the notes, in one of two shapes: a notes file with
`## What changed, by area` renders that section (one bullet per area, its changes nested under it as
`  - ` bullets, each breaking one beginning `Breaking:` and first in its area) and its optional
`## Security and robustness`, `## Dependencies and tooling` and `## Removed` sections as written, while a
notes file without it renders its optional `## Upgrade notes` and then the version's CHANGELOG.md section
with each `###` kind header raised to `##`; `## Concordance and wall time` from the
release and population provenance records, with one dataset's compressed-output wall times after the
whole-genome table when the population record carries a `compressed_output_wall_time` block, closing with
the plugin table and the table of plugins not
ported, by reason, when the release record carries a `plugin_concordance` block; `## Install` from
SHA256SUMS, the glibc floors
`check_glibc_floor.py --json` measured on the Linux archives, the build and the workspace rust-version: from
1.1.0 one table, a row per download of BUILDS (who it is for, what it needs, what it does on a processor
that lacks it, its checksum) and a row for the training profiles when SHA256SUMS lists them, then the
bullets, the measured build of each architecture the one BUILDS marks, which a release record carrying a
`measured_builds` block must name; before 1.1.0 one bullet per archive of TARGETS;
`## Cite` from CITATION.cff; and the full-changelog footer. A page over `LINE_CAP` lines or over
`CHARACTER_CAP` characters is refused.

usage: render_release_notes.py --repo DIR --version X.Y.Z --previous vX.Y.Z --commit SHA
                               --toolchain 1.97.1 --sha256sums FILE --glibc-floors FILE [--notes FILE]
                               [--changelog-section NAME] [--date YYYY-MM-DD] [--out FILE]

A dry run before the CHANGELOG has the version's dated section passes
`--changelog-section Unreleased --date <today>`.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from collections.abc import Iterator
from decimal import ROUND_CEILING, ROUND_HALF_UP, Decimal, InvalidOperation
from itertools import pairwise
from pathlib import Path
from typing import NamedTuple

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "concordance"))
from reference_release import release_from_provenance  # noqa: E402  (one reading of a reference's release for every script)

REPO_URL = "https://github.com/natera-open-source/vep-rs"
CONCEPT_DOI = "10.5281/zenodo.22837896"
LINE_CAP = 800
# GitHub refuses a release body over GITHUB_BODY_CAP characters; CHARACTER_CAP holds the page under it.
CHARACTER_CAP = 120_000
GITHUB_BODY_CAP = 125_000
AREA_NAME_CAP = 60
# The first version whose page opens with `## Highlights`; a version before it opens with an opener paragraph.
HIGHLIGHTS_FIRST = (1, 1, 0)
HIGHLIGHTS_BULLETS = (2, 8)
HIGHLIGHTS_WORDS = 25
LEAD_IN_WORDS = (2, 7)
SCORED = ("s01", "s02", "s03", "s04", "s05", "s06", "s07", "s08")
# The first version whose Linux downloads carry a build's name and whose Install section is a table; a
# version before it lists the archives of TARGETS as bullets.
BUILD_NAMES_FIRST = (1, 1, 0)
# The `target_cpu` of each architecture's measured build before BUILD_NAMES_FIRST; from it on, BUILDS marks it.
MEASURED_CPU = {"arm64": "neoverse-v1", "x86_64": "x86-64-v3"}


class Build(NamedTuple):
    """One download of a version from BUILD_NAMES_FIRST on, a row of the Install table: who it is for, what
    it needs (the instruction set, then the compiler's target name, then the processors that have it), and
    what it does on a processor that lacks the set; for a Linux build the architecture its wall time is
    recorded under, the `target_cpu` its record cells carry and whether it is the measured build of that
    architecture. A build's name is the last word of its key."""

    audience: str
    needs: str
    older: str
    arch: str | None = None
    target_cpu: str | None = None
    measured: bool = False


BUILDS = {
    "x86_64-unknown-linux-gnu-generic": Build(
        "Any x86 machine with SSE4.2: laptops, desktops, older servers, virtual machines that hide newer instructions",
        "SSE4.2, POPCNT (`x86-64-v2`): Intel from Nehalem (2008), AMD from Bulldozer (2011)",
        "Stops with one line that names a build from source; no download runs on an x86 processor without SSE4.2",
        "x86_64",
        "x86-64-v2",
    ),
    "x86_64-unknown-linux-gnu-avx2": Build(
        "Machines with AVX2",
        "AVX2, BMI2, FMA (`x86-64-v3`): Intel from Haswell (2013), AMD from Zen",
        "Stops with one line that names the `generic` file",
        "x86_64",
        "x86-64-v3",
    ),
    "x86_64-unknown-linux-gnu-avx512": Build(
        "Servers with AVX-512",
        "AVX-512 F, BW, CD, DQ, VL (`x86-64-v4`): Intel Xeon from Skylake-SP (2017), AMD from Zen 4",
        "Stops with one line that names the `avx2` file and the `generic` build; Intel laptop and desktop chips from "
        "Alder Lake on, Intel E-core Xeons and AMD Zen 1 to 3 have no AVX-512",
        "x86_64",
        "x86-64-v4",
        measured=True,
    ),
    "aarch64-unknown-linux-gnu-generic": Build(
        "Any 64-bit Arm machine: Linux containers on Apple-silicon Macs, older Arm servers, small boards",
        "NEON (`generic`): AWS Graviton2, Ampere Altra, Raspberry Pi",
        "No such processor: every 64-bit Arm processor has NEON",
        "arm64",
        "generic",
    ),
    "aarch64-unknown-linux-gnu-sve": Build(
        "Arm servers with SVE",
        "SVE (`neoverse-v1`): AWS Graviton3 and newer",
        "Stops with one line that names the `generic` file; AWS Graviton2, Ampere Altra and Apple M1 to M4 "
        "have no SVE",
        "arm64",
        "neoverse-v1",
    ),
    "aarch64-unknown-linux-gnu-sve2": Build(
        "Arm servers with SVE2",
        "SVE2 (`neoverse-v2`): AWS Graviton4 and newer, Google Axion, Azure Cobalt 200; Azure Cobalt 100 by its "
        "published feature list and a start under emulation, not a run on one",
        "Stops with one line that names the `sve` file and the `generic` build; AWS Graviton3 has SVE and no SVE2",
        "arm64",
        "neoverse-v2",
        measured=True,
    ),
    "aarch64-apple-darwin": Build(
        "Apple-silicon Macs on macOS 11 or later",
        "Any Apple M-series (`apple-m1`)",
        "No such Mac: every Apple-silicon Mac runs it",
    ),
    "x86_64-apple-darwin": Build(
        "Intel Macs",
        "AVX2, BMI2, FMA (`x86-64-v3`): every Intel Mac macOS 26 supports",
        "An Intel Mac without AVX2 is not supported",
    ),
}
# The file of a release's training profiles, the six profiles its Linux builds are compiled with.
TRAINING_PROFILES = "vep-{version}-training-profiles.tar.zst"


class Target(NamedTuple):
    """One binary archive of a version before BUILD_NAMES_FIRST: the platform it runs on, its CPU floor with
    the processors that meet it, the architecture its wall time is recorded under when the record times it,
    for a generic build the `target_cpu` its campaign cells carry and the measured archive it is compared
    with, and whether a SHA256SUMS may lack the archive (an optional archive is listed when present)."""

    platform: str
    cpu: str
    arch: str | None = None
    target_cpu: str | None = None
    generic_of: str | None = None
    optional: bool = False


TARGETS = {
    "x86_64-unknown-linux-gnu": Target(
        "Linux x86_64", "x86-64-v3 (AVX2, BMI2, FMA: Intel Haswell 2013 or later, AMD Zen or later)", "x86_64"
    ),
    "x86_64-unknown-linux-gnu-v2": Target(
        "Linux x86_64",
        "x86-64-v2 (SSE4.2, POPCNT: Intel Nehalem 2008 or later, AMD Bulldozer 2011 or later, and VMs that hide AVX2)",
        "x86_64",
        "x86-64-v2",
        "x86_64-unknown-linux-gnu",
        optional=True,
    ),
    "aarch64-unknown-linux-gnu": Target(
        "Linux aarch64",
        "Armv8.4-A with SVE (Arm Neoverse V1 or later: AWS Graviton3 and later, not Graviton2, Ampere Altra or Raspberry Pi)",
        "arm64",
    ),
    "aarch64-unknown-linux-gnu-generic": Target(
        "Linux aarch64",
        "Armv8.0-A with NEON (any 64-bit Arm: AWS Graviton2, Ampere Altra, Raspberry Pi, Apple silicon under Linux)",
        "arm64",
        "generic",
        "aarch64-unknown-linux-gnu",
        optional=True,
    ),
    "aarch64-apple-darwin": Target("macOS 11 or later on Apple silicon", "any Apple M-series"),
    "x86_64-apple-darwin": Target(
        "macOS on Intel", "x86-64-v3 (AVX2, BMI2, FMA: every Intel Mac macOS 26 supports)", optional=True
    ),
}
LINUX = tuple(t for t, target in TARGETS.items() if target.arch)
GENERIC_DATASET = "s02"
DATASET_LABELS = {
    "s01": ("ClinVar full", "GRCh37"),
    "s02": ("ClinVar full", "GRCh38"),
    "s03": ("gnomAD v2.1.1 chr21", "GRCh37"),
    "s04": ("gnomAD v4.1 chr21", "GRCh38"),
    "s05": ("1KG Phase 3 chr21", "GRCh37"),
    "s06": ("1KG high-cov chr21", "GRCh38"),
    "s07": ("SV per-VCF (16 files)", "GRCh37"),
    "s08": ("SV per-VCF (16 files)", "GRCh38"),
}
CLINVAR = {"s01": "ClinVar GRCh37", "s02": "ClinVar GRCh38"}
SV = {"s07": "GRCh37", "s08": "GRCh38"}
FAMILIES = ("snv_indel", "sv")
ARCH_LABELS = {"arm64": "ARM", "x86_64": "x86"}
SV_SETS = (("clinvar_sv_", "ClinVar SV"), ("gnomad_sv_", "gnomAD SV"), ("1kg_sv_", "1000 Genomes SV"))
SYNTHETIC = re.compile(r"^\d{2}_")
SYNTHETIC_FILES = 13
LIST_ITEM = re.compile(r"^\s*(?:[-*+]|\d+\.)(?:\s|$)")
BULLET = re.compile(r"[-*] ")
NEST = "  "
BREAKING = re.compile(r"(?:\*\*Breaking:\*\*|Breaking:)(?!\*)")
BREAKING_LIKE = re.compile(r"[*_`~\[]*breaking(?:[ -]changes?)?[*_`~\]]*\s*:[*_`~]*", re.IGNORECASE)
DASH = re.compile(r"-(?: |$)")
# What a bullet of the list a page opens with may not carry, each read by its shape: a backtick, a Markdown
# or HTML link or a URL, `#` before a digit, two dashes before a letter, and `@` before a word character.
NOT_PLAIN = (
    (re.compile(r"`"), "inline code"),
    (re.compile(r"\]\(|://|\bwww\.|<a\b|\]\["), "a link"),
    (re.compile(r"#\d"), "an issue or pull request number"),
    (re.compile(r"(?<![\w-])--[A-Za-z]"), "a flag"),
    (re.compile(r"@\w"), "a login or an e-mail address"),
)
# Markdown reads `**` as bold only where no space follows the opening pair and none precedes the closing one.
LEAD_IN = re.compile(r"\*\*(?=\S)(.+?)(?<=\S)\*\*")
# A figure of the list, with the space before it: a whole percentage with its sign, in parentheses, after a word
# or after a lead-in's closing `**`.
FIGURE = re.compile(r"(?<=[\w*]) \([+-]\d+%\)")
VERSION_NUMBER = re.compile(r"(?<![\w.])\d+\.\d+\.\d+(?!\w)(?!\.\d)")
# The version of another tool that a list names, read after the tool's name: `Ensembl VEP N`, `Ensembl VEP N.M`
# and `Rust N.M`.
NAMED_VERSION = re.compile(r"(?<=\bEnsembl VEP )\d+(?:\.\d+)?|(?<=\bRust )\d+\.\d+")
# A number left once the figures and the version numbers are taken out: digits that stand alone, or digits
# before a unit. Digits inside a name (`GRCh38`, `x86-64`, `64-bit`) belong to the name; beside a hyphen they
# do only where a word character precedes a hyphen before them or no digit follows a hyphen after them, so
# `-30` and `10-20` are numbers.
NUMBER = re.compile(
    r"(?<![\w.])(?<!\w-)\d[\d.,]*(?!\w|-(?!\d))"
    r"|\d\s?(?:%|percent\b|[x\u00d7]\b|times\b|-?fold\b|[kKMGT]i?B\b|ms\b|s\b|seconds?\b|minutes?\b|hours?\b)"
)
AREAS = "What changed, by area"
COMPANIONS = ("Security and robustness", "Dependencies and tooling", "Removed")
HAND_SECTIONS = {
    "Highlights": "highlights",
    "Upgrade notes": "upgrade",
    AREAS: "areas",
    COMPANIONS[0]: "security",
    COMPANIONS[1]: "dependencies",
    COMPANIONS[2]: "removed",
}
SENTENCE_END = re.compile(r"[.!?][\"'`)\]]*(?=\s|$)")
GENERATION = re.compile(r"^[a-z]+(\d+)")
NEWEST_CLASS = "the newest available class per architecture"
WALL_TIME = "the population record's wall_time.vep_rs"
SINGLE_FILE = "the release record's single_file_whole_genome"
SAME_DAY = "the population record's previous_release_wall_time"
# The keys of that block and of each `per_dataset` entry, the ones the caption reads first.
SAME_DAY_KEYS = (
    "release", "per_dataset", "campaign_id", "release_campaign_id", "n_clones_per_cell", "instance_types",
    "binary_sha256", "warmup_run_discarded_per_clone", "note",
)
SAME_DAY_ENTRY_KEYS = (
    "dataset", "arch", "ratio_release_over_previous", "label", "assembly", "n_cells",
    "release_sum_of_cell_medians_sec", "previous_release_sum_of_cell_medians_sec",
)
RELEASE_TAG = re.compile(r"v(\d+\.\d+\.\d+)")
MEASURED_BUILDS = "the release record's measured_builds"
LIST_FIGURES = "the release record's highlight_figures"
# A figure as that block states it: the text between the parentheses of a FIGURE, a whole percentage above zero,
# in the digits 0 to 9 alone, where `\d` also reads the digits of every other script.
STATED_FIGURE = re.compile(r"[+-][1-9][0-9]*%")
COMPRESSED = "the population record's compressed_output_wall_time"
REEVALUATION = "the release record's divergence_reevaluation"
# The keys of that block, the ones the caption reads first, and the verdicts its `verdicts` object counts.
REEVALUATION_KEYS = (
    "ensembl_vep", "entries_run", "verdicts", "retired", "retraced", "previous_ensembl_vep", "image", "plugins_commit",
    "verdict_file_sha256",
)
REEVALUATION_VERDICTS = ("still-present", "closed", "changed", "error")
PLUGINS = "the release record's plugin_concordance"
PLUGIN_ASSEMBLIES = ("GRCh37", "GRCh38")
PLUGIN_DATA = {"clinvar": "ClinVar", "synthetic_fixture": "synthetic fixture", "committed_table": "committed table"}
PLUGIN_CAPTION = (
    "Each supported plugin is measured on the released binary against the same Ensembl VEP reference, as raw and "
    "adjusted F1 over the plugin's populated fields. A plugin verified on real data is measured on the genome-wide "
    "ClinVar dataset of each assembly; a plugin whose data cannot be redistributed, on synthetic fixtures; a plugin "
    "that reads the user's own table, on a committed table. An empty cell is an assembly the plugin is not supported on."
)
NOT_PORTED_SENTENCE = (
    "vep-rs supports {supported} of the {total} Ensembl VEP plugins in its support table. The {not_ported} it does "
    "not port are counted by reason below; {named} names each one."
)
# The first version whose tree holds the results pages under `docs/benchmarks/`, where the plugin results page
# names each plugin not ported; the tree of a version before it names them in the README.
RESULTS_PAGES_FIRST = (1, 1, 0)
NOT_PORTED_NAMED = {False: "the README", True: "the plugin results page, `docs/benchmarks/plugins.md`,"}


def fail(message: str) -> None:
    sys.exit(f"ERROR: [render_release_notes] {message}")


def half_up(x: float, places: int) -> str:
    return str(Decimal(str(x)).quantize(Decimal(1).scaleb(-places), rounding=ROUND_HALF_UP))


def f1_9(intersection, a, b) -> str:
    """F1 as 2I/(A+B) from the integer tuple counts at nine decimal places; an exact match reads 1.000000000,
    and so do two empty sides, the figure the records' own per-file `f1` carries for that case. Computed from
    the counts rather than copied from a record's rounded field, so the page never prints a coarser rounding
    than the counts support."""
    denominator = int(a) + int(b)
    if denominator == 0:
        return "1.000000000"
    q = Decimal(2 * int(intersection)) / Decimal(denominator)
    return str(q.quantize(Decimal("0.000000001"), rounding=ROUND_HALF_UP))


def pooled_f1(cells: list[tuple[int, int, int]]) -> str:
    """F1 of several cells from their summed (intersection, A, B) counts."""
    return f1_9(*(sum(c) for c in zip(*cells)))


def whole_seconds(x: Decimal) -> str:
    """A wall time as whole seconds, rounded half up with thousands separators; one too large for the Decimal
    context to round to a whole number is refused."""
    try:
        return f"{int(x.quantize(Decimal(1), rounding=ROUND_HALF_UP)):,}"
    except InvalidOperation:
        fail(f"a wall time of {x.normalize()} seconds is too large to round to whole seconds")


def changelog_section(text: str, name: str) -> tuple[str, str | None]:
    """Return (body, date) of the `## [name]` section, body without the heading."""
    pattern = re.compile(rf"^## \[{re.escape(name)}\](?: - (\d{{4}}-\d{{2}}-\d{{2}}))?[^\n]*\n", re.MULTILINE)
    m = pattern.search(text)
    if not m:
        fail(f"no '## [{name}]' section in CHANGELOG.md")
    rest = text[m.end() :]
    nxt = re.search(r"^## \[", rest, re.MULTILINE)
    body = rest[: nxt.start()] if nxt else rest
    body = re.sub(r"\n{3,}", "\n\n", body).strip("\n")
    return body, m.group(1)


def fenced_lines(text: str) -> Iterator[tuple[str, bool]]:
    """Each line of `text` with whether it lies in a fenced code block, the fence lines themselves counted
    as fenced: a list-looking line inside a fence is code, never a bullet."""
    fenced = False
    for line in text.split("\n"):
        if line.lstrip().startswith(("```", "~~~")):
            fenced = not fenced
            yield line, True
        else:
            yield line, fenced


def unwrap_bullets(text: str) -> str:
    """Join each list item's wrapped continuation lines (indented, not list items themselves, outside a
    fenced block) into its line, so the page carries one physical line per bullet in the changelog's words."""
    out: list[str] = []
    for line, fenced in fenced_lines(text):
        if (
            not fenced
            and out
            and line.startswith("  ")
            and line.strip()
            and not LIST_ITEM.match(line)
            and LIST_ITEM.match(out[-1])
        ):
            out[-1] = out[-1] + " " + line.strip()
            continue
        out.append(line)
    return "\n".join(out)


def kind_blocks(section: str) -> list[str]:
    """The page blocks of a CHANGELOG section: text before the first kind header as it stands, then each
    `### Kind` header as `## Kind` followed by its content; a kind with no content is dropped."""
    groups: list[tuple[str | None, list[str]]] = [(None, [])]
    for line in unwrap_bullets(section).split("\n"):
        m = re.match(r"^### (.+)$", line)
        if m:
            groups.append((m.group(1).strip(), []))
        else:
            groups[-1][1].append(line)
    blocks: list[str] = []
    for kind, lines in groups:
        content = "\n".join(lines).strip("\n")
        if not content:
            continue
        if kind is not None:
            blocks.append(f"## {kind}")
        blocks.append(content)
    return blocks


def changelog_entries(section: str) -> int:
    """How many changes a CHANGELOG section lists: its bullets outside fenced blocks less the area groups, a
    group being a bullet at the margin whose next bullet is nested under it."""
    bullets = [line for line, fenced in fenced_lines(unwrap_bullets(section)) if not fenced and LIST_ITEM.match(line)]
    groups = sum(1 for bullet, nxt in pairwise(bullets) if BULLET.match(bullet) and nxt.startswith(NEST))
    return len(bullets) - groups


def version_numbers(version: str) -> tuple[int, ...]:
    """The three numbers `version` begins with; a version that does not begin `X.Y.Z` is refused."""
    m = re.match(r"(\d+)\.(\d+)\.(\d+)", version)
    if not m:
        fail(f"--version {version!r} does not begin X.Y.Z")
    return tuple(int(part) for part in m.groups())


def opens_with_highlights(version: str) -> bool:
    """Whether the page of `version` opens with `## Highlights`: every version from HIGHLIGHTS_FIRST on."""
    return version_numbers(version) >= HIGHLIGHTS_FIRST


def names_builds(version: str) -> bool:
    """Whether the downloads of `version` carry a build's name: every version from BUILD_NAMES_FIRST on."""
    return version_numbers(version) >= BUILD_NAMES_FIRST


def has_results_pages(version: str) -> bool:
    """Whether the tree of `version` holds the results pages: every version from RESULTS_PAGES_FIRST on."""
    return version_numbers(version) >= RESULTS_PAGES_FIRST


def measured_cpu(version: str) -> dict[str, str]:
    """The `target_cpu` of the measured build per architecture: the builds BUILDS marks from
    BUILD_NAMES_FIRST on, MEASURED_CPU before it."""
    if not names_builds(version):
        return MEASURED_CPU
    return {build.arch: build.target_cpu for build in BUILDS.values() if build.measured}


def measured_targets(release: dict, version: str) -> dict[str, str]:
    """The `target_cpu` by which a `per_cell_aggregates` entry names the measured build of its architecture, as
    the release record states it: its `measured_builds` block names each architecture's measured build by
    `build_name` and `target_cpu`. A record without the block states none and the result is empty: an entry of
    such a record that names a `target_cpu` is another build's, whatever the version. From BUILD_NAMES_FIRST
    on, the build the block names must be the one BUILDS marks as measured, by its name and by its
    `target_cpu`, since the Install table calls that build the measured one. Refused by name: a block that is
    not an object, a null one included, an architecture it lacks, and a `build_name` or `target_cpu` that is
    absent or not a non-empty string."""
    if "measured_builds" not in release:
        return {}
    block = release["measured_builds"]
    if not isinstance(block, dict):
        fail(f"{MEASURED_BUILDS} is not an object")
    targets: dict[str, str] = {}
    for arch, entry in zip(ARCH_LABELS, required(block, tuple(ARCH_LABELS), MEASURED_BUILDS)):
        where = f"{MEASURED_BUILDS}.{arch}"
        build_name, target_cpu = required(entry, ("build_name", "target_cpu"), where)
        for key, value in (("build_name", build_name), ("target_cpu", target_cpu)):
            if not isinstance(value, str) or not value.strip():
                fail(f"{where} carries {key} that is not a non-empty string: {value!r}")
        if names_builds(version):
            marked = (build_names(arch, measured=True)[0], measured_cpu(version)[arch])
            if (build_name, target_cpu) != marked:
                fail(
                    f"{where} names the build {build_name} ({target_cpu}); the Install table of {version} marks "
                    f"{marked[0]} ({marked[1]}) as the measured build"
                )
        targets[arch] = target_cpu
    return targets


def hand_written(path: Path) -> dict[str, str]:
    """The maintainer's lines: the text above the first section (a page before HIGHLIGHTS_FIRST opens with
    it), then the sections of HAND_SECTIONS, each bullet on one line; any other section, one written twice,
    or one with nothing under its header is an error (an empty section would otherwise vanish from the page,
    and an empty area section would flip the page to the shape without it)."""
    out = {"opener": "", **{key: "" for key in HAND_SECTIONS.values()}}
    if not path.exists():
        return out
    text = re.sub(r"^# .*\n", "", path.read_text(), count=1)
    parts = re.split(r"^## ", text, flags=re.MULTILINE)
    out["opener"] = parts[0].strip()
    seen: set[str] = set()
    for part in parts[1:]:
        title, _, body = part.partition("\n")
        title = title.strip()
        key = HAND_SECTIONS.get(title)
        if key is None:
            fail(f"unknown section '## {title}' in {path}")
        if key in seen:
            fail(f"'## {title}' appears twice in {path}")
        seen.add(key)
        out[key] = strip_blank_lines(unwrap_bullets(body))
        if not out[key]:
            fail(f"'## {title}' in {path} has nothing under its header")
    return out


def strip_blank_lines(text: str) -> str:
    """`text` without its leading and trailing blank lines and trailing spaces, the first line's indentation
    kept: a section opening with a nested bullet stays one, to be refused by name rather than read as a
    bullet at the margin."""
    return re.sub(r"\A(?:[ \t]*\n)+", "", text.rstrip())


def bullets_only(name: str, body: str, notes: Path) -> list[str]:
    lines = [line for line in body.splitlines() if line.strip()]
    if any(not BULLET.match(line) for line in lines):
        fail(f"'## {name}' in {notes} is bullets only")
    return lines


def nested_bullets(name: str, body: str, notes: Path) -> list[tuple[str, list[str]]]:
    """A section's bullets as (text, nested texts): a bullet at the margin, then the `  - ` bullets under
    it. Refused: a line that is not a `-` bullet (a `*` marker beside a `-` one renders as two lists), a
    bullet with no text, a nested bullet with none at the margin above it, a bullet indented other than
    two spaces, and a third level."""
    items: list[tuple[str, list[str]]] = []
    for line in body.splitlines():
        if not line.strip():
            continue
        text = line.lstrip(" ")
        indent = len(line) - len(text)
        if not DASH.match(text):
            fail(f"'## {name}' in {notes} is bullets only, each a '-' bullet")
        entry = text[1:].strip()
        if not entry:
            fail(f"'## {name}' in {notes} has a bullet with no text")
        if indent == 0:
            items.append((entry, []))
        elif indent == len(NEST):
            if not items:
                fail(f"'## {name}' in {notes} opens with a nested bullet; a nested bullet sits under one at the margin")
            items[-1][1].append(entry)
        elif indent >= 2 * len(NEST):
            fail(f"'## {name}' in {notes} nests a bullet three levels deep; two is the most")
        else:
            fail(f"'## {name}' in {notes} indents a bullet by {indent}; a nested bullet is indented two spaces")
    return items


def breaking_first(entries: list[str], where: str, notes: Path) -> None:
    """Every entry beginning `Breaking:` (bold or plain) comes before the first that does not; a mark in
    another dress (`BREAKING:`, `**Breaking**:`, `Breaking :`, `Breaking change:`, `[Breaking]:`) is
    refused rather than read as plain, so the order rule cannot be slipped by a misspelling."""
    plain_seen = False
    for entry in entries:
        if BREAKING.match(entry):
            if plain_seen:
                fail(f"{where} in {notes} lists a Breaking: bullet after one that is not")
        elif near_miss := BREAKING_LIKE.match(entry):
            fail(f"{where} in {notes} marks a breaking change as '{near_miss.group()}'; the mark is Breaking:")
        else:
            plain_seen = True


def check_by_area(hand: dict[str, str], notes: Path) -> None:
    """The page by area: `## What changed, by area` is one bullet per area, the area's name at most
    AREA_NAME_CAP characters and carrying no breaking mark in any dress (the mark goes on a change under it),
    with at least one change nested under it and its breaking changes first;
    `## Security and robustness`, `## Dependencies and tooling` and `## Removed` are bullets, nested at
    most one level, breaking ones first in every list; `## Upgrade notes` has no place on it, since each
    breaking change is marked where it sits, and the three companion sections have none without it, since
    the page then carries the CHANGELOG kinds."""
    if hand["areas"]:
        if hand["upgrade"]:
            fail(f"'## Upgrade notes' and '## {AREAS}' in {notes} are two shapes of one page")
        for name, changes in nested_bullets(AREAS, hand["areas"], notes):
            if len(name) > AREA_NAME_CAP:
                fail(f"the area '{name}' in {notes} is {len(name)} characters; at most {AREA_NAME_CAP}")
            if BREAKING_LIKE.match(name):
                fail(f"the area '{name}' in {notes} carries a breaking mark; the mark goes on a change under it")
            if not changes:
                fail(f"the area '{name}' in {notes} has no bullets")
            breaking_first(changes, f"the area '{name}'", notes)
    for title in COMPANIONS:
        body = hand[HAND_SECTIONS[title]]
        if not body:
            continue
        if not hand["areas"]:
            fail(f"'## {title}' in {notes} needs '## {AREAS}'; without it the page lists the CHANGELOG kinds")
        items = nested_bullets(title, body, notes)
        breaking_first([text for text, _ in items], f"'## {title}'", notes)
        for text, nested in items:
            breaking_first(nested, f"'## {title}' under '{text}'", notes)


def check_plain_list(hand: dict[str, str], version: str, notes: Path) -> None:
    """The list a page from HIGHLIGHTS_FIRST opens with: `## Highlights` is required whatever the release
    carries, and nothing stands above it; it is HIGHLIGHTS_BULLETS flat `-` bullets (a wrapped bullet is one
    bullet; a `*` marker beside a `-` one renders as two lists), each opening with a bold lead-in of
    LEAD_IN_WORDS words and running to at most HIGHLIGHTS_WORDS words, a FIGURE counting as none, with nothing
    of NOT_PLAIN and no NUMBER but its figures, its version numbers and a NAMED_VERSION."""
    if hand["opener"]:
        fail(f"{notes} carries text above its first section; the page of {version} opens with '## Highlights'")
    if not hand["highlights"]:
        fail(f"'## Highlights' is missing from {notes}; the page of {version} opens with it")
    lines = [line for line in hand["highlights"].splitlines() if line.strip()]
    for line in lines:
        if not DASH.match(line):
            nested = line[0] == " " and DASH.match(line.lstrip())
            fault = "nests a bullet; its bullets are flat" if nested else "is bullets only, each a '-' bullet"
            fail(f"'## Highlights' in {notes} {fault}")
    fewest, most = HIGHLIGHTS_BULLETS
    if not fewest <= len(lines) <= most:
        fail(f"'## Highlights' in {notes} has {len(lines)} bullets; {fewest} to {most}")
    for line in lines:
        words = line[2:].split()
        if not words:
            fail(f"'## Highlights' in {notes} has a bullet with no text")
        bullet = list_bullet(words, notes)
        lead_in = LEAD_IN.match(line[2:].lstrip())
        shortest, longest = LEAD_IN_WORDS
        if not lead_in:
            fail(f"{bullet} opens with no bold lead-in; a lead-in is {shortest} to {longest} words")
        led = len(FIGURE.sub("", lead_in.group(1)).split())
        if not shortest <= led <= longest:
            fail(f"{bullet} opens with a bold lead-in of {led} words; {shortest} to {longest}")
        counted = len(FIGURE.sub("", line[2:]).split())
        if counted > HIGHLIGHTS_WORDS:
            fail(f"{bullet} is {counted} words; at most {HIGHLIGHTS_WORDS}")
        for shape, name in NOT_PLAIN:
            if shape.search(line):
                fail(f"{bullet} carries {name}; the list is plain words")
        # A NAMED_VERSION is read as a name ending in a digit, so one before a unit is still a number.
        if NUMBER.search(NAMED_VERSION.sub("v0", VERSION_NUMBER.sub("", FIGURE.sub("", line)))):
            fail(
                f"{bullet} carries a number; the list's numbers are version numbers and whole percentages "
                "in parentheses after a word, as (+12%)"
            )


def list_bullet(words: list[str], notes: Path) -> str:
    """A bullet of the list as a refusal names it: by its first four words and its notes file."""
    return f"the '## Highlights' bullet beginning '{' '.join(words[:4])}' in {notes}"


def plain_words(text: str) -> str:
    """The words of `text` as a figure's place is compared: bold marks and a closing colon set aside, each run
    of white space one space, case ignored."""
    return " ".join(text.replace("*", "").split()).removesuffix(":").rstrip().casefold()


def stated_figures(release: dict) -> dict[str, tuple[str, str]]:
    """The figures of the release record's `highlight_figures` block, by the `plain_words` of each entry's
    `after`: the words as the entry writes them, and its `figure`. Nothing else of the block is read. Refused
    by name: a block that is not an object, a `figures` that is absent or not a list, an entry whose `after` is
    absent or not a non-empty string, a `figure` that is absent or not a STATED_FIGURE, and two entries whose
    `after` words are the same once case is ignored."""
    block = release.get("highlight_figures")
    if not isinstance(block, dict):
        fail(f"{LIST_FIGURES} is not an object")
    (figures,) = required(block, ("figures",), LIST_FIGURES)
    if not isinstance(figures, list):
        fail(f"{LIST_FIGURES}.figures is not a list")
    stated: dict[str, tuple[str, str]] = {}
    for index, entry in enumerate(figures):
        where = f"{LIST_FIGURES}.figures[{index}]"
        after, figure = required(entry, ("after", "figure"), where)
        # An `after` of marks alone holds no words, and would stand before every figure.
        if not isinstance(after, str) or not plain_words(after):
            fail(f"{where} carries after that is not a non-empty string: {after!r}")
        if not isinstance(figure, str) or not STATED_FIGURE.fullmatch(figure):
            fail(f"{where} carries the figure {figure!r}; one of the form +N% or -N% is read")
        words, written = plain_words(after), " ".join(after.split())
        if words in stated:
            fail(f"{LIST_FIGURES}.figures states a figure after '{written}' twice")
        stated[words] = (written, figure)
    return stated


def check_list_figures(hand: dict[str, str], release: dict, notes: Path) -> None:
    """Every FIGURE of the `## Highlights` list is the one the release record states for its place: the words
    before the figure in its bullet, read as `plain_words`, end at a word boundary with the `after` words of
    an entry of `highlight_figures.figures`, the longest such entry, and the figure written is that entry's
    `figure`. A list with no figure is held to nothing, and the block is then not read; an entry the list does
    not show is no fault. Refused by name, with the bullet, the figure and the words it follows: a figure over
    a record without the block, a figure after words no entry states, and a figure other than its entry's; a
    block off its shape is refused as `stated_figures` says, once the list carries a figure."""
    stated: dict[str, tuple[str, str]] | None = None
    for line in hand["highlights"].splitlines():
        text = line[2:]
        bullet = list_bullet(text.split(), notes)
        last = 0
        for found in FIGURE.finditer(text):
            figure = found.group().strip()
            # The words a refusal quotes: the last four between the figure before this one and this one.
            since = " ".join(text[last : found.start()].replace("*", "").split()).removesuffix(":").strip(" ,;")
            follows = " ".join(since.split()[-4:])
            last = found.end()
            if release.get("highlight_figures") is None:
                fail(
                    f"{bullet} carries the figure {figure} after '{follows}', and the release record holds no "
                    "highlight_figures block, which states every figure of the list"
                )
            if stated is None:
                stated = stated_figures(release)
            before = plain_words(text[: found.start()])
            hits = [words for words in stated if re.search(rf"(?<!\w){re.escape(words)}\Z", before)]
            if not hits:
                fail(f"{bullet} carries the figure {figure} after '{follows}'; {LIST_FIGURES} states no figure after those words")
            written, expected = stated[max(hits, key=len)]
            if figure != f"({expected})":
                fail(
                    f"{bullet} carries the figure {figure} after '{written}'; {LIST_FIGURES} states ({expected}) "
                    "after those words"
                )


def check_hand_written(hand: dict[str, str], section: str, notes: Path, version: str) -> None:
    """A page from HIGHLIGHTS_FIRST is held to `check_plain_list`. Before it, the opener is one paragraph of
    at most two sentences and 50 words, and Highlights, when present, is two to four bullets over a CHANGELOG
    section of at least three changes. On every page Upgrade notes, when present, is bullets with every
    `Breaking:` bullet before the first that is not; then the page by area's rules."""
    if opens_with_highlights(version):
        check_plain_list(hand, version, notes)
    else:
        opener = hand["opener"]
        if not opener:
            fail("the release-notes file needs an opener paragraph")
        if "\n\n" in opener:
            fail(f"the opener in {notes} is more than one paragraph")
        words = len(opener.split())
        if words > 50:
            fail(f"the opener in {notes} is {words} words; at most 50")
        sentences = len(SENTENCE_END.findall(opener))
        if sentences > 2:
            fail(f"the opener in {notes} is {sentences} sentences; at most two")
        if hand["highlights"]:
            lines = bullets_only("Highlights", hand["highlights"], notes)
            if not 2 <= len(lines) <= 4:
                fail(f"'## Highlights' in {notes} has {len(lines)} bullets; two to four")
            changes = changelog_entries(section)
            if changes < 3:
                fail(f"'## Highlights' needs at least three CHANGELOG bullets; the section has {changes}")
    if hand["upgrade"]:
        lines = bullets_only("Upgrade notes", hand["upgrade"], notes)
        breaking_first([line[2:].strip() for line in lines], "'## Upgrade notes'", notes)
    check_by_area(hand, notes)


def read_doi(cff: Path, version: str) -> str | None:
    """This version's own DOI, or None.

    Read from an `identifiers` entry whose description names `version X.Y.Z`, or from the
    top-level `doi` when the file's `version` is this version and the DOI is not the concept
    DOI; the concept DOI never counts as a version's own."""
    text = cff.read_text()
    for m in re.finditer(r"value: (10\.5281/zenodo\.\d+)\n\s+description: (.*)", text):
        doi, desc = m.group(1), m.group(2)
        vm = re.search(r"version (\d+\.\d+\.\d+)", desc)
        if vm and doi != CONCEPT_DOI and vm.group(1) == version:
            return doi
    top_doi = re.search(r"^doi: (10\.5281/zenodo\.\d+)$", text, re.MULTILINE)
    top_version = re.search(r"^version: (\d+\.\d+\.\d+)$", text, re.MULTILINE)
    if top_doi and top_version and top_doi.group(1) != CONCEPT_DOI and top_version.group(1) == version:
        return top_doi.group(1)
    return None


def latest_record(repo: Path, kind: str, version: str) -> Path:
    """The last docs/concordance-provenance/<date>-<kind>-v<version>.json by name, which is the latest date."""
    pattern = f"*-{kind}-v{version}.json"
    records = sorted((repo / "docs" / "concordance-provenance").glob(pattern))
    if not records:
        fail(f"no docs/concordance-provenance/{pattern}")
    return records[-1]


def six_dataset_shape(release: dict, conc: dict) -> bool:
    """Whether a release record is of the six-dataset shape: its ClinVar GRCh37 cell carries the adjusted
    counts, or its `perl_reference` block is keyed by dataset family (`snv_indel`, `sv`). The version
    number never decides, so a record of any other shape renders the page with the chromosome 21 table
    whatever its version."""
    block = release.get("perl_reference")
    by_family = isinstance(block, dict) and any(isinstance(block.get(f), dict) for f in FAMILIES)
    s01 = conc.get("s01")
    return by_family or (isinstance(s01, dict) and "adj_intersection" in s01)


def load_release_record(repo: Path, version: str) -> tuple[dict, dict, dict, str]:
    """The release record, its per-cell concordance, its whole-genome concordance and the record directory's
    path; the record and its two blocks are refused by name when not objects, and the whole-genome block when
    it lacks `per_dataset` or `pooled`. A record of the six-dataset shape needs the two ClinVar cells and the
    two structural-variant cells; any other needs the eight scored cells."""
    record_path = latest_record(repo, "release", version)
    record = json.loads(record_path.read_text())
    if not isinstance(record, dict):
        fail(f"{record_path.name} is not an object")
    conc = record.get("concordance")
    if not isinstance(conc, dict):
        fail("the release record's concordance is not an object")
    needed = (*CLINVAR, *SV) if six_dataset_shape(record, conc) else SCORED
    missing = [s for s in needed if not isinstance(conc.get(s), dict)]
    if missing:
        fail(f"{record_path.name} lacks concordance rows for {missing}")
    pop = record.get("population_concordance")
    if pop is None:
        fail(f"{record_path.name} lacks population_concordance")
    if not isinstance(pop, dict):
        fail("the release record's population_concordance is not an object")
    per_dataset, _ = required(pop, ("per_dataset", "pooled"), "population_concordance")
    if not isinstance(per_dataset, list):
        fail("the release record's population_concordance.per_dataset is not a list")
    return record, conc, pop, record_path.relative_to(repo).parent.as_posix()


def load_population_record(repo: Path, version: str) -> dict:
    """The release's population record: the whole-genome wall time per chromosome and architecture; one that is
    not an object is refused by name."""
    path = latest_record(repo, "population", version)
    population = json.loads(path.read_text())
    if not isinstance(population, dict):
        fail(f"{path.name} is not an object")
    return population


def comparator_version(population: dict, pop: dict, release: dict | None = None) -> str:
    """The Ensembl VEP release the whole genome's concordance was scored against: the `perl_reference`
    block of the release record (top level or under `population_concordance`) or of the population
    record when one is present, read as the comparators read a reference's provenance (the image tag,
    else the archived prefix, else the cache version mapped to its release, so a block naming cache
    116 alone renders 116.2); else the population record's `ensembl_vep` engine version, else the
    release number in the release record's reference prefix. The wall-time table's version stays the
    engine's own `engine_version`, which a carried-forward comparator block keeps."""
    for block in ((release or {}).get("perl_reference"), pop.get("perl_reference"), population.get("perl_reference")):
        if isinstance(block, dict):
            try:
                return release_from_provenance(block)
            except ValueError as exc:
                fail(f"a perl_reference block names no release: {exc}")
    engine = (population.get("wall_time") or {}).get("ensembl_vep") or {}
    m = re.search(r"(\d+(?:\.\d+)?)$", str(engine.get("engine_version", "")))
    if m:
        return m.group(1)
    m = re.search(r"_r(\d+(?:\.\d+)?)_", str(pop.get("perl_reference_prefix", "")))
    if m:
        return m.group(1)
    fail("neither record names the Ensembl VEP version")


def named_releases(where: str, block) -> dict[str, str]:
    """The Ensembl VEP release each part of a `perl_reference` block names, keyed by its place: one part per
    dataset family when the block is keyed by family, else the block itself; an absent block names nothing."""
    if not isinstance(block, dict):
        return {}
    parts = {f"{where}.{f}": block[f] for f in FAMILIES if isinstance(block.get(f), dict)} or {where: block}
    out: dict[str, str] = {}
    for name, part in parts.items():
        try:
            out[name] = release_from_provenance(part)
        except ValueError as exc:
            fail(f"the perl_reference block of {name} names no release: {exc}")
    return out


def reference_release(release: dict, pop: dict, population: dict) -> str:
    """The one Ensembl VEP release the records' `perl_reference` blocks name: the release record's, the one
    under its `population_concordance` and the population record's. A record without a block is refused
    rather than read from an engine version, which a carried-forward wall-time run keeps at an earlier
    release; blocks naming different releases are refused."""
    named = named_releases("the release record", release.get("perl_reference"))
    if not named:
        fail("the release record carries no perl_reference block")
    named.update(named_releases("population_concordance", pop.get("perl_reference")))
    from_population = named_releases("the population record", population.get("perl_reference"))
    if not from_population:
        fail("the population record carries no perl_reference block")
    named.update(from_population)
    if len(set(named.values())) != 1:
        fail("the records name different Ensembl VEP releases: " + ", ".join(f"{k} {v}" for k, v in named.items()))
    return next(iter(named.values()))


def released_wall_time(population: dict) -> dict:
    """The population record's `wall_time.vep_rs` block, the released binary's whole-genome wall time; the
    record's `wall_time` and the block are refused by name when absent, and the block when not an object."""
    (wall_time,) = required(population, ("wall_time",), "the population record")
    (vep_rs,) = required(wall_time, ("vep_rs",), "the population record's wall_time")
    if not isinstance(vep_rs, dict):
        fail(f"{WALL_TIME} is not an object")
    return vep_rs


def timed_cells(population: dict) -> list:
    """The released binary's per-chromosome cells, `per_cell` of its wall-time block; refused by name when
    absent or not a list."""
    (cells,) = required(released_wall_time(population), ("per_cell",), WALL_TIME)
    if not isinstance(cells, list):
        fail(f"{WALL_TIME}.per_cell is not a list")
    return cells


def wall_time_sums(cells: list) -> dict[tuple[str, str], Decimal]:
    """Per (dataset, arch), the sum of the per-chromosome wall-time medians of the released binary; a cell's
    dataset, arch or median is refused by name when absent, and its median when it is not a finite number."""
    sums: dict[tuple[str, str], Decimal] = {}
    for index, cell in enumerate(cells):
        where = f"{WALL_TIME}.per_cell[{index}]"
        dataset, arch, median = required(cell, ("dataset", "arch", "median_sec"), where)
        key = (dataset, arch)
        sums[key] = sums.get(key, Decimal(0)) + median_seconds(median, where)
    return sums


def peak_rss_mb(block, where: str) -> Decimal:
    """A record block's `peak_rss_mb_median` as a Decimal of megabytes, refused by name when absent or not a
    finite number."""
    (value,) = required(block, ("peak_rss_mb_median",), where)
    try:
        peak = Decimal(str(value))
    except InvalidOperation:
        fail(f"{where} carries a peak_rss_mb_median that is not a number: {value!r}")
    if not peak.is_finite():
        fail(f"{where} carries a peak_rss_mb_median that is not finite: {value!r}")
    return peak


def gigabytes(mb: Decimal) -> str:
    """Megabytes as GB rounded up to one decimal, so a stated bound is never below the measured value."""
    return str((mb / 1000).quantize(Decimal("0.1"), rounding=ROUND_CEILING))


def cell_peaks(cells: list) -> dict[tuple[str, str], Decimal]:
    """Per (dataset, arch), the largest per-chromosome median peak RSS of the released binary in megabytes; a
    cell's dataset, arch or peak is refused by name when absent, and its peak when not a finite number."""
    peaks: dict[tuple[str, str], Decimal] = {}
    for index, cell in enumerate(cells):
        where = f"{WALL_TIME}.per_cell[{index}]"
        dataset, arch = required(cell, ("dataset", "arch"), where)
        key = (dataset, arch)
        peaks[key] = max(peaks.get(key, Decimal(0)), peak_rss_mb(cell, where))
    return peaks


def peak_rss_gb(cells: list) -> str:
    """The largest per-chromosome median peak RSS of the released binary over every cell, in GB rounded up to
    one decimal; the README's own reading of the same field. A record with no cells is refused."""
    peaks = cell_peaks(cells)
    if not peaks:
        fail(f"{WALL_TIME}.per_cell is empty")
    return gigabytes(max(peaks.values()))


def dataset_peaks(dataset: str, peaks: dict[tuple[str, str], Decimal]) -> tuple[str, str]:
    """A population dataset's peak RSS in GB on ARM, then on x86; `dataset_wall_time` has refused a dataset the
    record did not time on both architectures before this is read."""
    return gigabytes(peaks[(dataset, "arm64")]), gigabytes(peaks[(dataset, "x86_64")])


def aggregate_peak_gb(aggregate: dict, where: str) -> str:
    """A ClinVar cell's peak RSS in GB when its aggregate carries `peak_rss_mb_median`, else the empty cell: a
    whole-file aggregate recorded without a memory reading leaves the cell blank rather than inventing a figure."""
    if aggregate.get("peak_rss_mb_median") is None:
        return ""
    return gigabytes(peak_rss_mb(aggregate, where))


def single_file_clause(release: dict) -> str:
    """The single-file whole-genome bound, when the release record carries a `single_file_whole_genome` block:
    one population dataset run as one input file (`label`, `assembly`, `fork`), its `per_arch` entries each
    with `arch`, `n_clones`, `median_sec` and `peak_rss_mb_median`, rendered as a clause naming the dataset,
    the wall time and peak RSS per architecture and the clone count. An absent block renders nothing; a
    present block is refused by name when its label, assembly, thread count, entries or any field of an entry
    is absent or malformed."""
    block = release.get("single_file_whole_genome")
    if block is None:
        return ""
    label, assembly, fork, per_arch = required(block, ("label", "assembly", "fork", "per_arch"), SINGLE_FILE)
    fork = integer(fork, "fork", SINGLE_FILE)
    if not isinstance(per_arch, list):
        fail(f"{SINGLE_FILE}.per_arch is not a list")
    entries: dict[str, tuple[Decimal, Decimal, int]] = {}
    for index, entry in enumerate(per_arch):
        where = f"{SINGLE_FILE}.per_arch[{index}]"
        arch, median, n_clones = required(entry, ("arch", "median_sec", "n_clones"), where)
        if arch not in ARCH_LABELS:
            fail(f"{where} names the architecture {arch!r}; one of {', '.join(ARCH_LABELS)} is read")
        if arch in entries:
            fail(f"{SINGLE_FILE}.per_arch carries {arch} twice")
        entries[arch] = (median_seconds(median, where), peak_rss_mb(entry, where), integer(n_clones, "n_clones", where))
    missing = [arch for arch in ARCH_LABELS if arch not in entries]
    if missing:
        fail(f"{SINGLE_FILE}.per_arch carries no {', '.join(missing)}")
    parts: list[str] = []
    clone_counts: list[int] = []
    for arch, arch_label in ARCH_LABELS.items():
        seconds, peak, n_clones = entries[arch]
        parts.append(f"{whole_seconds(seconds)} s at a peak of {gigabytes(peak)} GB on {arch_label}")
        clone_counts.append(n_clones)
    if len(set(clone_counts)) == 1:
        count = str(clone_counts[0])
    else:
        count = " and ".join(str(n_clones) for n_clones in clone_counts)
    return (
        f"; the whole of {short_label(str(label))} {assembly} as one input file ran in {' and '.join(parts)}, the "
        f"median of {count} machines at {fork} threads"
    )


def stored_ratio(value, where: str) -> str:
    """A record's `ratio_release_over_previous` at two decimals, rounded half up from the stored figure itself
    and never divided again from the two sums beside it; refused by name when it is not a positive number, or
    is too large to state at two decimals."""
    refusal = f"{where} carries a ratio_release_over_previous that is not a positive number: {value!r}"
    try:
        ratio = Decimal(str(value))
    except InvalidOperation:
        fail(refusal)
    if not ratio.is_finite() or ratio <= 0:
        fail(refusal)
    try:
        return str(ratio.quantize(Decimal("0.01"), rounding=ROUND_HALF_UP))
    except InvalidOperation:
        fail(f"{where} carries a ratio_release_over_previous too large to state at two decimals: {value!r}")


def same_day_sentence(population: dict, datasets: list[tuple[str, str]], version: str) -> str:
    """The whole-genome caption's sentence on the population record's `previous_release_wall_time` block: the
    summed wall time of the version rendered over that of the release the block names (`release`, a tag), whose
    archived binaries the block's campaign timed on the same day, instance classes and clone count, as the
    stored ratio per architecture for each of `datasets`, the table's population datasets as (id, label) in
    the table's order. An absent block renders nothing. A present block is refused by name when it lacks a
    key of `SAME_DAY_KEYS`, when `release` is not a tag or is the version rendered, when `per_dataset` is
    not a list, and when an entry lacks a key of `SAME_DAY_ENTRY_KEYS`, names a dataset the table's
    population rows do not carry or an architecture other than the two, or repeats another; so is a dataset
    of the table without an entry on both architectures."""
    block = population.get("previous_release_wall_time")
    if block is None:
        return ""
    release, per_dataset, *_ = required(block, SAME_DAY_KEYS, SAME_DAY)
    tag = RELEASE_TAG.fullmatch(release) if isinstance(release, str) else None
    if not tag:
        fail(f"{SAME_DAY} names the release {release!r}; a tag of the form vX.Y.Z is read")
    compared = tag.group(1)
    if compared == version:
        fail(f"{SAME_DAY} names {release}, the version rendered, as the release it is compared with")
    if not isinstance(per_dataset, list):
        fail(f"{SAME_DAY}.per_dataset is not a list")
    labels = dict(datasets)
    ratios: dict[tuple[str, str], str] = {}
    for index, entry in enumerate(per_dataset):
        where = f"{SAME_DAY}.per_dataset[{index}]"
        dataset, arch, ratio, *_ = required(entry, SAME_DAY_ENTRY_KEYS, where)
        if not isinstance(dataset, str) or dataset not in labels:
            fail(f"{where} names the dataset {dataset!r}, no population dataset of the whole-genome table")
        if not isinstance(arch, str) or arch not in ARCH_LABELS:
            fail(f"{where} names the architecture {arch!r}; one of {', '.join(ARCH_LABELS)} is read")
        if (dataset, arch) in ratios:
            fail(f"{SAME_DAY}.per_dataset carries {dataset} on {arch} twice")
        ratios[(dataset, arch)] = stored_ratio(ratio, where)
    parts: list[str] = []
    for dataset, label in datasets:
        missing = [arch for arch in ARCH_LABELS if (dataset, arch) not in ratios]
        if missing:
            fail(f"{SAME_DAY}.per_dataset carries no entry for {dataset} on {', '.join(missing)}")
        per_arch = " and ".join(f"{ratios[(dataset, arch)]} ({arch_label})" for arch, arch_label in ARCH_LABELS.items())
        parts.append(f"{per_arch} for {label}")
    return (
        f"The summed wall time of vep-rs {version} over that of vep-rs {compared}, whose archived binaries were "
        f"timed on the same day, instance classes and clone count, is {', '.join(parts)}."
    )


def reevaluation_sentence(release: dict) -> str:
    """The whole-genome caption's sentence on the release record's `divergence_reevaluation` block: the
    documented divergences run again on the Ensembl VEP release the block names (`entries_run` of them, on
    `ensembl_vep`), how many of them that release corrects (`verdicts.closed`) and how many were traced again
    in its source (the members of `retraced`), each noun and verb agreeing with its count. An absent block
    renders nothing. A present block is refused by name when it lacks a key of `REEVALUATION_KEYS` or its
    `verdicts` a count of `REEVALUATION_VERDICTS`, when `ensembl_vep` is not a non-empty string, when a count
    is not an integer or is below zero, when `retired` or `retraced` is not a list, when the four verdict
    counts do not sum to `entries_run`, when `verdicts.error` is not zero, which counts a divergence that
    did not run, and when `retired` has another number of members than `verdicts.closed`."""
    block = release.get("divergence_reevaluation")
    if block is None:
        return ""
    ensembl_vep, run, verdicts, retired, retraced, *_ = required(block, REEVALUATION_KEYS, REEVALUATION)
    if not isinstance(ensembl_vep, str) or not ensembl_vep.strip():
        fail(f"{REEVALUATION} carries ensembl_vep that is not a non-empty string: {ensembl_vep!r}")
    run = count(run, "entries_run", REEVALUATION)
    where = f"{REEVALUATION}.verdicts"
    counts = {
        verdict: count(value, verdict, where)
        for verdict, value in zip(REEVALUATION_VERDICTS, required(verdicts, REEVALUATION_VERDICTS, where))
    }
    for key, members in (("retired", retired), ("retraced", retraced)):
        if not isinstance(members, list):
            fail(f"{REEVALUATION}.{key} is not a list")
    if sum(counts.values()) != run:
        fail(f"{where} sums to {sum(counts.values())} and entries_run is {run}")
    if counts["error"]:
        fail(f"{where} carries error that is not zero: {counts['error']}")
    closed, traced = counts["closed"], len(retraced)
    if len(retired) != closed:
        fail(f"{REEVALUATION}.retired lists {len(retired)} and verdicts.closed is {closed}")
    return (
        f"Of the {run} documented {'divergence' if run == 1 else 'divergences'} run again on Ensembl VEP {ensembl_vep}, "
        f"{closed} {'is' if closed == 1 else 'are'} corrected by that release and retired, and {traced} "
        f"{'was' if traced == 1 else 'were'} traced again in its source."
    )


def caption_close(same_day: str, reevaluation: str, records: str) -> str:
    """How a whole-genome caption ends: the clause naming the records, joined by a semicolon; or, when the page
    carries the same-day sentence, the re-evaluation sentence or both, a full stop, the sentences it carries in
    that order, and the records clause as a sentence of its own."""
    sentences = [sentence for sentence in (same_day, reevaluation) if sentence]
    if not sentences:
        return f"; {records}"
    return f". {' '.join(sentences)} {records[0].upper()}{records[1:]}"


def instance_types(block, where: str) -> dict[str, str]:
    """A record's instance type per architecture, `arm64` and `x86_64`; either is refused by name when absent
    or not a string."""
    types = dict(zip(ARCH_LABELS, required(block, tuple(ARCH_LABELS), where)))
    for arch, instance_type in types.items():
        if not isinstance(instance_type, str):
            fail(f"{where} carries {arch} that is not a string: {instance_type!r}")
    return types


def generation(instance_type: str, where: str) -> int:
    """The generation of an instance type, the number after its family letters (`c9gd.8xlarge` is the 9th);
    a type whose name carries none is refused by name."""
    m = GENERATION.match(instance_type)
    if not m:
        fail(f"{where} names the instance type {instance_type!r}, whose name carries no generation number")
    return int(m.group(1))


def class_names(types: dict[str, str]) -> str:
    """The pair of classes a measurement ran on: `c9gd.8xlarge` (ARM) and `c8id.8xlarge` (x86)."""
    return " and ".join(f"`{types[arch]}` ({label})" for arch, label in ARCH_LABELS.items())


def pair_label(types: dict[str, str], where: str) -> str:
    """The label of a pair of classes of different generations, so the ARM and x86 columns are not read as a
    same-generation comparison; empty for a pair of one generation."""
    return NEWEST_CLASS if generation(types["arm64"], where) != generation(types["x86_64"], where) else ""


def classes_clause(types: dict[str, str], where: str) -> str:
    """The pair of classes mid-sentence, the label set off by commas when the pair carries one:
    "`c9gd.8xlarge` (ARM) and `c8id.8xlarge` (x86), the newest available class per architecture,"."""
    label = pair_label(types, where)
    names = class_names(types)
    if label:
        return f"{names}, {label},"
    return names


def short_label(label: str) -> str:
    """A dataset label without its ', whole genome' suffix: the caption carries the scale."""
    return label.replace(", whole genome", "")


def population_counts(entry, where: str) -> tuple[tuple[int, int, int], tuple[int, int, int]]:
    """A population dataset's (intersection, Ensembl VEP tuples, vep-rs tuples), raw and then less the excluded
    counts, each count refused by name when it is absent or not an integer."""
    keys = ("intersection", "perl_tuples", "vep_rs_tuples", "excluded_perl", "excluded_rust")
    values = required(entry, keys, where)
    i, a, b, excluded_perl, excluded_rust = (integer(v, k, where) for v, k in zip(values, keys))
    return (i, a, b), (i, a - excluded_perl, b - excluded_rust)


def whole_genome_row(
    label: str, entry: dict, arm: Decimal, x86: Decimal, where: str, peaks: tuple[str, str] | None = None
) -> str:
    """A whole-genome row: raw F1 over every tuple and adjusted F1 over the tuples left after the excluded
    counts, both from the integer counts, then the wall time per architecture and, on the six-dataset page, the
    peak RSS per architecture."""
    raw, adjusted = population_counts(entry, where)
    row = f"| {label} | {f1_9(*raw)} | {f1_9(*adjusted)} | {whole_seconds(arm)} | {whole_seconds(x86)} |"
    if peaks is not None:
        arm_peak, x86_peak = peaks
        row += f" {arm_peak} | {x86_peak} |"
    return row


def whole_genome_setup(population: dict) -> tuple[int, int, dict[str, str], dict[tuple[str, str], Decimal], list[str]]:
    """Where both pages' whole-genome tables start: the released binary's clones per cell and its threads, its
    instance type per architecture, the per-(dataset, arch) sums of its per-chromosome medians and the table's
    header rows; the clone count, the thread count and the instance types are refused by name when absent, and
    the counts when not integers."""
    types, clones = required(released_wall_time(population), ("instance_types", "n_clones_per_cell"), WALL_TIME)
    (fork,) = required(population, ("fork",), "the population record")
    header = ["| Dataset | Raw F1 | Adjusted F1 | ARM (s) | x86 (s) |", "| --- | --- | --- | --- | --- |"]
    return (
        integer(clones, "n_clones_per_cell", WALL_TIME),
        integer(fork, "fork", "the population record"),
        instance_types(types, f"{WALL_TIME}.instance_types"),
        wall_time_sums(timed_cells(population)),
        header,
    )


def dataset_wall_time(dataset: str, sums: dict[tuple[str, str], Decimal]) -> tuple[Decimal, Decimal]:
    """A population dataset's summed wall time on ARM, then on x86; one the population record did not time on
    both architectures is refused."""
    if any((dataset, arch) not in sums for arch in ARCH_LABELS):
        fail(f"the population record has no wall time for {dataset}")
    return sums[(dataset, "arm64")], sums[(dataset, "x86_64")]


def required(block, keys: tuple[str, ...], where: str) -> tuple:
    """The values under `keys` of a record block, refused by name when any is absent or the block is not an
    object."""
    values = block if isinstance(block, dict) else {}
    missing = [k for k in keys if values.get(k) is None]
    if missing:
        fail(f"{where} carries no {', '.join(missing)}")
    return tuple(values[k] for k in keys)


def integer(value, key: str, where: str) -> int:
    """A record's integer count, refused by name when it is not one: `int()` would read 19.6 as 19 and `true`
    as 1, and `bool` is a subclass of `int`."""
    if isinstance(value, bool) or not isinstance(value, int):
        fail(f"{where} carries {key} that is not an integer: {value!r}")
    return value


def median_seconds(value, where: str) -> Decimal:
    """A record's `median_sec` as a Decimal, refused by name when it is not a number or not finite."""
    try:
        seconds = Decimal(str(value))
    except InvalidOperation:
        fail(f"{where} carries a median_sec that is not a number: {value!r}")
    if not seconds.is_finite():
        fail(f"{where} carries a median_sec that is not finite: {value!r}")
    return seconds


def int_triple(block, keys: tuple[str, str, str], where: str) -> tuple[int, int, int]:
    """Three integer counts of a record block, each refused by name when absent or not an integer, so a record's
    rounded F1 field is never printed in their place."""
    i, a, b = required(block, keys, where)
    return integer(i, keys[0], where), integer(a, keys[1], where), integer(b, keys[2], where)


def whole_file_aggregate(
    release: dict, measured: dict[str, str], dataset_id: str, arch: str, target_cpu: str | None = None
) -> dict:
    """The release record's `per_cell_aggregates` entry of one ClinVar cell and architecture: the measured
    binary's whole-file wall time, or another build's when `target_cpu` names one; refused when absent or
    repeated, as is a `per_cell_aggregates` that is not a list of objects."""
    entries = release.get("per_cell_aggregates")
    if not isinstance(entries, list) or not all(isinstance(a, dict) for a in entries):
        fail("the release record's per_cell_aggregates is not a list of objects")
    hits = cell_aggregates(release, measured, dataset_id, arch, target_cpu)
    if len(hits) != 1:
        build = f" of the {target_cpu} build" if target_cpu else ""
        fail(f"the release record has {len(hits)} per_cell_aggregates entries for {dataset_id} on {arch}{build}; one is read")
    return hits[0]


def cell_aggregates(
    release: dict, measured: dict[str, str], dataset_id: str, arch: str, target_cpu: str | None
) -> list[dict]:
    """The `per_cell_aggregates` entries timing vep-rs built for `target_cpu` on one cell and architecture. A
    block that is not a list, and an entry that is not an object, contribute nothing: `whole_file_aggregate`
    refuses those by name first, and `wall_time_against_measured` reads an empty result as a build not measured."""
    entries = release.get("per_cell_aggregates")
    if not isinstance(entries, list):
        return []
    return [
        a
        for a in entries
        if isinstance(a, dict)
        and a.get("suite_id") == dataset_id
        and a.get("arch") == arch
        and is_vep_rs(a, target_cpu, measured)
    ]


def is_vep_rs(aggregate: dict, target_cpu: str | None, measured: dict[str, str]) -> bool:
    """Whether an aggregate times vep-rs built for `target_cpu`: an entry without `target_cpu`, a null reading
    as none, or naming the one `measured` holds for its architecture, is the measured build; another build's
    cells name their `target_cpu`. `measured` is what `measured_targets` reads, empty for a record without
    `measured_builds`, so no entry of such a record that names a `target_cpu` is the measured build."""
    if aggregate.get("engine", "vep_rs") != "vep_rs":
        return False
    cpu = aggregate.get("target_cpu")
    if target_cpu is None:
        return cpu is None or cpu == measured.get(aggregate.get("arch"))
    return cpu == target_cpu


def whole_file_wall_time(
    release: dict, measured: dict[str, str], dataset_id: str, arch: str
) -> tuple[Decimal, str, int, str]:
    """One ClinVar cell's aggregate as (median seconds, instance type, clone count, peak RSS in GB or the empty
    cell), each refused by name when absent, the median when it is not a finite number and the clone count
    when it is not an integer."""
    where = f"the per_cell_aggregates entry for {dataset_id} on {arch}"
    keys = ("median_sec", "instance_type", "n_clones")
    aggregate = whole_file_aggregate(release, measured, dataset_id, arch)
    median, instance_type, n_clones = required(aggregate, keys, where)
    return (
        median_seconds(median, where),
        str(instance_type),
        integer(n_clones, "n_clones", where),
        aggregate_peak_gb(aggregate, where),
    )


def one(values: set, what: str) -> str:
    """The one value the ClinVar cells agree on, refused when they name several."""
    if len(values) != 1:
        fail(f"the ClinVar cells name {len(values)} {what}: {sorted(values)}")
    return str(next(iter(values)))


def clone_count_clause(clones: dict[tuple[str, str], int]) -> str:
    """The clone count the ClinVar cells agree on, else each cell's own in the table's order, ClinVar GRCh37 then
    GRCh38 and ARM before x86 within each, whatever the record's order:
    `19 (ClinVar GRCh37, ARM), 20 (ClinVar GRCh37, x86), ... and 20 (ClinVar GRCh38, x86)`."""
    if len(set(clones.values())) == 1:
        return str(next(iter(clones.values())))
    parts = [f"{n} ({CLINVAR[dataset_id]}, {ARCH_LABELS[arch]})" for (dataset_id, arch), n in clones.items()]
    return f"{', '.join(parts[:-1])} and {parts[-1]}"


def file_counts(block, where: str) -> dict[str, tuple[int, int, int]]:
    """A `per_file` or `per_file_adjusted` block as {file: (intersection, Ensembl VEP tuples, vep-rs tuples)}."""
    if not isinstance(block, dict) or not block:
        fail(f"{where} is absent or empty")
    keys = ("intersection", "perl_tuples", "engine_tuples")
    return {name: int_triple(entry, keys, f"{where} {name}") for name, entry in block.items()}


def sv_sets(cell: dict, where: str) -> list[tuple[str, list, list]]:
    """A structural-variant cell's file sets as (label, raw cells, adjusted cells): the ClinVar, gnomAD and
    1000 Genomes sets, each one file found by the prefix of its name, then the synthetic feature files,
    named by a two-digit index, pooled. The two per-file blocks must list the same files, each real set
    one file and the synthetic set SYNTHETIC_FILES; any other file is refused."""
    listing = f"{where}.per_file"
    raw = file_counts(cell.get("per_file"), listing)
    adjusted = file_counts(cell.get("per_file_adjusted"), f"{where}.per_file_adjusted")
    if raw.keys() != adjusted.keys():
        fail(f"{where} per_file and per_file_adjusted list different files")
    real: dict[str, list[str]] = {}
    synthetic: list[str] = []
    for name in raw:
        label = next((label for prefix, label in SV_SETS if name.startswith(prefix)), None)
        if label is not None:
            real.setdefault(label, []).append(name)
        elif SYNTHETIC.match(name):
            synthetic.append(name)
        else:
            fail(f"{listing} lists {name}, a file of no known set")
    sets: list[tuple[str, list, list]] = []
    for _, label in SV_SETS:
        files = real.get(label, [])
        if len(files) != 1:
            fail(f"{listing} lists {len(files)} files of the {label} set; one is read")
        sets.append((label, [raw[files[0]]], [adjusted[files[0]]]))
    if len(synthetic) != SYNTHETIC_FILES:
        fail(f"{listing} lists {len(synthetic)} synthetic files; the set has {SYNTHETIC_FILES}")
    sets.append((f"Synthetic ({SYNTHETIC_FILES} files)", [raw[n] for n in synthetic], [adjusted[n] for n in synthetic]))
    return sets


def count(value, key: str, where: str) -> int:
    """A record's count, refused by name when it is not an integer or is below zero."""
    if integer(value, key, where) < 0:
        fail(f"{where} carries {key} that is below zero: {value!r}")
    return value


def table_cell(value, key: str, where: str) -> str:
    """A record's text as one table cell, refused by name when it is not text or would break its row."""
    if not isinstance(value, str) or not value.strip() or "|" in value or "\n" in value:
        fail(f"{where} carries {key} that is not the text of one table cell: {value!r}")
    return value.strip()


def plugin_table(block: dict) -> tuple[list[str], int]:
    """The plugin table of a `plugin_concordance` block, for vep-rs alone, as (its lines, the plugins it
    scores): one table row per label and kind of data in the block's order, the two assemblies as column
    pairs, an empty pair where the block has no row for the assembly, raw F1 from `intersection`, `perl` and
    `rust` and adjusted F1 from the `adj_` counts. A row
    labelled `X (...)` is a table row of its own and a row of the plugin `X`. Refused by name: a row that is
    not a perfect adjusted match (`adj_perl`, `adj_rust` and `adj_intersection` equal) or whose
    `residual_rows` is not zero, a kind of data or an assembly the table has no cell for, and a label on one
    assembly twice."""
    (rows,) = required(block, ("rows",), PLUGINS)
    if not isinstance(rows, list) or not rows:
        fail(f"{PLUGINS}.rows is not a list of rows")
    figures: dict[tuple[str, str], dict[str, str]] = {}
    for index, row in enumerate(rows):
        where = f"{PLUGINS}.rows[{index}]"
        plugin, assembly, scored_on, residual = required(row, ("plugin", "assembly", "scored_on", "residual_rows"), where)
        label = table_cell(plugin, "plugin", where)
        where = f"{where} ({label} on {assembly})"
        if not isinstance(scored_on, str) or scored_on not in PLUGIN_DATA:
            fail(f"{where} is scored on {scored_on!r}; one of {', '.join(PLUGIN_DATA)} is read")
        if assembly not in PLUGIN_ASSEMBLIES:
            fail(f"{where} names an assembly the table has no columns for; one of {', '.join(PLUGIN_ASSEMBLIES)} is read")
        raw = int_triple(row, ("intersection", "perl", "rust"), where)
        adjusted = int_triple(row, ("adj_intersection", "adj_perl", "adj_rust"), where)
        if len(set(adjusted)) != 1:
            fail(
                f"{where} is not a perfect adjusted match: adj_perl {adjusted[1]}, adj_rust {adjusted[2]}, "
                f"adj_intersection {adjusted[0]}"
            )
        if count(residual, "residual_rows", where) != 0:
            fail(f"{where} carries {residual} residual rows; the page states a plugin with none")
        cells = figures.setdefault((label, scored_on), {})
        if assembly in cells:
            fail(f"{PLUGINS}.rows carries {label} on {assembly} twice")
        cells[assembly] = f" {f1_9(*raw)} | {f1_9(*adjusted)} |"
    columns = " | ".join(f"{assembly} raw F1 | {assembly} adjusted F1" for assembly in PLUGIN_ASSEMBLIES)
    table = [f"| Plugin | Data | {columns} |", "| --- | --- |" + " --- | --- |" * len(PLUGIN_ASSEMBLIES)]
    for (label, scored_on), cells in figures.items():
        table.append(f"| {label} | {PLUGIN_DATA[scored_on]} |" + "".join(cells.get(assembly, " | |") for assembly in PLUGIN_ASSEMBLIES))
    return table, len({label.partition(" (")[0] for label, _ in figures})


def not_ported_table(block: dict, scored: int, version: str) -> tuple[str, list[str]]:
    """The sentence and the table of plugins not ported of a `plugin_concordance` block: one row per group of
    `not_ported.groups` in the block's order, its `label` and `count`, and a total row; no plugin is named.
    The sentence closes on where each one is named in the tree of `version`: the plugin results page from
    RESULTS_PAGES_FIRST on, the README before it.
    The sentence's three numbers are `support.read`, `not_ported.of`, the plugins the support table lists,
    and the sum of the groups' counts, the plugins not ported. Refused by name: a `support.read` and a sum of
    the groups that do not give `not_ported.of`, and a `support.read` that is not `scored`, the plugins the
    block's rows score."""
    support, not_ported = required(block, ("support", "not_ported"), PLUGINS)
    (supported,) = required(support, ("read",), f"{PLUGINS}.support")
    supported = count(supported, "read", f"{PLUGINS}.support")
    where = f"{PLUGINS}.not_ported"
    listed, groups = required(not_ported, ("of", "groups"), where)
    listed = count(listed, "of", where)
    if not isinstance(groups, list):
        fail(f"{where}.groups is not a list")
    table = ["| Reason | Count |", "| --- | --- |"]
    total = 0
    for index, group in enumerate(groups):
        group_where = f"{where}.groups[{index}]"
        label, counted = required(group, ("label", "count"), group_where)
        table.append(f"| {table_cell(label, 'label', group_where)} | {count(counted, 'count', group_where)} |")
        total += counted
    if supported + total != listed:
        fail(f"{PLUGINS} counts {supported} plugins supported and {total} not ported, which are not the {listed} it lists")
    if supported != scored:
        fail(f"{PLUGINS}.support reads {supported} plugins and the rows score {scored}")
    table.append(f"| Total | {total} |")
    named = NOT_PORTED_NAMED[has_results_pages(version)]
    return NOT_PORTED_SENTENCE.format(supported=supported, total=listed, not_ported=total, named=named), table


def plugin_blocks(release: dict, reference: str, version: str) -> list[str]:
    """The blocks a `plugin_concordance` block of the release record adds after the structural-variant F1
    table: the plugin table under its caption, then the sentence and the table of plugins not ported. A
    record without the block adds nothing. Refused by name: a block that is not an object, and one whose
    `ensembl_vep` is not `reference`, the release the records' `perl_reference` blocks name."""
    block = release.get("plugin_concordance")
    if block is None:
        return []
    if not isinstance(block, dict):
        fail(f"{PLUGINS} is not an object")
    (ensembl_vep,) = required(block, ("ensembl_vep",), PLUGINS)
    if ensembl_vep != reference:
        fail(f"{PLUGINS} names Ensembl VEP {ensembl_vep!r}; the records' perl_reference blocks name {reference}")
    table, scored = plugin_table(block)
    sentence, not_ported = not_ported_table(block, scored, version)
    return [PLUGIN_CAPTION, "\n".join(table), sentence, "\n".join(not_ported)]


def one_line(value, key: str, where: str) -> str:
    """A record's text as words of a sentence, refused by name when it is not a non-empty string of one line, a
    carriage return ending a line as a line feed does, and when it holds a backtick, which would open or close
    a code span of the sentence."""
    if not isinstance(value, str) or not value.strip() or "\n" in value or "\r" in value:
        fail(f"{where} carries {key} that is not one line of text: {value!r}")
    if "`" in value:
        fail(f"{where} carries {key} that holds a backtick, which the page reads as the edge of a code span: {value!r}")
    return value.strip()


def and_list(items: list[str]) -> str:
    """`items` as words read them: `a`, `a and b`, `a, b and c`."""
    return items[0] if len(items) == 1 else f"{', '.join(items[:-1])} and {items[-1]}"


def summed_seconds(value, where: str) -> Decimal:
    """A record's `sum_of_cell_medians_sec` as a Decimal, refused by name when it is not a positive number."""
    refusal = f"{where} carries a sum_of_cell_medians_sec that is not a positive number: {value!r}"
    try:
        seconds = Decimal(str(value))
    except InvalidOperation:
        fail(refusal)
    if not seconds.is_finite() or seconds <= 0:
        fail(refusal)
    return seconds


def compressed_part(part, where: str, dataset: str) -> tuple[object, str]:
    """One part of the `compressed_output_wall_time` block, a tool's wall time on the block's dataset, as (its
    `engine_version`, its two table cells): the `sum_of_cell_medians_sec` of its one `per_dataset` row on each
    architecture, in whole seconds, ARM before x86. Refused by name: a part without `engine_version` or
    `per_dataset`, a `per_dataset` that is not a list, a row without its dataset, architecture or sum, a row of
    another dataset than the block's or of an architecture other than the two, an architecture with two rows
    or with none, and a sum that is not a positive number."""
    engine_version, per_dataset = required(part, ("engine_version", "per_dataset"), where)
    if not isinstance(per_dataset, list):
        fail(f"{where}.per_dataset is not a list")
    sums: dict[str, Decimal] = {}
    for index, row in enumerate(per_dataset):
        row_where = f"{where}.per_dataset[{index}]"
        named, arch, total = required(row, ("dataset", "arch", "sum_of_cell_medians_sec"), row_where)
        if named != dataset:
            fail(f"{row_where} names the dataset {named!r}; the block's dataset is {dataset}")
        if not isinstance(arch, str) or arch not in ARCH_LABELS:
            fail(f"{row_where} names the architecture {arch!r}; one of {', '.join(ARCH_LABELS)} is read")
        if arch in sums:
            fail(f"{where}.per_dataset carries {arch} twice")
        sums[arch] = summed_seconds(total, row_where)
    missing = [arch for arch in ARCH_LABELS if arch not in sums]
    if missing:
        fail(f"{where}.per_dataset carries no row for {', '.join(missing)}")
    return engine_version, " | ".join(whole_seconds(sums[arch]) for arch in ARCH_LABELS)


def compressed_output_blocks(population: dict, datasets: list[tuple[str, str]], version: str) -> list[str]:
    """The blocks the population record's `compressed_output_wall_time` block adds after the whole-genome
    table, for one of `datasets`, the table's population datasets as (id, label): a sentence naming the dataset
    by the block's `label` and the block's `arguments`; a table of the summed wall time per architecture, a
    row for each part the block carries, `vep_rs` under the version rendered, `previous_release` under the
    tag its `engine_version` names and `ensembl_vep` under the release its own `engine_version` names; and a
    sentence for each entry of `absent`, a tool with no row, in the words of its statements. The figures stand
    beside the table's: no ratio is computed from them, and none reaches the whole-genome table or
    `same_day_sentence`. A record without the block adds nothing. Refused by name: a block that is not an
    object, lacks `vep_rs`, `label`, `arguments` or `dataset`, or names a dataset the table's population rows do
    not carry; a part as `compressed_part` says; a `vep_rs` part of another version than the one rendered; a
    `previous_release` part whose `engine_version` is not a tag or is the version rendered; an `absent`
    that is not a list or an entry of it without `name`, `stated_by.version` or statements that each say
    something; and a text `one_line` refuses: the `label`, the `arguments`, the `ensembl_vep` part's
    `engine_version`, an entry's `name` and `stated_by.version` and each statement's `says`."""
    block = population.get("compressed_output_wall_time")
    if block is None:
        return []
    if not isinstance(block, dict):
        fail(f"{COMPRESSED} is not an object")
    released, label, arguments, dataset = required(block, ("vep_rs", "label", "arguments", "dataset"), COMPRESSED)
    if not isinstance(dataset, str) or dataset not in dict(datasets):
        fail(f"{COMPRESSED} names the dataset {dataset!r}, no population dataset of the whole-genome table")
    sentence = (
        f"{short_label(one_line(label, 'label', COMPRESSED))} with compressed output "
        f"(`{one_line(arguments, 'arguments', COMPRESSED)}`): each figure is the wall time summed over the dataset's "
        "chromosomes, beside the plain-output figures of the table above."
    )
    rows = ["| Tool | ARM (s) | x86 (s) |", "| --- | --- | --- |"]
    where = f"{COMPRESSED}.vep_rs"
    engine_version, cells = compressed_part(released, where, dataset)
    if engine_version != f"v{version}":
        fail(f"{where} names the version {engine_version!r}; the version rendered is v{version}")
    rows.append(f"| vep-rs {version} | {cells} |")
    if block.get("previous_release") is not None:
        where = f"{COMPRESSED}.previous_release"
        engine_version, cells = compressed_part(block["previous_release"], where, dataset)
        tag = RELEASE_TAG.fullmatch(engine_version) if isinstance(engine_version, str) else None
        if not tag:
            fail(f"{where} names the release {engine_version!r}; a tag of the form vX.Y.Z is read")
        if tag.group(1) == version:
            fail(f"{where} names {engine_version}, the version rendered, as the release timed the same day")
        rows.append(f"| vep-rs {tag.group(1)}, timed the same day | {cells} |")
    if block.get("ensembl_vep") is not None:
        where = f"{COMPRESSED}.ensembl_vep"
        engine_version, cells = compressed_part(block["ensembl_vep"], where, dataset)
        ensembl_vep = one_line(table_cell(engine_version, "engine_version", where), "engine_version", where)
        rows.append(f"| Ensembl VEP {ensembl_vep.removeprefix('release_')} | {cells} |")
    absent = block.get("absent")
    if absent is not None and not isinstance(absent, list):
        fail(f"{COMPRESSED}.absent is not a list")
    sentences: list[str] = []
    for index, entry in enumerate(absent or []):
        where = f"{COMPRESSED}.absent[{index}]"
        name, stated_by = required(entry, ("name", "stated_by"), where)
        (stated_at,) = required(stated_by, ("version",), f"{where}.stated_by")
        statements = stated_by.get("statements")
        says = [item.get("says") if isinstance(item, dict) else None for item in statements] if isinstance(statements, list) else []
        if not says or not all(isinstance(clause, str) and clause.strip() for clause in says):
            fail(f"{where}.stated_by.statements is not a list of statements that each say something")
        clauses = [one_line(clause, "says", f"{where}.stated_by.statements[{position}]") for position, clause in enumerate(says)]
        tool = f"{one_line(name, 'name', where)} v{one_line(stated_at, 'version', f'{where}.stated_by').removeprefix('v')}"
        sentences.append(
            f"{tool}'s documentation says {and_list([f'that {clause}' for clause in clauses])}, so it has no row."
        )
    return [sentence, "\n".join(rows), *([" ".join(sentences)] if sentences else [])]


def six_dataset_blocks(
    release: dict, conc: dict, pop: dict, population: dict, record_dir: str, version: str
) -> list[str]:
    """The page of the six-dataset shape: the whole-genome table (the four population datasets in the
    record's order, the two genome-wide ClinVar files, then `All six` pooled from the summed integer counts
    of all six) under a caption naming the reference release, both protocols, the instance types and the
    peak memory, with `same_day_sentence` when the population record carries its block and
    `reevaluation_sentence` when the release record carries its own, then `compressed_output_blocks` when the
    population record carries a `compressed_output_wall_time` block, then the
    structural-variant F1 table (per assembly the ClinVar, gnomAD and 1000 Genomes
    sets and the synthetic files pooled) under the caption that the paper's figures stay as published, then
    `plugin_blocks` when the release record carries a `plugin_concordance` block.
    `All six` carries no wall time: the ClinVar whole-file medians and the per-chromosome sums are two protocols,
    so their sum is not a figure; the caption says whether the two also ran on different classes. A record's
    chromosome 21 cells render no row."""
    clones, fork, types, sums, _ = whole_genome_setup(population)
    rows = [
        "| Dataset | Raw F1 | Adjusted F1 | ARM (s) | x86 (s) | ARM peak (GB) | x86 peak (GB) |",
        "| --- | --- | --- | --- | --- | --- | --- |",
    ]
    cells = timed_cells(population)
    peaks = cell_peaks(cells)
    raw: list[tuple[int, int, int]] = []
    adjusted: list[tuple[int, int, int]] = []
    population_labels: list[tuple[str, str]] = []
    datasets = pop["per_dataset"]
    if len(datasets) != 4:
        fail(
            f"the population concordance has {len(datasets)} datasets; "
            "the six-dataset table pools four with the two ClinVar files"
        )
    for index, r in enumerate(datasets):
        dataset, label = required(r, ("dataset", "label"), f"population_concordance.per_dataset[{index}]")
        where = f"population_concordance.per_dataset {dataset}"
        arm, x86 = dataset_wall_time(dataset, sums)
        raw_counts, adjusted_counts = population_counts(r, where)
        raw.append(raw_counts)
        adjusted.append(adjusted_counts)
        row_label = short_label(str(label))
        population_labels.append((dataset, row_label))
        rows.append(whole_genome_row(row_label, r, arm, x86, where, dataset_peaks(dataset, peaks)))
    clinvar_types: dict[str, set[str]] = {"arm64": set(), "x86_64": set()}
    clinvar_clones: dict[tuple[str, str], int] = {}
    measured = measured_targets(release, version)
    for dataset_id, label in CLINVAR.items():
        cell, where = conc[dataset_id], f"concordance.{dataset_id}"
        i, a, b = int_triple(cell, ("intersection", "perl", "rust"), where)
        adj = int_triple(cell, ("adj_intersection", "adj_perl", "adj_rust"), where)
        raw.append((i, a, b))
        adjusted.append(adj)
        medians: dict[str, str] = {}
        clinvar_peaks: dict[str, str] = {}
        for arch, seen in clinvar_types.items():
            seconds, instance_type, n_clones, peak = whole_file_wall_time(release, measured, dataset_id, arch)
            medians[arch] = whole_seconds(seconds)
            clinvar_peaks[arch] = peak
            seen.add(instance_type)
            clinvar_clones[(dataset_id, arch)] = n_clones
        peak_cells = "".join(f" {clinvar_peaks[arch]} |" if clinvar_peaks[arch] else " |" for arch in ARCH_LABELS)
        rows.append(f"| {label} | {f1_9(i, a, b)} | {f1_9(*adj)} | {medians['arm64']} | {medians['x86_64']} |{peak_cells}")
    rows.append(f"| All six | {pooled_f1(raw)} | {pooled_f1(adjusted)} | | | | |")
    clinvar_pair = {arch: one(seen, f"{ARCH_LABELS[arch]} instance types") for arch, seen in clinvar_types.items()}
    if clinvar_pair == types:
        clinvar_classes = "the same classes for the ClinVar files, another protocol"
    else:
        clinvar_classes = (
            f"{classes_clause(clinvar_pair, 'the release record')} for the ClinVar files, another instance class and protocol"
        )
    reference = reference_release(release, pop, population)
    caption = (
        f"Whole genome against Ensembl VEP {reference}: the population datasets "
        "one run per chromosome, each ClinVar release one genome-wide file; wall time is the sum of the "
        f"per-chromosome medians of {clones} machines at {fork} threads on "
        f"{classes_clause(types, WALL_TIME)} for the population datasets, and the whole-file "
        f"median of {clone_count_clause(clinvar_clones)} machines on {clinvar_classes}, so the `All six` row carries "
        f"no wall time; peak memory is each dataset's largest per-chromosome median, at most {peak_rss_gb(cells)} GB on "
        f"any chromosome, and a whole-file cell's own median where its campaign recorded one{single_file_clause(release)}"
    ) + caption_close(
        same_day_sentence(population, population_labels, version),
        reevaluation_sentence(release),
        "tuple counts, per-chromosome rows and per-file counts are in the "
        f"[provenance records]({REPO_URL}/tree/v{version}/{record_dir}).",
    )
    sv_caption = (
        "Structural-variant file sets measured on the released binary against the same reference, each set's files "
        "pooled by summed counts; the paper's own figures stay as published in "
        f"[docs/published-figures.md]({REPO_URL}/blob/v{version}/docs/published-figures.md)."
    )
    sv = ["| File set | Assembly | Raw F1 | Adjusted F1 |", "| --- | --- | --- | --- |"]
    for dataset_id, assembly in SV.items():
        for label, raw_files, adjusted_files in sv_sets(conc[dataset_id], f"concordance.{dataset_id}"):
            sv.append(f"| {label} | {assembly} | {pooled_f1(raw_files)} | {pooled_f1(adjusted_files)} |")
    return [
        "## Concordance and wall time", caption, "\n".join(rows),
        *compressed_output_blocks(population, population_labels, version),
        sv_caption, "\n".join(sv),
        *plugin_blocks(release, reference, version),
    ]


def measurements_blocks(repo: Path, version: str) -> list[str]:
    """The `## Concordance and wall time` blocks for the record's shape: six_dataset_blocks for a record of
    the six-dataset shape, else the page with the chromosome 21 table: the whole-genome table (one row per
    population dataset and the pooled row: raw and adjusted F1 from the release record's counts, wall time
    per architecture from the population record) under its caption, then the chromosome 21 table over the
    eight scored cells under its caption. A cell's adjusted F1 is the record's `adj_f1`: the cells carry no
    excluded counts to derive it from. Either shape's whole-genome caption carries `same_day_sentence` when
    the population record carries its block and `reevaluation_sentence` when the release record carries its
    own. The release record's `plugin_concordance` block and the population record's
    `compressed_output_wall_time` block are rendered by the six-dataset page alone, so either is refused
    beside a release record of any other shape."""
    release, conc, pop, record_dir = load_release_record(repo, version)
    population = load_population_record(repo, version)
    if six_dataset_shape(release, conc):
        return six_dataset_blocks(release, conc, pop, population, record_dir, version)
    if release.get("plugin_concordance") is not None:
        fail(f"{PLUGINS} is rendered after the structural-variant table, which only a record of the six-dataset shape carries")
    if population.get("compressed_output_wall_time") is not None:
        fail(f"{COMPRESSED} is rendered before the structural-variant table, which only a record of the six-dataset shape carries")
    clones, fork, types, sums, rows = whole_genome_setup(population)
    generation_label = pair_label(types, WALL_TIME)
    classes = class_names(types)
    if generation_label:
        classes = f"{classes}, {generation_label}"
    caption = (
        f"Whole genome against Ensembl VEP {comparator_version(population, pop, release)}, one run per chromosome; "
        f"wall time is the sum of the per-chromosome medians of {clones} machines at {fork} threads on {classes}; "
        f"peak memory at most {peak_rss_gb(timed_cells(population))} GB on any chromosome"
    )
    total_arm = total_x86 = Decimal(0)
    population_labels: list[tuple[str, str]] = []
    for index, r in enumerate(pop["per_dataset"]):
        dataset, label = required(r, ("dataset", "label"), f"population_concordance.per_dataset[{index}]")
        arm, x86 = dataset_wall_time(dataset, sums)
        total_arm += arm
        total_x86 += x86
        where = f"population_concordance.per_dataset {dataset}"
        row_label = short_label(str(label))
        population_labels.append((dataset, row_label))
        rows.append(whole_genome_row(row_label, r, arm, x86, where))
    p = pop["pooled"]
    (label,) = required(p, ("label",), "population_concordance.pooled")
    rows.append(whole_genome_row(str(label), p, total_arm, total_x86, "population_concordance.pooled"))
    caption += caption_close(
        same_day_sentence(population, population_labels, version),
        reevaluation_sentence(release),
        "tuple counts and per-chromosome rows are in the "
        f"[provenance records]({REPO_URL}/tree/v{version}/{record_dir}).",
    )
    chr21_caption = (
        "The paper's chromosome 21 cells measured on the released binary; the paper's own figures stay as "
        f"published in [docs/published-figures.md]({REPO_URL}/blob/v{version}/docs/published-figures.md)."
    )
    chr21 = ["| Dataset | Assembly | Raw F1 | Adjusted F1 |", "| --- | --- | --- | --- |"]
    for s in SCORED:
        r = conc[s]
        dataset, assembly = DATASET_LABELS[s]
        chr21.append(
            f"| {dataset} | {assembly} | {f1_9(r['intersection'], r['perl'], r['rust'])} | {half_up(float(r['adj_f1']), 9)} |"
        )
    return ["## Concordance and wall time", caption, "\n".join(rows), chr21_caption, "\n".join(chr21)]


def read_sums(path: Path) -> dict[str, str]:
    """SHA256SUMS as {file: digest}."""
    if not path.exists():
        fail(f"no SHA256SUMS at {path}")
    out: dict[str, str] = {}
    for line in path.read_text().splitlines():
        parts = line.split()
        if len(parts) == 2:
            out[parts[1].lstrip("*")] = parts[0]
    return out


def read_floors(path: Path | None, archives: list[str]) -> dict[str, str]:
    """The glibc floor `check_glibc_floor.py --json` measured for each Linux archive, {archive: version};
    refused when the file is absent, when a Linux archive in SHA256SUMS has no entry, when an entry names an
    archive SHA256SUMS lacks, or when a floor is not a version."""
    if path is None:
        fail("Linux archives need --glibc-floors, the file check_glibc_floor.py --json writes")
    if not path.exists():
        fail(f"no glibc floors at {path}")
    floors = json.loads(path.read_text())
    if not isinstance(floors, dict):
        fail(f"{path} is not an object")
    missing = [n for n in archives if n not in floors]
    if missing:
        fail(f"{path} has no glibc floor for {missing}")
    extra = [n for n in floors if n not in archives]
    if extra:
        fail(f"{path} names {extra}, archives SHA256SUMS lacks")
    for name, floor in floors.items():
        if not isinstance(floor, str) or not re.fullmatch(r"\d+(\.\d+)+", floor):
            fail(f"{path} carries a glibc floor for {name} that is not a version: {floor!r}")
    return floors


def wall_time_against_measured(
    release: dict, measured: dict[str, str], arch: str, target_cpu: str, measured_name: str
) -> str:
    """How the wall time of the build compiled for `target_cpu` compares with the measured build's on the
    campaign's cell for the other builds, the genome-wide ClinVar GRCh38 file: the ratio of the two medians
    when the record carries the build's aggregate, else that it was not measured. `measured_name` is the
    measured build as the page names it."""
    if not cell_aggregates(release, measured, GENERIC_DATASET, arch, target_cpu):
        return f"wall time against the {measured_name} build not measured"
    where = f"the per_cell_aggregates entry for {GENERIC_DATASET} on {arch} of the {target_cpu} build"
    (other,) = required(whole_file_aggregate(release, measured, GENERIC_DATASET, arch, target_cpu), ("median_sec",), where)
    reference, _, _, _ = whole_file_wall_time(release, measured, GENERIC_DATASET, arch)
    if reference == 0:
        fail(f"the measured build's {GENERIC_DATASET} median on {arch} is zero")
    ratio = (median_seconds(other, where) / reference).quantize(Decimal("0.01"), rounding=ROUND_HALF_UP)
    return f"{ratio} times the {measured_name} build's wall time on {CLINVAR[GENERIC_DATASET]}"


def binary_archives(version: str, sums: dict[str, str], targets: dict, required_targets: list[str]) -> dict[str, str]:
    """{target: archive} for the archives of `targets` that SHA256SUMS lists, in the order of `targets`. Every
    required target's archive and the source archive must be there, and every binary archive there must be
    of a known target."""
    prefix, suffix = f"vep-{version}-", ".tar.gz"
    archive = {t: f"{prefix}{t}{suffix}" for t in targets}
    missing = [t for t in required_targets if archive[t] not in sums]
    if missing:
        fail(f"SHA256SUMS lacks the archive for {missing}")
    unknown = [
        n for n in sums if n.startswith(prefix) and n.endswith(suffix) and n[len(prefix) : -len(suffix)] not in targets
    ]
    if unknown:
        fail(f"SHA256SUMS lists {unknown}, archives of no known target")
    src = f"vep-rs-{version}.tar.gz"
    if src not in sums:
        fail(f"SHA256SUMS lacks {src}")
    return {t: archive[t] for t in targets if archive[t] in sums}


def closing_bullets(
    version: str, sums: dict[str, str], commit: str, toolchain: str, version_doi: str | None
) -> list[str]:
    """The bullets every Install section ends with: the build and its attestation, and the source archive."""
    tag = f"v{version}"
    dl = f"{REPO_URL}/releases/download/{tag}"
    src = f"vep-rs-{version}.tar.gz"
    doi = f"; version DOI [{version_doi}](https://doi.org/{version_doi})" if version_doi else ""
    built = (
        f"- Built by the [release workflow]({REPO_URL}/actions/workflows/release.yml) from tag `{tag}` "
        f"(commit `{commit}`) with Rust {toolchain}; every file in [`SHA256SUMS`]({dl}/SHA256SUMS) carries a "
        "GitHub build-provenance attestation: `gh attestation verify <file> --repo natera-open-source/vep-rs`"
    )
    source = (
        f"- [`{src}`]({dl}/{src}) is `git archive --format=tar.gz --prefix=vep-rs-{version}/ {tag}`; "
        f"sha256 `{sums[src]}`{doi}"
    )
    return [built, source]


def install_bullets(
    version: str,
    sums: dict[str, str],
    floors_path: Path | None,
    release: dict,
    commit: str,
    toolchain: str,
    rust_version: str,
    version_doi: str | None,
) -> str:
    """The Install section of a version before BUILD_NAMES_FIRST: one bullet per binary archive in the order
    of TARGETS, each with its platform, the glibc floor measured on its binaries (Linux) and its CPU floor, a
    generic build's with its wall time against the measured archive; then the archive contents and the source
    build, the container image, the build and its attestation, and the source archive. An optional target's
    archive is listed when present."""
    dl = f"{REPO_URL}/releases/download/v{version}"
    archive = binary_archives(version, sums, TARGETS, [t for t, target in TARGETS.items() if not target.optional])
    floors = read_floors(floors_path, [archive[t] for t in archive if t in LINUX])
    measured = measured_targets(release, version)
    # The measured build as a bullet names it: by the target the record states, else by the version's own.
    measured_names = measured or measured_cpu(version)
    bullets = []
    for t in archive:
        target = TARGETS[t]
        clauses = [target.platform]
        if t in LINUX:
            clauses.append(f"glibc {floors[archive[t]]} or later")
        clauses.append(target.cpu)
        if target.generic_of:
            clauses.append(
                wall_time_against_measured(release, measured, target.arch, target.target_cpu, measured_names[target.arch])
            )
        bullets.append(f"- [`{archive[t]}`]({dl}/{archive[t]}): {', '.join(clauses)}; sha256 `{sums[archive[t]]}`")
    if any(TARGETS[t].generic_of for t in archive):
        image = (
            "linux/amd64 and linux/arm64: the `x86-64-v2` and the generic aarch64 binaries, which run on almost every "
            f"64-bit host; the single-platform tags `{version}-x86-64-v3` and `{version}-neoverse-v1` carry the measured "
            "binaries; every image adds `bgzip`, `tabix` and `ps`"
        )
    else:
        image = "linux/amd64: the x86_64 binaries with `bgzip`, `tabix` and `ps`"
    contents = (
        f"- Each archive unpacks to `vep-{version}-<target>/` holding `vep`, `vep-cache-builder` and "
        "`vep-cache-converter`; a binary below its CPU floor aborts with an illegal-instruction fault, so on "
        f"such a host build from source (Rust {rust_version} or later), which compiles for the machine it runs "
        'on: `RUSTFLAGS="-C target-cpu=native" cargo build --release --locked`'
    )
    bullets += [
        contents,
        f"- Container image: `docker pull ghcr.io/natera-open-source/vep-rs:{version}` ({image})",
        *closing_bullets(version, sums, commit, toolchain, version_doi),
    ]
    return "\n".join(bullets)


def build_names(arch: str, measured: bool | None = None) -> list[str]:
    """The names of the Linux builds of BUILDS on `arch`, each the last word of its key, in the order of
    BUILDS: all of them, or the measured one alone, or the others alone."""
    return [
        target.rsplit("-", 1)[1]
        for target, build in BUILDS.items()
        if build.arch == arch and measured in (None, build.measured)
    ]


def install_table(
    version: str,
    sums: dict[str, str],
    floors_path: Path | None,
    release: dict,
    commit: str,
    toolchain: str,
    rust_version: str,
    version_doi: str | None,
) -> str:
    """The Install section of a version from BUILD_NAMES_FIRST on: one table, a row per download in the order
    of BUILDS (the file, who it is for, what it needs, what it does on a processor that lacks it, its
    checksum), every one of them required in SHA256SUMS. A Linux row's needs end with the glibc floor
    measured on its binaries; the measured build of an architecture says so, and each other Linux build
    states its wall time against it. A row for the training profiles follows when SHA256SUMS lists
    TRAINING_PROFILES, with the bullet that says which builds are compiled with them. Then the bullets: the
    measured builds, which file to take, the archive contents and the source build, the container image and
    its tags, the build and its attestation, and the source archive."""
    dl = f"{REPO_URL}/releases/download/v{version}"
    archive = binary_archives(version, sums, BUILDS, list(BUILDS))
    floors = read_floors(floors_path, [archive[t] for t, build in BUILDS.items() if build.arch])
    measured = measured_targets(release, version)
    measured_names = {arch: f"`{build_names(arch, measured=True)[0]}`" for arch in ARCH_LABELS}
    rows = [
        "| File | For | Needs | On a processor without it | SHA-256 |",
        "| --- | --- | --- | --- | --- |",
    ]
    for t, build in BUILDS.items():
        audience, needs = build.audience, build.needs
        if build.measured:
            audience += "; the measured build"
        elif build.arch:
            timed = wall_time_against_measured(release, measured, build.arch, build.target_cpu, measured_names[build.arch])
            audience += f"; {timed}"
        if build.arch:
            needs += f"; glibc {floors[archive[t]]} or later"
        rows.append(f"| [`{archive[t]}`]({dl}/{archive[t]}) | {audience} | {needs} | {build.older} | `{sums[archive[t]]}` |")
    bullets = [
        (
            f"- The {measured_names['x86_64']} and {measured_names['arm64']} builds are the measured builds: the "
            "wall times on this page are theirs. Every other build writes the same bytes."
        ),
        (
            "- Not sure which to take: the `generic` build runs on every 64-bit Arm machine and on every x86 "
            "machine with SSE4.2. A Linux build started on a processor that lacks what it needs stops with one "
            "line that says what to use instead."
        ),
    ]
    profiles = TRAINING_PROFILES.format(version=version)
    if profiles in sums:
        rows.append(
            f"| [`{profiles}`]({dl}/{profiles}) | Anyone rebuilding the Linux builds from the tag: the six profiles "
            f"they are compiled with. Not needed to run `vep` | Nothing: it holds no program | Does not apply | `{sums[profiles]}` |"
        )
        bullets.append(
            "- Each of the six Linux builds is compiled with profile-guided optimisation from its own profile "
            f"in `{profiles}`. The macOS builds, the Bioconda package and `cargo install` are compiled without one."
        )
    tags = {
        arch: " and ".join(f"`{version}-{name}`" for name in build_names(arch) if name != "generic")
        for arch in ARCH_LABELS
    }
    contents = (
        "- Each archive unpacks to a folder of its own name holding `vep`, `vep-cache-builder` and "
        f"`vep-cache-converter`. To compile for the machine at hand, build from source (Rust {rust_version} or "
        'later): `RUSTFLAGS="-C target-cpu=native" cargo build --release --locked`'
    )
    image = (
        f"- Container image: `docker pull ghcr.io/natera-open-source/vep-rs:{version}` (linux/amd64 and "
        f"linux/arm64, the `generic` build of each; the single-platform tags {tags['x86_64']} (linux/amd64) and "
        f"{tags['arm64']} (linux/arm64) hold the build each names; every image adds `bgzip`, `tabix` and `ps`)"
    )
    bullets += [contents, image, *closing_bullets(version, sums, commit, toolchain, version_doi)]
    return "\n".join(rows) + "\n\n" + "\n".join(bullets)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", required=True, type=Path)
    ap.add_argument("--version", required=True)
    ap.add_argument("--previous", required=True, help="previous release tag, e.g. v0.1.0")
    ap.add_argument("--commit", required=True)
    ap.add_argument("--toolchain", required=True)
    ap.add_argument("--sha256sums", required=True, type=Path)
    ap.add_argument("--glibc-floors", type=Path, help="check_glibc_floor.py --json output: the floor per Linux archive")
    ap.add_argument("--notes", type=Path, help=".github/release-notes/vX.Y.Z.md")
    ap.add_argument("--changelog-section", help="defaults to the version")
    ap.add_argument("--date", help="release date; defaults to the CHANGELOG heading's")
    ap.add_argument("--out", type=Path)
    a = ap.parse_args()

    v, tag = a.version, f"v{a.version}"
    repo = a.repo
    section, cl_date = changelog_section((repo / "CHANGELOG.md").read_text(), a.changelog_section or v)
    date = a.date or cl_date
    if not date:
        fail("no date: pass --date or date the CHANGELOG heading")
    rust_version = re.search(r'^rust-version\s*=\s*"([^"]+)"', (repo / "Cargo.toml").read_text(), re.MULTILINE)
    if not rust_version:
        fail("no rust-version in Cargo.toml")
    notes = a.notes or repo / ".github" / "release-notes" / f"{tag}.md"
    hand = hand_written(notes)
    check_hand_written(hand, section, notes, v)
    sums = read_sums(a.sha256sums)
    version_doi = read_doi(repo / "CITATION.cff", v)
    cite_doi = version_doi or CONCEPT_DOI

    blocks = [] if opens_with_highlights(v) else [hand["opener"]]
    if hand["highlights"]:
        blocks += ["## Highlights", hand["highlights"]]
    if hand["areas"]:
        for title in (AREAS, *COMPANIONS):
            text = hand[HAND_SECTIONS[title]]
            if text:
                blocks += [f"## {title}", text]
    else:
        if hand["upgrade"]:
            blocks += ["## Upgrade notes", hand["upgrade"]]
        blocks += kind_blocks(section)
    release = load_release_record(repo, v)[0]
    if opens_with_highlights(v):
        check_list_figures(hand, release, notes)
    blocks += measurements_blocks(repo, v)
    install = install_table if names_builds(v) else install_bullets
    blocks += [
        "## Install",
        install(v, sums, a.glibc_floors, release, a.commit, a.toolchain, rust_version.group(1), version_doi),
        "## Cite",
        f"Porter M, Borkowski R. vep-rs, version {v}. {date[:4]}. doi:[{cite_doi}](https://doi.org/{cite_doi})",
        f"**Full changelog**: [CHANGELOG]({REPO_URL}/blob/{tag}/CHANGELOG.md) · "
        f"[`{a.previous}...{tag}`]({REPO_URL}/compare/{a.previous}...{tag})",
    ]
    body = "\n\n".join(blocks) + "\n"
    lines = body.count("\n")
    if lines > LINE_CAP:
        fail(f"the page is {lines} lines; the cap is {LINE_CAP}")
    if len(body) > CHARACTER_CAP:
        fail(
            f"the page is {len(body):,} characters; the cap is {CHARACTER_CAP:,}, "
            f"and GitHub refuses a release body over {GITHUB_BODY_CAP:,} characters"
        )
    if a.out:
        a.out.write_text(body)
    else:
        sys.stdout.write(body)


if __name__ == "__main__":
    main()
