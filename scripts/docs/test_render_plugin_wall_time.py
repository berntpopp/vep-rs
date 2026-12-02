"""Tests for `render_plugin_wall_time.py`: on trees the tests write, the section it gives a fabricated record,
the section's shape and its ratios, and each input it refuses; on this tree, the committed plugin results
page against its record and the website's limits, and the record against the release record and the plugin
support table."""

from __future__ import annotations

import copy
import hashlib
import json
import re
import statistics
import subprocess
import sys
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
sys.path.insert(0, str(HERE))
import render_plugin_wall_time as render

VERSION = "1.2.3"
RECORD_NAME = f"2001-01-01-plugin-walltime-v{VERSION}.json"
BEFORE = "# Plugin results\n\nA paragraph the script leaves alone.\n\n"
AFTER = "\nA closing line the script leaves alone.\n"
HEADER = ["Plugin", "vep-rs (s)", "Ensembl VEP 999.1 (s)", "Times faster"]


def runs(ensembl, vep_rs):
    """A cell's runs, the same on both architectures but for one second more on x86_64."""
    return {
        "arm64": {"ensembl-vep": {"wall_seconds": ensembl}, "vep-rs": {"wall_seconds": vep_rs}},
        "x86_64": {"ensembl-vep": {"wall_seconds": [w + 1 for w in ensembl]}, "vep-rs": {"wall_seconds": [w + 1 for w in vep_rs]}},
    }


def record():
    """A record of the release: two rows without a plugin and two plugins, one of them under `--hgvs`."""
    return {
        "record": "plugin-walltime",
        "release": f"v{VERSION}",
        "arches": [
            {"arch": "arm64", "instance_type": "a1.large", "cpu": "AWS Graviton9", "host_vcpu_count": 8, "local_nvme": True},
            {"arch": "x86_64", "instance_type": "b1.large", "cpu": "Intel x86_64", "host_vcpu_count": 8, "local_nvme": True},
        ],
        "datasets": {"GRCh38": {"label": "ClinVar", "variants": 1234567}},
        "engines": {
            "ensembl-vep": {"name": "Ensembl VEP", "version": "999.1", "discarded_full_runs": 0,
                            "arguments": "vep --buffer_size 500 --fork 4 --stats_text --quiet <the row's arguments>"},
            "vep-rs": {"name": "vep-rs", "version": f"v{VERSION}", "discarded_full_runs": 1,
                       "arguments": "vep --fork 4 --buffer_size 500 --no_stats <the row's arguments>"},
        },
        "loftee_note": "A note the record carries.",
        "cells": [
            {"plugin": None, "hgvs": False, "assembly": "GRCh38", "runs": runs([1000.005], [1.0, 3.0, 2.004, 9.0, 0.5])},
            {"plugin": None, "hgvs": True, "assembly": "GRCh38", "runs": runs([2000.0], [4.0, 4.0, 5.0, 6.0, 7.0])},
            {"plugin": "First", "hgvs": False, "assembly": "GRCh38", "runs": runs([12345.675], [2.675])},
            {"plugin": "Second", "hgvs": True, "assembly": "GRCh38", "runs": runs([3000.0], [7.0])},
        ],
    }


def tree(tmp_path, records=None, page=None):
    """A repository of the release: the README's heading, the page with its markers, and the records given."""
    (tmp_path / "README.md").write_text(f"# vep-rs\n\n## Current release: v{VERSION}\n\nFigures.\n", encoding="utf-8")
    directory = tmp_path / render.RECORDS
    directory.mkdir(parents=True)
    for name, data in ({RECORD_NAME: record()} if records is None else records).items():
        (directory / name).write_text(json.dumps(data), encoding="utf-8")
    path = tmp_path / render.PAGE
    path.parent.mkdir(parents=True)
    path.write_text(BEFORE + f"{render.BEGIN}\n{render.END}\n" + AFTER if page is None else page, encoding="utf-8")
    return path


def between_the_markers(page):
    """The lines of a page between its two marker lines."""
    lines = page.split("\n")
    return lines[lines.index(render.BEGIN) + 1 : lines.index(render.END)]


def tables(lines):
    """A section's tables as (architecture heading, assembly line) -> the table's rows, header and rule first,
    each row as its cells."""
    found, heading, assembly = {}, None, None
    for line in lines:
        if line.startswith("### "):
            heading = line[4:]
        elif re.fullmatch(r"\*\*[^*]+\*\*", line):
            assembly = line.strip("*")
        elif line.startswith("| "):
            found.setdefault((heading, assembly), []).append([cell.strip() for cell in line.strip("|").split(" | ")])
    return found


def website_check(tmp_path, lines):
    """The website's legibility check on a page that holds the lines and nothing else, as (exit status, output)."""
    docs = tmp_path / "measured"
    docs.mkdir()
    (docs / "section.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    done = subprocess.run(
        [sys.executable, str(HERE / "site_metrics.py"), "--docs", str(docs), "--gate", str(docs / "section.md")],
        capture_output=True, text=True, check=False,
    )
    return done.returncode, done.stdout + done.stderr


SECTION = f"""
## Wall time with each plugin

Seconds for one annotation run of the genome-wide ClinVar dataset of each assembly: 1,234,567 variants on GRCh38. \
The engines timed are vep-rs v{VERSION} and Ensembl VEP 999.1. \
`Times faster` is Ensembl VEP's figure divided by vep-rs's, computed before either is rounded.

- A plugin's row is the run of the first row, `No plugin`, with that one plugin added.
- Second, which reads `--hgvs`, is added to the run under `--hgvs`.
- The 2 plugins timed are verified on real data, and the [Agreement by plugin](#agreement-by-plugin) tables score them on ClinVar.
- A plugin whose data cannot be redistributed is not timed, and neither is TranscriptAnnotator, which reads a table of the user's own.

### ARM (a1.large)

**GRCh38**

| Plugin | vep-rs (s) | Ensembl VEP 999.1 (s) | Times faster |
| --- | --- | --- | --- |
| No plugin | 2.00 | 1,000.01 | 499x |
| No plugin, `--hgvs` | 5.00 | 2,000.00 | 400x |
| First | 2.68 | 12,345.68 | 4,615x |
| Second | 7.00 | 3,000.00 | 429x |

### x86 (b1.large)

**GRCh38**

| Plugin | vep-rs (s) | Ensembl VEP 999.1 (s) | Times faster |
| --- | --- | --- | --- |
| No plugin | 3.00 | 1,001.01 | 333x |
| No plugin, `--hgvs` | 6.00 | 2,001.00 | 334x |
| First | 3.68 | 12,346.68 | 3,360x |
| Second | 8.00 | 3,001.00 | 375x |

**Method**

- For a row and architecture both engines ran on one machine: `a1.large` (ARM Graviton9) or `b1.large` (x86 Intel), 8 vCPU with local NVMe.
- Each engine ran with `--fork 4` and `--buffer_size 500`.
- The timed span is the engine's process alone.
- vep-rs's figure is the median of 5 timed runs on the rows without a plugin, and one timed run on every other row, after one discarded full run.
- Ensembl VEP's figure is one timed run.
- Ensembl VEP ran with `--stats_text`, as its concordance reference runs do, where the ClinVar rows of the release's \
[Wall time](current-release.md#wall-time) tables time it with `--no_stats`.
- A note the record carries.
- Every timed run is in [`docs/concordance-provenance/{RECORD_NAME}`](../concordance-provenance/{RECORD_NAME}).

"""


def test_the_section_is_written_between_the_markers_and_the_rest_of_the_page_is_left(tmp_path, capsys):
    path = tree(tmp_path)
    render.main(["--repo", str(tmp_path)])
    assert capsys.readouterr().out == f"{render.PAGE}: plugin wall-time section of v{VERSION}\n"
    assert path.read_text(encoding="utf-8") == BEFORE + render.BEGIN + "\n" + SECTION + render.END + "\n" + AFTER


def test_a_second_run_changes_no_byte_and_the_check_passes(tmp_path):
    path = tree(tmp_path)
    render.main(["--repo", str(tmp_path)])
    written = path.read_bytes()
    render.main(["--repo", str(tmp_path)])
    assert path.read_bytes() == written
    render.main(["--repo", str(tmp_path), "--check"])


def test_the_check_writes_nothing_and_names_the_first_line_that_differs(tmp_path):
    path = tree(tmp_path)
    before = path.read_bytes()
    with pytest.raises(SystemExit) as excinfo:
        render.main(["--repo", str(tmp_path), "--check"])
    assert excinfo.value.code == (
        f"ERROR: [render_plugin_wall_time] {render.PAGE} line 6 is not the line the plugin wall-time record of v{VERSION} gives; "
        "scripts/docs/render_plugin_wall_time.py writes the section"
    )
    assert path.read_bytes() == before


def test_a_figure_is_the_median_of_its_runs_rounded_half_up_from_the_decimal_text(tmp_path):
    data = record()
    data["cells"] = [{"plugin": None, "hgvs": False, "assembly": "GRCh38", "runs": runs([0.005, 0.015], [1.005, 1.005, 7.0])}]
    for engine in data["engines"].values():
        engine["discarded_full_runs"] = 0
    tree(tmp_path, {RECORD_NAME: data})
    page, _ = render.build(tmp_path)
    found = tables(between_the_markers(page))
    assert found[("ARM (a1.large)", "GRCh38")][2] == ["No plugin", "1.01", "0.01", "0.0x"]
    assert found[("x86 (b1.large)", "GRCh38")][2] == ["No plugin", "2.01", "1.01", "0.5x"]
    assert "- vep-rs's figure is the median of 3 timed runs.\n- Ensembl VEP's figure is the median of 2 timed runs.\n" in page


def test_the_page_is_the_plugin_results_page_and_a_tree_without_it_is_refused(tmp_path):
    """The markers of another page of the folder are not read."""
    path = tree(tmp_path)
    assert render.PAGE == "docs/benchmarks/plugins.md"
    path.rename(path.with_name("current-release.md"))
    with pytest.raises(SystemExit) as excinfo:
        render.build(tmp_path)
    assert excinfo.value.code == "ERROR: [render_plugin_wall_time] no docs/benchmarks/plugins.md"


def two_assemblies():
    """The record with a second assembly, listed first, that times the first plugin and not the second."""
    data = record()
    data["datasets"]["GRCh37"] = {"label": "ClinVar", "variants": 7654321}
    bare, under_hgvs, first, second = data["cells"]
    data["cells"] = [{**bare, "assembly": "GRCh37"}, bare, {**under_hgvs, "assembly": "GRCh37"}, under_hgvs,
                     {**first, "assembly": "GRCh37"}, first, second]
    return data


def test_each_architecture_has_a_heading_and_one_table_of_four_columns_per_assembly(tmp_path):
    tree(tmp_path, {RECORD_NAME: two_assemblies()})
    page, _ = render.build(tmp_path)
    section = between_the_markers(page)
    assert [line for line in section if line.startswith("#") or re.fullmatch(r"\*\*[^*]+\*\*", line)] == [
        "## Wall time with each plugin", "### ARM (a1.large)", "**GRCh37**", "**GRCh38**",
        "### x86 (b1.large)", "**GRCh37**", "**GRCh38**", "**Method**",
    ]
    found = tables(section)
    assert list(found) == [(heading, assembly) for heading in ("ARM (a1.large)", "x86 (b1.large)") for assembly in ("GRCh37", "GRCh38")]
    for (_, assembly), rows in found.items():
        assert rows[:2] == [HEADER, ["---"] * 4]
        assert {len(row) for row in rows} == {4}
        assert [row[0] for row in rows[2:]] == ["No plugin", "No plugin, `--hgvs`", "First"] + (["Second"] if assembly == "GRCh38" else [])
    # A table's header row stands one blank line below the bold line that names its assembly.
    headers = [n for n, line in enumerate(section) if line.startswith("| Plugin ")]
    assert len(headers) == 4
    assert all(section[n - 3 : n] == ["", f"**{assembly}**", ""] for n, (_, assembly) in zip(headers, found))
    assert "7,654,321 variants on GRCh37 and 1,234,567 variants on GRCh38." in page


@pytest.mark.parametrize(
    ("slower", "faster", "text"),
    [
        ("880", "2", "440x"),
        ("100", "1", "100x"),
        ("201", "2", "101x"),
        ("2469", "2", "1,235x"),
        ("1999", "20", "100x"),
        ("9994", "100", "99.9x"),
        ("43", "5", "8.6x"),
        ("173", "20", "8.7x"),
        ("3", "1", "3.0x"),
        ("1", "2", "0.5x"),
        ("1", "3", "0.3x"),
    ],
    ids=["a-whole-number-from-100-up", "100", "a-half-rounds-up-to-a-whole-number", "a-thousands-separator",
         "one-decimal-that-rounds-to-100", "just-under-100", "one-decimal-below-100", "a-half-rounds-up-to-one-decimal",
         "a-whole-ratio-below-100-keeps-its-decimal", "under-one", "a-ratio-that-does-not-end"],
)
def test_times_faster_is_a_whole_number_from_100_up_and_one_decimal_below_each_rounded_half_up(slower, faster, text):
    assert render.times_faster(Decimal(slower), Decimal(faster)) == text


def test_times_faster_divides_the_unrounded_medians_where_the_printed_figures_give_another_ratio(tmp_path):
    """The ARM row's printed figures divide to 100, and the medians they round from to 95.4."""
    data = record()
    data["cells"] = [{"plugin": None, "hgvs": False, "assembly": "GRCh38", "runs": runs([10.004], [0.1049])}]
    tree(tmp_path, {RECORD_NAME: data})
    page, _ = render.build(tmp_path)
    assert tables(between_the_markers(page))[("ARM (a1.large)", "GRCh38")][2] == ["No plugin", "0.10", "10.00", "95.4x"]
    assert render.times_faster(Decimal("10.00"), Decimal("0.10")) == "100x"


def test_the_section_of_the_fabricated_record_passes_the_website_s_limits(tmp_path):
    tree(tmp_path, {RECORD_NAME: two_assemblies()})
    page, _ = render.build(tmp_path)
    status, output = website_check(tmp_path, between_the_markers(page))
    assert status == 0 and "Gate: PASS" in output, output


def test_the_newest_record_up_to_the_release_is_the_one_shown(tmp_path):
    older, newer, later = record(), record(), record()
    older["release"], newer["release"], later["release"] = "v0.9.10", "v1.2.0", "v1.3.0"
    for data, version in ((older, "v0.9.10"), (newer, "v1.2.0"), (later, "v1.3.0")):
        data["engines"]["vep-rs"]["version"] = version
    tree(tmp_path, {"a.json": later, "b.json": older, "c.json": newer})
    page, version = render.build(tmp_path)
    assert version == "1.2.0"
    assert "The engines timed are vep-rs v1.2.0 and Ensembl VEP 999.1." in page
    assert "- Every timed run is in [`docs/concordance-provenance/c.json`](../concordance-provenance/c.json).\n" in page
    with pytest.raises(SystemExit) as excinfo:
        render.main(["--repo", str(tmp_path), "--check"])
    assert excinfo.value.code == (
        f"ERROR: [render_plugin_wall_time] {render.PAGE} line 6 is not the line the plugin wall-time record of v1.2.0 gives; "
        "scripts/docs/render_plugin_wall_time.py writes the section"
    )


def test_a_tree_whose_only_record_is_of_a_later_release_gets_an_empty_section(tmp_path):
    other = record()
    other["release"] = "v9.9.9"
    filled = BEFORE + render.BEGIN + "\n\nA section of another release.\n\n" + render.END + "\n" + AFTER
    path = tree(tmp_path, {RECORD_NAME: other, "2001-01-01-release.json": {"record": "release-addendum", "release": f"v{VERSION}"}}, filled)
    render.main(["--repo", str(tmp_path)])
    assert path.read_text(encoding="utf-8") == BEFORE + f"{render.BEGIN}\n{render.END}\n" + AFTER


def test_a_record_without_the_statistics_flag_or_a_note_states_neither(tmp_path):
    data = record()
    del data["loftee_note"]
    data["engines"]["ensembl-vep"]["arguments"] = "vep --buffer_size 500 --fork 4 --no_stats"
    tree(tmp_path, {RECORD_NAME: data})
    page, _ = render.build(tmp_path)
    assert f"- Ensembl VEP's figure is one timed run.\n- Every timed run is in [`docs/concordance-provenance/{RECORD_NAME}`]" in page
    assert "--stats_text" not in page


def without(key):
    def change(data):
        del data[key]

    return change


def set_runs(cell, engine, walls):
    def change(data):
        for arch in ("arm64", "x86_64"):
            data["cells"][cell]["runs"][arch][engine]["wall_seconds"] = walls

    return change


def other_fork(data):
    data["engines"]["vep-rs"]["arguments"] = "vep --fork 8 --buffer_size 500"


def no_run_on_an_architecture(data):
    del data["cells"][2]["runs"]["x86_64"]["vep-rs"]


def counts_differ_by_architecture(data):
    data["cells"][2]["runs"]["x86_64"]["vep-rs"]["wall_seconds"] = [1.0, 2.0]


def no_dataset_of_the_assembly(data):
    del data["datasets"]["GRCh38"]


def an_architecture_without_a_label(data):
    data["arches"][1]["arch"] = "riscv64"
    for cell in data["cells"]:
        cell["runs"]["riscv64"] = cell["runs"].pop("x86_64")


@pytest.mark.parametrize(
    ("change", "message"),
    [
        (without("cells"), f"{RECORD_NAME} has no `cells`"),
        (without("arches"), f"{RECORD_NAME} has no `arches`"),
        (no_run_on_an_architecture, f"{RECORD_NAME}: the cell of First on GRCh38, x86_64 has no `vep-rs`"),
        (set_runs(2, "vep-rs", []), f"{RECORD_NAME}: the cell of First on GRCh38, arm64, vep-rs: `wall_seconds` is not a list of numbers"),
        (set_runs(2, "vep-rs", ["2.5"]), f"{RECORD_NAME}: the cell of First on GRCh38, arm64, vep-rs: `wall_seconds` is not a list of numbers"),
        (set_runs(2, "vep-rs", [0.0]), f"{RECORD_NAME}: the cell of First on GRCh38, arm64, vep-rs: `wall_seconds` holds a run of zero seconds or fewer"),
        (other_fork, f"{RECORD_NAME}: the engines do not share one `--fork`"),
        (counts_differ_by_architecture, f"{RECORD_NAME}: vep-rs has different run counts on the architectures of First"),
        (set_runs(2, "vep-rs", [1.0, 2.0, 3.0]), f"{RECORD_NAME}: vep-rs's run counts [1, 3, 5] are not one count, or one count beside single runs"),
        (set_runs(1, "vep-rs", [4.0]), f"{RECORD_NAME}: vep-rs's rows without a plugin do not all hold 5 timed runs"),
        (no_dataset_of_the_assembly, f"{RECORD_NAME}, `datasets` has no `GRCh38`"),
        (an_architecture_without_a_label, f"{RECORD_NAME}: no label for the architecture riscv64"),
    ],
    ids=["no-cells", "no-arches", "no-run-of-an-engine", "no-timed-run", "a-run-that-is-text", "a-run-of-zero-seconds", "another-fork", "counts-by-architecture",
         "three-run-counts", "a-bare-row-with-one-run", "no-dataset-of-the-assembly", "an-architecture-without-a-label"],
)
def test_a_record_the_section_cannot_be_written_from_is_refused(tmp_path, change, message):
    data = copy.deepcopy(record())
    change(data)
    tree(tmp_path, {RECORD_NAME: data})
    with pytest.raises(SystemExit) as excinfo:
        render.build(tmp_path)
    assert excinfo.value.code == f"ERROR: [render_plugin_wall_time] {message}"


def test_a_record_whose_release_is_not_a_version_is_refused(tmp_path):
    data = record()
    data["release"] = "main"
    tree(tmp_path, {RECORD_NAME: data})
    with pytest.raises(SystemExit) as excinfo:
        render.build(tmp_path)
    assert excinfo.value.code == f"ERROR: [render_plugin_wall_time] {RECORD_NAME}: `release` is not vX.Y.Z"


def test_two_records_of_the_release_are_refused_by_name(tmp_path):
    tree(tmp_path, {RECORD_NAME: record(), "2001-01-02-plugin-walltime.json": record()})
    with pytest.raises(SystemExit) as excinfo:
        render.build(tmp_path)
    assert excinfo.value.code == (
        f"ERROR: [render_plugin_wall_time] 2 files of {render.RECORDS} are the plugin wall-time record of v{VERSION}: "
        f"{RECORD_NAME}, 2001-01-02-plugin-walltime.json"
    )


@pytest.mark.parametrize(
    "page",
    [BEFORE + AFTER, BEFORE + render.BEGIN + "\n" + AFTER, BEFORE + f"{render.END}\n{render.BEGIN}\n", BEFORE + f"{render.BEGIN}\n{render.BEGIN}\n{render.END}\n"],
    ids=["no-marker", "no-end", "end-before-begin", "two-begins"],
)
def test_a_page_without_its_two_markers_in_order_is_refused(tmp_path, page):
    tree(tmp_path, page=page)
    with pytest.raises(SystemExit) as excinfo:
        render.build(tmp_path)
    assert excinfo.value.code == (
        f"ERROR: [render_plugin_wall_time] {render.PAGE} does not hold one `{render.BEGIN}` line followed by one `{render.END}` line"
    )


def test_a_readme_without_one_current_release_heading_is_refused(tmp_path):
    tree(tmp_path)
    (tmp_path / "README.md").write_text("# vep-rs\n", encoding="utf-8")
    with pytest.raises(SystemExit) as excinfo:
        render.build(tmp_path)
    assert excinfo.value.code == "ERROR: [render_plugin_wall_time] README.md has 0 '## Current release: vX.Y.Z' headings; one is read"


# This tree


def committed_record():
    version = render.current_release(ROOT / "README.md")
    found = render.release_record(ROOT, version)
    assert found is not None, f"no plugin wall-time record up to v{version}"
    return found


def test_the_committed_plugin_results_page_is_the_page_its_record_gives():
    page, _ = render.build(ROOT)
    assert (ROOT / render.PAGE).read_text(encoding="utf-8") == page


def test_the_committed_section_passes_the_website_s_limits(tmp_path):
    section = between_the_markers((ROOT / render.PAGE).read_text(encoding="utf-8"))
    status, output = website_check(tmp_path, section)
    assert status == 0 and "Gate: PASS" in output, output


def half_up(value: Fraction, places: int) -> int:
    """`value` in units of ten to the minus `places`, rounded half up in whole-number arithmetic."""
    return (value * 10**places * 2 + 1) // 2


def seconds_text(value: Fraction) -> str:
    hundredths = half_up(value, 2)
    return f"{hundredths // 100:,}.{hundredths % 100:02d}"


def ratio_text(slower: Fraction, faster: Fraction) -> str:
    tenths = half_up(slower / faster, 1)
    return f"{tenths // 10}.{tenths % 10}x" if tenths < 1000 else f"{half_up(slower / faster, 0):,}x"


def test_the_committed_section_prints_each_figure_and_ratio_the_record_s_unrounded_medians_give():
    """Every row of the committed tables, worked again in whole-number arithmetic. A row whose printed figures
    divide to another ratio than its medians shows the medians' ratio."""
    name, data = committed_record()
    found = tables(between_the_markers((ROOT / render.PAGE).read_text(encoding="utf-8")))
    header = ["Plugin", "vep-rs (s)", f"Ensembl VEP {data['engines']['ensembl-vep']['version']} (s)", "Times faster"]
    assemblies = list(dict.fromkeys(cell["assembly"] for cell in data["cells"]))
    headings = [f"{render.ARCH_LABELS[arch['arch']]} ({arch['instance_type']})" for arch in data["arches"]]
    assert list(found) == [(heading, assembly) for heading in headings for assembly in assemblies]
    for arch, heading in zip(data["arches"], headings):
        for assembly in assemblies:
            rows = found[(heading, assembly)]
            cells = [cell for cell in data["cells"] if cell["assembly"] == assembly]
            assert rows[:2] == [header, ["---"] * 4] and len(rows) == 2 + len(cells), (heading, assembly)
            for row, cell in zip(rows[2:], cells):
                vep_rs, ensembl = (Fraction(statistics.median(render.cell_runs(cell, arch["arch"], engine, name)))
                                   for engine in ("vep-rs", "ensembl-vep"))
                assert row == [render.row_label(cell), seconds_text(vep_rs), seconds_text(ensembl), ratio_text(ensembl, vep_rs)], (heading, assembly)


def measured_sha256(release, arch):
    """The sha256 of the binary a release record measured on `arch`. A record measured at a commit other than
    its `source_commit` states it under `binary_proof`: where the proof holds `builds`, as the digest of the
    build that `measured_builds` names for the architecture, whose binary the proof must call `measured`, and
    otherwise under the architecture's `measured`. A record measured at `source_commit` holds no such entry,
    and states the digest of the binary the plugin gate ran, which it marks as the measured build."""
    proof = release["binary_proof"]
    if proof.get("measured_commit_is_the_pushed_commit"):
        gate = release["plugin_concordance"]["binaries"][arch]
        assert gate["equal_to_measured"]["release"], arch
        return gate["sha256"]
    if "builds" in proof:
        name = release["measured_builds"][arch]["build_name"]
        ours = proof["builds"][arch][name]["ours"]
        assert ours["standing"] == "measured", (arch, name)
        return ours["sha256"]
    return proof[arch]["measured"]["sha256"]


ARCHES = ("arm64", "x86_64")


def proof_by_build(standing="measured"):
    """The parts of a made-up release record whose `binary_proof` holds `builds`: two builds an architecture,
    the one that `measured_builds` names holding a binary of the `standing` given, the other a `built` one."""
    def build(digit, target, standing):
        digests = {"md5": digit * 32, "sha256": digit * 64}
        return {"target_cpu": target, "recipe": f"a made-up recipe for {target}", "training_profile_sha256": None,
                "ours": {"standing": standing, **digests}, "rebuilt": dict(digests), "equal": True}

    return {
        "measured_builds": {"arm64": {"build_name": "second", "target_cpu": "made-up-arm-target"},
                            "x86_64": {"build_name": "first", "target_cpu": "made-up-x86-target"}},
        "binary_proof": {"builds": {
            "arm64": {"first": build("1", "made-up-plain-target", "built"), "second": build("2", "made-up-arm-target", standing)},
            "x86_64": {"first": build("3", "made-up-x86-target", standing), "second": build("4", "made-up-plain-target", "built")},
        }},
    }


def test_the_measured_digest_of_a_proof_by_architecture_is_its_measured_entry():
    release = {"binary_proof": {"recipe": "a made-up recipe"} | {
        arch: {"equal": True, "measured": {"md5": digit * 32, "sha256": digit * 64}, "rebuilt": {"md5": digit * 32, "sha256": digit * 64}}
        for arch, digit in zip(ARCHES, "56")
    }}
    assert [measured_sha256(release, arch) for arch in ARCHES] == ["5" * 64, "6" * 64]


def test_the_measured_digest_of_a_record_measured_at_its_source_commit_is_the_plugin_gates_binary():
    release = {
        "binary_proof": {"measured_commit_is_the_pushed_commit": True},
        "plugin_concordance": {"binaries": {arch: {"equal_to_measured": {"release": True}, "md5": digit * 32, "sha256": digit * 64}
                                            for arch, digit in zip(ARCHES, "78")}},
    }
    assert [measured_sha256(release, arch) for arch in ARCHES] == ["7" * 64, "8" * 64]
    # A gate binary the record does not mark as equal to the measured one gives no digest.
    release["plugin_concordance"]["binaries"]["x86_64"]["equal_to_measured"]["release"] = False
    assert measured_sha256(release, "arm64") == "7" * 64
    with pytest.raises(AssertionError):
        measured_sha256(release, "x86_64")


def test_the_measured_digest_of_a_proof_by_build_is_that_of_the_build_measured_builds_names():
    release = proof_by_build()
    assert [measured_sha256(release, arch) for arch in ARCHES] == ["2" * 64, "3" * 64]
    # The name decides which build is read: the architecture's other build, where `measured_builds` names it and
    # the proof calls its binary `measured`, gives its own digest.
    release["measured_builds"]["arm64"]["build_name"] = "first"
    release["binary_proof"]["builds"]["arm64"]["first"]["ours"]["standing"] = "measured"
    assert measured_sha256(release, "arm64") == "1" * 64
    # A name the proof holds no build under, and a record without `measured_builds`, give no digest.
    release["measured_builds"]["arm64"]["build_name"] = "third"
    with pytest.raises(KeyError):
        measured_sha256(release, "arm64")
    del release["measured_builds"]
    with pytest.raises(KeyError):
        measured_sha256(release, "x86_64")


def test_a_measured_build_whose_binary_the_proof_calls_built_gives_no_digest():
    release = proof_by_build(standing="built")
    for arch in ARCHES:
        with pytest.raises(AssertionError):
            measured_sha256(release, arch)
    # Nor does the other build of an architecture, whose binary the proof calls `built`, where `measured_builds`
    # names it.
    release = proof_by_build()
    release["measured_builds"]["arm64"]["build_name"] = "first"
    assert release["binary_proof"]["builds"]["arm64"]["first"]["ours"]["standing"] == "built"
    with pytest.raises(AssertionError):
        measured_sha256(release, "arm64")
    assert measured_sha256(release, "x86_64") == "3" * 64


def test_the_committed_record_times_the_binaries_and_classes_the_release_record_measured():
    name, data = committed_record()
    releases = [json.loads(path.read_text(encoding="utf-8")) for path in sorted((ROOT / render.RECORDS).glob("*.json"))]
    (release,) = [r for r in releases if isinstance(r, dict) and r.get("record") == "release-addendum" and r.get("release") == data["release"]]
    for arch in data["arches"]:
        (stated,) = [a for a in release["arches"] if a["arch"] == arch["arch"]]
        assert {key: stated[key] for key in ("instance_type", "cpu", "host_vcpu_count", "local_nvme")} == {
            key: arch[key] for key in ("instance_type", "cpu", "host_vcpu_count", "local_nvme")
        }, name
        assert data["engines"]["vep-rs"]["binary_sha256"][arch["arch"]] == measured_sha256(release, arch["arch"]), name
    assert data["engines"]["vep-rs"]["version"] == data["release"]


def support_table():
    """The plugin support table's rows as plugin -> (assemblies, status)."""
    rows = {}
    for line in (ROOT / "docs" / "plugins.md").read_text(encoding="utf-8").splitlines():
        cells = [cell.strip() for cell in line.strip().strip("|").split(" | ")]
        if line.startswith("| ") and len(cells) == 6 and cells[4].startswith(("supported", "not ported")):
            name = re.sub(r"^\[([^\]]+)\]\([^)]*\)$", r"\1", cells[0])
            rows[name] = ([assembly.strip() for assembly in cells[3].split(",")], cells[4])
    return rows


def test_the_committed_record_times_plugins_verified_on_real_data_and_no_other():
    """A plugin whose data cannot be redistributed has another status in the support table, so none is timed."""
    _, data = committed_record()
    table = support_table()
    real = {(plugin, assembly) for plugin, (assemblies, status) in table.items() if status == "supported, verified on real data"
            for assembly in assemblies}
    timed = [(cell["plugin"], cell["assembly"]) for cell in data["cells"] if cell["plugin"] is not None]
    assert len(real) > 30 and len(timed) > 30
    assert len(timed) == len(set(timed))
    assert set(timed) <= real
    assert "TranscriptAnnotator" not in {plugin for plugin, _ in timed}
    assert not {plugin for plugin, _ in timed} & {plugin for plugin, (_, status) in table.items() if "synthetic" in status}


def test_the_committed_record_lists_its_rows_in_the_table_s_order_and_every_run_of_both_engines():
    name, data = committed_record()
    cells = data["cells"]
    keys = [(cell["plugin"] is not None, (cell["plugin"] or "").lower(), cell["hgvs"], cell["assembly"]) for cell in cells]
    assert keys == sorted(keys), name
    assert {(cell["hgvs"], cell["assembly"]) for cell in cells if cell["plugin"] is None} == {
        (hgvs, assembly) for hgvs in (False, True) for assembly in data["datasets"]
    }
    for cell in cells:
        assert cell["output_rows"] > data["datasets"][cell["assembly"]]["variants"], cell
        for arch in data["arches"]:
            for engine in render.ENGINES:
                walls = render.cell_runs(cell, arch["arch"], engine, name)
                assert all(wall > Decimal(0) for wall in walls), cell
                assert cell["hgvs"] == ("--hgvs" in cell["arguments"][engine].split()), cell


def test_the_release_wall_time_runs_time_ensembl_vep_without_its_statistics_report():
    """The section's sentence on `--stats_text` names the flag the release's own wall-time runs pass."""
    script = (ROOT / "scripts" / "concordance" / "run_clone_measurement.sh").read_text(encoding="utf-8")
    assert "--no_headers --no_stats --quiet --force_overwrite" in script
    assert render.STATISTICS_FLAG not in script


EARLIER_VERSION = "1.2.2"
EARLIER_NAME = f"plugin-walltime-v{EARLIER_VERSION}.json"
CLASS_KEYS = ("instance_type", "cpu", "host_vcpu_count", "local_nvme")


def earlier_record():
    """The record of the release before: the same rows, timed for that release."""
    data = record()
    data["release"] = f"v{EARLIER_VERSION}"
    data["engines"]["vep-rs"]["version"] = f"v{EARLIER_VERSION}"
    return data


def carrying_record(engine="ensembl-vep"):
    """A record of the release whose times of one engine are the earlier record's."""
    data = record()
    data["engines"][engine]["carried_from"] = {"release": f"v{EARLIER_VERSION}", "record": EARLIER_NAME, "sha256": "0" * 64}
    return data


def test_a_record_that_carries_an_engine_names_the_release_its_times_were_timed_for(tmp_path):
    path = tree(tmp_path, {RECORD_NAME: carrying_record(), EARLIER_NAME: earlier_record()})
    render.main(["--repo", str(tmp_path)])
    render.main(["--repo", str(tmp_path), "--check"])
    # The Method list's first item gives each engine a machine of its own, and one item more, below the timed
    # span's, names the release the carried times belong to and the record that states them.
    timed_together = "- For a row and architecture both engines ran on one machine: "
    timed_span = "- The timed span is the engine's process alone.\n"
    carried = (
        f"- Ensembl VEP's times are the ones timed for vep-rs {EARLIER_VERSION} on the same rows, inputs and machine classes, which "
        f"[`docs/concordance-provenance/{EARLIER_NAME}`](../concordance-provenance/{EARLIER_NAME}) states.\n"
    )
    assert SECTION.count(timed_together) == SECTION.count(timed_span) == 1
    section = SECTION.replace(timed_together, "- For a row and architecture each engine ran on a machine of its own: ").replace(timed_span, timed_span + carried)
    page = path.read_text(encoding="utf-8")
    assert page == BEFORE + render.BEGIN + "\n" + section + render.END + "\n" + AFTER
    status, output = website_check(tmp_path, between_the_markers(page))
    assert status == 0 and "Gate: PASS" in output, output


def test_the_carried_record_of_an_earlier_release_leaves_the_shown_record_the_release_s_own(tmp_path):
    path = tree(tmp_path, {RECORD_NAME: carrying_record(), EARLIER_NAME: earlier_record()})
    render.main(["--repo", str(tmp_path)])
    text = path.read_text(encoding="utf-8")
    assert f"The engines timed are vep-rs v{VERSION} and Ensembl VEP 999.1." in text and f"vep-rs v{EARLIER_VERSION}" not in text
    assert f"Every timed run is in [`docs/concordance-provenance/{RECORD_NAME}`]" in text


def carried_from(engine="ensembl-vep", **fields):
    def change(data):
        data["engines"][engine]["carried_from"].update(fields)

    return change


def carried_on_both_engines(data):
    data["engines"]["vep-rs"]["carried_from"] = dict(data["engines"]["ensembl-vep"]["carried_from"])


def carried_from_no_object(data):
    data["engines"]["ensembl-vep"]["carried_from"] = EARLIER_NAME


def carried_on_the_release_s_engine(data):
    data["engines"]["vep-rs"]["carried_from"] = data["engines"]["ensembl-vep"].pop("carried_from")


def an_earlier_record_that_carries():
    data = earlier_record()
    data["engines"]["ensembl-vep"]["carried_from"] = {"release": "v1.2.1", "record": "plugin-walltime-v1.2.1.json", "sha256": "0" * 64}
    return data


NOT_THAT_RELEASE_S = (
    f"{RECORD_NAME}: the times of ensembl-vep are carried from docs/concordance-provenance/{EARLIER_NAME}, "
    f"which is not the plugin wall-time record of v{EARLIER_VERSION} in this tree"
)


@pytest.mark.parametrize(
    ("change", "earlier", "message"),
    [
        (carried_from_no_object, earlier_record(), f"{RECORD_NAME}: `carried_from` of ensembl-vep does not name a release vX.Y.Z and a record's file name"),
        (carried_from(release=EARLIER_VERSION), earlier_record(), f"{RECORD_NAME}: `carried_from` of ensembl-vep does not name a release vX.Y.Z and a record's file name"),
        (carried_from(record=f"elsewhere/{EARLIER_NAME}"), earlier_record(),
         f"{RECORD_NAME}: `carried_from` of ensembl-vep does not name a release vX.Y.Z and a record's file name"),
        (carried_on_both_engines, earlier_record(), f"{RECORD_NAME}: both engines carry their times from another record; one engine is timed for the release"),
        (None, None, NOT_THAT_RELEASE_S),
        (None, dict(earlier_record(), release="v1.2.1"), NOT_THAT_RELEASE_S),
        (None, dict(earlier_record(), record="another-kind"), NOT_THAT_RELEASE_S),
        (carried_on_the_release_s_engine, earlier_record(),
         f"{RECORD_NAME}: vep-rs carries its times from another record; the release's own engine is timed for the release"),
        (carried_from(release=f"v{VERSION}", record=RECORD_NAME), earlier_record(),
         f"{RECORD_NAME}: the times of ensembl-vep are carried from the record of v{VERSION}, which is no release before v{VERSION}"),
        (carried_from(release="v1.10.0", record="plugin-walltime-v1.10.0.json"), earlier_record(),
         f"{RECORD_NAME}: the times of ensembl-vep are carried from the record of v1.10.0, which is no release before v{VERSION}"),
        (None, an_earlier_record_that_carries(),
         f"{RECORD_NAME}: the times of ensembl-vep are carried from docs/concordance-provenance/{EARLIER_NAME}, which does not time ensembl-vep itself"),
    ],
    ids=["no-object", "release-not-a-version", "a-path", "both-engines", "no-such-record", "record-of-another-release", "another-kind-of-record",
         "the-release-s-engine", "its-own-release", "a-later-release", "a-record-that-carries"],
)
def test_a_carried_engine_the_section_cannot_name_is_refused(tmp_path, change, earlier, message):
    data = carrying_record()
    if change:
        change(data)
    path = tree(tmp_path, {RECORD_NAME: data} | ({EARLIER_NAME: earlier} if earlier else {}))
    before = path.read_bytes()
    with pytest.raises(SystemExit) as excinfo:
        render.main(["--repo", str(tmp_path)])
    assert excinfo.value.code == f"ERROR: [render_plugin_wall_time] {message}"
    assert path.read_bytes() == before


def carried_differences(data, files):
    """Where a record states its carried engine otherwise than the record it names, one line a difference;
    `files` maps each file name of the records directory to its bytes, and both records' numbers are read as
    `json.loads` reads them. A record that carries no engine gives none."""
    lines = []
    for engine, block in data["engines"].items():
        source = block.get("carried_from")
        if source is None:
            continue
        held = files.get(source["record"])
        if held is None:
            lines.append(f"{source['record']} is no file of the records directory")
            continue
        if hashlib.sha256(held).hexdigest() != source["sha256"]:
            lines.append(f"{source['record']} is not the bytes carried_from.sha256 names")
        earlier = json.loads(held)
        if (earlier.get("record"), earlier.get("release")) != ("plugin-walltime", source["release"]):
            lines.append(f"{source['record']} is not the plugin wall-time record of {source['release']}")
        lines += [f"engines.{engine}.{key}" for key in ("version", "image", "digest") if block.get(key) != earlier["engines"][engine].get(key)]
        classes = {arch["arch"]: {key: arch.get(key) for key in CLASS_KEYS} for arch in earlier["arches"]}
        lines += [f"arches: {arch['arch']}" for arch in data["arches"] if classes.get(arch["arch"]) != {key: arch.get(key) for key in CLASS_KEYS}]
        cells = {(cell["plugin"], cell["hgvs"], cell["assembly"]): cell for cell in earlier["cells"]}
        for cell in data["cells"]:
            key = (cell["plugin"], cell["hgvs"], cell["assembly"])
            before = cells.get(key)
            if before is None:
                lines.append(f"{key}: no cell of {source['record']}")
                continue
            lines += [f"{key}: output_rows" for _ in [0] if cell.get("output_rows") != before.get("output_rows")]
            lines += [f"{key}: arguments" for _ in [0] if cell.get("arguments", {}).get(engine) != before.get("arguments", {}).get(engine)]
            lines += [f"{key}: {arch}" for arch in cell["runs"] if cell["runs"][arch][engine] != before["runs"].get(arch, {}).get(engine)]
    return lines


def as_files(*records):
    """Records as the files of a records directory, each under its release's name, with the first one's digest
    written into every `carried_from` that names it."""
    files = {}
    for data in records:
        for block in data["engines"].values():
            if "carried_from" in block and block["carried_from"]["record"] in files:
                block["carried_from"]["sha256"] = hashlib.sha256(files[block["carried_from"]["record"]]).hexdigest()
        files[f"plugin-walltime-{data['release']}.json"] = json.dumps(data).encode()
    return files


def test_carried_times_equal_to_the_named_record_s_show_no_difference():
    data = carrying_record()
    assert carried_differences(data, as_files(earlier_record(), data)) == []
    assert carried_differences(record(), {}) == []


def test_a_carried_time_class_or_file_that_is_not_the_named_record_s_is_a_difference():
    earlier = earlier_record()
    earlier["cells"][2]["runs"]["x86_64"]["ensembl-vep"]["wall_seconds"] = [1.5]
    earlier["arches"][0]["instance_type"] = "z9.large"
    del earlier["cells"][3]
    data = carrying_record()
    assert carried_differences(data, as_files(earlier, data)) == [
        "arches: arm64", "('First', False, 'GRCh38'): x86_64", f"('Second', True, 'GRCh38'): no cell of {EARLIER_NAME}",
    ]
    assert carried_differences(carrying_record(), {}) == [f"{EARLIER_NAME} is no file of the records directory"]
    assert carried_differences(carrying_record(), {EARLIER_NAME: json.dumps(earlier_record()).encode()}) == [
        f"{EARLIER_NAME} is not the bytes carried_from.sha256 names"
    ]


def test_the_committed_record_s_carried_times_are_the_ones_the_record_it_names_states():
    name, _ = committed_record()
    files = {path.name: path.read_bytes() for path in sorted((ROOT / render.RECORDS).glob("*.json"))}
    assert carried_differences(json.loads(files[name]), files) == [], name
