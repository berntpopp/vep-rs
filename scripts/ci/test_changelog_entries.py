"""Tests for the changelog entry files: the file grammar `parse_entry` reads, the section `assemble`
writes into a changelog, the pull request numbers read from the commits of a scratch repository,
and the command end to end. The last test holds this tree's own entry files, and the example its
`changelog.d/README.md` prints, to the grammar."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
sys.path.insert(0, str(HERE))
import changelog_entries as ce

VALID = "kind: Fixed\narea: Plugins\n\n`--flag` reads the value it is given.\n"
CHANGELOG = (
    "# Changelog\n\nIntro.\n\n## [Unreleased]\n\n### Changed\n\n- Tools\n  - A tool changes. (#1)\n\n"
    "## [0.1.0] - 0000-00-00\n\n### Added\n\n- Plugins\n  - Old. (#0)\n"
)


# --- the file -------------------------------------------------------------------------------------


def test_parse_entry_reads_the_kind_the_area_and_the_line():
    assert ce.parse_entry(VALID) == (
        ce.Entry("Fixed", "Plugins", "`--flag` reads the value it is given."),
        [],
    )
    assert ce.parse_entry("kind: added\n\nA line.\n") == (ce.Entry("Added", None, "A line."), [])
    spaced = "Kind : SECURITY\nArea:  Input formats and records \n\n\n  A line.  \n\n"
    assert ce.parse_entry(spaced)[0] == ce.Entry("Security", "Input formats and records", "A line.")
    # After the blank line the entry may open with a word and a colon.
    breaking = ce.parse_entry("kind: Removed\n\nBreaking: `--flag` is removed.\n")[0]
    assert breaking == ce.Entry("Removed", None, "Breaking: `--flag` is removed.")
    assert ce.parse_entry(f"kind: Fixed\narea: {'x' * ce.AREA_MAX}\n\nA line.\n")[1] == []


@pytest.mark.parametrize(
    "text, problem",
    [
        ("area: Plugins\n\nA line.\n", "no `kind:` line"),
        ("", "no `kind:` line"),
        ("kind: Mended\n\nA line.\n", "names none of Added, Changed, Deprecated, Removed, Fixed, Security"),
        ("kind:\n\nA line.\n", "names none of"),
        ("kind: Fixed\nkind: Added\n\nA line.\n", "two `kind:` lines"),
        ("kind: Fixed\narea:\n\nA line.\n", "names no area"),
        (f"kind: Fixed\narea: {'x' * 61}\n\nA line.\n", "61 characters; at most 60"),
        ("kind: Fixed\nA line.\n", "line 2 is neither a `kind:` nor an `area:` line"),
        ("kind: Fixed\nowner: someone\n\nA line.\n", "line 2 is neither"),
        ("kind: Fixed\nBreaking: a flag is removed.\n", "line 2 is neither"),
        ("A line.\n", "line 1 is neither"),
        ("kind: Fixed\n", "holds no entry"),
        ("kind: Fixed\n\n\n", "holds no entry"),
        ("kind: Fixed\n\nA line.\nAnother line.\n", "holds 2 lines of text"),
        ("kind: Fixed\n\nA line.\n\nAnother line.\n", "holds 2 lines of text"),
        ("kind: Fixed\n\n- A line.\n", "opens with a list marker"),
        ("kind: Fixed\n\n1. A line.\n", "opens with a list marker"),
        ("kind: Fixed\n\nA line. (#12)\n", "ends with a pull request number"),
        ("kind: Fixed\n\nA line (#12).\n", "ends with a pull request number"),
    ],
)
def test_parse_entry_says_what_is_wrong(text, problem):
    entry, problems = ce.parse_entry(text)
    assert entry is None and any(problem in stated for stated in problems), problems


def test_parse_entry_keeps_a_number_inside_the_line_and_never_quotes_the_file():
    inside = ce.parse_entry("kind: Fixed\n\nThe input of (#12) is read on a second pass.\n")
    assert inside[1] == [] and inside[0].line.startswith("The input of (#12)")
    hostile = "kind: @someone\narea: @someone\nowner: @someone\n\n- @someone (#1)\n@someone\n"
    entry, problems = ce.parse_entry(hostile)
    assert entry is None and len(problems) == 3
    assert all("someone" not in stated for stated in problems)


def test_parse_entry_reads_a_file_that_opens_with_a_byte_order_mark():
    entry = ce.Entry("Fixed", "Plugins", "`--flag` reads the value it is given.")
    assert ce.parse_entry("\N{BYTE ORDER MARK}" + VALID) == (entry, [])
    assert ce.parse_entry("\N{BYTE ORDER MARK}" + VALID.replace("\n", "\r\n")) == (entry, [])


def test_is_entry_path_takes_a_markdown_file_directly_in_the_directory():
    for path in ("changelog.d/a-change.md", "changelog.d/127_fix.v2.md"):
        assert ce.is_entry_path(path), path
    for path in (
        "changelog.d/README.md",
        "changelog.d/a.txt",
        "changelog.d/sub/a.md",
        "changelog.d/.hidden.md",
        "changelog.d/a b.md",
        "docs/changelog.d/a.md",
        "CHANGELOG.md",
    ):
        assert not ce.is_entry_path(path), path


# --- the section ----------------------------------------------------------------------------------


def test_assemble_writes_each_entry_under_its_kind_and_its_area():
    entries = [
        (ce.Entry("Changed", "Tools", "Another tool changes."), 7),
        (ce.Entry("Changed", "Plugins", "A plugin changes."), 8),
        (ce.Entry("Changed", None, "Something changes."), 9),
        (ce.Entry("Added", "Plugins", "A plugin arrives."), 10),
        (ce.Entry("Fixed", None, "A flag is read."), 11),
        (ce.Entry("Added", "Plugins", "Another plugin arrives."), 12),
    ]
    assert ce.assemble(CHANGELOG, entries) == (
        "# Changelog\n\nIntro.\n\n## [Unreleased]\n\n"
        "### Added\n\n- Plugins\n  - A plugin arrives. (#10)\n  - Another plugin arrives. (#12)\n\n"
        "### Changed\n\n- Something changes. (#9)\n- Tools\n  - A tool changes. (#1)\n"
        "  - Another tool changes. (#7)\n- Plugins\n  - A plugin changes. (#8)\n\n"
        "### Fixed\n\n- A flag is read. (#11)\n\n"
        "## [0.1.0] - 0000-00-00\n\n### Added\n\n- Plugins\n  - Old. (#0)\n"
    )


def test_assemble_into_an_empty_section_and_into_the_last_section():
    empty = "# Changelog\n\n## [Unreleased]\n\n## [0.1.0] - 0000-00-00\n\n- Old (#0)\n"
    assert ce.assemble(empty, [(ce.Entry("Fixed", "Plugins", "A line."), 3)]) == (
        "# Changelog\n\n## [Unreleased]\n\n### Fixed\n\n- Plugins\n  - A line. (#3)\n\n"
        "## [0.1.0] - 0000-00-00\n\n- Old (#0)\n"
    )
    entry = [(ce.Entry("Fixed", None, "A line."), 3)]
    written = "# Changelog\n\n## [Unreleased]\n\n### Fixed\n\n- A line. (#3)\n"
    assert ce.assemble("# Changelog\n\n## [Unreleased]\n", entry) == written
    assert ce.assemble("# Changelog\n\n## [Unreleased]", entry) == written


def test_assemble_keeps_the_text_the_section_holds():
    """Text before the first kind heading, a heading that is no kind and the blank lines between
    two areas stay; a kind the section lacks takes its place in the order of the kinds."""
    text = (
        "## [Unreleased]\n\nA note before the kinds.\n\n### Notes\n\nFree text.\n\n"
        "### Fixed\n\n- An entry at the margin. (#5)\n- Plugins\n  - One. (#1)\n\n- Tools\n  - Two. (#2)\n\n"
        "## [0.1.0] - 0000-00-00\n"
    )
    entries = [
        (ce.Entry("Fixed", "Plugins", "Three."), 3),
        (ce.Entry("Added", None, "Four."), 4),
        (ce.Entry("Fixed", None, "Six."), 6),
        (ce.Entry("Security", "Tools", "Seven."), 7),
    ]
    assert ce.assemble(text, entries) == (
        "## [Unreleased]\n\nA note before the kinds.\n\n### Notes\n\nFree text.\n\n"
        "### Added\n\n- Four. (#4)\n\n"
        "### Fixed\n\n- An entry at the margin. (#5)\n- Six. (#6)\n- Plugins\n  - One. (#1)\n  - Three. (#3)\n\n"
        "- Tools\n  - Two. (#2)\n\n"
        "### Security\n\n- Tools\n  - Seven. (#7)\n\n"
        "## [0.1.0] - 0000-00-00\n"
    )


def test_assemble_without_entries_leaves_a_changelog_as_it_stands():
    assert ce.assemble(CHANGELOG, []) == CHANGELOG
    tree = (ROOT / ce.CHANGELOG_NAME).read_text(encoding="utf-8")
    assert ce.assemble(tree, []) == tree


def test_assemble_needs_the_unreleased_section():
    with pytest.raises(ce.ChangelogError, match=r"no `## \[Unreleased\]` section"):
        ce.assemble("# Changelog\n\n## [0.1.0] - 0000-00-00\n", [])


def test_named_areas_are_the_margin_bullets_with_a_nested_bullet():
    text = CHANGELOG + "\n### Fixed\n\n- An entry at the margin. (#2)\n- Last\n"
    assert ce.named_areas(text) == {"Tools", "Plugins"}
    assert ce.unreleased_section(CHANGELOG) == (
        "## [Unreleased]\n\n### Changed\n\n- Tools\n  - A tool changes. (#1)"
    )


# --- the command on a scratch repository ----------------------------------------------------------


def git(repo: Path, *args: str) -> str:
    return subprocess.run(
        ["git", "-C", str(repo), *args], capture_output=True, text=True, check=True
    ).stdout


@pytest.fixture
def repo(tmp_path: Path) -> Path:
    repo = tmp_path / "repo"
    repo.mkdir()
    git(repo, "init", "-q", "-b", "main")
    git(repo, "config", "user.email", "dev@example.com")
    git(repo, "config", "user.name", "Dev")
    (repo / ce.CHANGELOG_NAME).write_text(CHANGELOG)
    (repo / ce.ENTRY_DIR).mkdir()
    (repo / ce.ENTRY_DIR / ce.README_NAME).write_text("# Changelog entries\n")
    git(repo, "add", "-A")
    git(repo, "commit", "-q", "-m", "Base")
    return repo


def add_entry(repo: Path, name: str, text: str, subject: str) -> None:
    (repo / ce.ENTRY_DIR / name).write_text(text)
    git(repo, "add", "-A")
    git(repo, "commit", "-q", "-m", subject)


def run(repo: Path, *args: str) -> int:
    return ce.main(["--repo-dir", str(repo), *args])


def test_the_number_is_the_one_that_ends_the_subject_of_the_commit_that_added_the_file(repo, capsys):
    add_entry(repo, "one.md", "kind: Fixed\narea: Plugins\n\nOne is read.\n", "Read one (#12)")
    add_entry(repo, "two.md", "kind: Added\n\nTwo arrives.\n", "Add two (#13)")
    # A later commit rewords the entry under another number: the adding commit's stands.
    (repo / ce.ENTRY_DIR / "one.md").write_text("kind: Fixed\narea: Plugins\n\nOne is read whole.\n")
    git(repo, "commit", "-q", "-a", "-m", "Reword one (#14)")
    assert ce.adding_subject(repo, "changelog.d/one.md") == "Read one (#12)"
    assert run(repo) == 0
    assert (repo / ce.CHANGELOG_NAME).read_text() == (
        "# Changelog\n\nIntro.\n\n## [Unreleased]\n\n"
        "### Added\n\n- Two arrives. (#13)\n\n"
        "### Changed\n\n- Tools\n  - A tool changes. (#1)\n\n"
        "### Fixed\n\n- Plugins\n  - One is read whole. (#12)\n\n"
        "## [0.1.0] - 0000-00-00\n\n### Added\n\n- Plugins\n  - Old. (#0)\n"
    )
    assert sorted(path.name for path in (repo / ce.ENTRY_DIR).iterdir()) == [ce.README_NAME]
    captured = capsys.readouterr()
    assert "2 entries written under `## [Unreleased]`" in captured.out
    assert "2 entry files deleted" in captured.out and captured.err == ""
    assert run(repo) == 0
    assert "holds no entry file; nothing to assemble" in capsys.readouterr().out


def test_an_entry_without_a_number_takes_a_given_one_or_stops_the_run(repo, capsys):
    add_entry(repo, "one.md", "kind: Fixed\n\nOne is read.\n", "Read one")
    # A file no commit holds has no adding commit.
    (repo / ce.ENTRY_DIR / "two.md").write_text("kind: Added\narea: A new area\n\nTwo arrives.\n")
    before = (repo / ce.CHANGELOG_NAME).read_text()
    assert run(repo) == 1
    err = capsys.readouterr().err
    assert (
        "ERROR: [changelog] changelog.d/one.md: the commit that added the file names no pull "
        "request in its subject; pass --number one.md=<N> or --pull-request <N>"
    ) in err
    assert "ERROR: [changelog] changelog.d/two.md: " in err
    assert (repo / ce.CHANGELOG_NAME).read_text() == before
    assert (repo / ce.ENTRY_DIR / "one.md").is_file()
    assert run(repo, "--pull-request", "20", "--number", "changelog.d/two.md=21") == 0
    text = (repo / ce.CHANGELOG_NAME).read_text()
    assert "- One is read. (#20)\n" in text and "- A new area\n  - Two arrives. (#21)\n" in text
    assert "changelog: no section names the area `A new area`" in capsys.readouterr().err


def test_a_given_number_outranks_the_subject_s_and_the_fallback(repo):
    add_entry(repo, "one.md", "kind: Fixed\n\nOne is read.\n", "Read one (#12)")
    add_entry(repo, "two.md", "kind: Fixed\n\nTwo is read.\n", "Read two (#13)")
    assert run(repo, "--number", "one.md=30", "--pull-request", "40") == 0
    text = (repo / ce.CHANGELOG_NAME).read_text()
    assert "- One is read. (#30)\n- Two is read. (#13)\n" in text


def test_dry_run_prints_the_section_and_changes_nothing(repo, capsys):
    add_entry(repo, "one.md", "kind: Fixed\n\nOne is read.\n", "Read one (#12)")
    before = (repo / ce.CHANGELOG_NAME).read_text()
    assert run(repo, "--dry-run") == 0
    assert capsys.readouterr().out == (
        "## [Unreleased]\n\n### Changed\n\n- Tools\n  - A tool changes. (#1)\n\n"
        "### Fixed\n\n- One is read. (#12)\n"
    )
    assert (repo / ce.CHANGELOG_NAME).read_text() == before
    assert (repo / ce.ENTRY_DIR / "one.md").is_file()


def test_a_file_that_does_not_parse_or_is_no_entry_file_stops_the_run(repo, capsys):
    add_entry(repo, "good.md", VALID, "Good (#2)")
    add_entry(repo, "bad.md", "kind: Mended\n\nA line.\n", "Bad (#3)")
    (repo / ce.ENTRY_DIR / "notes.txt").write_text("x\n")
    (repo / ce.ENTRY_DIR / "sub.md").mkdir()
    (repo / ce.ENTRY_DIR / "latin.md").write_bytes(b"kind: Fixed\n\nA na\xefve line.\n")
    before = (repo / ce.CHANGELOG_NAME).read_text()
    assert run(repo) == 1
    err = capsys.readouterr().err
    assert "ERROR: [changelog] changelog.d/bad.md: the `kind:` line names none of" in err
    assert "ERROR: [changelog] changelog.d/latin.md: the file is not UTF-8 text" in err
    assert "ERROR: [changelog] changelog.d/notes.txt: not an entry file" in err
    assert "ERROR: [changelog] changelog.d/sub.md: not an entry file" in err
    assert "good.md" not in err
    assert (repo / ce.CHANGELOG_NAME).read_text() == before
    assert (repo / ce.ENTRY_DIR / "good.md").is_file()


def test_usage_and_environment_errors_exit_two(repo, tmp_path, capsys):
    assert run(repo, "--number", "missing.md=3") == 2
    assert "holds no entry file of that name" in capsys.readouterr().err
    add_entry(repo, "one.md", VALID, "One (#1)")
    for value in ("one.md=x", "one.md=0", "one.md"):
        assert run(repo, "--number", value) == 2
        assert "write <file name>=<pull request number>" in capsys.readouterr().err
    for value in ("0", "-3"):
        assert run(repo, "--pull-request", value) == 2
        assert "write a pull request number" in capsys.readouterr().err
    (repo / ce.CHANGELOG_NAME).write_text("# Changelog\n")
    assert run(repo) == 2
    assert "no `## [Unreleased]` section" in capsys.readouterr().err
    (repo / ce.CHANGELOG_NAME).unlink()
    assert run(repo) == 2
    assert "is not a file" in capsys.readouterr().err
    assert (repo / ce.ENTRY_DIR / "one.md").is_file()
    with pytest.raises(ce.ChangelogError, match="git log did not read"):
        ce.adding_subject(tmp_path / "absent", "changelog.d/one.md")
    assert run(tmp_path / "absent") == 0


def test_a_shallow_checkout_is_refused_where_a_subject_is_read(repo, tmp_path, capsys):
    """The oldest commit of a shallow checkout reads as adding every file it holds, so the number
    of its subject would end every entry; a number given for each file needs no commit."""
    add_entry(repo, "one.md", "kind: Fixed\n\nOne is read.\n", "Read one (#12)")
    add_entry(repo, "two.md", "kind: Added\n\nTwo arrives.\n", "Add two (#13)")
    shallow = tmp_path / "shallow"
    subprocess.run(
        ["git", "clone", "-q", "--depth", "1", repo.as_uri(), str(shallow)], check=True
    )
    assert run(shallow, "--dry-run") == 2
    captured = capsys.readouterr()
    assert "ERROR: [changelog] the checkout is shallow" in captured.err and captured.out == ""
    assert run(shallow, "--dry-run", "--number", "one.md=12", "--number", "two.md=13") == 0
    out = capsys.readouterr().out
    assert "- One is read. (#12)\n" in out and "- Two arrives. (#13)\n" in out


# --- this tree ------------------------------------------------------------------------------------


def test_the_tree_s_entry_files_parse_and_its_readme_prints_an_entry():
    directory = ROOT / ce.ENTRY_DIR
    paths, strays = ce.entry_files(ROOT)
    assert (directory / ce.README_NAME).is_file() and strays == []
    for path in paths:
        entry, problems = ce.parse_entry(path.read_text(encoding="utf-8"))
        assert entry is not None, (path.name, problems)
    readme = (directory / ce.README_NAME).read_text(encoding="utf-8")
    example = readme.split("```text\n", 1)[1].split("```", 1)[0]
    entry, problems = ce.parse_entry(example)
    assert problems == [] and entry is not None
    changelog = (ROOT / ce.CHANGELOG_NAME).read_text(encoding="utf-8")
    assert entry.area in ce.named_areas(changelog)
    assert all(f"`{kind}`" in readme for kind in ce.KINDS)
    assert f"at most {ce.AREA_MAX} characters" in readme
    assert "scripts/ci/changelog_entries.py" in readme
