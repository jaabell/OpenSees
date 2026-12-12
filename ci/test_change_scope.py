"""Self-test of ci/change_scope.py (WP-290) on throwaway git repos: it may say "documents only"
only for Markdown no test reads, and it must fail toward running Zone-A."""
from __future__ import annotations

import os
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import change_scope as cs  # noqa: E402


def _git(root, *args):
    subprocess.run(["git", "-C", str(root), *args], check=True, capture_output=True)


def _repo(tmp_path):
    root = tmp_path / "r"
    (root / "tests").mkdir(parents=True)
    (root / "docs").mkdir()
    (root / "src").mkdir()
    (root / "tests" / "test_x.py").write_text('"""See docs/adr.md."""\n# also docs/adr.md\nDOC = "contracts.md"\n')
    (root / "tests" / "helper.py").write_text('def f():\n    """Reads nothing: notes.md."""\n    return ("docs", "joined.md")\n')
    (root / "docs" / "adr.md").write_text("adr\n")
    (root / "docs" / "contracts.md").write_text("contract\n")
    (root / "docs" / "joined.md").write_text("joined\n")
    (root / "docs" / "notes.md").write_text("notes\n")
    (root / "src" / "a.cpp").write_text("int a;\n")
    _git(root, "init", "-q", "-b", "main")
    _git(root, "-c", "user.name=t", "-c", "user.email=t@t", "add", "-A")
    _git(root, "-c", "user.name=t", "-c", "user.email=t@t", "commit", "-qm", "base")
    _git(root, "checkout", "-qb", "pr")
    return root


def _commit(root, edit):
    edit(root)
    _git(root, "-c", "user.name=t", "-c", "user.email=t@t", "add", "-A")
    _git(root, "-c", "user.name=t", "-c", "user.email=t@t", "commit", "-qm", "pr")
    return cs.scope(str(root), "main", "pr")


def test_markdown_no_test_reads_is_documents_only(tmp_path):
    root = _repo(tmp_path)
    code, why = _commit(root, lambda r: ((r / "docs" / "adr.md").write_text("adr v2\n"),
                                         (r / "docs" / "new.md").write_text("new\n")))
    assert code is False, why


def test_docstrings_and_comments_do_not_count_but_code_strings_do(tmp_path):
    root = _repo(tmp_path)
    code, why = _commit(root, lambda r: ((r / "docs" / "adr.md").write_text("v2\n"),
                                         (r / "docs" / "notes.md").write_text("v2\n")))
    assert code is False, why  # adr.md only in a module docstring and a comment, notes.md in a function docstring
    code, why = _commit(root, lambda r: (r / "docs" / "joined.md").write_text("v2\n"))
    assert code is True and "joined.md" in why  # a path piece in code


def test_unparsable_python_is_searched_as_text(tmp_path):
    root = _repo(tmp_path)
    code, why = _commit(root, lambda r: ((r / "tests" / "broken.py").write_text("def (:\n  'adr.md'\n"),
                                         (r / "docs" / "adr.md").write_text("v2\n")))
    assert code is True, why  # broken.py is not Markdown anyway, so check the helper directly too
    assert "adr.md" in cs.code_strings("def (:\n  'adr.md'\n")


def test_any_non_markdown_file_runs_zone_a(tmp_path):
    root = _repo(tmp_path)
    code, why = _commit(root, lambda r: ((r / "docs" / "adr.md").write_text("v2\n"),
                                         (r / "src" / "a.cpp").write_text("int b;\n")))
    assert code is True and "non-Markdown" in why


def test_markdown_a_test_names_runs_zone_a(tmp_path):
    root = _repo(tmp_path)
    code, why = _commit(root, lambda r: (r / "docs" / "contracts.md").write_text("v2\n"))
    assert code is True and "contracts.md" in why


def test_rename_counts_both_names(tmp_path):
    root = _repo(tmp_path)
    code, why = _commit(root, lambda r: (r / "src" / "a.cpp").rename(r / "src" / "a.md"))
    assert code is True, why  # the old name a.cpp is not Markdown


def test_deleting_markdown_a_test_reads_runs_zone_a(tmp_path):
    root = _repo(tmp_path)
    code, why = _commit(root, lambda r: (r / "docs" / "contracts.md").unlink())
    assert code is True, why


def test_errors_and_empty_diffs_fail_toward_zone_a(tmp_path):
    root = _repo(tmp_path)
    assert cs.scope(str(root), "main", "pr")[0] is True  # empty diff
    assert cs.scope(str(root), "no-such-rev", "pr")[0] is True
    assert cs.scope(str(tmp_path / "missing"), "main", "pr")[0] is True


def test_main_prints_a_github_output_line(tmp_path, capsys):
    root = _repo(tmp_path)
    _commit(root, lambda r: (r / "docs" / "adr.md").write_text("v2\n"))
    assert cs.main(["--base", "main", "--head", "pr", "--root", str(root)]) == 0
    assert capsys.readouterr().out.strip() == "code=false"
