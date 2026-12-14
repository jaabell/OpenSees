#!/usr/bin/env python3
"""Change scope (WP-290): does a PR need the ~45-min Zone-A build, or does it only change documents?

Prints `code=true` or `code=false` for $GITHUB_OUTPUT (the reasons go to stderr). Zone-A skips when
it reads `code=false`; a job skipped by its `if:` reports "skipped", which branch protection counts
as passing its required check.

  code=false  every file the PR changes (three-dot base...head, renames by both names, deletions
              included) is Markdown (`.md`), and no file under tests/ names any of them. Markdown
              nobody reads cannot change a build or a test result.
  code=true   anything else: a non-Markdown file, a Markdown file a test reads (e.g.
              `232a_mpm_contracts.md`, read by test_mpm_contracts.py), an empty diff, or ANY error
              (git missing, unknown revision, no merge base). The gate fails toward running Zone-A.

The test check is by file name, not by path: a test that builds the path from pieces
(`os.path.join(..., "Ladruno_implementation", "x.md")`) still names `x.md`. In a Python file only
string literals that are not docstrings count (the code that could open a file); a docstring or a
comment that cites an ADR ("Plan/ADR: Ladruno_implementation/31_...md", in 212 test files) cannot
read it. A Python file that does not parse, and every non-Python file, is searched as plain text. Static gates
(ledger, classTag, quirk patterns) run on every PR regardless; this only gates Zone-A.

usage: python ci/change_scope.py --base <rev> --head <rev> [--root <repo>]
"""
from __future__ import annotations

import argparse
import ast
import os
import subprocess
import sys

TEST_DIRS = ("tests",)
TEXT_EXT = (".py", ".tcl", ".txt", ".json", ".yml", ".yaml", ".cfg", ".ini", ".toml", ".bat", ".sh")


def changed_paths(root: str, base: str, head: str) -> list[str]:
    out = subprocess.run(["git", "-C", root, "diff", "--name-status", "-M", f"{base}...{head}"],
                         capture_output=True, text=True, check=True).stdout
    paths: list[str] = []
    for line in out.splitlines():
        parts = line.split("\t")
        paths.extend(p for p in parts[1:] if p)  # R/C lines carry both the old and the new name
    return paths


def names_read_by_tests(root: str, names: set[str]) -> set[str]:
    hits: set[str] = set()
    for d in TEST_DIRS:
        for dirpath, _dirs, files in os.walk(os.path.join(root, d)):
            for f in files:
                if not f.lower().endswith(TEXT_EXT):
                    continue
                try:
                    with open(os.path.join(dirpath, f), encoding="utf-8", errors="replace") as fh:
                        text = fh.read()
                except OSError:
                    continue
                if f.lower().endswith(".py"):
                    text = code_strings(text)
                hits.update(n for n in names if n in text)
    return hits


def code_strings(source: str) -> str:
    """The non-docstring string literals of a Python source, joined; the whole source if it does not parse."""
    try:
        tree = ast.parse(source)
    except (SyntaxError, ValueError):
        return source
    docstrings = set()
    for node in ast.walk(tree):
        if isinstance(node, (ast.Module, ast.ClassDef, ast.FunctionDef, ast.AsyncFunctionDef)) and node.body:
            first = node.body[0]
            if isinstance(first, ast.Expr) and isinstance(first.value, ast.Constant) and isinstance(first.value.value, str):
                docstrings.add(id(first.value))
    return "\n".join(n.value for n in ast.walk(tree)
                     if isinstance(n, ast.Constant) and isinstance(n.value, str) and id(n) not in docstrings)


def scope(root: str, base: str, head: str) -> tuple[bool, str]:
    """(needs_code_ci, reason)."""
    try:
        paths = changed_paths(root, base, head)
    except (OSError, subprocess.CalledProcessError) as e:
        return True, f"cannot diff {base}...{head} ({e}); running Zone-A"
    if not paths:
        return True, "empty diff; running Zone-A"
    other = [p for p in paths if not p.lower().endswith(".md")]
    if other:
        return True, f"{len(other)} non-Markdown file(s), e.g. {other[0]}"
    read = names_read_by_tests(root, {os.path.basename(p) for p in paths})
    if read:
        return True, f"Markdown read by tests/: {', '.join(sorted(read))}"
    return False, f"documents only: {len(paths)} Markdown file(s), none read by tests/"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", required=True)
    ap.add_argument("--head", required=True)
    ap.add_argument("--root", default=".")
    a = ap.parse_args(argv)
    code, why = scope(a.root, a.base, a.head)
    print(f"change scope: {why}", file=sys.stderr)
    print(f"code={'true' if code else 'false'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
