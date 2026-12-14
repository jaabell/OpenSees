---
wp: WP-290
title: "WP-290 — CI: a PR that changes only documents skips Zone-A"
pr: "#1274"
date: 2026-12-11
status: "draft"
section: "table"
---
| **WP-290 — CI: documents-only PRs skip Zone-A** — A new `changes` job (`ci/change_scope.py`, self-test `ci/test_change_scope.py`) diffs the PR three-dot and prints `code=false` only when every changed file (renames by both names, deletions included) is Markdown and no file under `tests/` names it in code: in Python only non-docstring string literals count, so the 212 test files that cite an ADR in a docstring do not block, while `232a_mpm_contracts.md` (read by `test_mpm_contracts.py`) does. `zone-a-ubuntu` now `needs: changes` and skips on `code == 'false'`; a skipped required check counts as passing, so ADR and ledger PRs merge on the static gates (seconds) instead of the ~45-min build. It fails toward running Zone-A: any git error or an empty diff gives `code=true`, a failed `changes` job leaves `code` empty, and Zone-A runs unless it reads exactly `false` (`!cancelled()` keeps it running on push / schedule / dispatch, where `changes` is skipped). Checked on real PRs: #1238 (ADR-288, 3 Markdown files) → documents only; #1273 and #1261 (C++) → Zone-A. | CI | — | `.github/workflows/ladruno.yml`, `ci/change_scope.py`, `ci/test_change_scope.py` | draft | #1274 |
