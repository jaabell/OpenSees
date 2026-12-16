---
wp: PR-1337
title: "imposedMotion in a pattern staged after analyze left the dof free (no domainChange)"
pr: "#1337"
date: 2026-12-16
---
### imposedMotion in a pattern staged after analyze left the dof free (no domainChange)

- **Bites:** a `pattern MultipleSupport { groundMotion ...; imposedMotion ... }`
  added after an `analyze`, without `wipeAnalysis`. The node does not follow
  the ground motion (TIMs drainage-law footing push, 2026-12-16: ~1e-7 m
  against a 4e-4 m path, and a spurious −1 865 kN damping reaction, because
  `ImposedMotionSP::applyConstraint` still writes vel/accel onto the free node).
  No warning. `-other` (`ImposedMotionSP1`) is just as dead.
- **Cause:** the `pattern` command adds the pattern to the domain BEFORE its
  body runs, so `Domain::addLoadPattern` counts zero SPs and skips
  `domainChange()` (upstream f4af972cd); `imposedMotion` then called
  `LoadPattern::addSP_Constraint`, which flags nothing. The constraint handler
  is never re-run. A plain `sp` was fine: it goes through
  `Domain::addSP_Constraint(sp, patternTag)`, which calls `domainChange()`.
- **Fixed (#1337):** both `imposedMotion` commands (classic Tcl and
  interpreter) add through `Domain::addSP_Constraint(sp, patternTag)`. Lint
  rule `imposed-motion-domain-add` keeps it that way; any NEW command that
  adds an SP to a pattern after the pattern is in the domain must do the same.
- **Engines built before #1337:** add an explicit `domainChange` (Tcl) after
  the pattern, or `wipeAnalysis` and rebuild the analysis.
