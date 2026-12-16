---
wp: PR-1337
title: "imposedMotion adds its SP through the Domain (late pattern enforced)"
date: 2026-12-16
pr: "#1337"
files: ["`SRC/modelbuilder/tcl/TclModelBuilder.cpp`", "`SRC/interpreter/OpenSeesPatternCommands.cpp`"]
table: "upstreamable"
---
| `SRC/modelbuilder/tcl/TclModelBuilder.cpp` | `// Ladruno:` `TclCommand_addImposedMotionSP` — **an `imposedMotion` staged after `analyze` was never enforced.** It added its `ImposedMotionSP` with `thePattern->addSP_Constraint(theSP)`, which flags nothing, and the pattern is already in the domain when its `{ }` body runs, so `Domain::addLoadPattern` saw no SPs either (upstream f4af972cd): the constraint handler never re-ran and the dof stayed free (TIMs footing push: ~1e-7 m against a 4e-4 m path, spurious damping reaction). Now `theTclDomain->addSP_Constraint(theSP, loadPatternTag)`, which calls `domainChange()` like the plain `sp` command. Inert for a pattern defined before the first analysis. Gated by `tests/test_imposed_motion_late_pattern.py` + `tests/tcl/imposed_motion_late_pattern.tcl` (fail on eb972efdf) and lint rule `imposed-motion-domain-add`. | [#1337](https://github.com/nmorabowen/OpenSees/pull/1337) |
| `SRC/interpreter/OpenSeesPatternCommands.cpp` | `// Ladruno:` `OPS_ImposedMotionSP` — the same fix on the openseespy / interpreter path: `theDomain->addSP_Constraint(theSP, loadPatternTag)` instead of `thePattern->addSP_Constraint(theSP)`. Gated by the openseespy half of `tests/test_imposed_motion_late_pattern.py` (fails on eb972efdf). | [#1337](https://github.com/nmorabowen/OpenSees/pull/1337) |
