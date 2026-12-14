---
wp: WP-296
title: "A staged run with ladrunoActivate loses the PARDISO symbolic reuse as soon as anything between stages calls Domain::domainChange (eleLoad, fix, sp, a pattern with SPs, wipeAnalysis)"
pr: "#1286"
date: 2026-12-11
status: "documented (by design; ADR-296 D2)"
---
### Staged analysis refactors symbolically every stage although only `ladrunoActivate` changed
- **Bites:** a print / staged-construction loop that switches elements with `ladrunoActivate`
  (WP-296) and expects PARDISO's METIS ordering + symbolic phase once for the whole run, but
  between stages also adds an `eleLoad`, a `fix`/`sp`/`equalDOF`, a load pattern carrying SP
  constraints, new nodes or elements, or calls `wipeAnalysis`.
- **Why:** each of those calls `Domain::domainChange()` (`Domain::addElementalLoad` always does;
  `addLoadPattern`/`removeLoadPattern` only when the pattern holds SPs). The next `analyze`
  then renumbers, rebuilds the graph and calls `LinearSOE::setSize`, which sets PARDISO's
  `needsSymbolic` (ADR-75). Results stay right; only the reuse is lost. `ladrunoActivate`
  itself, a plain pattern of nodal loads (`pattern` / `remove loadPattern`), `reset` and
  `loadConst` do not mark a change.
- **Do:** carry gravity on the element body force (`stdBrick ... b1 b2 b3`, `LadrunoBrick -b`,
  which an inactive element does not apply) rather than `eleLoad`; move the nozzle load with a
  new nodal pattern per stage; fix all base nodes up front. Check with the profiler:
  `soe.symbolic` calls should be 1 for the run (`tests/test_wp296_element_activation.py::test_g2_symbolic_factorisation_reused`).
