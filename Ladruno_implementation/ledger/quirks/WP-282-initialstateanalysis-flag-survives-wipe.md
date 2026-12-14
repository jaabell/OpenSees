---
wp: WP-282
title: "ops_InitialStateAnalysis survives wipe(): a deck or test that dies between `InitialStateAnalysis on` and `off` makes every later ops.reset() of a guarded material keep its state"
date: 2026-12-09
status: "open, #1255"
pr: "#1237"
---
### `ops_InitialStateAnalysis` survives `wipe()`: a run that dies between `on` and `off` makes every later `ops.reset()` keep the state of a guarded material
- **Bites:** a script, notebook or pytest process that calls `InitialStateAnalysis on` and then fails
  (an exception, a failed `analyze`, a test assertion) before `InitialStateAnalysis off`, and later
  builds another model in the same process. Every material that guards `revertToStart` with the flag
  (DruckerPrager, ManzariDafalias, PM4Sand, LadrunoSANISAND, and LadrunoHS since WP-282) then keeps its
  committed state on `ops.reset()` / `Domain::revertToStart` (and `mpm reset`), silently, and
  `InitialStateAnalysisWrapper` adds its strain offset again.
- **Why:** the flag is the process global `bool ops_InitialStateAnalysis` (`SRC/domain/domain/Domain.cpp:107`),
  written only by `InitialStateParameter::setDomain`. `wipe()` -> `Domain::clearAll()` does not reset it
  (the same family as "`wipe()` does NOT recreate the Domain", ADR-46), so it stays `true` across models.
- **Measured (WP-282, LadrunoHS stdBrick oedometer, gravity then `ops.reset()`):** flag never set: p_p
  69.90 -> 0.1 after the reset (a real revert); `InitialStateAnalysis on`, `wipe()`, new model, gravity,
  reset: p_p stays 69.90; after an explicit `off`: 0.1 again.
- **Related:** the LEGACY entry "`InitialStateAnalysis on|off` (openseespy/interpreter path)
  heap-corrupts" (legacy_seq 178) covers a different way to get the flag stuck (the tag-0 parameter
  collision, fixed by the #568 backport) and the same consequence for `ops.reset()`.
- **Do:** pair every `on` with an `off` in a `try/finally`; a pytest module that uses ISA clears the
  flag in an autouse fixture (`ops.wipe(); ops.InitialStateAnalysis("off")` before and after each test,
  as `tests/test_wp282_hs_initial_state_analysis.py` does). Status: open (vanilla behaviour; a reset in
  `Domain::clearAll()` would be a vanilla edit and an owner decision).
