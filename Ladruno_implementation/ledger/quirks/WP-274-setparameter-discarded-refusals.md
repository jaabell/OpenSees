---
wp: WP-274
title: "setParameter discards every updateParameter result, runs only with a selector in classic Tcl, and loses the name without one in the DL engines"
pr: "#1207"
date: 2026-11-30
status: "open (fixed for the WP-274 tokens only; the general fix is #1204's follow-up)"
---
### `setParameter -val ... <name>` returns OK although the object refused the value (or although nothing was set at all)

- **Bites:** anyone who relies on `setParameter` to fail when a value is rejected — a runtime
  switch (WP-274), a staged-analysis knob, a DDM parameter edit. Issue #1204 is the same defect on
  the `parameter` / `addToParameter` path.
- **Why (vanilla, three separate holes):**
  - DL `OPS_setParameter` (`SRC/interpreter/OpenSeesParameterCommands.cpp`) and the classic-Tcl
    `setParameter` (`SRC/tcl/commands.cpp`, a SEPARATE implementation: fixing one leaves the other)
    both build a transient `ElementStateParameter`, add and remove it. Its `setDomain` calls
    `Parameter::update` per claiming element and throws the sum away; `setDomain` is `void`. A
    material that returns -1 from `updateParameter` prints its warning and the command returns 0.
    Example: LadrunoUP `setParameter -val -1 -ele 1 perm` prints "perm must be >= 0 ... unchanged"
    and succeeds.
  - DL: with no `-ele`/`-eleRange` the first token is consumed as the selector and dropped, so
    `setParameter -val v name` finds `argv` empty and returns 0 — a silent no-op, not "every element".
  - Classic Tcl: without `-ele*` nothing runs at all (and `setParameter -val v` with nothing after it
    read `argv[argc]`; WP-274 added the `argc` guard).
- **What WP-274 does — its own tokens ONLY** (owner, 2026-11-30): for `dualTangent`,
  `cornerSens`, `corotTangent`, `exactTangent`, both commands call
  `ladruno_tangent_switch::applyElementState` (the same loop, counting claims and refusals) and
  `verdict()`: a refusal fails the command, a token no element claims fails it, and no selector
  reaches every element. Every other name keeps the vanilla path verbatim, so no existing deck
  changes (`tests/test_wp274_runtime_tangent_switch.py::test_non_token_refusal_keeps_vanilla_behaviour`).
- **A refusal is per object:** the elements before the refusing one in the loop are already
  switched. The refusing object keeps its value; the command fails so the script knows.
- **The general fix is #1204's follow-up** (owner's plan): strict everywhere, with "not
  recognised" silent and "recognised but refused" an error, plus an explicit escape (`-lenient`)
  or a warning when some elements accepted. `updateParameter $tag $v` (`OPS_updateParameter`) also
  ignores `Domain::updateParameter`'s return, and the `parameter` command its `addComponent`
  failures.
- **Grep:** `ladruno_tangent_switch::verdict` in `SRC/`.
