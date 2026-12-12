---
wp: WP-278
title: "A failed and reverted step is not invisible to the next step: with the state bit-identical, the retry still takes a different Newton path"
date: 2026-12-04
status: "open"
---
### After a failed step and `revertToLastCommit`, the retried step does not repeat the history it would have had, even though every stress, strain and displacement is bit-identical
- **Bites:** any test or driver that assumes a failed and reverted step leaves no trace, e.g.
  "cut the step, retry it, and expect the uncut run's numbers". Measured by the orchestrator on
  the WP-278 review's staged strip footing (tests/test_wp278_sanisand_safe_step.py), 2026-12-04,
  with probes `wp278_safe/probe.py` and `probe2.py`:
  - after one failed step (a single Newton iteration), every stress, strain, back-stress and
    nodal displacement (9,333 values) is bit-identical to before the step;
  - yet the retried push step 1 under `-dualTangent off` converges in 2 iterations instead of 3,
    to a settlement that differs in the last digits;
  - the same on the pre-WP-278 engine `85fa150b4`: not introduced by WP-278.
- **Likely cause (NOT proven):** the first Newton iteration of a step uses the tangent the
  materials kept from their LAST trial update. Without the cut that is the converged trial of
  the previous step (here the hold); with the cut it is the zero-increment state determination
  that `Domain::revertToLastCommit` pushes through every point. Same state, different stored
  tangent, different first iterate.
- **Why it mattered for WP-278:** on that deck the dual tangent is on an edge in its first steps.
  Without a cut the default passes 6 of 6 steps. After a cut, the safe step passes and the
  dual's step 2 then FAILS, while `off` passes 6 of 6 and an explicit `on` passes 6 of 6 there.
  So in mode 2 a failed step re-opens the safe step at every point whose reverted trial was
  real, and the retry runs on `off`'s tangent (quirk WP-278-sanisand-default-tangent-is-dual).
  "Failed" is told by a flag the analysis sets around its failure-branch reverts, because
  drivers also revert by design every step.
- **Rule:** do not pin "cut then retry == uncut" bit for bit, and do not read a pass or fail
  after a cut as a property of the tangent alone.
