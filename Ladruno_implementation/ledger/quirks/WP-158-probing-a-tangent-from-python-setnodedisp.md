---
wp: WP-158
title: "Probing a tangent from Python: setNodeDisp without -commit RESETS the node's other DOFs, and printA -ret is the TRANSPOSE (WP-158)"
legacy_seq: 541
---
### Probing a tangent from Python: `setNodeDisp` without `-commit` RESETS the node's other DOFs, and `printA -ret` is the TRANSPOSE (WP-158)
- **Bites:** an FD check `setNodeDisp n 1 ux; setNodeDisp n 2 uy; setNodeDisp n 3 uz; printB` evaluates the residual at
  (committed_x, committed_y, uz), not at (ux, uy, uz). `OPS_setNodeDisp` copies `getDisp()` (the COMMITTED vector), sets
  one component and calls `setTrialDisp`, so each call wipes the trial value of the DOFs set before it. R0.7 lost a day
  to a "12 % tangent error" that was this. Separately, `printA -ret` hands back the `Matrix` buffer, which is
  column-major, so `np.array(...).reshape(n, n)` is `Kᵀ`. A symmetric tangent hides it; a non-symmetric one
  (`-consistanttan`, or the parked FD oracle patch) looks wrong by exactly a transpose.
- **Also:** `setNodeDisp` does not `update()` elements, so a zeroLength or brick keeps its last-`update()` force in
  `printB`. Add their exact linear part analytically (or FD only contact DOFs).
- **Workaround/status:** use `setNodeDisp ... -commit` (a node-level commit; the contact Domain path state is untouched)
  and `reshape(n, n).T`. Probes: `contact_prototypes/probe_adr158_mortar_tangent_fd.py`, `probe_adr158_newton.py`.

#### Follow-up (WP-282): `setNodeDisp -commit` then a step under `NormDispIncr` "converges" on a state nobody equilibrated
- **Bites:** emulating a state change by moving nodes (`setNodeDisp n d v -commit` on every DOF, e.g. to zero the
  gravity displacements by hand) and then taking a `LoadControl` step. `-commit` too only sets node displacements
  (no element `update()`, as above and as ADR-97's free-node rig notes), and `LoadControl::newStep` does not update
  the domain either, so the step's FIRST residual comes from the stale trial (the last update, here the gravity
  equilibrium): R = 0, du ~ 0. Newton then updates the domain at the new displacements, and `NormDispIncr` accepts
  at iteration 1 because |du| ~ 3e-16. The step returns rc 0 and commits an unequilibrated state.
- **Measured (G02 spec probe, WP-282):** LadrunoHS stdBrick oedometer under 100 kPa, every displacement set to 0
  with `-commit`, hold step `LoadControl 0`: rc 0, syy -0.1 kPa (the tension apex at zero strain), uy 6e-17.
  The same hold under `NormUnbalance` iterates (8 Newton iterations) and re-settles to the gravity displacement.
- **Do:** use `NormUnbalance` for the step after `setNodeDisp -commit` (Newton forms the residual after its update
  and before the test, so it sees the real unbalance; `EnergyIncr` multiplies it by the ~0 du and can be fooled too),
  or a command that updates the domain (`InitialStateAnalysis off` and `ops.reset()` end with `Domain::update`).
