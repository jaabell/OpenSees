---
wp: WP-305
title: "Penalty/Lagrange transient on a sparse system: DISCARDED from addA, from the nodal mass block of a diaphragm master"
pr: "#PRNUM"
date: 2026-12-15
status: "fixed-by WP-305"
---
### `constraints Penalty` (or `Lagrange`) + `system Pardiso`/`UmfPack`, transient only: "an element matrix entry has NO slot in the CSR pattern ... DISCARDED"
- **Bites:** a transient run with a `rigidDiaphragm` (or `equalDOF`) master that carries `mass` and
  `fix 0 0 1 1 1 0`, under the Penalty or Lagrange handler. The YOO S2 tower benchmark (esmeralda
  Job 16789, PARDISO pin `23e0f0002`) printed it on every Penalty arm; the gravity stage, the
  Transformation arms and every static run were clean. It reproduced at `49778ba5d`, which
  contains WP-260f2 `5e283f031`, so the mapped-scatter rewrite did not cause it and did not fix it.
- **Why:** the warning names an "element" entry, but the culprit is the nodal DOF_Group block.
  `TransientIntegrator::formTangent` assembles each DOF_Group's full ndf x ndf tangent (mass,
  Rayleigh `alphaM*M`), and `AnalysisModel::getDOFGraph` built its edges from FE IDs only. Under
  Penalty and Lagrange the master's fixed DOFs 3/4/5 stay equations, tied only to single-DOF
  PenaltySP_FEs, while the PenaltyMP_FEs couple DOFs 1, 2 and 6, so (1,3), (2,4), ... had no slot.
  Static integrators assemble no DOF_Group tangent, and Transformation removes the fixed DOFs,
  which is why only the transient Penalty arm warned.
- **Consequence:** with the diagonal `mass` command the dropped entries are exact zeros, so the
  Job 16789 Penalty + PARDISO results are not wrong on this account (the minimal deck matches
  Transformation to about 1e-9). A node mass with off-diagonal terms would have been truncated.
- **Fixed** by WP-305: `getDOFGraph` adds every DOF_Group's own equation pairs to the graph. On an
  older binary, read the warning as harmless only when every element-free node's mass is diagonal.
