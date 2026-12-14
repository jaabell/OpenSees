---
wp: PR-1230
title: "3D faceted NTS had no edge/vertex ownership"
date: 2026-12-07
---
### 3D NTS contact Newton 2-cycles, or carries 2x/4x/0x force, when slave nodes sit on master facet edges or corners

Until #1227 the 3D NTS handler built one stateless adapter per (slave, candidate facet), and each one
gated itself on its OWN in-bounds test (`inBounds`, 1e-9 parametric slack). Nothing coordinated the
adapters of one slave. A slave exactly on a facet edge or vertex, which every matching/flush mesh
produces, was claimed by 0..k facets as deformed-geometry roundoff decided:
- a stable **2× force on a flat shared edge** (P/(2kn) penetration);
- **4× under a concave vertex, 0× at a convex one**, flipping iteration to iteration: a Newton
  2-cycle with a fixed geometric active set. That was 58 rejected attempts / ~50% of CPU in the #1225
  pound deck, and the footing kn 1.5e4 run never finished;
- a lone facet dropping a penetrated corner slave once the facet warped by ~1e-6.

The `-smoothNormal` P2.1 shared-edge mask had the opposite hole: every adjacent facet rejected a
deep vertex slave, so the slave had zero force, converged silently and passed through (#1229).

Fixed by `LadrunoContactProjection::resolveOwner3D` (PR #1230): one owner per slave, the nearest
closest point among in-bounds projections and 5%-of-lref end-caps. Ties go to the committed owner,
then the lowest ordinal. **Nearest first, not lowest-index first**: on a convex ridge the
lowest-index in-bounds facet can be the spurious one (ADR-63 P2.1).
**The cap-owner tiebreak is path state under D3: it is not shipped, and a restarted run can differ
from an uninterrupted one only at an exact cap tie.** Diagnose with `ladrunoNtsOwner contactTag
slaveTag` and with per-iterate `ladrunoContactForce` reads (the `FixedNumIter` replay,
`Ladruno_files/testbed/wp260_contact_cutback/diag1227.py`, study PR #1228).

A residual limit of single-owner NTS: a slave in a steep concave pit is supported by ONE facet at a
time. Restrain it laterally or use the mortar lane.
