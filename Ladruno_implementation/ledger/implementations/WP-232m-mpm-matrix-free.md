---
wp: WP-232m
title: "WP-232m: Matrix-free implicit MPM core (opensees-NeDO Phase 1)"
date: 2026-12-12
status: "draft"
section: "table"
---
| **WP-232m — Matrix-free implicit MPM core (opensees-NeDO Phase 1)** (`LadrunoMPMMatrixFree.h`, `Engine::advanceMatrixFree`). Opt-in matrix-free implicit MPM solver (`mpm mode implicit\|quasiStatic -matrixFree`, `mpm solver direct\|matrixFree [-tol] [-maxIter] [-krylov] [-restarts] [-newmark g b] [-openmp 0\|1]`, `mpm info matrixFree\|mfNewtonIters\|mfKrylovIters\|mfResEvals\|mfNonMonotone`, `mpm debug trialStateless`) solving exact Mode-A single-phase implicit equations without assembling $81\times 81$ (`bspline2`) or $192\times 192$ (`bspline3`) particle tangents or sparse LU graphs. Uses $O(P)$ P2G elastic diagonal scaling $D_a$, Inexact Newton (Eisenstat-Walker) + restarted right-preconditioned GMRES(m), clean final trial evaluation before commit, and Mode-A batched G2P. Refuses FE-coupled, two-phase, plate, traction, `betaK != 0`, non-Newmark transient integrators, and `gridvel`/`fix` conflicts cleanly. Default Mode A is untouched. | MPM core + host extension | **none — no new classes** | `SRC/domain/pattern/ladrunoMPM/{LadrunoMPMMatrixFree.h,LadrunoMPMCore.h,LadrunoMPMPattern.h,LadrunoMPMPattern.cpp,LadrunoMPMImplicit.cpp,OPS_LadrunoMPM.cpp,CMakeLists.txt}`, `SRC/analysis/integrator/Newmark.h`, `tests/{mpm_matrixfree_core_check.cpp,test_ladruno_mpm_matrixfree.py}` | draft | — |
