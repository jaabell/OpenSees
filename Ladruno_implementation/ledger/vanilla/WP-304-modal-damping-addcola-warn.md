---
wp: WP-304
title: "modalDamping on a sparse SOE warns once instead of dropping the tangent term silently"
pr: "#1311"
date: 2026-12-15
table: "main"
files: ["`SRC/analysis/integrator/IncrementalIntegrator.cpp`", "`SRC/analysis/integrator/IncrementalIntegrator.h`"]
---
| `SRC/analysis/integrator/IncrementalIntegrator.cpp` | `// Ladruno WP-304`: `addModalDampingMatrix()` now checks `addColA()`. On the first refusal it prints one `opserr` warning per analysis (forces still in the residual, convergence may need extra iterations) and stops building columns nobody takes; `setLinks()` re-arms the warning. Before, every sparse SOE (UmfPack, SparseGEN/SYM, Mumps, Pardiso) dropped the modal C term silently. | #1311 |
| `SRC/analysis/integrator/IncrementalIntegrator.h` | `// Ladruno WP-304`: `ladrunoModalColWarned` flag. | #1311 |
