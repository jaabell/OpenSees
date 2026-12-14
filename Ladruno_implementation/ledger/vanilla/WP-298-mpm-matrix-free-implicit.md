---
wp: WP-298
title: "WP-298: Matrix-free Newton-Krylov implicit MPM -- vanilla rows"
date: 2026-12-12
status: "draft"
section: "table"
---
| `SRC/analysis/integrator/Newmark.h` | Added inline `ladrunoGetParams(double &g, double &b) const` getter (matching `LoadControl::ladrunoGetIncrement` from WP-232f) so matrix-free Newton–Krylov implicit MPM adopts the user's Newmark $(\gamma, \beta)$ without silent fallback. | WP-298 (draft) |
