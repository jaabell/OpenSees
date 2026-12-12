---
wp: WP-232m
title: "WP-232m: Matrix-free implicit MPM core -- vanilla rows"
date: 2026-12-12
table: "main"
files: ["`SRC/analysis/integrator/Newmark.h`"]
---
| `SRC/analysis/integrator/Newmark.h` | Added inline `ladrunoGetParams(double &g, double &b) const` getter (matching `LoadControl::ladrunoGetIncrement` from WP-232f) so matrix-free implicit MPM adopts the user's Newmark $(\gamma, \beta)$ without silent fallback. | WP-232m (draft) |
