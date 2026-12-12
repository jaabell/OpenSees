---
wp: WP-270
title: "The contact closest-point projection iterates with a Gauss-Newton matrix: its IFT step needs the d.x_xi-eta term"
pr: "#1188"
date: 2026-11-29
status: "resolved in WP-270"
---
### The contact closest-point projection iterates with a Gauss-Newton matrix: an implicit-function step with that matrix gives the wrong dξ on a warped master

- **Bites:** anyone who pushes a dual number (or writes an analytic dξ/dx) through
  `LadrunoContactProjection::project` and its copies. The loop solves R_a = (x_s − x̄)·g_a = 0
  with K_ab = g_a·g_b, which drops the curvature term: the exact Jacobian is
  ∂R_a/∂ξ_b = −(K_ab − H_ab), H₁₂ = H₂₁ = d·x,ξη = d·¼(X₀ − X₁ + X₂ − X₃) (bilinear quad;
  0 for a tri). The rule-4 IFT step `c = R/dR` with dR = K is exact only where H = 0 in value:
  a flat master (d is along n, x,ξη in-plane) or zero gap.
- **Why it matters:** on a warped quad master with a gap the derivative is wrong by O(gap·warp/L²);
  the value is still right (Gauss-Newton converges, linearly, to the same root, and tolP 1e-8 /
  tolR 1e-12 bound it).
- **Workaround/status:** `LadrunoMortarKernel::projectT` (WP-270) takes its IFT step with
  A = K − H in value. The check's warped-master state passes at 8.3e-12 and dξ_m at ≤ 4.7e-9
  (the FD of the 1e-12-converged double projection is the noise there, not the dual).
