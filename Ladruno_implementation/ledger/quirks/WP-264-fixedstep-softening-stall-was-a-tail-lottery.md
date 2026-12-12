---
wp: WP-264
title: "Concrete3D's \"fixed-step implicit stalls at the softening limit point\" test was a round-off lottery in the fully-cracked tail"
pr: "#1175"
date: 2026-11-29
status: "fixed-by WP-264"
---
### A 1e-8 tangent change turns "fixed-step implicit stalls (< 150 of 300 steps)" into 300 of 300 on Ubuntu: the stall was never a limit point

- **Bites:** anyone who reads a steps-converged count as physics on a single Concrete3D element under plain
  `DisplacementControl` with no step-cutting. The old `test_explicit_completes_where_fixedstep_implicit_stalls`
  (steep softening, lch = 50) asserted that fixed-step implicit converges fewer than 150 of 300 steps. WP-264's dual
  driver gradients move the tangent by about 1e-8, and Zone-A then read 300 of 300 steps.
- **Why:** a homogeneous cube under displacement control is under strain control, and strain control has no
  snap-back. There is no limit point to stall at. Measured step by step with `ops.testIter`:
  - **pre-WP engine (FD drivers, MSVC):** 72 steps, every one in 1–3 Newton iterations, σ_xx down to 8e-5 with
    ω_t = 1 − 1e-6. Step 73 fails on a stagnating Newton (norm about 2.6e-5 for 200 iterations).
  - **WP-264 engine, MSVC:** the same curve to 7 digits; 79 steps, failing the same way.
  - **WP-264 engine, glibc:** all 300 steps.

  The first-softening return map converges in every case; no step needs more than 3 iterations. The implicit
  curve matches the explicit one to 0.04 MPa (1.3 % of ft). Where the run ends is decided by round-off in the tail,
  where the damaged stiffness is floored (ω_t → 1). So the exact tangent did not make the local return map more
  robust (D1's question): it never failed here. The exact tangent only moved the lottery's outcome. The comments of
  earlier fixes also read the count as physics: 73 steps; 300 steps blamed on a wrong chain tangent; 7 steps.
- **Fix (WP-264):** renamed to `test_explicit_completes_and_fixedstep_implicit_tracks_steep_softening`. It asserts
  three things, and not where the implicit run stops:
  - the explicit run completes;
  - the implicit run reaches the open crack (σ ≤ 1e-2 ft, ω_t ≥ 0.9999) with at most 5 Newton iterations per step;
  - it matches the explicit curve within 0.05 ft.

  It passes on both the pre- and post-WP MSVC engines. A real snap-back contrast needs a non-homogeneous deck, for
  example a localizing bar with an elastic remainder.
- **Scope of "stress bit-identical" (WP-264):** it holds per material call for a given strain: the replay's C and F
  records, and `concrete3d_dual_check` T1a/T2. A global Newton analysis iterates on the tangent, so its converged
  states move within the convergence tolerance. The same holds for the plane-stress σ₂₂ condensation (the replay's R
  records). The lateral stresses of this cube differ at 1e-15 to 1e-10, and σ_xx agrees to 7 digits.
- **Why the Windows battery missed it:** the test passed there. It was in the battery, and on MSVC the run still
  ends early (79 steps < 150). Only glibc's round-off carried it through the tail.
