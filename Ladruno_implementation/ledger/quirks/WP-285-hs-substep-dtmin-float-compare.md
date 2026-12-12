---
wp: WP-285
title: "An adaptive substepper that compares the realized substep with its minimum by plain <= can reject the same minimum step forever: (T + dT_min) - T rounds to just above dT_min"
date: 2026-12-10
status: "open (rule; designed out of LadrunoHS -substep in WP-285 G14; -substep open items #1266)"
---
### An adaptive substepper that tests `h <= dT_min` on the realized step can reject the same minimum step forever
- **Bites:** any local-error-controlled substepping loop (Sloan-type modified Euler, RK pairs)
  that forces acceptance once the substep has shrunk to its minimum and tests that with the
  REALIZED step `h = Tb - T`, where `Tb = T + dT` (or `min(1, T + dT)`). In floating point
  `(T + dT_min) - T` is not `dT_min`: for T of order 0.1-1 it rounds a few ulp above or below.
  When it lands above, `h <= dT_min` is false, the substep is rejected again, the next proposal
  is clamped back to `dT_min`, and the loop repeats the identical rejection with no end. The
  material call never returns (a hang, not a refusal), at one Gauss point, inside Newton.
- **How it showed up:** the WP-285 G14 prototype of `-substep` (scratch `g14_proto.cpp`)
  looped forever in the stress-free cohesionless sand oedometer, where the error stays above tol
  down to the minimum step near the apex.
- **What is right:** compare with a relative slack, `h <= dT_min (1 + 1e-9)` (the realized step
  differs from `dT_min` by a few ulp, far below 1e-9), and cap the attempts (LadrunoHS: 16384,
  four times the 4096 minimum substeps of one increment) with a refusal (`REGIME_REFUSED`, the
  element cuts the step) rather than an endless loop. A refused pass at the minimum refuses too,
  and so does a substep that still fails its error test there: never force-accept it (the
  bounded-work rule of the material guide). The first G14 commit force-accepted and counted it;
  the WP-285 review made it a refusal (`substepStats` slot 2 = 1). The slack still matters: the
  loop must REACH the minimum to refuse.
  `return_map_3d_comp_substep` (`LadrunoHSKernel.h`) does both; kernel_check exit 29 feeds wild
  increments (|deps| = 4.99, just under the map's guard at 5) and bounds attempts and wall clock.
- **Generalises to:** every "accept at the floor" test on a quantity computed by subtraction
  (step sizes, arc lengths, pseudo-times): compare against the floor with a relative tolerance,
  and give every adaptive loop a hard iteration cap that fails closed.
