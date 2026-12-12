---
wp: WP-263
title: "A local Newton that steps on the EXACT tangent can diverge where the secant converges: the RC sigma_33 condensation"
date: 2026-11-29
status: "fixed-by WP-263"
pr: "#1181"
---
### PlaneStress / PlateFiber `-dualTangent`: sigma_33 condensation needs more iterations, and once eps33 runs off to ~6e2

- **Bites:** any local Newton inside a material view or an element that steps on the tangent the
  material reports, when that tangent becomes exact. Examples: the RC sigma_33 = 0 condensation,
  the BeamFiber lateral balance, a Concrete3D or SANISAND local solve fed a dual tangent.
- **Seen:** the out-of-family review's random probe (4000 configurations x 16 plane-stress steps,
  production tolerance 1e-10, 25 iterations).
  - Mode 0 converged on every trial. Newton on the dual d22 took 1.28x the evaluations
    (163752 vs 128000).
  - Newton on the dual d22 failed once where mode 0 did not: trial 2851, step 13,
    `-beta -tensStiff`, dt = 0.905. There the exact d22 = -11.04 at s33 = +0.495 (softening).
    The iterate went to eps33 = 4.5e-2, then 5.9e2, and stalled at |s33| = 0.051.
- **Why:** on a softening branch the exact d sigma_33 / d eps_33 can be small or NEGATIVE.
  Newton from the committed eps33 then steps away from the root. The secant W_B C0 is SPD by
  construction, so its Newton cannot step that way.
- **Fix (WP-263, review M1):**
  - The loop moved into the kernel (`condenseSigma33`, arithmetic unchanged) so the g++ oracle
    runs the production algorithm.
  - It steps on the mode-0 d22 for a dual material, then takes one Dual pass at the converged
    eps33 for the tangent it reports. The root is sigma_33 = 0 either way, so eps33, the stress,
    the history and the iteration count are mode 0's bit for bit (64000 trials).
  - The condensed dual tangent equals an FD of the condensed map (659 sampled states, worst
    1.4e-8).
  - Gate: `tests/test_ladrunoRCConcrete_dual_cpp.py::test_plane_stress_condensation_random_sweep`.
    Its break-the-gate leg runs the legacy loop, which fails on the review's state.
- **Rule:** iterate a LOCAL solve on a robust (SPD, secant) slope. Use the exact tangent only for
  the condensation or IFT at the converged point. The answer is the root, not the path.
- **Not changed:** `driveBeamFiber` still starts its Broyden-corrected lateral Newton from the
  reported tangent, with a backtracking line search. No failure is known there.
