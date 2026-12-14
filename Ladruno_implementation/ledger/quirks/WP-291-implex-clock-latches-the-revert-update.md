---
wp: WP-291
title: "An IMPL-EX step clock that reopens in revertToLastCommit latches dt = 0: Domain::revertToLastCommit updates the reverted state with dT = 0, so the retried step runs with no step ratio"
date: 2026-12-11
status: "open (designed out of LadrunoHS -implexClock pseudo in WP-291; the four WP-217 users keep it, follow-up #1276)"
pr: "#1275"
---
### A cut-back under `-implexDt pseudo` / `-implexClock pseudo` gives the retried step f = 1 instead of the step ratio
- **Bites:** a material whose IMPL-EX extrapolation factor is latched from `ops_Dt` at the first
  trial of a step and reopened in `revertToLastCommit` (the WP-217 `LadrunoImplexClock` pattern:
  `LadrunoCohesiveHinge`, `LadrunoCohesiveHingeBiaxial`, `ModIMKPeakOriented`, `Bilin` with
  `-implexDt pseudo`; LadrunoHS `-implexClock pseudo` before its guard), whenever the analysis
  reverts a failed step and retries it with another step size.
- **Why:** `Domain::revertToLastCommit` (`SRC/domain/domain/Domain.cpp`) calls every element's
  `revertToLastCommit` (the material reopens its clock) and THEN sets `dT = 0`, applies the
  load at the committed time and calls `update()`. That update re-evaluates the committed
  strain through `setTrialStrain`, the first trial after the reopen, so the clock latches
  `ops_Dt = 0`. The retried step keeps the latch (`latched` is true), gets `noRatio`, f = 1,
  and records dt = 0 at its commit, so the step after it has no ratio either. The WP-217
  entry's "re-latched after a `revertToLastCommit`" holds for the material call alone, not
  for the Domain's revert.
- **How it showed up:** WP-291 (G16), read from the source before any run and confirmed.
  LadrunoHS `-implexClock pseudo` on a forced failure (one Newton iteration at a 1e-30
  tolerance) retried as two half steps, built once without the guard below: the cut-back differs
  from the same halving planned by 5.62 kPa (2.1 % of q_max) under LoadControl and 6.68 kPa
  under Newmark (with the guard: bit for bit). LadrunoCohesiveHinge
  (Mc 120, Gf 1.5, Kpen 48000, `-linear -implex -implexDt pseudo`, in series with an elastic
  spring, 22 steps of 1.40625e-4, then the same halving forced vs planned): `-implexDt step`
  gives the same moments forced and planned, but `pseudo` differs by up to 2.91 (moment units,
  Mc = 120): the retried step and the one after it return the step-mode values (planned
  -117.08, cut-back -114.17), and the error decays over the next steps. Measured on the build
  before WP-291 and on WP-291's build, identically: the hinges are untouched.
- **What is right:** do not latch on a trial with `ops_Dt == 0` exactly (f = 1 for that trial,
  no latch); the first trial with a nonzero dt latches. A hold step (dt = 0 throughout) still
  gives f = 1 and records dt = 0, which is what the clock gives. LadrunoHS does this in
  `integrate3D` (WP-291), HS-local: the shared header's latch is unchanged (WP-291 gave it only a per-instance
  cap). Under DisplacementControl a
  predictor with a dλ of exactly 0 would latch at a later iterate (degenerate). Gate:
  `tests/test_wp291_hs_implex_clock.py::test_cutback_relatches` (static and Newmark: the
  forced cut-back equals the planned halving within 1e-9 q_max, f = 0.5 at the retried step).
- **Open:** the four WP-217 users (follow-up #1276; the fix is the same one-line guard in each
  `factor` call, or in `LadrunoImplexClock::factor` itself once its users are re-pinned).
