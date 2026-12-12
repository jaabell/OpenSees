---
wp: WP-291
title: "Under DisplacementControl with the Transformation or Auto handler an IMPL-EX step clock latched from ops_Dt takes the 1.0 of the integrator's unit-load probe: the handler updates its elements inside the probe, so their second step gets the predictor's increment over 1.0"
date: 2026-12-11
status: "open (documented: keep -implexClock step under DisplacementControl or arc-length; no fix in WP-291; follow-up #1277)"
pr: "#1275"
---
### `-implexClock pseudo` under DisplacementControl: the second step's ratio is the predictor's load-factor increment over 1.0 (Transformation or Auto handler)
- **Bites:** a material whose IMPL-EX extrapolation factor is latched from `ops_Dt` at the first
  trial of a step (LadrunoHS / LadrunoHSSmall `-implexClock pseudo`, no cap; by the same code the WP-217
  users with `-implexDt pseudo`, capped at 2, not measured), run under DisplacementControl with a
  constraint handler whose `applyLoad` updates elements (Transformation: the elements with a node in an
  SP or the constrained node of an MP; Auto: the elements touching an SP node), and by the same code
  under the other integrators that find their reference load with a unit-load probe (ArcLength,
  ArcLength1, LadrunoArcLength, MinUnbalDispNorm, HSConstraint, EQPath, DistributedDisplacementControl,
  LadrunoIndirectControl; not measured). Penalty and Lagrange do not update elements in `applyLoad`.
- **Why:** `DisplacementControl::domainChanged` finds the reference load by applying the load at
  lambda, then at lambda + 1, and then setting the time back. Each apply is
  `AnalysisModel::applyLoadDomain`, which calls `Domain::applyLoad` (it sets `ops_Dt = dT`: 0 at lambda
  whenever the probe runs at the committed time, 1.0 at lambda + 1) and then the handler's `applyLoad`.
  `TransformationConstraintHandler::applyLoad` (`enforceSPs`, the `updateElement` loop, upstream too) and
  `AutoConstraintHandler::applyLoad` (the ADR-80 loop) update every element they hold, so at lambda + 1
  those elements run a trial with `ops_Dt = 1.0`, the first trial since the last commit with
  `ops_Dt != 0` (the lambda apply runs one with `ops_Dt = 0`, which does not latch), and latch 1.0.
  The latch is taken inside the probe. The 1.0 that setting the time back leaves in `ops_Dt` is never
  latched: `DisplacementControl::newStep` calls `applyLoadDomain` (which overwrites `ops_Dt`) before
  any element update, and `formTangent` before it does not run a trial on `stdBrick`. Every element the
  handler does not update latches its first trial of the step, the predictor's load-factor increment.
  That increment follows the paraelastic IMPL-EX tangent and barely moves, so the second step's ratio
  is the predictor's increment over 1.0 for the updated elements and about 1 for the others. By the
  code, the first step after any other domain change re-runs the probe the same way (not measured).
- **How it showed up:** WP-291 review round 1. A declared criterion (f within 1e-2 of 1 at every
  step after the first under DisplacementControl) failed on the build it was declared on. Deck: the
  probe's stdBrick cube in drained TXC, 100 kPa confinement, lambda = q, the top face tied by
  equalDOF, Transformation handler, one DisplacementControl integrator, dU = -1e-4, 300 steps. The
  recorded dt was 1.0 at step 1 and 9.00 to 9.01 at every later step, while the converged increment
  fell from 4.3 to 0.14. So f = 9.0 at step 2, then within 6e-4 of 1. At step 2, q = -23.6 kPa in pseudo
  mode against 9.7 in step mode and 9.5 implicit. With dU = -2e-4 the recorded dt was still 1.0 at step 1
  and f = 18 at step 2, where q = -126 kPa. With the integrator re-created every step, every step
  latched 1.0, f = 1 throughout, and pseudo equalled step bit for bit (the one element is updated in
  every probe). Round 1 gave the cause as the 1.0 left in `ops_Dt` after the probe; review round 2
  traced it to the handler's update inside the probe and measured it on the same deck with only the
  handler changed. Penalty (1e10): step 1 latched 8.99996, f = 1 at step 2 (converged increment 0.670
  against -32.65 under Transformation). Lagrange: 9 and f = 1. Auto: 1.0 and f = 8.98 at step 2, as
  Transformation. On a 3 x 3 x 3 stdBrick mesh of the same test (top tied in z to a corner node),
  Transformation mixed the latches: the 23 elements touching a fixed or tied node latched 1.0 and got
  f = 9 at step 2, the 4 with no constrained node latched 9 and got f = 1; under Penalty all 27 got
  f = 1. These handler runs had 6 steps; in steps 3 to 6, f was within 6e-4 of 1 on the cubes and within
  5.2e-3 of 1 on the Transformation mesh, after its mixed step 2. With the integrator re-created
  every step, only the elements the handler updates latch 1.0 every step (by the code), so `pseudo`
  equals `step` bit for bit only where the handler updates every element, as on the one-element cube.
  LoadControl and Newmark have no probe and are not affected.
- **What is right:** a DisplacementControl or arc-length step has no step size to form a ratio
  from (the WP-217 clock note: "explicit, but not a meaningful clock"). Use `-implexClock step`
  there; `pseudo` is for LoadControl and transient runs (210 plan, Known Differences "IMPL-EX").
  Gates: `tests/test_wp291_hs_implex_clock.py::test_dc_latch_takes_the_first_trial` (the latch is the
  first trial's, not the converged, increment) and `::test_dc_pseudo_ratio_is_about_one` (the
  failing criterion under Transformation, a strict xfail).
- **Open:** not decided in WP-291. Restoring `ops_Dt` after the probe would not help, because the
  latch is taken inside the probe, before any restore. Candidates: reopen the clock after
  `domainChanged` (materials have no hook for it today); do not latch on a probe-time update (the
  material cannot tell one today); have the handler skip or flag its probe-time `updateElement` (a
  base-handler change every material would see); or have LadrunoHS refuse or warn about `pseudo` under
  a probing integrator. Tracked in #1277.
