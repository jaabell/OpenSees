---
wp: WP-272
title: "The intersection factor's IFT derivative is NOT the executed map's: differentiate the secant iterate the integrator uses; and an FD oracle of ModifiedEuler must latch more than alpha_in"
date: 2026-11-29
status: "open"
---
### A dual tangent with the implicit-function step on SANISAND's elastic->plastic intersection disagrees with a finite difference of the material (2e-5 where the plain dual gives 7e-8)
- **Bites:** applying WP-262 rule 4 (one value-zeroed Newton step at the
  converged point) to EVERY local solve. `ManzariDafalias::IntersectionFactor`
  is a regula-falsi loop whose last iterate a_k (|f(a_k)| < TolF) IS the elastic
  ratio the integrator uses. The root a* and a_k agree to ~1e-7 in value, but
  their strain derivatives differ by the secant line's error: on the
  current-void-ratio-G case (`fork_curvoid`, a reversal state) the IFT-corrected
  dual is 2.1e-5 off a direction-safe FD of the map, the plain dual (through the
  iterate) 6.6e-8.
- **Why:** rule 4 is about a Newton whose derivative lags its value by one
  iterate; here the executed map is defined by the iterate, so its derivative is
  the iterate's. Differentiate what executes.
- **Second trap, the oracle:** a one-sided FD of ModifiedEuler must keep, per
  column, not only alpha_in (quirk LEGACY-a-central-difference-fd-tangent-of)
  but the explicit_integrator path, the whole substep accept/reject record AND the
  drift-correction and secant iteration counts; with alpha_in alone half the
  cyclic states gave FD noise of 1e-3..1e-1 (the TolF-scale jumps of the
  correction loop), and a single step size is truncation-limited (dual/FD = 4/3
  of the noise, the second-order signature) -- use h, h/2, h/4 with Richardson.
  On an elastic (hold) state alpha_in is not read, so it is not latched there.
- **Third trap, a Macaulay kink:** at `n:d_eps = 0` (e.g. the first pure-shear step
  after K0 with an alpha_in reset) the executed map has a kink, the dual returns the
  derivative of whichever side round-off puts the value on, and the other one-sided
  FD differs by ~17 % (review of #1195). Neither is wrong; the map is not
  differentiable there.
- **Workaround/status (WP-272):** `Params::iftIntersection` defaults to false
  (the executed iterate); `true` is kept for measurement. The check latches all
  four (`Ctx::corrIters`, `Ctx::secantIters`, diagnostics that are 0 in
  production) and Richardson-combines three steps; the dual matches it to <= 1.3e-6
  on every smooth state (1250 states, 7 classes).
