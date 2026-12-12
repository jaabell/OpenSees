---
wp: WP-285
title: "A mean-stress tension cutoff at a FLOORED apex that collapses every p_tr <= p_cut trial to p_cut*I skips the tension multiplier test: with psi > 0 the update jumps by O(q_tr) at p_tr = p_cut and Newton cycles (the T5 associated Prandtl-strip wall)"
date: 2026-12-10
status: "fixed (WP-285 G07: every p_tr <= p_cut trial goes through solve_tension_corner; the detached returns carry the G07 tangent floor)"
---
### A tension cutoff at a floored apex that collapses to p_cut*I skips the tension multiplier test
- **Bites:** LadrunoHS whenever p_cut = max(p_min - a, -sigma_t) is the FLOORED apex p_min - a, i.e.
  sigma_t >= a - p_min, and by default whenever c cot phi <= p_min = pMinRatio p_ref: every c' = 0
  deck, and the T5 deck (c' 0.02, phi 27.47, a = 0.0385 < 0.1). Before WP-285 every trial with
  p_tr <= p_cut there returned sigma = p_cut I with a 1e-3 C_e tangent, booked the tension strain
  into gamma_p, and never tested lambda_t = (p_cut - p_tr)/Ke - sin(psi_m) dgamma >= 0, which the
  case above the apex (`solve_tension_corner`, WP-210 round 4) applies. The floored apex is not a
  point: the failure cone admits the disc q <= M_c p_min / Theta there. With psi > 0 the dilatancy
  alone lifts p back above p_cut (lambda_t < 0), so the right return is on the cone; the collapse
  put it at q = 0 instead. Along a strain path through p_tr = p_cut the stress jumped by O(q_tr)
  (12.19 kPa at p0 0.5, q_tr 20; 5.985 at p0 2, q_tr 10; the smooth rate is 1.2e-4), and with psi = 0
  q fell from 0.080 to 0 at the first tension point.
- **Misread as:** a step-control or solver wall. The associated (psi = phi) T5 Prandtl strip walled
  at s/B ~ 0.001 (96-element half strip: 0.975 mm, 39 cut-backs, no material refusal) with Newton in
  a period-3 cycle, and -sigmat changed nothing (it moves p_cut but keeps case (a)). The cap-on
  associated wall (#1264) is a different mechanism (regime chattering, no jump) and is not G07; with
  the routing below it still walls, later (s/B 0.0028825 and 45.25 kPa instead of 0.00086 and
  17.53 on pin 14c6fa0cc, comment on #1264), and the new wall is not probed.
- **What is right:** one tension return. Every p_tr <= p_cut trial goes through `solve_tension_corner`
  with p_hat = max(p_min, p_cut + a), q continuous with the cone regimes and only while lambda_t >= 0;
  otherwise the cone regimes return it. Its tangent is the consistent one; where q is pinned too
  (the failure line or the cap at p_cut, and the stress-free c' = 0 point, where the cap has
  collapsed to the apex, q_lim = 0: fully detached) it carries the owner's 1e-3 C_e floor
  (quirk `WP-285-hs-detached-tension-corner-tangent-is-singular`), without which WP-282's c' = 0 bare
  InitialStateAnalysis hold cannot re-settle (C_yy at round-off, 4.1e-13 kPa) and an isotropic
  force-driven start from a stress-free c' = 0 point meets a singular K (with the floor it still
  fails, bounded, as before G07; #1271). Gates: kernel_check exit 33 (36 jump sweeps across p_cut,
  the FD tangent at a floored-apex return against the no-floor tangent, 6.4e-10,
  and the floor form there), the dual oracle's tension_apex rows (hand sens and C_alg against the
  dual, + floor where detached), oracle T2-C, `tests/test_wp285_hs_tension_apex.py` (sweeps; the
  half strip reaches 6.06 mm with 0 cut-backs at c' 0.02 and 0; the stress-free cohesionless guard).
- **Generalises to:** any return map with a floored or regularised apex: the floor changes the
  admissible set from a point to a small region, and the return there must apply the same
  complementarity test as everywhere else. Test continuity of sigma(eps) along a strain path that
  crosses the cutoff at the floored apex, with dilatancy on, not only an FD tangent deep in tension.
