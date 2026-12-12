---
wp: WP-210
title: "A mean-stress tension cutoff ABOVE the cone apex that collapses the stress to p_cut*I makes sigma(eps) jump at p_tr = p_cut"
date: 2026-11-09
---
### Footing BVPs stall with "material refused" on a mesh that converged when coarser

- **Bites:** a (p, q) cone model with cohesion has its apex at p = -c cot(phi). A tension
  cutoff p >= p_cut = -sigma_t with the default sigma_t = 0 sits ABOVE that apex. LadrunoHS
  sent every trial with p_tr <= p_cut to sigma = p_cut*I (q = 0), which is only the exact
  return when p_cut IS the apex. Just above p_tr = p_cut the ordinary shear return keeps
  q ~ M_c a_apex (about 20 kPa for c = 10, phi = 25); just below, q = 0. Surface Gauss points
  beside a footing edge sit near p = 0, so Newton chatters across the jump. Finer meshes put
  points closer to the edge singularity and stall earlier.
- **Misread as:** "return-map refusal in the shear+cap corner". The refusals were the
  |deps| > 5 runaway-increment guard tripping on Newton iterates that had ALREADY diverged;
  the oracle solves every refused state. Read a refusal dump (st_n, eps_trial) before
  blaming the solver it names.
- **Why the gates missed it:** the tension FD row tested a trial deep in tension, where the
  collapsed map is constant, and the round-3 "apex exactness" assert pinned the wrong
  behaviour. Nothing scanned a strain path ACROSS p_tr = p_cut.
- **Fix (WP-210 round 4):** `solve_tension_corner` holds p = p_cut and keeps q continuous
  (q_tr if admissible, else the shear root at p_cut, the failure line or the non-hardening
  cap), with exact sensitivities; it steps aside when dilatancy alone lifts p above p_cut.
  The apex collapse stays only for sigma_t >= c cot(phi). Gates: kernel check cases
  `tension_corner` (FD tangent, rc 18) and `tension_continuity` (no jump along a path
  through p_cut, rc 19); oracle T2-C row and continuity scan. Mutation (old collapse) fails
  rc 18 with FD error 157.
- **Generalises to:** any multi-surface return whose surfaces intersect away from the
  model's natural corner. Test continuity of sigma(eps) along a strain path that crosses
  every surface boundary, not only FD tangents inside each regime.

#### Follow-up (WP-268)

The hand-coded `solve_tension_corner` sens is exact. The dual oracle
(`tests/ladruno_hs_dual_check.cpp`) covers all four modes: q = q_tr (mode 0), the shear root
at p_cut (1), the failure line (2) and the non-hardening cap (3). It also covers states 1e-7
either side of the shear -> tension switch. Against the dual IFT, sens and C_alg agree to
<= 4.5e-16. The apex case (sigma_t >= c cot phi) ships exactly 1e-3 C_e. That is a Newton-rate
floor in the tangent only, where the exact tangent is 0. It is kept, per WP-263's lesson
that an exact tangent can break a solve.

#### Follow-up (WP-285)

The "apex collapse stays only for sigma_t >= c cot(phi)" of round 4 was the same bug one level
down. The cutoff is p_cut = max(p_min - a, -sigma_t), so the collapse applied whenever p_cut is the
FLOORED apex p_min - a: sigma_t >= a - p_min, and by default every deck with c cot phi <= p_min
(every c = 0 deck, and the T5 deck c 0.02 / phi 27.47). The floored apex is not a point: the cone
admits q <= M_c p_min / Theta there, and with psi > 0 the dilatancy lifts p back above p_cut
(lambda_t < 0). The collapse never tested lambda_t, so sigma(eps) jumped by O(q_tr) at p_tr = p_cut
(12.19 kPa at p0 0.5, q_tr 20) and the associated T5 Prandtl strip walled at s/B ~ 0.001. WP-285 G07
deletes the collapse: every p_tr <= p_cut trial goes through `solve_tension_corner`, with the
consistent tangent, plus the owner's 1e-3 C_e floor at the fully detached returns (modes 2 and 3,
and mode 0 where the cap has collapsed to the apex, q_lim = 0, the stress-free c' = 0 point)
in both apex cases (the 1e-3 C_e that this section kept is now that floor: the exact tangent at the
floored apex is not 0 but the corner's, which in modes 2 and 3 annihilates the meridional plane).
The round-4 gates did not see it: the continuity scan ran above the apex only, and kernel_check's
apex block (exit 7) pinned sigma = p_cut I. Quirks `WP-285-hs-floored-apex-tension-skips-lambda-t`
and `WP-285-hs-detached-tension-corner-tangent-is-singular`.
The cap-on associated T5 wall (#1264) is a different mechanism (regime chattering, no jump); on
WP-285 pin 14c6fa0cc it still walls, later (s/B 0.0028825, 45.25 kPa; comment on #1264).
