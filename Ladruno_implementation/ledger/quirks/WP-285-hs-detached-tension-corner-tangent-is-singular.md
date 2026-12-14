---
wp: WP-285
title: "A tension-corner return that pins both p and q has a consistent tangent that annihilates the meridional plane: an oedometer strain is in its null space and Newton cannot move (c' = 1 bare InitialStateAnalysis hold, rc -3); floor the tangent at such a point"
date: 2026-12-10
status: "fixed (WP-285 G07 floor, owner decisions 2026-12-10: + 1e-3 C_e at a fully detached tension return, i.e. tension-corner modes 2 and 3 and mode 0 where q_lim = 0, tangent only)"
---
### A tension-corner return that pins both p and q has a singular consistent tangent along every axisymmetric strain
- **Bites:** LadrunoHS with c > 0 and the default sigma_t = 0, so the cutoff p_cut = 0 lies above
  the cone apex and `solve_tension_corner` handles every trial with p_tr <= p_cut. In its modes 2
  (q on the failure line at p_cut) and 3 (q on the non-hardening cap at p_cut) the return pins q
  as well as p, both independent of the trial: the consistent tangent annihilates the meridional
  plane (the volumetric direction and the radial deviator). Along an axisymmetric deviator, an
  oedometer for instance, every strain is in that null space: WP-282's bare InitialStateAnalysis
  hold with c' = 1 (stdBrick oedometer, HS 30000/30000/90000 m 0.5 phi 35 psi 5, gravity 100 kPa
  with InitialStateAnalysis on, then off, then a hold step) unloads the point to zero strain, lands
  in mode 2 with C_yy at round-off (3.2e-11 kPa MC and 4.0e-14 MN in kernel_check 34; 1.2e-11 in
  the G07 report's probe of the binary) against C_e,yy = 6.6e4, and the hold fails,
  analyze rc -3 (NormDispIncr 1e-10 not met in 50 iterations). c' = 5 passes (its return is not
  detached); c' = 0 passed only because the floored-apex collapse (sigma_t >= c cot phi) already
  shipped 1e-3 C_e.
- **How it showed up:** the blocked first attempt at WP-285 G07, which routes the floored apex
  through `solve_tension_corner` too: the c' = 0 hold then failed the same way (C_yy at round-off,
  4.1e-13 kPa), and the same deck with c' = 1 failed already on the shipped build.
- **What is right:** the converged stress is right; only Newton has no direction to move in. The
  owner's decision (2026-12-10): "keep a 1e-3*C_e tangent floor at a fully detached tension point,
  in both apex cases. Only the tangent changes". `return_map_3d_comp` adds 1e-3 C_e (the predictor
  tangent) to the consistent tangent at a tension return in mode 2 or 3, after both reconstruction
  branches and below WP-260c2's tangent-off return; where the consistent tangent vanishes that is
  the apex floor bit for bit. Mode 1 (the shear root) and mode 0 (q = q_tr) with q_lim > 0 keep a
  deviatoric stiffness and get nothing. Mode 0 where q_lim = min(q_fail, q_cap) = 0 is detached too
  (owner decision 2026-12-10, WP-285 part 3: "Floor it: floor mode 0 only where q_lim = 0, the
  stress-free c' = 0 point. That keeps the old apex floor as 'keep' said."): at the stress-free
  c' = 0 point the cap has collapsed to the apex at p_cut (p_p = p_min, a = 0: q_cap = 0), a trial
  with q_tr <= q_lim (q_tr = 0, sigma = p_cut I: the zero increment, the first tangent of every
  stress-free c' = 0 point) is mode 0 and every larger q_tr is mode 3. Its consistent tangent
  2 G I_dev has no bulk stiffness; with the floor the bulk is 1e-3 K_e, the pre-G07 apex bulk.
  `solve_tension_corner` reports the q_lim its mode test used (`q_lim_out`) and the test is
  q_lim == 0.0, no new tolerance. An isotropic force-driven load from that point still cannot start,
  bounded as before G07 (NormDispIncr 292 / 73 / 18 after 100 iterations at N = 1 / 4 / 16; a
  singular K, 1.59e15, between the routing and part 3): the floor is a regularisation, not a
  compressive stiffness (#1271). At the default sigma_t = 0 (or any sigma_t when
  c' cot phi' <= p_min) every stress-free point with c' > 0 is mode 0 with q_lim > 0 and
  keeps the unfloored 2 G I_dev, as decided, so an isotropic force-driven start there meets a
  singular K (NormDispIncr 2.29e15 at c' = 0.02, 4.57e14 at c' = 1, N = 1): a G07 regression for
  0 < c' cot phi' <= p_min (c' = 0.02 had 1e-3 C_e before G07), older than WP-285 for
  c' cot phi' > p_min (c' = 1; by code reading, not measured on a pre-WP-285 build). With
  sigma_t > 0 and c' cot phi' > p_min, p_cut < 0 and a stress-free point stays elastic. An oedometer, or a gravity block with rollers, starts. Gates:
  `tests/test_wp285_hs_tension_floor.py` (the c' = 1 hold re-settles; c' = 5 guard; the stress-free
  first tangent, c' 0 / 0.02 / 1), kernel_check exit 34 (state bit for bit with and without the
  floor, C_alg the floor form exactly, untouched elsewhere, nothing done when doTangent is false;
  the `sf` rows, with sf_c0_hard / sf_c0_ulp at the rule's boundary: mode 0, q_lim 2.4e-7 /
  2.2e-9, no floor), the dual oracle's four detached rows and eight SFAPEX scenarios against the dual
  chain + floor, and the bit-identity lane's 184 skipped detached tangents. The -substep K > 1
  tangent (a forward FD of the substepped map) gets no floor (#1266, comment 2026-12-10). Condensed
  views move: the sigma_33 condensation reads Dtan_[2][2], so the two implicit PlaneStress paths of
  the condensed pin that cross the cutoff moved by 1.5e-11 / 3.0e-11 of their scale (re-pinned; the
  fixture's "stays out of tension" premise is false there, #1272), and the PlateFiber implicit legs
  at 1.5e-3 / 4e-3, which refused at steps 19 / 20 without the floor, now complete all 40 steps
  (#1202's ill-conditioned legs, comment 2026-12-10). Since WP-285 G07 the floored apex
  (p_cut = p_min - a) goes through `solve_tension_corner` too, and its detached returns carry the
  same floor: the c' = 0 hold lands in mode 2 with a consistent C_yy at round-off (kernel_check 34
  `oedo_c0`: at most 2.1e-12 kPa in magnitude) and ships 63.94 = 1e-3 C_e,yy, the value the old
  collapse shipped, so it still re-settles (`test_bare_isa_off_keeps_the_state_and_resettles`).
- **Precedent:** LadrunoSANISAND WP-152 (`-sasTensionCutoff`, opt-in;
  `SRC/material/nD/LadrunoSANISANDSasME.cpp`, `ladrunoSasSetIsotropic`) gives a separated point the
  elastic stiffness at p_min as its tangent, "a declared Newton regularisation, since a separated
  point's stress does not depend on the strain" (implementation row
  `WP-152-sas-me-tension-cutoff-separation-for-zero`, plan `152_sanisand_tension_cutoff.md`). HS
  differs in form: it adds 1e-3 C_e to the consistent tangent and keeps no separation state
  (re-contact is the return map itself), while SANISAND replaces the tangent and keeps a separation
  state with volumetric re-contact.
- **Generalises to:** any multi-surface return whose corner fixes every invariant the strain can
  change (an apex, a corner between a cutoff and a perfectly plastic surface): its exact tangent
  is singular, and a strain path inside the null space (oedometer, isotropic compression) stalls
  Newton however small the step. Keep a small, documented tangent-only floor there and gate it
  with a deck whose strain lies in the null space, not only with an FD of the tangent.
