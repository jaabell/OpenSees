---
wp: WP-285
title: "Substepping from an inadmissible committed stress absorbs a schedule-dependent part of the strain at the return: sigma(eps) jumps where the number of substeps changes; return the committed stress with a zero increment first"
date: 2026-12-10
status: "open (rule; designed out of LadrunoHS -substep in WP-285 G14; -substep open items #1266)"
---
### Substepping from an inadmissible committed stress absorbs a schedule-dependent part of the strain at the return
- **Bites:** an adaptive substepper (LadrunoHS `-substep`, WP-285 G14) whose start state is
  outside the admissible set. LadrunoHS: a stress-free cohesionless start (`c = 0`, so
  `p_cut = max(p_min - a, -sigma_t) = p_min > 0` and `p = 0 < p_cut`), and every point in the
  strength-reduction mode (`Msf`, WP-282 G06), where the reduced surfaces may exclude the
  committed stress. The first, small substep then lands in the tension (apex) or shear return,
  and how much strain that return swallows depends on how many substeps the error control
  chose. Where the count changes, the stress jumps: in the stress-free sand oedometer,
  sigma_33(eps_33) on a uniform grid moved 0.008 kPa between neighbours except for one jump of
  0.198 kPa at eps_33 = 6.31e-4, where K went from 89 to 95 substeps; Newton 2-cycled across
  the jump at N = 256. In the strength-reduction mode the first substep cannot meet the error
  tolerance at any size (pass 1 and pass 2 differ by the return itself, not by the strain path)
  and fails it at dT_min on every call (forced on the prototype; a refusal since the WP-285
  review, so without the projection every such call would refuse).
- **How it showed up:** the WP-285 G14 prototype (scratch `g14_proto.cpp`, sand set c = 0) and,
  for the strength-reduction mode, the scratch design of kernel_check check 28 (13 substeps, one
  forced, for a zero increment).
- **What is right:** at T = 0 return the committed stress with a ZERO strain increment of the
  default map (its tension branch runs first; in the strength-reduction mode it returns what the
  reduced surfaces exclude and is the nil step otherwise), then substep from there; refuse if
  the projected p is still below p_cut (critic: the nil-step shortcut can come back unprojected).
  A zero increment in the strength-reduction mode is that projection alone (one default call, bit
  for bit). Option-on results from such a start therefore begin at p_min I, not 0 (0.1 kPa, a
  documented difference). kernel_check exit 28 (strength reduction: projected, no failure of the
  error test at dT_min) and 29 (continuity ratio <= 2; 12 without the projection on the scratch
  kernel).
- **Generalises to:** any substepped or sub-incremented integrator (explicit return maps, RK
  stress integration, IMPL-EX correction splits) started from a state its own yield conditions
  reject: make the start admissible first, with no strain, so the strain path is integrated
  from an admissible point and the result does not depend on the schedule.
