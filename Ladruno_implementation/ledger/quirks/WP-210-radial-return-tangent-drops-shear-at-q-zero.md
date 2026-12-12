---
wp: WP-210
title: "A radial-return (p, q) tangent that special-cases q_tr = 0 by dropping the deviatoric block gives ZERO shear stiffness under isotropic loading"
date: 2026-11-06
---
### Isotropic consolidation on a cap model gives a singular element matrix (or Newton stalls) at the very first plastic step

- **Bites:** an invariant-space return map reconstructs `sigma = p I + (q/q_tr) s_tr`
  and builds the tangent from `n_s = s_tr / q_tr`. At `q_tr = 0` the direction is
  undefined, so the natural guard `if (q_tr > tol) {...} else { C = m (x) grad_p : C_e }`
  keeps only the volumetric part. The material tangent then has rank 1: C44 = C55 = C66 = 0
  and C11 = C12. Every isotropically consolidated CIU/CID test, and every near-isotropic
  Gauss point in a BVP, hits it. LadrunoHS shipped this (`LadrunoHSKernel.h`, regime-3
  reconstruction) until WP-210 round 3.
- **Why the FD gate missed it:** the cap FD case used a strain with shear components, so
  `q_tr > 0` and the q = 0 branch never ran. A tangent test needs a case AT the special
  point (purely isotropic strain from an isotropic state) where FD perturbs only the
  shear strains off zero.
- **Fix:** the limit of `q/q_tr` as `q_tr -> 0` is `dq/dq_tr` (the regime's `sens[1][1]`;
  for the HS cap, `p_hat / (p_hat + c_q deps_v^pc)`), so the deviatoric block is
  `sens[1][1] * I_dev`, not zero. Gate: `ladruno_hs_kernel_check.cpp` case
  `cap_isotropic` and the `test_t2c_consistent_tangent_fd_all_regimes` isotropic cap row.
- **Generalises to:** any (p, q) return map (cap models, Cam-clay family, cone apex
  handling). Look for an `else` branch under `q > tol` that builds the tangent from
  `grad_p` alone.

#### Follow-up (WP-268)

The dual oracle (`tests/ladruno_hs_dual_check.cpp`, `QTR0` lines) confirms the fix is the
limit, BUT ONLY WHILE THE SHEAR SURFACE STAYS INACTIVE (the legs use gamma_p = 0.05). The kernel's isotropic branch at q_tr = 0 differs from the dual tangent at
q_tr = 6.5e-5 (a 1e-9 shear on the same isotropic cap step) by 1.4e-8, O(q_tr) as it
should. At q_tr = 6.5e-5 itself, the main branch equals the dual chain to 2.1e-16
(`cap_qtr_1e-9_*`). The dual chain cannot evaluate q_tr = 0: sqrt(0) has an infinite
derivative, so the special branch keeps its dedicated handling (rule 6).

**Scope (WP-268 review m2):** at a VIRGIN isotropic state (gamma_p from the initial stress,
0 at q = 0), any q > 0 activates shear hardening. So the one-sided limit of the tangent is
the shear+cap one, and the isotropic branch (cap only) is too stiff: C00 by 10-12 % and C33
by 20-26 % (`QTR0V` lines; xfail `test_qtr_zero_limit_virgin`).
- Pre-existing.
- It costs only the first Newton iteration of an isotropic consolidation from a virgin state.
- Issue #1201.

#### Follow-up (WP-285)

The virgin scope above (issue 1201) is fixed by WP-285 G15, along the direction the kernel's q = 0
convention names. At a gamma_p-virgin state (committed gamma_p <= 1e-12) the isotropic branch now
builds its deviatoric block from the shear+cap one-sided limit, 1/r_sc = 1/r_cap + 3 Ge c_hyp0
Theta_sig / (s c_gam), in the TANGENT only (the stress keeps sens[1][1], so stress, history and
regime are bit-identical). Along TXC (x = +1) it equals the dual at q_tr = 6.5e-5 to 1.4e-7 (was
9.6e-2) and a one-sided FD2 to 4.4e-10 (`QTR0VT` lines); every other tested direction is closer than
the cap-only tangent (`QTR0VD`). The rule of this entry still holds unchanged (gamma_p > 0: the cap
limit is right, the QTR0 legs still pass at 1.4e-8). The `QTR0V` xfail along shear 12 stays: no
isotropic tangent can pass it (quirk `WP-285-hs-isotropic-tangent-is-a-directional-limit`).
