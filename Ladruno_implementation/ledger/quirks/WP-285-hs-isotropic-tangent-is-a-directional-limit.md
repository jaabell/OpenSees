---
wp: WP-285
title: "The q_tr = 0 tangent of a (p, q) return map at a shear-virgin isotropic state is a directional limit: exact along one Lode direction at most, and a pure-shear gate cannot pass for any isotropic tangent"
date: 2026-12-10
status: "open (rule; the LadrunoHS instance is fixed along TXC by WP-285 G15)"
---
### An isotropic-branch tangent cannot match the one-sided limit in every direction when any q > 0 activates shear
- **Bites:** a (p, q) return map whose shear yield surface passes through q = 0 at the committed
  state. LadrunoHS at a gamma_p-virgin isotropic state (committed gamma_p <= 1e-12, e.g. `-sig0`
  OCR 1): Phi_s(p, q) - gamma_p_n = Phi_s > 0 for every q > 0, so an exactly isotropic step (q_tr =
  0, the isotropic branch, regime cap) is a kink. Any deviatoric perturbation activates shear, and
  the one-sided limit q_tr -> 0+ is the shear+cap return, not the cap-only one the branch shipped
  (issue 1201: C33 19 % too stiff, C00 about 10 % on the base deck).
- **The limit depends on the direction.** The shear compliance adds in series with the cap one,
  1/r_sc = 1/r_cap + 3 Ge c_hyp0 Theta_sig / (s c_gam), c_gam = 3 k1, and Theta_sig / (3 k1) is a
  function of the Lode angle of the perturbation: 1/2 at TXC, 2/3 in pure shear (MC), 1 at TXE. Off
  x = +-1 the one-sided limit is not even linear: the dual tangent at q_tr > 0 carries an O(1)
  n_s (x) q_tr d(ratio)/dx dx/dsig term, i.e. shear-normal entries (C[3][0], C[3][2] along shear 12)
  that EVERY isotropic tangent leaves at zero. So rel66 along shear 12 has a floor of 4.94e-2 (MC) /
  6.50e-2 (MN) for any q_tr = 0 tangent (`QTR0VD ... iso_floor`, `tests/ladruno_hs_dual_check.cpp`).
- **What is right:** pick the direction the kernel's own q = 0 convention names.
  `invariants_and_lode_grad` resolves q < 1e-12 to x = +1 (TXC), Theta = 1, zero Lode gradients,
  where dx/dsig = 0 and the limit IS a linear map. WP-285 G15 takes the shear+cap limit there
  (tangent only; the stress keeps the cap-only scale, bit for bit): TXC exact (1.4e-7 against the
  dual at q_tr = 6.5e-5, 4.4e-10 against a one-sided FD2), every other direction closer than the
  cap-only tangent (TXE 0.388 -> 0.163, shear 12 0.259 -> 0.054 MC / 0.204 -> 0.0086 MN, along the
  direction). A Newton step from such a point off TXC still sees a 0.8-16 % error along its own
  direction (the 24 measured plain-HS directions; TXE is the worst).
- **The gate trap:** the WP-268 review wrote the defect as a strict xfail along shear 12 at 1e-6
  (`test_qtr_zero_limit_virgin`). No fix can turn it into a pass: the criterion is unattainable for
  an isotropic tangent. WP-285 kept the xfail (now documented as unattainable) and gates TXC at the
  same 1e-6 plus "no direction worse than before" in TXE, shear 12, x = 0, a mixed and 8 random
  directions (`test_qtr_zero_limit_virgin_txc`, `test_qtr_zero_virgin_no_direction_worse`; binary
  twin `test_virgin_isotropic_cap_tangent_is_the_shear_limit`). Restating the xfail's direction to
  TXC is the owner's call.
- **A second, separate kink in HSsmall:** at gamma = 0 the HSsmall secant modulus has dGe/deps =
  G'(gamma) (2/gamma1) H1_dev, a unit-direction term (`LadrunoHSKernel.h`, hssmall_predictor), so the
  gamma_p-virgin isotropic HSsmall point is O(1) off in every direction (about 1.0, before and after
  G15). G15 is not worse there (gated non-strict) and no tangent can fix it.
- **One-sided FD only:** a central FD straddles the kink at q = 0; check such a point with
  (-3 f(0) + 4 f(h) - f(2h)) / 2h from the side the regime lives on, along a direction where the
  limit is linear.
- **Generalises to:** every invariant-space return map with an isotropic special branch (cap
  models, Cam-clay family, a cone apex) whose shear surface goes through q = 0 at the committed
  state (no initial shear hardening). The branch is the limit along ONE Lode direction at most; say
  which, and gate that direction, not pure shear.
