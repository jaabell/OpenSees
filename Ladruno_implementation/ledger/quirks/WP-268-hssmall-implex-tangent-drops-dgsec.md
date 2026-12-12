---
wp: WP-268
title: "LadrunoHSSmall -implex shipped C_e(G_sec) as the tangent, but G_sec depends on the trial strain (8-19 % of the tangent dropped)"
pr: "#1190"
date: 2026-11-29
status: "fixed-by WP-268"
---
### LadrunoHSSmall -implex: Newton needs several iterations per step, although IMPL-EX is supposed to be linear in a step

- **Bites:** `LadrunoHSSmall -implex` (or `LadrunoHS -smallStrain ... -implex`). The IMPL-EX
  stress is sig_n + C_e(G_sec(eps)) : deps - dsig_p_n. `hssmall_predictor` gets the TRIAL strain
  (`LadrunoHS.cpp` integrate3D), so G_sec depends on eps. The material shipped
  `build_isotropic_elastic_tangent(K(G_sec), G_sec)` and threw away the predictor's own C_e,
  which carries (kappa deps_v m + 2 deps_dev) (x) dG_sec/deps. Plain `LadrunoHS -implex` is
  NOT affected: there G = Gur s_n depends on the committed stress only.
- **Measured** (`IMPLEX` lines, `tests/ladruno_hs_dual_check.cpp`, the shipped tangent against
  the dual derivative of the executed map, or a central FD where the eigen-solver forbids a
  dual): pre-WP-268, 18.5 % at first loading, 2.8 % for a small first step, 1.9e-5 continuing
  in the same direction, 18.5 % after a full reversal, 16 % after a Masing split, 9.8-86 %
  after a partial reversal. The binary rig on the pre-WP engine gave 8.5e-2.
- **Fix (WP-268):** the predictor moved verbatim into the kernel (`implex_predictor_3d_comp`,
  bit-identical to the old .cpp block) and returns C_exact = d(sig_tr)/d(eps). LadrunoHS
  computes the stress with C_e(G_sec), unchanged, then ships C_exact. Shipped vs dual is now
  <= 1.3e-15, and <= 7.5e-7 against the FD on reversal states. The extrapolation has no
  time-step ratio: dsig_p_n is latched at the commit, so "the clock latched" is automatic here.
- **The MPM host relied on the old symmetry (WP-268 review M1).**
  - `LadrunoMPMPattern::unsymmetricSoil()` (D15) admitted a symmetric-storage SOE for every HS
    `-implex` particle, on the premise that the IMPL-EX tangent is frozen isotropic elastic.
  - With the exact tangent, HSsmall `-implex` is unsymmetric (8.5e-2 relative), so a symmetric
    SOE would solve a different matrix.
  - Now `LadrunoHS::implexTangentIsSymmetric()` is false for small strain (G0_ref > Gur_ref)
    and the host refuses (`tests/test_ladruno_mpm_soil_admission.py::test_d15_hssmall_implex_symmetric_soe_refused`;
    D15 amended in `tests/mpm_soil_interface.md`).
  - Plain HS `-implex` stays admitted.
  - Lesson: a tangent fix must grep for consumers of the tangent's SHAPE (symmetry, sparsity,
    "frozen elastic"), not only of its values.
- **A test pinned the old artifact:** `test_ladruno_hs_material.py::test_implex_hssmall_and_condensed_planestress_and_responses`
  asserted C01/(C00 + C01) = nu_ur = 0.2 to 1e-12 on the IMPL-EX HSsmall tangent. That
  identity holds only for the isotropic C_e(G_sec). The exact tangent adds the rank-1
  u (x) dG_sec/deps, so the ratio is 0.2000533 at that state.
  - On the WP-268 build (43110c52f), a central FD of the executed IMPL-EX stress gives the
    same 0.2000533 and matches the shipped tangent to 1.1e-9; C_e(G_sec) alone misses by 6.7e-5.
  - The test now checks nu on the isotropic part. Ge = C33 (the shear rows carry no
    correction); u_1 * row0 - u_0 * row1 eliminates the rank-1 term on a uniaxial step, and
    that gives Ke. Measured nu = 0.2 to 7e-17.
  - Side note: the material's `G_sec` response differs from the IMPL-EX Ge by 4.5e-5
    (relative) at that state. Pre-existing; the test's 1e-4 slack on C33 covers it.
- **Trap kept:** the sigma_33 condensation Newton (`-PlaneStress`, `PlateFiber`) reads its slope
  from `d22Slope_`, which keeps the pre-fix C_e(G_sec)[2][2] under -implex. So the condensed
  stress path stays bit-identical too. An exact tangent can change a local solve's iterates
  (WP-263 lesson); here the slope was kept on purpose.
