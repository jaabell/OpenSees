---
wp: WP-268
title: "LadrunoHSSmall dG_sec/deps held the reset history fixed: after a PARTIAL Masing reversal the tangent was 6-13 % wrong at a Gauss point"
pr: "#1190"
date: 2026-11-29
status: "fixed-by WP-268"
---
### LadrunoHSSmall: element K misses the FD by a few percent after non-proportional cyclic loading, while every kernel FD check passes

- **Bites:** `LadrunoHSSmall` (and `-smallStrain`), implicit or `-implex`, at any Gauss point
  whose strain increment reverses along SOME, not all, of its eigen-directions relative to
  the stored history `H_hist`. A non-proportional committed path reaches that within three
  steps. Measured on the pre-WP-268 engine (`tests/test_ladrunoHS_tangent_gate.py`, one
  LadrunoBrick, two committed modes and a probe): element K vs FD 6.8e-2 (`hss_shear`) and
  4.5e-2 (`hss_corner`). Per Gauss point 1-13 %: 7 of 8 GPs wrong, the 8th exact because
  there G_sec sat on its Gur clamp.
- **Why:** `hssmall_predictor` resets the history along each reversed direction
  (w_a = 0), so H0 = P_S H_hist P_S and H1 = H0 + de_dev, where P_S projects onto the
  NON-reversed eigen-directions of de_dev. P_S depends on eps through the eigenvectors.
  The hand dGe_deps = dG/dgam1 (2/gam1) dev(H1) treats H0 (so gam0, and the P_S part of
  H1) as constant. That is exact only for P_S = I (no reversal) or P_S = 0 (full reversal):
  precisely the two cases the kernel check (`hss_shear`, `hss_masing_cross`) and the
  first WP-268 oracle draft covered. After a partial reversal dGe_deps was 82-98 % off
  (`GSEC partial_*` in `tests/ladruno_hs_dual_check.cpp`).
- **Why the dual oracle missed it at first:** its full-tangent chain seeded Ge with the
  kernel's own hand dGe_deps (the predictor is eigen-based, so no dual goes through it).
  An oracle that seeds a hand-coded derivative inherits that derivative's bugs. The defect
  surfaced only in the binary K-vs-FD rig, then a per-Gauss-point split
  (D_k B_k vs FD of sigma_k(u)), then a kernel replay of one GP's strain history.
- **Fix (WP-268):** after a PARTIAL reset only (some, not all, w_a = 0), `hssmall_dgsec_deps`
  computes dGe_deps by one `Dual<6>` pass over the six strains. With no reset or a full one,
  the hand form is exact and stays (rule 7), so those tangents are bit-identical. Cost:
  +1.5 us per HSsmall return map at a partial-reset point (2.1 -> 3.6 us, g++ -O2), none
  elsewhere. The eigen-solve stays in double. P_S is differentiated by the spectral chain rule
  dP_S = sum over a in S, b not in S of (P_a dA P_b + P_b dA P_a)/(l_a - l_b), never by a dual
  through the Jacobi rotations (wave-1 lesson). Only cross-cluster pairs enter, so repeated
  eigenvalues inside S or its complement are harmless. G_sec, H_new, the virgin flag and
  gamma_hist_max stay bit-identical (checked against a verbatim copy of the pre-WP
  predictor), so the stress path is unchanged; only the tangent moves. After the fix the
  kernel C_alg matches the FD at all eight rig GPs to 3-7e-10, and the `FDC` legs give
  <= 3.3e-9.
- **Its conditioning floor (WP-268 review M2).** A cross pair (a kept, b reset) with eigen-gap
  g adds ~ |H_hist| / g to the tangent. That is the true local derivative, but of a map that
  JUMPS when the pair's reset flags swap, so it is valid only within a strain radius ~ g.
  - The first fix had only a 1e-12 guard. With increment eigenvalues (2a, -a + d, -a - d) and a
    non-coaxial history, max|C| reached 1.1e15 against C_e 1.9e5 at d/a = 3e-12, and on a
    200-step cyclic path the shipped tangent was 3x the old one.
  - Fix: `kResetGapFloor` = 1e-2 of s = max(l_max, |H_hist|_F). Below it the pair's term is
    dropped, i.e. the hand form for that pair.
  - The floor is relative to |H| as well as to l_max because the term scales as |H| / g. A floor
    on l_max alone grew to 4.3 C_e at |H| = 3x and is unbounded for small steps against a large
    history.
  - Measured (`DEGEN`, history x0.1-10, a = 1e-4 and 1e-5): max|C| <= 1.63 C_e; exact against
    FD above the floor (<= 2.9e-6).
  - The value 1e-2 is outside the review's suggested 1e-3 … 1e-6, on the measured criterion:
    at 1e-3 the tangent reaches ~7.5 C_e (22 C_e at |H| = 3x), and at 1e-4 its prediction of
    G over a 5e-4 |de_dev| step is 3.4x too large.
  - Same lesson as WP-263's D1: a production exact tangent needs its conditioning floor.
- **The one stress path that can move:** implicit HSsmall in `PlaneStress` / `PlateFiber`,
  at partial-reset points. Its sigma_33 condensation Newton takes its slope from
  C_alg[2][2], so with the corrected tangent it takes different iterates. It converges to the
  same 1e-10 tolerance; the result is not bit-identical. 3D, plane strain and axisymmetric
  stress is bit-identical.
  - Pinned by `tests/test_ladrunoHS_tangent_gate.py::test_condensed_hssmall_paths_pinned`
    against the pre-WP engine, at 1e-12. Measured on 43110c52f: PlaneStress implicit <= 1.8e-15,
    PlateFiber implicit at amplitude 3e-4 6.3e-15, every -implex leg bit-identical or
    <= 1.5e-14.
  - **Not pinned:** PlateFiber implicit at amplitude >= 1.5e-3. That run is ill-conditioned on
    the pre-WP engine as well: it REFUSES mid-path (steps 11 and 18), and the engines separate
    at one step and stay ~1.6e-4 apart. Only "gets at least as far" is asserted; WP-268 got
    to 19 and 20.
  - The same membrane strain on a PlaneStress quad does not show this. Separately, inside the
    tension cutoff the sigma_33 condensation is nearly flat: a quad and a shell disagree from
    step 8 on ONE engine, void ratio 0.52 vs 0.54 and drifting. Issue #1202.
- **Still open:** at an EXACTLY repeated eigenvalue the reset decision itself depends on the
  Jacobi eigenvector frame (~8 % on G_sec; pre-existing, issue #1203).
- **Also open:** `tests/ladruno_hs_reference.py` (`_hssmall_predictor`) carries the same
  hand form. No test consumes its HSsmall tangent at a partial reversal; see the WP-268
  follow-up issue.
- **Generalises to:** any history-reset rule applied per eigen-direction of the increment
  (Masing / Brick-type small-strain models, per-direction damage). The tangent needs the
  derivative of the reset projector. Gate it with a FD of the whole map on a path where only
  some directions reverse, not only on proportional and fully reversed paths.
