---
wp: WP-285
title: "A history reset that zeroes the HSsmall history H but not the strain origin of the Masing rejoin lets the stage-0 strain back into H; every later per-direction reset then jumps G_sec 30-45 % and Newton 2-cycles"
date: 2026-12-10
status: "fixed-by WP-285 (G08); open (rule; the per-trial reset toggle #1262, the gap floor #1263)"
---
### A history reset that zeroes H but not the strain origin of the Masing rejoin lets the stage-0 strain back into H; every later per-direction reset then jumps `G_sec` 30-45 % and Newton 2-cycles
- **Bites:** `LadrunoHSSmall` after the stage 0 -> 1 flip or `resetSmallStrain` (WP-282 G19),
  i.e. every staged HSsmall analysis (gravity in stage 0, then cyclic or dynamic loading). Both
  resets zeroed H, `is_virgin` and `gamma_hist_max`, but the extended-Masing rejoin
  (`hssmall_predictor`, `LadrunoHSKernel.h`) measured `gam_dev_new = |e_dev_new|` and re-seeded
  `H := e_dev_new` from the STRAIN ORIGIN, and `e_dev` keeps `dev(eps_stage0)`. The first
  reversal-then-reload past the post-reset maximum therefore loaded the K0 gravity strain into
  H: |H| 6e-4 to 1.1e-3 against a stage-1 history of 1e-5 to 5e-5. With ongoing volumetric strain
  the total norm keeps growing, so the rejoin fired at the very first reversal.
- **Two symptoms.** (1) Wrong result: a staged point and its `-sig03` twin at the same stress
  diverge from the first rejoin (6.9e-3 relative in pure shear, 6.2e-2 with compaction); the
  Masing closed form is off by 13 % of tau after the flip and 17 % after `resetSmallStrain`.
  (2) Convergence: the reset decision is taken per trial, direction by direction, on the
  eigenvectors of the increment (`w_a = [vals_a Hhat_aa >= -1e-16]`). With a contaminated |H|,
  an ordinary shear increment sits near `Hhat_aa = 0`, and the decision toggles between Newton
  iterates with `G_sec` jumping 30-45 % (static column: 40912 <-> 31108; Newmark: 54.7k <-> 79.1k,
  in regime 1 on the plane-strain z eigenvalue). Newton then sits in an exact 2-cycle (|dU|
  3.14e-7, Norm R alternating 0.0102 / 0.0072) that sub-stepping does not cure: a 10-quad
  column refused at reverse step 40 of a static cyclic push and at step 7 of a Newmark run, both
  with `-cornerSens fd` and `dual`, while plain HS on the same decks converges every step.
- **Fix (WP-285 G08):** a per-point origin `HSState::e_dev_ref`, 0 at the start, `dev(eps)` at
  the flip and at `resetSmallStrain`; the rejoin test, `gamma_hist_max`, the H re-seed and the
  split `dG_sec/deps` (hand form and `hssmall_dgsec_deps`) use `e_dev - e_dev_ref`. Wire 77 -> 83
  (pre-WP-285 databases fail closed). Every path without a reset with nonzero strain keeps its
  bits (`x - 0.0 == x`; the WP-268 bit-identity lane). After it: twin 2e-13 / 1.7e-11 kPa, closed
  form 1.8e-14 kPa, static column 200/200 (max 3 iterations), Newmark 400/400 (max 4).
- **Not fixed (#1262):** the reset decision is still per trial and discontinuous; F1 only shrinks
  the jumps. A per-step latch (F2) would close the toggle on its own but moves converged results
  (0.41 kPa static); it is a follow-up option (slot 30 bit 9 or higher), not the default. F1 also
  moves where the toggle fires: the same column with `-OCR 2` (probe `dyn_hss_ocr2`), which
  converged every step before G08 (400 / 400, mean 2.95 iterations), now 2-cycles at Newmark step
  78 (|dU| 1.471076e-6 for 50 iterations; element 5, GP 1, regime 1, `G_sec` 51962 <-> 101436),
  on Esmeralda (Linux, 1fa753c38) and on Windows (6c9b36b31) to the same digits. Owner decision
  2026-12-10: pin it, ship G08 (strict xfail `test_g08_ocr2_newmark_column_two_cycle`).
- **Also open (#1263):** the reset-projector derivative `hssmall_dgsec_deps` drops a kept/reset
  pair below `kResetGapFloor` x max(l_max, |H|_F), so a large stage-1 history against small
  increments still loses that term (G08 shrinks |H|, it does not change the floor).
- **Rule:** a reset of a history variable must reset EVERY origin that history is measured
  from (here the rejoin's deviatoric-strain origin, with H). Test it with a staged point against
  its `-sig03` twin at the same stress on the same strain increments: the two must agree to
  round-off from the first post-reset reversal on.
- **Gates:** `tests/test_wp285_g08_hssmall_strain_origin.py` (twin, static and Newmark columns,
  Masing closed form after the flip and after `resetSmallStrain`, database round trip; the
  `-OCR 2` Newmark column as a strict xfail that accepts only the #1262 2-cycle near step 78);
  `tests/test_ladruno_hs_oracle.py::test_g08_strain_origin_*`; `tests/ladruno_hs_kernel_check.cpp`
  exits 24 (twin) / 25 (`initialize_state_from_stress` keeps a stale origin) and its ORIGIN rows;
  `tests/ladruno_hs_dual_check.cpp` ORIGIN rows (dGe_deps vs FD, twin, the pre-WP-268
  transcription must miss).
- **Generalises to:** any hysteretic memory measured from a reference state (Masing / Iwan
  back-strain, bounding-surface projection centres, kinematic-hardening back-stress origins)
  that a staged analysis "resets": reset the reference with the memory, or the gravity state
  re-enters the first cycle.
