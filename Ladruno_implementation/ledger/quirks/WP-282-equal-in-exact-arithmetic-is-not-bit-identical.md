---
wp: WP-282
title: "A default-path formula restated in an algebraically equal form is not bit-identical: LadrunoHS -sig0 -pop moved by 1 ulp, and by 15 % in the condensed views"
pr: "#1237"
date: 2026-12-09
status: "fixed-by WP-282 (review finding 3); the rule holds for every bit-identity claim"
---
### A default-path formula restated in an algebraically equal form moved `-sig0 -pop` results that were declared bit-identical
- **Symptom:** WP-282 G03 routed the default isotropic `-sig0` / `-sig03` start through the new
  "radial" construction, p_p = max(OCR, 1 + POP/sigma_1) p_eq, instead of the pre-WP-282
  p_p = max(OCR p_eq, p_eq + POP). For an isotropic stress p_eq = sigma_1, so the two are equal in
  exact arithmetic, and the G03 ledger listed isotropic starts as bit-identical. They were not:
  `-sig0 73.1 -pop 50` gave 123.09999999999998 against 123.1 (a 1-ulp move in 3,165 of 10,000 random
  (sigma, POP) pairs), the condensed PlaneStress / PlateFiber copy, whose start stress is (s, s, 0)
  and not isotropic, moved from 100.88 to 85.68, and `-sig0 0 -pop 50` (sigma_1 below p_min) fell to
  the K0nc branch, 50.1 -> 28.49. The validation decks and the bit-identity checks used OCR > 1 with
  POP = 0, where both forms reduce to the same multiplication, so nothing failed.
- **Why:** p_eq (1 + POP/sigma_1) and p_eq + POP round differently, and "isotropic at parse" is not
  "isotropic in every view": a condensed copy zeroes sigma_33 after the parser decided the route.
- **Fix (WP-282 review, #1237):** `ocr_path_for_route` keeps `OCR_PATH_AUTO_ISO` at the start and
  `initialize_state_with_history` calls the memory-free primitive with OCR and POP for it, the
  pre-WP-282 call itself; mirrored in `tests/ladruno_hs_reference.py`. Gates:
  `test_g03_auto_iso_start_keeps_the_pre_wp282_arithmetic` (3D, PlaneStrain, PlaneStress; sigma 73.1,
  100, 0; ==), the oracle's `test_g03_initialize_with_history_closed_form`, and exit 21 of
  `tests/ladruno_hs_kernel_check.cpp` (memcmp against the primitive).
- **Rule:** to keep a default path bit-identical, call the old expression, do not re-derive it. A
  bit-identity claim is tested with `==` on inputs that exercise every term (here POP > 0 and an
  irrational-looking sigma such as 73.1), in every view the material serves (the condensed copies
  re-run the start state on a different stress), and at the clamps (p_min). Round inputs (100, OCR
  1.5) hide 1-ulp moves.
