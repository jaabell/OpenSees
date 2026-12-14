---
wp: WP-282
title: "A runtime phi update on LadrunoHS recalibrated the cap with the K0nc of the first finalize (alpha clamped, or the update refused below about 22 deg)"
pr: "#1237"
date: 2026-12-09
status: "fixed-by WP-282 (G06)"
---
### A runtime `phi` update on LadrunoHS recalibrated the cap with the K0nc of the first finalize
- **Symptom:** `parameter 1 element 1 phi` + `updateParameter 1 30` on a material without `-K0nc`
  (E50 = Eoed = 35000, Eur = 105000, -sig0 100, phi 35) gave capParams [5.0, 1.559e-5]: alpha
  clamped, with no warning before G22, where a fresh phi-30 material has [1.159, 1.393e-5]; phi 25
  gave [5.0, 2.123e-5] against [0.875, 1.329e-5]. Below about 22.3 deg the update was refused at
  every Gauss point ("update refused"), the command returned normally (#1204) and the analysis went
  on at the old phi: a phi-c reduction stopped reducing at a factor of safety of about 1.7, silently
  (GAPS.md G06, probe job 13848; `tests/test_wp282_hs_strength_reduction.py::test_phi_update_follows_jaky_k0nc`).
- **Why:** `HSParams::finalize` resolves an auto K0nc (`K0nc <= 0`) to Jaky ONCE and stores it in
  `K0nc`. The update path reset `alpha_cap` / `beta_cap` to the user values before the re-finalize
  (`user_alpha_cap` / `user_beta_cap`), but K0nc had no user copy, so every later calibration ran
  with Jaky(phi at parse). The K0nc path then moved towards the hyperbolic shear limit as phi fell
  (r_k0 = Rf (1 - K0nc) / (K0nc kf) reaches 0.99 at about 22.3 deg from 35 deg), and finalize fails
  closed there. With Jaky at the CURRENT phi, r_k0 = Rf / 2 for every phi.
- **Fix (WP-282 G06, #1237):** `HSParams::user_K0nc` holds the parser's `-K0nc` (or <= 0 = auto),
  and the update path resets `K0nc = user_K0nc` next to the alpha / beta reset, so an auto K0nc
  follows phi; `finalize` is unchanged. The runtime `K0nc` id (G19) writes `user_K0nc`. Updates that
  do not change phi re-resolve the same bits. The wire keeps 77 doubles: the sign of slot 11 carries
  the status (negative = auto, |value| the resolved K0nc).
- **Moves, by design:** a deck that changes phi at runtime on an auto-K0nc material now gets the
  Jaky K0nc of the new phi: the cap, the stage-0 Poisson ratio, the OCR/POP construction of a later
  0 -> 1 flip and the start state of a later `revertToStart`. A deck that relied on the frozen K0nc
  must pass `-K0nc` (a user value never follows phi). A database written before G06 holds a
  positive K0nc and restores as user-set, i.e. with the old frozen behaviour; a pre-G06 binary reads
  a negative slot 11 as auto and re-resolves it (pre-WP-282 binaries cannot read WP-282 databases
  anyway, G03).
- **Rule:** a runtime update that re-runs a calibration must re-resolve every AUTO input from the
  user's value; keep the user's value next to the resolved one (`user_alpha_cap`, `user_K0nc`).
