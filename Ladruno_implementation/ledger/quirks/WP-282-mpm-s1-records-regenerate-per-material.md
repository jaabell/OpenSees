---
wp: WP-282
title: "Regenerating an MPM S1 record rewrites every leg; the SANISAND IS2 legs of s1_onepoint_options.json no longer reproduce on the WP-282 base build"
pr: "#1237"
date: 2026-12-09
status: "open, #1254 (rule; the IS2 drift is pre-existing and not investigated)"
---
### Regenerating `s1_onepoint_options.json` moves the SANISAND IS2 legs although nothing in SANISAND changed
- **Symptom:** WP-282 (G03) changed only the LadrunoHS stage 0 -> 1 flip state and had to regenerate
  the HS legs of `tests/data/mpm/soil/s1_onepoint.json` and `s1_onepoint_options.json`. A full
  regeneration (`tests/mpm_soil_reference.py`, `leg_onepoint()` / `leg_onepoint_options()`) also
  rewrote the six `sanisand_is2_*` legs of `s1_onepoint_options.json` (837 to 3215 numbers each,
  `fe_self_consistency` included). The `sanisand_*`, `sanisand_is129_*` and `sanisand_implex_*`
  legs came out byte-identical.
- **Why:** not G03. The SANISAND legs regenerated on the pre-G03 build (G22 source, stamp
  `9db7176ac`) and on the G03 build are byte-identical to each other, and the IS2 legs of both differ
  from the committed record (written on `7c932089c`). `fe_onepoint` is a pure FE run (one LadrunoBrick,
  every node prescribed) and no SANISAND file includes `LadrunoHSKernel.h`. Something between
  `7c932089c` and `32851315c` moved IntScheme 2; the cause was not investigated.
  `test_ladruno_mpm_soil_options.py::test_option_is2_shear_envelope[sanisand_is2_ps_shear-A]`
  already failed on the pre-G03 build (run of 2026-12-09, 1 failed / 179 passed), and may be the
  same drift.
- **Rule:** a WP that moves ONE material regenerates the S1 records and splices only that
  material's legs into the committed files, keeping every other leg and the record's original
  `build` / `engine` / `date` byte for byte, with a `regenerated` block (WP, legs, build, engine,
  date) next to them. Before committing, check that every pre-flip step of a regenerated leg is
  unchanged and that the moved flip state equals the oracle's prediction (G03: `stage_transition_state`).
  A wholesale regeneration would silently re-baseline the other material's legs to whatever the
  current build does.
- **Open (#1254):** whether the IS2 legs should be re-recorded (an owner decision for the MPM program, #1075).
