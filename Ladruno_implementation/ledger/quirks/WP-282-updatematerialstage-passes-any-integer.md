---
wp: WP-282
title: "updateMaterialStage -stage 2 is accepted by any material that does not range-check its stage id; LadrunoHS stored it in its tag registry"
pr: "#1237"
date: 2026-12-09
status: "fixed-by WP-282 for LadrunoHS (G22); the rule holds for every material with a stage"
---
### `updateMaterialStage -stage 2` is accepted by any material that does not range-check its stage id
- **Symptom:** `updateMaterialStage -material <hsTag> -stage 2` (a PressureDependMultiYield /
  DruckerPrager habit), `-stage 7` or `-stage -1` returned normally on LadrunoHS, and the material
  became elastoplastic at every Gauss point of the tag WITHOUT the stage 0 -> 1 initialisation of
  p_p and gamma_p: p_p stayed 100.0 instead of 136.8, and a shear step gave gamma_p 0.00862 on both
  elements of a two-brick deck, including the one `MaterialStageParameter` never reaches (WP-282
  probe, condensed-pin set, `-sig0 100`). Id 13 (`parameter ... stage`) did the same with 2.0 and
  truncated 0.5 to stage 0.
- **Why:** `OPS_updateMaterialStage` and `MaterialStageParameter` forward any int, and each
  material gives it its own meaning: PDMY / DruckerPrager use 0/1/2, LadrunoHS and LadrunoSANISAND
  0/1. LadrunoHS wrote the value into its tag-keyed stage registry (`ladrunoHSTagStageMap`, which
  every instance syncs lazily) and `applyStageTransition` initialises only on `newStage == 1`; the
  integrator treats any stage other than 0 as plastic.
- **Fix (WP-282, G22, #1237):** `LadrunoHS::updateParameter` ids 1 and 13 refuse any value other
  than 0 / 1 (id 13 compared as a double, exactly) BEFORE the registry write and the generation bump,
  print "stage wants 0 (elastic) or 1 (plastic), got <v>; refused, the stage is unchanged
  (WP-282)", and return -1. Gate: `tests/test_wp282_hs_input_guards.py::test_g22_runtime_stage_refuses_values_other_than_0_and_1`.
- **How a refusal surfaces depends on the route:** OpenSeesPy `updateMaterialStage` raises
  (`OPS_updateMaterialStage` returns the summed -1s). `parameter` + `updateParameter` and a plain
  `setParameter` discard the return (quirk "`setParameter -val ... <name>` returns OK although the
  object refused the value", #1204): a warning, the stage unchanged. The legacy Tcl
  `TclModelBuilderUpdateMaterialStageCommand` (`SRC/material/nD/soil/TclUpdateMaterialStageCommand.cpp:78`)
  also discards the update's return, so in OpenSees.exe the refusal is a warning, not a Tcl error.
- **Still open (#1256):** id 1 read through the `parameter ... updateMaterialStage` + `updateParameter v`
  double path sees an uninitialised `Information::theInt` (`Information()` does not initialise it;
  `Parameter`'s constructor sets only `theDouble`): the same trap as quirk "`setParameter ...
  stressCorrection` is a silent no-op". Since G22 most garbage values are refused, but a garbage 0 or
  1 still passes silently. Use `updateMaterialStage` or id 13 (`stage`).
- **Rule:** refuse an undefined stage id before writing any tag-wide state.
