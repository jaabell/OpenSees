---
wp: WP-152
title: "InitialStateAnalysis off ends with a domain update on the ZEROED displacements: a SANISAND point's trial jumps by −ε_n (pre-existing, found in WP-152)"
legacy_seq: 538
---
### `InitialStateAnalysis off` ends with a domain update on the ZEROED displacements: a SANISAND point's trial jumps by −ε_n (pre-existing, found in WP-152)
- **Bites:** reading a material's trial state right after `InitialStateAnalysis off` (or taking a step from it) with a strain-driven material that keeps its committed strain under ISA (ManzariDafalias / LadrunoSANISAND).
  - `OPS_InitialStateAnalysis` "off" calls `Domain::revertToStart`, which zeroes the displacements and ENDS with `this->update()`; the material's `revertToStart` keeps σ and ε_n under ISA, so the update integrates an increment of −ε_n.
  - Measured: a NORMAL point at p ≈ 1.77 kPa: trial p 1.769 → 1.731 kPa after ISA off; a separated point reads the same jump as closing (trial re-contact at 2.66 kPa).
- **Rule:** Under ISA, trust the COMMITTED state (and `sepActive`), not the trial read right after "off"; a deck that continues from ISA with SANISAND inherits the strain-frame jump.
- **Workaround/status:** open, not WP-152's (it predates it). WP-152 only makes the separation state survive the ISA revert (review #5).

#### Follow-up (WP-282)
- **LadrunoHS / LadrunoHSSmall join the materials that keep their committed state (strain included) under ISA** (gap G02, #1237). Before, LadrunoHS's `revertToStart` re-initialised the state, so `off` wiped the gravity stress.
- **Workaround: wrap the material in `InitialStateAnalysisWrapper`.** Its strain offset (`mEpsilon_o += mStrain` at the ISA revert) hands the material the committed strain again, so the post-off increment is exactly 0, no jump: LadrunoHS keeps syy -100 kPa after `off` and the hold step moves uy by ~3e-17 m (`tests/test_wp282_hs_initial_state_analysis.py`). The wrapper is what zeroes the displacements without moving the state.
- **Bare (no wrapper):** the jump of −ε_n described above happens (a LadrunoHS oedometer point lands on the tension apex, syy -0.1 kPa) and the next step re-settles to the gravity displacement from the kept committed state (uy -9.338917944214126e-3 against -9.338917944214153e-3, p_p kept), so the displacements are NOT zeroed. Same for every guarded material.
