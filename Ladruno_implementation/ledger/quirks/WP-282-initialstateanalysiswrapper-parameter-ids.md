---
wp: WP-282
title: "InitialStateAnalysisWrapper forwards vanilla ids 1/10-13 as the wrapped material's ids, drops its strain offset in getCopy, keeps it across a real reset, and returns 0 from setTrialStrain"
date: 2026-12-09
status: "open"
pr: "#1237"
---
### `InitialStateAnalysisWrapper` forwards vanilla ids 1/10-13 as the wrapped material's ids: `cohesion <wrapperTag>` sets the LadrunoHS STAGE
- **Fixed in WP-282 (G02, #1237):** the wrapper's `setParameter` answered only its five own names
  (`updateMaterialStage`, `shearModulus`, `bulkModulus`, `frictionAngle`, `cohesion`) aimed at the
  wrapper's tag and returned -1 for every other name, so a wrapped material was unreachable by
  `updateMaterialStage <its own tag>` ("no effect with material tag ..."), `parameter`/`setParameter`
  and the WP-274 tokens; and `updateParameter` returned 0 whatever the wrapped material said. Now every
  other name is forwarded, an owned name is forwarded when aimed at the WRAPPED material's tag (and
  stays refused for any other tag, as vanilla), and the code is returned.
- **Why an owned name aimed at a third tag is NOT forwarded:** some wrapped materials do not check the
  tag (stressDensity / StressDensityModel claim every `updateMaterialStage`; DruckerPrager claims every
  `shearModulus`/`bulkModulus`), and `MaterialStageParameter` stops at the first element that claims
  `updateMaterialStage`. Forwarded blindly, `shearModulus 99` changed a wrapped DruckerPrager's G
  (measured in WP-282; gate `test_wrapper_owned_name_reaches_only_the_wrapped_tag`). The same
  materials used BARE still claim names aimed at other tags (vanilla, not changed here); every
  non-owned name is forwarded, so a wrapped one now behaves as it does bare.
- **Still open -- the five owned names keep vanilla's ids** (1 updateMaterialStage, 10 shearModulus,
  11 bulkModulus, 12 frictionAngle, 13 cohesion) and the wrapper passes them to the wrapped material's
  `updateParameter` unchanged. Those ids are the UW soil materials' (PIMY / PDMY family). For
  LadrunoHS they mean 10 OCR, 11 pop, 12 rho, 13 stage, so `parameter ... cohesion <wrapperTag>` sets the
  HS stage (before G22 to `int(value)`, for any value), and `shearModulus 50000 <wrapperTag>` sets OCR = 50000, silently. Address
  the wrapped material by ITS tag (`cohesion <hsTag>` reaches HS id 5, `c`), never the wrapper's, for
  anything but `updateMaterialStage`.
- **Since G22 (WP-282, measured on a stdBrick with HS tag 2 inside wrapper 1):** `cohesion <wrapperTag>`
  with any value other than 0 / 1 is refused by HS's stage check ("stage wants 0 (elastic) or 1
  (plastic)", once per Gauss point; the `parameter` route does not raise) and the stage is unchanged;
  0 or 1 still flips it (1.0 flipped and initialised p_p). `updateMaterialStage -material <wrapperTag>
  -stage 2` raises. `shearModulus` / `bulkModulus` / `frictionAngle <wrapperTag>` reach HS ids 10/11/12,
  which now refuse OCR < 1, pop < 0 and rho < 0 ("OCR wants OCR >= 1", "pop wants pop >= 0", "rho wants
  rho >= 0"), but any value inside those bounds is still stored silently: `shearModulus 50000
  <wrapperTag>` still sets OCR = 50000.
- **Still open -- `getCopy` drops the strain offset:** it builds a new wrapper from the wrapped
  material's copy, with `mEpsilon_o` and `mStrain` zeroed. A copy taken after `InitialStateAnalysis off`
  (an element built later from the prototype, a `getCopy`-based clone) restarts from the material's
  committed strain with no offset, i.e. sees the WP-152 jump of −ε_n.
- **Still open -- a real reset keeps the offset:** `revertToStart` adds `mStrain` to `mEpsilon_o` under
  ISA and never zeroes it otherwise, so `ops.reset()` after a wrapped ISA run (flag off) resets the
  material but keeps the offset: the rerun starts from the offset strain. One-line vanilla fix
  (`else mEpsilon_o.Zero();`) left to the owner (G02 open question 3).
- **Still open -- `setTrialStrain` returns 0 always:** the wrapped material's refusal (WP-99 /
  ADR-33 contract) is discarded at the update; it reaches `analyze` only through the WP-99 commit latch.
- **Gate (the fixed part):** `tests/test_wp282_hs_initial_state_analysis.py::test_wrapper_forwards_what_it_does_not_own`.
