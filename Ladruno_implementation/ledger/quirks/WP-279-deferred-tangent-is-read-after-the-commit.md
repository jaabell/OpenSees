---
wp: WP-279
title: "A deferred (lazy) material tangent is read AFTER commitState and after revertToLastCommit: record the update's inputs, never read the members back"
date: 2026-12-05
status: "open"
---
### A lazy tangent that recomputes from the material's members at the read hands out a different tangent on the first Newton iteration of every LoadControl step
- **Bites:** any material that defers its tangent to the read (WP-279's lazy dual for
  `LadrunoSANISAND`, or any future "compute the expensive tangent only in getTangent").
- **The trap:** it looks as if every tangent read follows an update of the same step. It does
  not. `LoadControl::newStep` does not update the domain, so a LoadControl Newton step forms its
  FIRST tangent after `commitState` and before any `setTrialStrain`; it reads the tangent of the
  previous step's converged update. Likewise, after a failed step, `revertToLastCommit` (empty in
  `ManzariDafalias`) leaves the failed trial in the members, and the retry's first tangent is
  that trial's. WP-272's eager pass stored `mCepDual` and `mLadrunoDualValid` at the update and
  kept them across both, so that is the tangent Newton has always received.
- **What moves between the update and the read:** `ManzariDafalias::commitState` copies trial
  to committed (`mSigma_n`, `mEpsilon_n`, `mEpsilonE_n`, `mAlpha_n`, `mFabric_n`, `mAlpha_in_n`)
  and RECOMPUTES `mK`, `mG` and `mVoidRatio`. The IntScheme-1 kernel READS `mG`, `mK` (it never
  writes them: they are the previous update's), and the IntScheme-2 IFT reads `mK`, `mG` and the
  committed state. `ladrunoTrialUpdate` runs the ADR-92 P2-5 guard AFTER `integrate()`, which may
  put `mAlpha_in` back, so even without a commit the member is not the `alpha_in` the update
  used. And the refusal latch restores the trial from the committed state with no update.
- **Do:** record everything the deferred computation reads, by value, at the end of the update
  (`DualRecord`, `LadrunoSANISANDKernelTypes.h`), and let the record survive commit and revert.
  Clear it only where the eager cache was cleared (`revertToStart`, a mode reset, `recvSelf`).
  Check the replay's value lanes against the RECORDED result, not against the members, which
  the latch may have moved.
- **Also:** outputs that some path leaves untouched need their value BEFORE the update. In
  `explicitIntegrateME` the fabric and dGamma keep their old value on the `pn < p_residual`
  reset path (and dGamma where both Delta stages see temp4 ~ 0). Every other output is written
  before it is read.
- **Do not** count the replay in the census or let it warn: it reruns the kernel, so the WP-127
  substep census, the low-p clamp and substep-cap warning budgets and the replay trace must point
  at scratch (the double pass already counted and printed once).
- **A parameter changed between the update and the read** (e.g. `setParameter ... ShearModulus`,
  id 6, which feeds `Params` through the hardening `b0`) does NOT reach the tangent of that
  update: the replay uses the record's `Params`, the ones the update ran with, exactly as the
  eager pass computed D at the update. It reaches the next update. Gated by
  `test_parameter_change_between_update_and_read`.
- **The census changed meaning, and so did reading it.** `dualTangentStats` slots 2, 3, 6 and 7
  (non-finite, capped, last valid, last capped) describe a COMPUTED dual, and under the lazy
  path they read 0 until a tangent read computes it (slot 16 = 1 means a dual is owed). The
  census response is not a reader. A script that reads the stats first and then predicts which
  tangent comes back holds only where the last update ran eagerly, i.e. under full Newton with
  the adaptive strategy, which is not the default since WP-280 (lazy). Read the `tangent` or
  `dualTangent` response first to force it: `tests/test_ladruno_sanisand_dual_tangent.py` (the
  cap check and the plane-strain loop) and `tests/test_wp274_runtime_tangent_switch.py` (the
  saved-state check) relied on adaptive until WP-280 and now read `dualTangent` first.
- **The response grew from 11 to 18 slots** (slots appended, none moved), and so did the MPM
  `particleResponse dualTangentStats` stride (one 18-slot block per particle). An external script
  that slices by 11 must change.
- **The strategy is not on the wire** (`sendSelf` carries the mode and the armed flag, not
  `dualTangentStrategy`): an OpenSeesMP copy or a restored point takes the construction default,
  `LADRUNO_SANISAND_DUAL_STRATEGY` or lazy (adaptive before WP-280). This moves cost only, never values.
- **Gate:** `tests/test_wp279_sanisand_lazy_dual_cpp.py` (mutants
  `record_dropped_at_commit`, `record_dropped_at_revert`, `inputs_read_at_the_read`,
  `cppm_inputs_read_at_the_read`, `replay_writes_state`), and the bit-identity legs of
  `tests/test_wp279_sanisand_lazy_dual.py` on LoadControl decks.
