---
wp: WP-282
title: "LadrunoHS stage 1 -> 0 after stage-1 commits was accepted, and the 0 -> 1 that followed silently re-initialised p_p, gamma_p and the small-strain history"
pr: "#1237"
date: 2026-12-09
status: "fixed-by WP-282 (G19) for LadrunoHS; the residual edge below is open (owner decision)"
---
### LadrunoHS `updateMaterialStage 0` after stage-1 steps silently wipes the hardening at the next stage 1
- **Symptom:** `updateMaterialStage -material <hsTag> -stage 0` (or `parameter ... stage` + `updateParameter 0`)
  after the analysis had committed stage-1 steps returned normally; the next stage-0 steps ran the
  gravity law (stress-independent stiffness), and the next `-stage 1` re-ran the 0 -> 1
  initialisation from the current stress. On an unloaded oedometric cube (`-sig0 100`, three
  2e-3 steps, one 1e-3 unload) p_p fell from 451.78 to 342.42 = p_eq(current) and gamma_p from
  0.00420 to 0.00203, with no message (WP-282 G19, `test_g19_stage_one_to_zero_refused_after_stage1_commit`).
- **Why:** `applyStageTransition` initialises only on 0 -> 1, and any other change just set the
  stage, so 1 -> 0 -> 1 was a hidden re-initialisation. It is easy to hit: the PressureDependMultiYield
  habit is `updateMaterialStage 0` before gravity and `1` after, and staged decks repeat the pair.
- **Fix (WP-282 G19, #1237):** `LadrunoHS::updateParameter` ids 1 / 13 refuse 1 -> 0 once THIS
  Gauss point has committed a stage-1 step (a per-instance flag set in `commitState`, cleared by a
  re-initialising `revertToStart`, i.e. `initStartState`; NOT cleared by `InitialStateAnalysis off`,
  which keeps the state; copied by `getCopy`; on the wire as slot 30 bit 4, so a database restore or
  an OpenSeesSP partition transfer keeps it; a database written before WP-282 restores a stage-1
  point as committed). The warning contains "stage 1 -> 0 refused". (The first G19 cut kept the flag
  off the wire and set it to (stage == 1) in `recvSelf`: a point saved before any analysis then
  refused the PDMY-habit stage 0 after `restore` with the false "has committed stage-1 steps";
  review finding 2, `test_g19_stage1_commit_mark_rides_the_wire`. A flag that gates a refusal
  travels with the state it describes, or every transfer turns it into a guess.) Still accepted: 1 -> 0 before any stage-1
  commit (the PDMY habit on a default stage-1 tag), and after `reset` / `mpm reset`. A same-stage call
  (0 -> 0, 1 -> 1) is now a no-op with no registry write. OpenSeesPy `updateMaterialStage` raises on
  the refusal (summed -1s); `parameter` + `updateParameter` and the legacy Tcl command only warn
  (#1204). `mpm stage <hsTag> 0` after stage-1 steps fails loudly ("a particle material refused the
  stage update").
- **Residual edge (open):** the stage registry is tag-wide, the flag per instance.
  `MaterialStageParameter` stops at the first element (in ascending element TAG, `MapOfTaggedObjects`,
  not creation order) that answers; an element added after the stage-1 commits with a LOWER tag than
  the others has fresh instances (flag false), accepts the 1 -> 0, writes the registry, and every
  other instance of the tag follows lazily, unrefused. Closing it needs a tag-wide "stage-1
  committed" record in the registry (new tag-wide state under the WP-258 rule: main thread, mutex,
  generation bump); left to the owner (G19 open question 1 (c)).
- **Rule:** a material whose stage change re-initialises state must refuse the transition that
  would re-arm it once the state carries history, and say so; a same-value stage call must not
  write tag-wide state.
