---
wp: WP-278
title: "LadrunoSANISAND without -dualTangent runs the DUAL tangent (with a safe first step) since WP-278; old pins of TanType 2's tangent move"
date: 2026-12-01
status: "open"
---
### A `LadrunoSANISAND` deck without `-dualTangent` changed its Newton path in WP-278: the default tangent is now the dual one, with a safe first step after the stage flip
- **Bites:** every `LadrunoSANISAND` deck on `IntScheme` 1 or 2 with `TanType 2` (the
  ADR-86b parser default) and no `-implex`. From WP-278 on, such a deck runs mode 2, "default":
  the dual tangent of WP-272 (the exact derivative of the executed ModifiedEuler chain, or the
  implicit-function tangent at the CPPM root, capped at 3 ||Ce||, above which it hands out
  `mCep`), EXCEPT in the safe step: the safe step covers each point's first real plastic step
  after the flip, and the retry after any failed step. There it hands out what `-dualTangent
  off` hands out (`mCep_Consistent`) and runs no dual pass. The
  stress update is the same bits in every mode, so a zero-free-DOF deck commits the same state;
  the `tangent` response, the Newton path, the iteration counts and every free-DOF answer move.
  A pin taken before WP-278 on such a deck is a pin of the OLD tangent.
- **The three modes.** `tangentMode` reads `[exact, raw mode]`: off `[0, 0]`; an explicit
  `-dualTangent on` `[1, 1]`, exactly WP-272's (no safe step); the default `[1, 2]`.
  `setParameter ... dualTangent` takes 0, 1 or 2 (2 puts a point back on the default; under
  DDM sensitivities 2 is refused like 0, because its safe step commits on the robust tangent).
  `dualTangentStats` gains [8] (updates inside the safe step), [9] (armed now) and [10]
  (re-arms after a failed analysis step).
- **The safe step, exactly.** ARMED by an accepted commit on stage 0 (never by a trial).
  CLOSED by the first accepted commit on the plastic stage whose strain increment
  `||eps - eps_n||` exceeds 1e-10 (reversalTol's default, as a fixed constant because
  reversalTol may be 0). A hold after the flip does NOT close it: on the review's footing the
  hold's increments are ~1e-19 and every point moves > 7e-7 in the first real push step. Do not
  close on "the first commit" or on `ops_Dt`/`mPrimed`: that hold has dt = 0.1 and primes the
  point. A failed step does not close it (the retry runs on the old tangent again), and in mode
  2 a failed step RE-OPENS it at every point whose reverted trial was real (`||eps - eps_n|| >
  1e-10`, measured in `revertToLastCommit` before anything is restored; a revert with no trial
  since the commit changes nothing): after a cut the dual's next step failed on the review's
  footing where `off` ran (quirk WP-278-a-reverted-step-is-not-invisible). That re-arm happens
  ONLY on a revert an analysis makes because a step failed: `Domain::revertToLastCommit()`
  cannot tell, so a process-wide flag (`ladrunoFailedStepRevert()`, `LadrunoMaterialStatus.h`)
  is set by an RAII scope around the reverts on the failure branches of StaticAnalysis::analyze, DirectIntegrationAnalysis::analyzeStep, VariableTimeStepDirectIntegrationAnalysis::analyze and `mpm analyze` (its res == -1 branch; its res == -2 abort is not flagged, since nothing retries until `mpm reset`). Drivers that revert by design
  (LadrunoStaggeredDriver's fixed-stress iterations, the MPM implicit and two-phase loops,
  contact, CentralDifferenceLadruno, LadrunoDynamicRelaxation, ...) do not set it: before the
  flag the staggered driver re-armed every point on every step (24 re-arms a step on a 6-quad
  column, ~93 % of the updates on `mCep_Consistent`, no failure at all; review of #1216).
  Any other analysis class (the domain-decomposition ones of OpenSeesSP, which the fork does not
  support; BasicAnalysisBuilder, which the fork does not compile) retries a failed step on the
  dual. Going back to stage 0 and committing re-arms it; `revertToStart` clears it except under
  InitialStateAnalysis. A point with no stage-0 commit never arms: mode 2 is then mode 1, bit
  for bit, as long as no step fails (a failed step re-arms it, as at any point). That includes
  elements added AFTER the flip (staged construction): they copy an unarmed prototype, so
  their first plastic step runs on the dual. Gated on a
  free-DOF cube that is plastic from its first step and converges every step; a first version
  flipped a footing before gravity, failed every step in both modes, and so compared two
  identical failures. The armed flag travels in `getCopy` and in the existing `LWIRE_DUAL` wire slot (3 =
  default and armed), so older databases still restore 0 or 1 unchanged.
- **Why a dual default (owner, 2026-12-01, program #1174):** on the SFIM model (9,248 SANISAND
  elements) a run on `mCep_Consistent` -- about `(1 + T) Cep` after any drift correction, O(1)
  off the map's derivative (quirk WP-272-tantype2-chain-reset-by-drift-correction) -- reached a
  DIFFERENT load path, -29 % settlement at step 20 against a 1e-8 reference (#1215); the dual
  and TanType 1 agreed with the reference. **#1215's cause is not proven.** On the three
  standard decks of `tests/_testbed/sanisand_newton_count.py` (research bench
  `07_dsan_measurement.md`, normal tolerance, total Newton iterations with failed steps in
  brackets, old default vs dual): cube_mono 4040 (4) vs 334 (0), wall 3.34 vs 1.62 s;
  cube_cyc 2183 (2) vs 346 (0), wall 0.91 vs 0.92 s; footing 325 (1) vs 109 (0), wall 2.73
  vs 1.95 s. Those are those three decks, not a general rule.
- **Why the safe step (owner, 2026-12-03, review of #1216):** on a staged plane-strain strip
  footing an explicit `on` failed the first push after the flip on the Windows build, where
  `off` ran (on that deck pass/fail differs by platform: quirk
  WP-278-staged-strip-pass-fail-differs-by-platform). The safe step guarantees step 1 only;
  later steps may still fail on some platforms, and a retry of a failed step runs on `off`'s
  tangent (quirk
  WP-278-first-plastic-step-after-the-flip-is-not-solved).
- **What it costs, and when to turn it off.** One dual pass costs ~6x a plain ModifiedEuler
  call. Where the linear solver does not dominate (small decks) the review measured 2-4x the
  wall time. Where nobody reads the tangent the dual pass was pure cost: explicit analyses,
  MPM mode F, `ModifiedNewton -initial`, `algorithm Linear`, `ladrunoSANISANDReplay`.
  SUPERSEDED by WP-279 (#1223, the follow-up below): the dual is now computed only when the
  tangent is read, so those runs no longer need `-dualTangent off`.
- **Reproducing a pre-WP-278 run:** `-dualTangent off` restores it bit for bit (the WP-127 /
  129 / 130 byte-id baselines run that way). By the owner's ruling (2026-12-01) `off` is
  accepted on EVERY deck: where the dual cannot act (IntScheme other than 1 or 2, SAS-ME 129
  included; TanType 0 or 1; `-implex`) it is a no-op, and the startup line says so, with no
  WARNING, so a deck can name `off` unconditionally. Engines before that ruling (before
  `4d13ee2d6`) refuse `off` on those decks, and engines before WP-272 refuse the flag
  entirely. An explicit `-dualTangent on` on such a deck is still refused (ADR 86). Where the
  dual cannot act the default is quietly off (one echo line, no WARNING). `-cppmTangent
  vanilla` on IntScheme 2 also turns the default off (the dual would replace the reproduction
  the deck asks for; owner-confirmed).
- **IntScheme 2 at the default local TolR 1e-7 keeps the dual default (owner-confirmed):** the
  implicit-function tangent is the derivative of the CPPM's exact root, not of the return the
  loose local Newton stopped at, yet the WP-272 review measured it off-axis at a median 5.7e-5
  from the FD of the executed return, against 1.7e-2 for the CPPM's own `+CSigma`. Tighten TolR
  (1e-10 .. 1e-12) for a tangent exact to the executed map.
- **The default is decided once, when the `nDMaterial` command is parsed.** A later runtime
  change of IntegrationScheme or TanType keeps the mode; use `setParameter ... dualTangent` to
  change it.
- **Persistence (the trap avoided):** the default lives in the PARSER, applied after
  construction; the member's construction value is still 0. getCopy, recvSelf and the wire
  carry the value they are handed, so a database written before WP-278 (0 or 1) restores it
  unchanged even onto a skeleton built with the new default. A default put in `recvSelf`'s
  fallback, or a "flag absent -> default" read, would have flipped old databases silently. A
  restore that changes the mode the deck's `nDMaterial` line printed says so, once per tag and
  mode (`LadrunoSANISAND tag N: restored with -dualTangent ...`). Gates:
  `tests/test_wp278_sanisand_dual_default.py`, `tests/test_wp278_sanisand_dual_window_cpp.py`.
- **Test rule:** a test ABOUT the old tangent names `-dualTangent off`; a test about the default
  runs the default. WP-278's per-test decisions are in PR #1216.

#### Follow-up (WP-279)
- The dual pass no longer runs in every update (review of #1216, MAJOR-2). An update after which
  nobody has read the tangent runs in double and records its inputs; the first read replays it
  in Dual<6> from the record and hands out the same bits as the eager pass. An update after a
  read runs the dual eagerly, as before, so full Newton keeps its cost (the adaptive strategy).
  `ModifiedNewton -initial`, explicit runs, `Linear -factorOnce` and the replay command compute
  no dual; ModifiedNewton computes about two per step. Measured wall time against `off`:
  TODO-ORCH. `dualTangentStats` grew to 18 slots (quirk
  WP-279-deferred-tangent-is-read-after-the-commit; implementations row WP-279).
