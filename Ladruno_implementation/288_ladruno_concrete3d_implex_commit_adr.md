---
title: "ADR-288 — LadrunoConcrete3D IMPL-EX: the implicit companion at commit, and a commit that never refuses"
project: Ladruno
status: accepted design, owner decisions 2026-12-09 (no code in WP-288)
date: 2026-12-09
wp: WP-288
supersedes: "ADR-31 §16 'Real IMPL-EX behaviour' (the trial-time companion) once implemented"
related: ["ADR-31", "WP-99 commit latch", "ADR-86b refusal contract", "WP-260c2 (#1233)", "#1231", "#1234"]
tags:
  - adr
  - concrete
  - implex
---

# ADR-288 — LadrunoConcrete3D IMPL-EX: the implicit companion at commit, and a commit that never refuses

## 1. Context

### 1.1 What the code does today (origin/ladruno 982915f8e)

Under `-implex` (Tier-2, ADR-31 §4.4) one `returnMap` call does two things
(`LadrunoConcrete3DKernel.h:3323-3428`):

1. **The implicit companion.** `effectiveReturn` (the hardening return map, with the configured `-subIncr` ladder) and
   `damagedUpdate` compute the implicit effective stress, kappa_p, the dual damage and the plastic-strain increment at the trial
   strain (`:3364-3381`). These are stored in `out` and become the committed state and the source of the next step's
   extrapolation (`dwt`, `dwc`, `depl`, `dt_n`).
2. **The explicit response.** The reported stress is built from the COMMITTED state alone: frozen damage
   `w~ = w_n + r dw_n`, the frozen plastic-strain increment `r depl_n`, and the elastic predictor from `sigEff_n`. The tangent is
   the secant `D_dam(w~):C0` (`:3394-3426`). `r = dt/dt_n`, clamped to `[0, implexRmax]`.

The reported stress and tangent do not depend on the companion at all. The companion's only consumer is the COMMITTED state.
Yet it runs at every Newton iterate, and its status is the call's status (`:3427 return status;`). A failed companion
therefore refuses the trial (`LadrunoConcrete3D.cpp:605/621`, `LADRUNO_MATERIAL_REFUSED`), and `commitState` latches the same
refusal (`:787-791`).

### 1.2 What this costs (assessment 2026-12-09, study repo `reports/assessment/ladruno_concrete3d_state_2026-12-09.md`)

- **#1231 (R3, CR-01; confirmed by the adversarial checker).** Under `-implex` the refusal set is identical to Tier-1's
  (72/72 return codes agree). A one-brick model preloaded to 40 / 150 / 400 eps_cr and then given one large step refuses
  (`analyze()` returns -3), although the explicit stress it would have reported is finite and well defined. In the direct
  return, live heavily cracked points (omega_t 0.9-0.998, kappa_p 1e2-1e3) refuse 147/789, 77/156 and 32/75 trials at
  |deps| = 1e-2 (R2, measured, not re-verified by the checker).
- **No saving per iteration (P7, P11).** K&R 3PB: `-implex` costs 1.02x implicit per iteration. L&W beam 5: 107 vs
  100 ms per iteration. IMPL-EX's value is fewer iterations and fewer cuts, not cheaper ones, because the companion (the
  expensive part: return map, eigendecompositions, sub-increment ladder) runs at every iterate.
- **A commit-time refusal is terminal (CR-02; WP-260c2's quirk fragment).** `Domain::commit()`
  (`SRC/domain/domain/Domain.cpp`, the WP-99 `ladrunoPendingCommitRefusals()` block) cannot cut a step: nodes and sibling
  integration points have already committed, so it reports the commit INCONSISTENT and aborts (-1). WP-260c2 first moved the
  companion to `commitState` and refused there on failure (`-implexCommit`, and the #1231 change 5b562c4bc); the owner dropped
  both on 2026-12-09 because they turn a recoverable trial refusal into an abort. In the assessment's stdBrick continuation
  a commit refusal left the nodes at 0.6 against the last good 0.004, and the next step gave sigma_xx = -8858 MPa under IMPL-EX
  (numbers measured by the code_review assessor, not re-run by the checker).

### 1.3 The constraint

The companion has to move to commit to remove both the per-iteration cost and the #1231 refusal. Once it runs at commit it
**must not refuse**, because nothing can undo the commit. This ADR decides what a commit does when the companion fails.

## 2. Decision (proposed)

### D1 — The companion runs once per step, in `commitState`, at the converged strain

- `setTrialStrain` under `-implex` evaluates only the explicit stress and the secant from the committed state (the
  `:3394-3426` block, factored into its own kernel entry, e.g. `implexExplicit(mp, strain, in, dt, sigma, Dtan6)`), and records
  what the companion will need: the strain, `dt` (or the `LadrunoImplexClock` factor, see D6), the view and the condensed
  strain of the condensed views.
- `commitState` runs the companion (`effectiveReturn` + `damagedUpdate`, the same code as today, with the same `-subIncr` mode)
  from the committed state to the recorded converged strain, then stores the result as today.
- **Equivalence guarantee.** The companion is a pure function of (committed state, strain, dt, Params). Today the committed
  state is the companion evaluated at the last iterate's strain, which IS the converged strain. Therefore wherever today's
  companion converges at every point of every step, the deferred path commits **bit-identical** states and reports
  bit-identical stresses (gate G2). Only runs that hit a companion failure change.
- Trial-time refusals that stay: a non-finite trial strain or a non-finite explicit stress (the WP-260c2 daf08f5f3 idea).
  The explicit stress needs no iteration, so nothing else can fail at the trial.

### D2 — A failed companion at commit falls back to an explicit commit; it never refuses

Ladder at commit, every rung deterministic:

1. The companion with the configured `-subIncr` mode (deterministic by default: the `n`, `2n`, `4n` chain and the bounded
   adaptive rescue, ADR-31 §16).
2. **Explicit commit.** If every rung fails, commit the extrapolated state that produced the stress the global equilibrium
   actually used:
   - damage `w~_t = w_t,n + r dwt_n`, `w~_c = w_c,n + r dwc_n` (already clamped to `[0, 1)` by the explicit block;
     non-decreasing whenever `dw >= 0`, which the implementation must verify under `-tcTemper proj` before relying on it);
   - plastic strain `epl_n + r depl_n`; effective stress `sigEff = sig_bar_x` (the elastic predictor of the frozen plastic
     increment, already computed for the reported stress);
   - `kappa_p = kappa_p,n + r dkappa_p,n` (this needs one new committed field, `dkp`, the last increment of kappa_p) and the damage drive
     histories advanced the same way, or held, whichever keeps `damagedUpdate`'s monotonicity checks valid at the next step;
   - next-step increments: `dwt = w~_t - w_t,n`, `dwc = w~_c - w_c,n`, `depl = r depl_n`, `dt_n = dt`. The point keeps
     extrapolating at its last known rate.
   The committed nominal stress then equals the reported one for that point: the committed state is consistent with the
   equilibrium the domain committed. What is lost is the implicit correction for one step at one point. That is the
   ordinary IMPL-EX error, now unbounded only at the points that fell back.
3. Book-keeping: a per-instance census `implexFallbacks` (getResponse), a rate-limited warning that names the tag and
   says "explicit commit" (never "refused", never "elastic-trial fallback"), and the IMPL-EX error estimate of D3 set to
   +inf for that step so recorders and step control see it.

**Rejected alternatives.**
- *Refuse at commit.* Terminal (1.2): an abort with an inconsistent model.
- *Refuse at the trial (status quo).* Keeps #1231 and the per-iteration cost. Survives only as the opt-in of D4.
- *Freeze the internals (commit the old state with the new strain).* The committed damage would then contradict the stress
  the domain equilibrated with (the explicit one used `w~`, not `w_n`), and the next extrapolation would restart from zero
  rate. Inconsistent in the same way the abort is, only silently.
- *Commit the companion's last unconverged iterate.* Not admissible by construction (it failed); the review-3 history shows
  unprojected iterates leaving the admissible set (dlam < 0, kappa_p < 0).

### D3 — The IMPL-EX error is measured at commit and exposed; it does not refuse

At commit both the extrapolated damage `w~` and the implicit damage `w_impl` exist, so the Oliver-style error
`e = max(|w_t,impl - w~_t|, |w_c,impl - w~_c|)` is free. v1 stores it per point (getResponse `implexError`, a recorder
column) and keeps a per-step domain maximum readable from the interpreter. Using it to **cut** a step would need the check
at the trial (as ASDConcrete3D's `-implexControl` does, `ASDConcrete3DMaterial.cpp:1735-1756`, by running the implicit solve
at every iterate) or a step-advice hook that a load-control integrator reads after commit. The hook is out of scope here;
Q3 asks the owner.

### D4 — `-implexControl tol tmin`: the trial-time companion, opt-in, refusing at the trial

For users who want error-controlled steps now, `-implexControl` keeps today's behaviour (the companion at every iterate) and
adds ASDConcrete3D's error rule: refuse the trial when `e > tol` while `dt >= tmin dt_0`, and refuse when the companion fails.
Every refusal is at the trial, so it is recoverable on forwarding hosts (`LadrunoBrick`, `LadrunoQuad`, `LadrunoSolidShell`,
`LogStrainNDMaterial`, `TenNodeTetrahedron`). This is what `Domain.cpp`'s abort message already tells `-implex` users to use
("the recoverable alternative is -implexControl, which refuses at the trial"); today the parser rejects the flag
(ADR-31 §16).

### D5 — Views and hosts

| view / host | under D1-D2 |
|---|---|
| 3D, PlaneStrain | straightforward. |
| PlaneStress, PlateFiber (sigma_22 = 0 condensation) | the condensation Newton iterates on the explicit stress and its secant (linear in strain, so it converges in one or two iterations); the companion runs at commit at the condensed strain the trial recorded. |
| BeamFiber confined (`driveConfinedFiber`) | `-implex` is inert in this view today (`LadrunoConcrete3D.cpp:317-319`); unchanged. |
| LogStrain finite strain | **check before implementing.** `LogStrainNDMaterial::setTrialF` (`:196-210`) recovers eps_e = Ce:tau from the RETURNED stress, not from the implicit effective stress ADR-31 §4.4 [BLOCKING] promised. That gap predates this ADR and also affects Tier-1 damage. D1 does not make it worse (the returned stress is explicit today too), but WP-288's implementation must not build on the assumption that the contract is wired. |
| hourglass-shadow probes (`LadrunoQuad::commitHgShadows`, `LadrunoBrick`) | the shadow copies run their own trial/commit cycle inside `LadrunoProbeCommitScope`. Today their companion runs in `setTrialStrain`; under D1 it runs in their `commitState`. Same count, no new refusal path (the scope already mutes probe refusals). |
| Explicit dynamics (Tier-3) | `implex` is false; unaffected. |

### D6 — Order and state rules at commit

- `DisplacementControl::newStep` and similar integrators form the tangent right after `Domain::commit()` and before a new trial
  (the WP-260c2 quirk). `getTangent()` after commit returns the last trial's secant, which is unchanged by the companion.
  This does not stall Newton: any SPD-ish iteration matrix serves the first iterate under IMPL-EX.
- `revertToLastCommit` / `revertToStart` discard the recorded trial; nothing is pending across a commit, so
  `sendSelf`/`recvSelf` gain only the new committed fields (`dkp`, the census, the error).
- Recorders run after the commit and see the implicit (or explicit-commit) damage, as today. A `getResponse` during a trial
  reports extrapolated damage; document it.
- The extrapolation time base stays `r = dt/dt_n` with `ops_Dt`. `LadrunoImplexClock` (`step|pseudo`) can be offered later
  without changing this ADR; WP-260c2's `-implexClock` was dropped with the deferral.
- WP-259 threading: `commitState` runs in the serial commit loop (P8), so the companion moves from the threaded update into
  the serial commit. The net work is still lower (one companion per step instead of one per iteration), but on threaded
  runs the speed-up is smaller than the iteration count suggests. Threading the commit loop is WP-260's call.

## 3. Gates (done when)

- **G1 — #1231 class.** The assessment's construction (`runs/assessment_2026-12-09/challenge/c4_implex_refusal.py`: one
  LadrunoBrick preloaded to 40 / 150 / 400 eps_cr, lateral -0.2, then one large step) under `-implex`: `analyze()` returns 0,
  the census counts the explicit commits, and the continuation stays finite. WP-284's strict-xfail pin for this case flips
  to a pass. The same deck under `-implexControl` refuses at the trial and the step cut recovers.
- **G2 — equivalence.** On every `-implex` deck of the study (K&R coarse, L&W beam 5, PV20/PV19/PV27, A&I, C3 IMPL-EX) and on
  the fork's `-implex` tests: wherever the reference build's companion never fails, committed states, reported stresses
  and recorder outputs are bit-identical to ladruno at the parent commit (WP-260's G-BYTE battery, `Ladruno_scripts/wp260c2_gbyte.py`
  on #1233's branch, is the template). The libmmt and glibc replay records do not move, because no trial-time value changes.
- **G3 — cost.** Per-iteration cost of `-implex` on K&R and L&W, measured as in the assessment's performance dimension
  (interleaved A/B, at least 5 reps): report the ratio against today's `-implex` and against ASDConcrete3D `-implex`. The expected
  ratio against today's is well below 1, because the explicit block is an elastic predictor plus one eigendecomposition. The
  gate is the measurement, not a target.
- **G4 — explicit-commit quality.** On forced companion failures (a kernel test hook that makes the companion report failure),
  (a) the committed nominal stress equals the reported one to round-off; (b) the following 20 steps converge and their
  companions succeed or fall back again without growth of the error; (c) `EnergyBalance` stays bounded on a K&R run with
  injected fallbacks at 1 % of the points.
- **G5 — no commit refusal from Concrete3D under `-implex`.** A static check (or a `ci/check_quirk_patterns.py` rule) that
  `commitState`'s IMPL-EX path never calls `ladrunoNoteCommitRefusal`, plus a test that asserts the WP-99 counter stays 0 across
  the G1 deck on a discarding host (vanilla `stdBrick`) as well as on LadrunoBrick.
- **G6 — condensed views.** PV20 `-implex` (layered ASDShellQ4) bit-identical (G2) and sigma_22 condensation iterations
  counted and reported.
- **G7 — field decks.** jaabell's 27 dumped states and the `v_lad` / `m200` decks of #1231
  (`~/ladruno_build_test/c1231/` on esmeralda): no refusals. The `v_lad` divergence at step 275 is expected to persist (on
  #1233's build it diverges with no refusal at all; WP-260 measurement 2026-12-09), so G7 reports the outcome. Passing does
  not depend on it.
- **G8 — `-implexControl`.** Error-controlled steps on K&R: refusals only at the trial, the step cut recovers, the result is
  within 1 % of implicit Tier-1 at a stated tolerance.

## 4. Owner decisions (2026-12-09, recorded on #1238)

- **Q1 — default or opt-in: DEFAULT.** `-implex` itself becomes the deferred path. G2 proves it bit-identical wherever
  today's companion converges, so only runs that refuse today change (#1231's class, and the aborts on discarding hosts).
  `-implexControl` keeps the trial-time behaviour. The implementation develops behind a temporary flag and flips the
  default in the same PR once G2 passes, so no released build carries two IMPL-EX behaviours.
- **Q2 — fallback policy: EXPLICIT COMMIT ONLY.** No `-implexStrict` abort in v1: a commit-time abort is the harmful case
  (CR-02). Users who prefer a stop to one uncorrected step use `-implexControl`, which refuses at the trial, where the step
  cut recovers. Every explicit commit is counted, warned and given an infinite error estimate (D2 step 3).
- **Q3 — error-based step control: NOT YET.** v1 exposes the error per point (D3), and the implementation measures its
  size on the study's `-implex` decks. A step-advice hook, if the numbers justify it, is one WP shared with WP-260
  (LadrunoHS and the cohesive hinges would use the same mechanism).
- **Order.** The implementation follows the units-free tolerance fix (assessment V1). Both wait for #1233 to release the
  Concrete3D files.

## 5. Out of scope

- Units-free tolerances (assessment V1), the Tier-1 Newton stall at the dead-point crossing (V2), material-call cost
  (P2/P3, eig3sym's absolute stop), the C3 crawl (defect #20): separate concrete WPs after #1233 merges.
- LadrunoHS IMPL-EX (WP-260's), the cohesive hinges' `LadrunoImplexClock` use, threading the commit loop (WP-260).
- The LogStrain eps_e recovery gap of D5: filed as #1257 (blocked by #1233; implemented with this ADR, the recovery moves to LogStrain::commitState).

## 6. Implementation sketch (for the follow-up WP, after #1233 merges)

1. Kernel: split `returnMap`'s Tier-2 block into `implexExplicit(...)` (trial) and keep the companion as is; add
   `implexExplicitCommitState(mp, strain, in, dt, out)` (D2 step 2) and `dkp` to `State`.
2. Wrapper: under `-implex` without `-implexControl`, `integrate()` calls `implexExplicit` only and records the companion's inputs;
   `commitState` runs the companion, then D2's ladder, then the census/error; it never calls `ladrunoNoteCommitRefusal` on this
   path. `-implexControl` keeps today's `integrate()` plus the error rule.
3. Parser: `-implexControl tol tmin`; responses `implexFallbacks`, `implexError`.
4. Tests: G1, G4 (with a kernel failure hook), G5 static rule, G6, G8; WP-284's pins updated.
5. Kernel check / replay: no recorded value moves (G2); add a replay record class for an explicit commit.
6. Ledger: implementations row, a quirk fragment "IMPL-EX: run the companion at commit, never refuse there", and a
   follow-up on ADR-31 §16.
