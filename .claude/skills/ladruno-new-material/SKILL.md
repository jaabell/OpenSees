---
name: ladruno-new-material
description: >
  Checklist for adding or changing a MATERIAL in the Ladruno OpenSees fork (SRC/material/,
  nD or uniaxial: LadrunoSANISAND, LadrunoNorSand, LadrunoHS, LadrunoHSSmall, LadrunoJ2,
  LadrunoConcrete3D, LadrunoCohesiveHinge, LadrunoCohesiveHingeBiaxial, Bilin,
  ModIMKPeakOriented, Staged*/LogStrain wrappers, ASDPlasticMaterial3D changes,
  ManzariDafalias-family fixes). Use before writing or modifying
  a return map / substepping scheme, getTangent/getInitialTangent, IMPL-EX, getCopy,
  commit/revert, any static or process-wide state, a Tcl/Python material parser, or material
  tests. Every item points to the quirks-ledger entry that explains it.
---

# New or changed material — checklist

Read this before adding or changing a material under `SRC/material/`. Each item names the
quirk heading to grep for in `Ladruno_implementation/ledger/quirks/` (`rg`); read that entry when the item
applies. Items marked **[lint]** are enforced by `python ci/check_quirk_patterns.py`.

## Registration (a new material)

- [ ] classTag, manifest row + test, header stamp, ledger row, banner line: same as an element
      (see `AGENTS.md` and the `ladruno-new-element` guide).
- [ ] The Tcl `nDMaterial` command is a hand-written `strcmp` ladder, separate from the Python
      path: register in both. Quirks: "The Tcl `nDMaterial` command is a hand-written strcmp ladder".

## Process-wide state — the recurring one

- [ ] **[lint]** No process-wide mutable state unless it is reset on `wipe`. `wipe()` does not
      recreate the Domain; reset in `Domain::clearAll()`, or mark the declaration
      `// ladruno-lint: wipe-ok <reason>`. Quirks: "`wipe()` does NOT recreate the Domain",
      "HardeningLawStorage is a process-global", "`ManzariDafalias::mElastFlag` is STATIC",
      "`getCommitTag()` is a GLOBAL monotonic counter". Open instance: PR #841 (SANISAND).
- [ ] `getCopy` makes every Gauss point an instance: a "budget" or latch is per instance unless
      you deliberately make it process-wide. A latch set in place must be copied by `getCopy`,
      and a loud failure must not latch. Quirks: "getCopy must PROPAGATE the latch".
- [ ] `MaterialStageParameter::setDomain` stops after the FIRST element that accepts
      `"updateMaterialStage"`, and never touches the prototype in `Domain::theNDMaterials`:
      a material without a class-wide static stage flag must store stage updates (for both
      `"updateMaterialStage"` and `"stage"`/`"materialState"`) in a ref-counted tag-keyed map,
      apply the stage transition lazily at the top of `setTrialStrain`, and adopt the active
      stage in `getCopy()` without clobbering the map (WP-210 `LadrunoHS`). Quirks:
      "`updateMaterialStage` reaches one element; the static `mElastFlag` hides it".
- [ ] `updateMaterialStage` forwards ANY integer (`-stage 2` is a PDMY habit): range-check the
      stage id in `updateParameter` and refuse an undefined one BEFORE writing any tag-wide
      state (WP-282 G22, `LadrunoHS`). Quirks: "`updateMaterialStage -stage 2` is accepted by any
      material that does not range-check its stage id".
- [ ] A stage change that re-initialises state (HS 0 -> 1) must not be re-armable once the point
      carries history: refuse 1 -> 0 after a stage-1 commit (a per-instance flag cleared only by
      a re-initialising `revertToStart`), and make a same-stage call a no-op that writes no
      tag-wide state (WP-282 G19, `LadrunoHS`). Quirks: "`updateMaterialStage 0` after stage-1
      steps silently wipes the hardening at the next stage 1".
- [ ] A runtime update that re-runs a calibration must re-resolve every AUTO input from the
      user's value: keep the user's value next to the resolved one (`user_alpha_cap`,
      `user_K0nc`), or a value resolved at parse stays frozen and the update calibrates against
      it (WP-282 G06, `LadrunoHS` K0nc). Quirks: "A runtime `phi` update on LadrunoHS
      recalibrated the cap with the K0nc of the first finalize".
- [ ] A runtime parameter name must not CONTAIN "material" or "damp": vanilla quad / stdBrick
      send such a name to the Gauss-point selector (strstr), so aimed at the element it reaches no
      material (WP-282 G19). Quirks: "is claimed by nobody on a vanilla quad or stdBrick".

- [ ] Vanilla materials that keep per-material data in static `...x[matN]` arrays (PDMY/PIMY
      family): a new field needs the constructor store, the `matCount%20` copy loop AND the
      `recvSelf` reallocation, plus a test that creates >20 materials after the one under test.
      Quirks: "hard-coded its critical-state line".

## Threads (WP-107 / WP-192 / WP-258 / WP-259)

- [ ] **[lint]** A material that answers `ladrunoThreadSafeUpdate` / `ladrunoThreadSafeForm` true
      has no plain function-scope static (`thread-static`) and no class-scope static return
      buffer (`thread-class-static`: `static Vector stress;` behind `getStress` is one buffer for
      every thread). Make them `static thread_local`; waive a main-thread-only flag with a reason.
- [ ] Print from a worker only through `opserr` under `LadrunoOutputGuard`, and never call a
      `Py*` API from a loop body: under openseespy a worker has no Python thread state. This was
      the WP-107 ManzariDafalias "segfault on a worker". Quirks: "`opserr` from an OpenMP worker
      under openseespy" (WP-258).
- [ ] A process-wide warn budget ("print the first N"): claim it with ONE `fetch_add` and print
      by the claimed index (`k < N` prints, `k + 1 == N` prints the suppression line). That is
      the serial sequence exactly and cannot overshoot; a check-then-increment can. Quirk:
      "a warn-once budget under threads" (WP-259, `LadrunoConcrete3D`).
- [ ] A process-wide diagnostic accumulator written at commit (IMPL-EX error, refusal counts):
      atomic integers, and per-thread partials folded before any read for FP sums
      (`LadrunoSANISAND` `LadrunoImplexGlobals`, ASDConcrete WP-192). Opt in per option, and
      gate it with a threaded-vs-1-thread bit-identity test on a deck that is really plastic
      (`tests/test_wp258_soil_threads.py`). Quirks: "a static grep is an audit" (WP-107).

## Return map, tangent, substepping

- [ ] A non-converged return map must FAIL (return < 0), never commit `f > 0` as success, and
      the refusal must reach `analyze`: several vanilla elements swallow it. Quirks:
      "`Backward_Euler` ACCEPTS a non-converged return map", "swallow the material's refusal".
- [ ] The work of one `setTrialStrain` must be BOUNDED, and hitting the bound must REFUSE
      (return < 0), never grind on and never force-accept. Newton, line-search and Krylov trial
      iterates can be far off the solution path (|Δu| ~ 1e4 has been observed), so any cost that
      scales with |Δε| (substep counts, recursive halvings, local-Newton restarts) needs a cap,
      and exceeding it refuses so the global step is cut. Three incidents, one rule: PDMY
      `setSubStrainRate` asked for ~1e9 substeps per point, a silent hang (WP-135, #874);
      SANISAND `BackwardEuler_CPPM` recursed up to 2^9 halvings, 12–134 s per failing step
      (WP-130, #868); SANISAND `ModifiedEuler` force-accepted failed substeps at `dT_min`
      (WP-127 finding C, SAS-ME fix WP-129, #871). Test it: feed one wild trial increment
      and assert the call returns < 0 within a wall-clock bound.
- [ ] **[lint]** Never DECLARE inside an unbraced `if` to set an outer variable: `if (p > small)
      Vector r = ...;` makes a new `r` that dies at the `;` (L9). And give every substep
      integrator's tangent an FD gate of its own: ForwardEuler's was wrong twice over and no gate
      saw it (WP-158). Quirks: "has a shadowed `Vector r`".
- [ ] A sub-stepper must hand each sub-step what the un-sub-stepped call would get -- moduli
      INITIALISED (and not taken after a callee wrote them), and EVERY evolved vector advanced,
      elastic strain included. Gate it with an identity the sub-steps must satisfy, not with
      a comparison to another integrator (WP-160). Quirks: "it passes uninitialised `nG, nK`".
- [ ] An invariant-space (p, q) return map needs its tangent checked AT q_tr = 0 (purely
      isotropic strain from an isotropic state): a `q > tol` guard whose `else` keeps only
      `grad_p` drops all shear stiffness (WP-210). Quirks: "ZERO shear stiffness under
      isotropic loading".
- [ ] Where the shear surface passes through q = 0 at the committed state (no shear hardening
      yet), that q_tr = 0 point is a kink: the one-sided limit depends on the Lode angle of the
      perturbation, so the isotropic branch is the limit along ONE direction at most (LadrunoHS:
      the kernel's x = +1, TXC). Gate that direction with a one-sided FD, and every other one as
      "no worse"; a pure-shear gate cannot pass for any isotropic tangent (WP-285 G15). Quirks:
      "An isotropic-branch tangent cannot match the one-sided limit in every direction".
- [ ] A corner return that pins every invariant the strain can move (LadrunoHS: the tension corner
      holding p = p_cut AND q on the failure line or the cap) has a singular consistent tangent: an
      oedometer strain lies in its null space and Newton cannot move (the c' = 1 bare
      InitialStateAnalysis hold, rc -3). Keep a small tangent-only floor there (LadrunoHS: + 1e-3 C_e,
      WP-285 G07 floor) and gate it with a deck whose strain is in the null space. Quirks: "A
      tension-corner return that pins both p and q has a singular consistent tangent".
- [ ] A floored or regularised apex is a small admissible REGION, not a point: the return there must
      apply the same complementarity test as everywhere else (LadrunoHS: the tension multiplier
      lambda_t >= 0; the old floored-apex collapse to p_cut I skipped it, so with psi > 0 the update
      jumped by O(q_tr) and the associated Prandtl strip walled, WP-285 G07). Scan sigma(eps) across
      the cutoff AT the floored apex with dilatancy on. Quirks: "A mean-stress tension cutoff at a
      FLOORED apex that collapses every p_tr <= p_cut trial to p_cut*I skips the tension multiplier
      test".
- [ ] A reset of a history (stage flip, "reset small strain") must reset EVERY origin that history
      is measured from, or the gravity strain re-enters it at the first post-reset cycle (LadrunoHS
      Masing rejoin, WP-285 G08). Gate it with a staged point against its `-sig03` twin on the
      same strain increments, from the first post-reset reversal on. Quirks: "A history reset that
      zeroes H but not the strain origin of the Masing rejoin".
- [ ] A bit-identity (`==`) database restore gate of a MATERIAL needs an element whose quadrature
      is a `const static`: vanilla `quad` rewrites its class-static Gauss points with a 15-digit
      literal in the broker's default constructor (one ulp off), `stdBrick` does not (WP-285).
      Quirks: "A database restore of a vanilla `quad` moves its class-static Gauss points by an ulp".
- [ ] A tangent can be checked exactly with dual numbers (`LadrunoDual.h`, WP-262): template
      the kernel on `T` (double callers unchanged, bit-identical), seed `Dual<6>` on the strain,
      compare with the analytic tangent to round-off (`tests/ladrunoj2_dual_check.cpp`). Through a
      local Newton, take one value-zeroed Newton step at the converged point. Quirks:
      "the derivative lags the local Newton by one iterate".
- [ ] A material that accepts `setParameter` names but does not implement
      `getStressSensitivity` / `commitSensitivity` contributes **0** to a DDM run, silently
      (the base stubs; `FiberSection` ignores the -1). Implement them, or refuse the parameter
      for sensitivity. Dual-number recipe: `LadrunoUniaxialJ2` (WP-262). Quirks:
      "contributes d(sigma)/d(theta) = 0 to a fiber beam, silently".
- [ ] Implement `getInitialTangent()` honestly: the base default returns `getTangent()`, so
      `-initial` silently becomes full Newton. Quirks: "`NDMaterial::getInitialTangent()` DEFAULTS".
- [ ] Substep schemes need error control and yield-drift correction, and must honour the
      tolerance passed in. Quirks: "`IntScheme` 3 (RungeKutta4) and 5 (ForwardEuler) have no
      error control", "IntScheme 1 (ModifiedEuler) IGNORES the `TolR`".
- [ ] The substep error must measure EVERY evolved internal variable (back-stress, fabric,
      ...), not only the stress: a stress-only test accepts an O(1) back-stress jump when both
      stages are elastic in stress. Quirks: "substep error is STRESS-ONLY" (WP-128).
- [ ] A substep scheme must not ACCEPT a substep that failed its error test at the minimum
      step, or return early at `T < 1`: REFUSE (the bounded-work item above), and report it
      (`substepStats`, WP-127). Counting a forced accept is not enough: the result silently misses
      the tolerance (LadrunoHS `-substep` did this until the WP-285 review). Quirks: "ACCEPTS a
      substep that FAILED its error test".
- [ ] A substep count sized from the increment (`|Δε|/h`) must be capped, and past the cap the
      trial refused: a Newton iterate can be ~1e4 and ask for ~1e9 substeps (an apparent hang).
      Quirks: "one wild Newton iterate makes `setSubStrainRate()` ask for".
- [ ] An adaptive substepper must compare the realized substep with its floor by a relative
      slack, never `h <= dT_min`: `(T + dT_min) - T` can round a few ulp above `dT_min`, and the
      same minimum step is then rejected forever; cap the attempts and refuse past the cap
      (LadrunoHS `-substep`, WP-285 G14). Quirks: "An adaptive substepper that tests `h <= dT_min`
      on the realized step".
- [ ] Substep only from an admissible state: return a committed stress the surfaces exclude (a
      stress-free cohesionless start, a strength-reduction state) with a ZERO strain increment
      first, else the first substep's return swallows a schedule-dependent part of the strain and
      sigma(eps) jumps where the substep count changes (WP-285 G14). Quirks: "Substepping from an
      inadmissible committed stress absorbs a schedule-dependent part of the strain".
- [ ] IMPL-EX in a static analysis: `ops_Dt` is pseudo-time and erratic; guard the
      extrapolation factor. Quirks: "IMPL-EX in a STATIC analysis".
- [ ] `revertToStart()` must not reset calibrated constants mid-analysis. Quirks:
      "`ManzariDafalias::revertToStart()` silently restores".
- [ ] `revertToStart()` keeps the committed state while `ops_InitialStateAnalysis` is true
      (`InitialStateAnalysis off` reverts the Domain BEFORE clearing the flag), and constructors
      call a private init, never `revertToStart()` (WP-282, LadrunoHS). Quirks:
      "`InitialStateAnalysis off` ends with a domain update on the ZEROED displacements".
- [ ] An initial stress outside the yield surface survives a nil step: a zero strain increment
      returns the committed stress as elastic, and only checks placed before that shortcut (HS: the
      tension cutoff) see it. Project a written initial state where it is seeded, in a pure helper
      if the seeding runs in a lazy (worker-thread) flip (WP-282 G04, LadrunoHS). Quirks: "A
      zero-increment step keeps a LadrunoHS initial stress that lies outside the failure surface".
- [ ] Constants that multiply a stress are dimensional: make them unit-consistent or document
      the units. Quirks: "`D_factor` dilatancy sigmoid is DIMENSIONAL".
- [ ] An IMPL-EX step clock latched from `ops_Dt` at the first trial and reopened in
      `revertToLastCommit` must not latch on a trial with `ops_Dt == 0`: `Domain::revertToLastCommit`
      updates the reverted state with dT = 0 after the reopen, so the retried step gets f = 1 (WP-291,
      LadrunoHS `-implexClock pseudo`; the four WP-217 users still do, follow-up #1276). Quirks: "A cut-back under
      `-implexDt pseudo` / `-implexClock pseudo` gives the retried step f = 1 instead of the step ratio".

- [ ] A fork block appended to a base `sendSelf` under the same dbTag and commitTag must NOT have the length of any vector the base sends: FE_Datastore keys vectors by size, and a same-size block overwrites the base state. `static_assert` the size. Quirks: "FE_Datastore keys a sent Vector by its SIZE".

## Concentrated, cohesive & reinforcing-steel materials (`Bilin`, `ModIMKPeakOriented`, `LadrunoCohesiveHinge`, `LadrunoCohesiveHingeBiaxial`, `LadrunoRebarBuckling`, `LadrunoUniaxialJ2`)

- [ ] **IMK cyclic deterioration guard & energy/hardening parameter units (`FB-5`):** In
      `ModIMKPeakOriented.cpp` (`lines 581, 616, 1084, 1117`), guard post-capping energy
      deterioration with `if (Enrgtd != 0.0 && Enrgts != 0.0)` (NOT `Enrgtd == 0.0`). In both
      `Bilin.cpp` (`Enrgts = LamdaS * My_pos`) and `ModIMKPeakOriented.cpp` (`Enrgts = Ls * My_pos`),
      `LamdaS` and `Ls` have units of **radians** (`LamdaS = LamdaS_ratio * Thetap_pos`,
      `Ls = gamma_haselton * theta_y_member` with $\theta_{y,\text{member}} = M_y L / (6 EI_{\text{eff}})$),
      NOT dimensionless ratios! Furthermore, `ModIMKPeakOriented` computes elastic rotation
      internally as `My_pos / Ke`, so `alfaPos = (Mc/My - 1) * (My_pos / Ke) / thetaPpos` scales by
      the **hinge** yield rotation `My_pos / Ke`, not $\theta_{y,\text{member}}$. In `apeGmsh`,
      always use `Bilin.from_lignos_ratios(...)` and `ModIMKPeakOriented.from_haselton_gamma(...)`.
- [ ] **Series $n$-factor core flexibility correction (`G7-F03-4`):** When a concentrated hinge sits
      in series with an elastic core of stiffness $K_{\text{core}} = \frac{n+1}{n}\frac{6EI}{L}$
      ($n=10$, $K_e = 66 EI/L$, `nFactor = 0.0`), convert member-level plastic rotations to isolated
      hinge parameters: $\theta_{p,\text{hinge}} = \theta_{p,\text{member}} - (M_c - M_y)/K_{\text{core}}$
      and $\theta_{pc,\text{hinge}} = \theta_{pc,\text{member}} + M_c/K_{\text{core}}$
      (`apply_series_core_correction=True, K_core=...` in `Bilin.from_lignos_ratios`).
- [ ] **OpenSeesPy numeric `nFactor` parser & `-implex` (`FB-4`, `FB-10`):** In `OPS_Bilin` /
      `OPS_ModIMKPeakOriented`, never pass `OPS_GetString()` directly to `strcmp(opt, "-implex")`
      without checking `opt != 0` and falling back to `OPS_GetDoubleInput` when a numeric `nFactor`
      is passed from Python (`FB-4`). When `implexFlag == 1`, `getTangent()` returns positive elastic
      `Ke` while committing the deteriorated state at `commitState()`; when hosted inside
      `LadrunoIMKBeam -implex`, `LadrunoIMKHinge.h` automatically calls `setImplex(false)` on the
      element's private hinge clones so element-level plastic-rotation extrapolation is not bypassed
      (`FB-10`).
- [ ] **Asymmetric RC column P–M spline (`-pmBal P0c P0t Pbal Mbal_ratio` / `pm_bal`, `FB-6`, `DR-2`, `DR-3`):**
      `LadrunoCohesiveHinge` and `LadrunoCohesiveHingeBiaxial` support both symmetric steel
      `-pm P0 alpha` and the 4-parameter $C^1$ Hermite spline `-pmBal P0c P0t Pbal Mbal_ratio`
      (`ladrunoIMKScalePMBal` / `ladrunoIMKScalePMBalDeriv`, `DR-3`), exposing `getPMDerivative()`
      for the host frame element's basic axial tangent column (`FB-6`). Enforce the
      Double-Localization Guard $\eta = M_c f_{\text{pm}}(N) / M_{\text{peak,fib}}(N) \le 0.90$ when
      pairing with a softening fiber section (`DR-2`).
- [ ] **Rebar buckling & uniaxial J2 (`FB-6`, `FB-7`, `FB-9`):** In `LadrunoRebarBuckling::copyCommittedToTrial()`,
      always reset `TmaxTenStrain = CmaxTenStrain` (`FB-7`) so non-convergent Newton steps do not
      pollute `e_cross_live` (note `BR_RESTRAIGHTEN` retains $+g_{\text{rev}}$ tensile overshoot at
      $L_{\text{eff}}/d_b \ge 10$ by design per ADR 14 §9, `FB-9`). In `LadrunoUniaxialJ2`, read
      `ops_TheActiveElement->getCharacteristicLength()` when `lch` is auto-regularized (`FB-6`).

## NaN and silent success

- [ ] Never check divergence with `pNorm(0)` (NaN-blind); use `std::isfinite`. Quirks:
      "`Vector::pNorm(0)` is NaN-BLIND". Eigen `*= 0` keeps NaN garbage:
      "with `*= 0` keep NaN heap garbage".
- [ ] `analyze()` returning 0 does not mean the numbers are finite. Quirks: "`analyze()` returns
      rc=0 on a NaN-poisoned system".

## Finite strain and regularization

- [ ] Don't lift a damage/softening material with the generic `LogStrainNDMaterial` wrapper.
      Quirks: "The generic LogStrainNDMaterial wrapper is UNSOUND".
- [ ] Crack-band `lch` comes from the element through a global. Quirks: "Crack-band materials
      read element size".

## Tests

- [ ] Verifying a tangent needs free equations: a fully prescribed material-point driver cannot
      see a wrong tangent. `setStrain` commits, so a central FD tangent is invalid for
      plasticity. Uniaxial single-element tests leave shear terms at zero; use `NDTest` (3D only).
      Quirks: "has ZERO free equations", "`setStrain` (testUniaxialMaterial) COMMITS",
      "Uniaxial single-element tests leave the shear".
- [ ] Tune test paths against plastic response, not elastic estimates. Quirks:
      "must be tuned against PLASTIC response".
- [ ] Break each new gate on purpose once. Quirks: "A test can be GREEN because of the very bug".
- [ ] OpenSeesPy `setParameter ... 'material', k, name`: pass the Gauss-point index k as a STRING
      ('1') and always give `-ele` / `-eleRange`, or the command aborts / drops the name (WP-282).
      Quirks: "OpenSeesPy `setParameter ... '-ele', e, 'material', 1, name` aborts with".
- [ ] A check added to `tests/ladruno_hs_kernel_check.cpp` is also built against the pre-WP-268
      header by the WP-268 bit-identity lane: put it inside `#ifndef
      LADRUNO_HS_CHECK_PRE_WP268_KERNEL` and print only to stderr (WP-282). Quirks: "A new check
      in `ladruno_hs_kernel_check.cpp` fails `test_double_path_bit_identical_to_pre_wp268`".
- [ ] A default path declared bit-identical keeps calling the OLD expression; an algebraically
      equal rewrite moves results by an ulp, and a condensed view or a clamp by more. Test the claim
      with `==` on non-round inputs in every view (WP-282 review). Quirks: "A default-path formula
      restated in an algebraically equal form moved".
- [ ] A per-instance flag that gates a refusal rides the wire (a spare bit of an existing slot
      keeps the wire size); a `recvSelf` default turns every restore and partition transfer into a
      guess (WP-282 review, LadrunoHS stage-1 mark). Quirks: "`updateMaterialStage 0` after stage-1
      steps silently wipes the hardening at the next stage 1".
- [ ] A tangent READ as "algorithmic" is not verified: compare it with a finite difference of the
      return map (the replay facility gives one at a real state). Quirks: "`TanType 2` tangent is
      MINUS the derivative of its own return map" (WP-130).
- [ ] Pin a number only from a step a RESIDUAL test converged, and re-measure pins after merging
      `ladruno`. A determinism gate needs no convergence: use `FixedNumIter`. Quirks: "where ONE
      tangent stopped".
- [ ] Moving a material DEFAULT moves every pin taken on it: put the default in the parser (after
      construction), never in a constructor or `recvSelf` fallback, so the wire keeps carrying old
      values (an old database restores as it was saved); name the OLD value explicitly in the
      byte-id harnesses that are about the old path. Quirks: "changed its Newton path in WP-278",
      "none of the three tangents actually solves that step".
- [ ] **[lint]** A `zone_a` test that branches on the platform declares `# ci-coverage:` (L8): PR CI
      is Ubuntu, so a win32-only leg never runs there. Gate only the MKL-specific leg. Quirks:
      "A win32-only `zone_a` test is NEVER run by PR CI".

Found a new trap? Write a quirks fragment (`Ladruno_implementation/ledger/quirks/WP-<nnn>-<slug>.md`;
never edit the generated `LEDGER_quirks.md`), then add one line here pointing to it. If the
trap has a greppable pattern, add a rule to `ci/check_quirk_patterns.py` instead.
