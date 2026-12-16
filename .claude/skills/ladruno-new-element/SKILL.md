---
name: ladruno-new-element
description: >
  Checklist for adding or changing an ELEMENT in the Ladruno OpenSees fork (SRC/element/,
  fork-authored classes such as LadrunoBrick/Quad/CST/LST/UP/SolidShell, Bezier*,
  LadrunoDispBeamColumn, LadrunoForceBeamColumn, LadrunoIMKBeam, couplings).
  Use before writing or modifying getResistingForceIncInertia, getTangentStiff, getMass,
  getDamp/Rayleigh, sendSelf/recvSelf, setResponse/getResponse, an OPS_ parser, or when
  registering a new element classTag. Every item points to the quirks-ledger entry that
  explains it.
---

# New or changed element — checklist

Read this before adding or changing an element under `SRC/element/`. Each item names the
quirk heading to grep for in `Ladruno_implementation/ledger/quirks/` (`rg`); read that entry when the item
applies. Items marked **[lint]** are enforced by `python ci/check_quirk_patterns.py`.

## Registration (a new element)

- [ ] classTag in `SRC/classTags.h` (fork band), recorded in your implementations fragment's
      `class_tags` (`Ladruno_implementation/ledger/implementations/WP-<nnn>-<slug>.md`);
      `python ci/check_classtags.py` clean.
- [ ] Register in ALL dispatch sites: `classTags.h`, `FEM_ObjectBrokerAllClasses.cpp`, the
      `functionMap` in `OpenSeesElementCommands.cpp` (Python), AND the Tcl table in
      `TclElementCommands.cpp`. Quirks: "A new element needs registering in THREE dispatch sites".
- [ ] Manifest row + a test (`python ci/check_manifest.py`); header stamp (add the files to
      `GLOBS` in `Ladruno_scripts/stamp_headers.py`, then run it); banner line via
      `banner_features.txt` → `patch_banner.py`. See `AGENTS.md`.

## Shared shell helpers — use them, don't copy another element's shell

- [ ] A continuum element includes `SRC/element/LadrunoElementShell.h` (WP-124) instead of
      copying Quad/Brick/Bezier code: `cacheKi`/`dropKi` (initial stiffness; return `*Ki`,
      never the scratch — #228/C1), `addGroundInertia` (the `−M·R·a_g` sign), `addNodalInertia`
      (the `M·a` term of `getResistingForceIncInertia`), `forwardToMaterials` /
      `forwardToMaterialPoint` / `isMaterialPointToken` (parameters; SSP maps every GP to
      slot 0; `materialState` is a broadcast, not a GP address), `finishResponse` (endTag,
      then the `Element` base vocabulary — pair it with `Element::getResponse` as the
      `getResponse` default). The snapshot + Rayleigh tail stays in the element (protected
      members). Mass caching: `SRC/element/LadrunoMassCache.h`. Pin them with the patterns in
      `tests/test_ladruno_element_shell_helpers.py`.
- [ ] An element holding `NDMaterial` pointers forwards `setParameter`
      (`LadrunoShell::forwardToMaterials` / `forwardToMaterialPoint`), or no parameter route
      (`updateMaterialStage`, `parameter`, `setParameter`, the WP-274 switches) reaches its
      materials. Quirks: "An element without setParameter disconnects".

## Dynamics, mass and damping

- [ ] **[lint]** In `getResistingForceIncInertia`, snapshot the shared static residual into a
      LOCAL before adding `getRayleighDampingForces()`: betaK Rayleigh calls `getTangentStiff()`,
      which may refill the static and silently drop inertia (and `-Q`). Quirks: "MUST snapshot
      the shared static `resid`" — read its 2026-07-11 recurrence note.
- [ ] **[lint]** An overridden `commitState()` calls `Element::commitState()` first — it is the only
      place `Kc` (behind `betaKc` damping) is refreshed; skipping it makes `betaKc` behave like
      `betaK0` (LadrunoIMKBeam, fixed WP-118 #853). A `betaKc` test must make the tangent change.
- [ ] **[lint]** Ground-motion SIGN: `addInertiaLoadToUnbalance` accumulates `−M·R·a_g` into the load
      vector and the residual subtracts it, so the residual gains `+M·R·a_g`. `+M·a` shakes the mesh the
      wrong way, silently (BezierTri6/BezierTet10, fixed WP-117 #852).
- [ ] **[lint]** Ground motion: the load vector accumulates `−M·R·a_g` and is subtracted ONCE — if
      `getResistingForceIncInertia` calls `getResistingForce()` (which subtracts it), it must not
      subtract it again. Quirks: "`ElasticBeam2d` subtracts the ground-motion load Q TWICE". Copy the
      rigid-body probe: every node's relative acceleration must be exactly `−a_g`.
- [ ] One mass model per element: the `M·a` in `getResistingForceIncInertia` uses the SAME matrix
      `getMass()` returns (lumped flag included) — else Newton's Jacobian is not the residual's
      derivative. Quirks: "A `-lumped` element must use the lumped mass in the inertia RESIDUAL too".
- [ ] Any element with mass gets a **dynamic Rayleigh regression test** (betaK ≠ 0, transient).
      Same entry: "a dynamic Rayleigh regression is mandatory".
- [ ] Ignoring Rayleigh (a pure penalty/constraint tie)? Derive from `LadrunoUndampedElement`
      (`SRC/element/ladrunoEmbeddedRebar/`, WP-123) instead of writing the overrides again; the four
      coupling elements do. A `getRayleighDampingForces` "override" does nothing — it is not virtual in
      `Element`. Quirks: "A no-op `setRayleighDampingFactors` WITHOUT a `getDamp` override" and
      "makes 11 `Element` methods dereference `theMatrices[-1]`".
- [ ] Quadratic/serendipity/T6: nodal-lumped corner masses can be zero or negative; use HRZ.
      Quirks: "T6 quirks", "runs 8/27 mass-deficient".
- [ ] `rho` and every construction input are serialized in `sendSelf`/`recvSelf` and
      zero-initialized in the broker ctor. Quirks: "element `rho` is NOT serialized",
      "FileDatastore silently CLOBBERS", "`recvSelf` into a LIVE element".
- [ ] `recvSelf` drops every cache it can invalidate (`dropKi`, mass cache) and REBUILDS any
      geometry cache itself when the element is live (`getDomain() != 0`): a checkpoint
      restore into the live domain calls `recvSelf` + `update()`, never `setDomain` (WP-124
      C6/C14). Test it with a save → change → restore into the SAME domain, not wipe+restore.

## Frame & beam-column elements (`LadrunoDispBeamColumn`, `LadrunoForceBeamColumn`, `LadrunoIMKBeam`)

- [ ] **Crack-band `-lch` regularization (`FB-8`):** `getCharacteristicLength(int ip)` must return
      the explicit `-lch $lch` value when `lchOverride > 0`, falling back to `w_ip * L` only when
      unset — and the parser must try `OPS_GetDoubleInput` before `OPS_GetString` so numeric `float`
      `-lch` inputs in OpenSeesPy are not rejected.
- [ ] **Tier-2 embedded cohesive hinges (`FB-1`, `FB-2`, `FB-6`, `DR-2`):**
      (a) Interior `-hingeLoc xi_k` projection weight must be kinematically admissible
      $\mathbf{W}_k = (-(1-\xi_k), +\xi_k)$ (`FB-1`).
      (b) Legacy single `-hinge $tag` without `-hingeLoc` uses `dualHingeMode = 0` ($G = -1/L$,
      average moment $VL/2$); explicit `-hingeI` / `-hingeJ` activates `dualHingeMode = 1` at the
      endpoint (`FB-2`).
      (c) Static condensation of the hinge must assemble the consistent $\partial M_{\text{coh}}/\partial N$
      (`getPMDerivative()`) column into basic axial column 0 (`FB-6`).
      (d) When pairing a softening fiber section with an embedded cohesive hinge, enforce the
      Double-Localization Guard $\eta = M_c f_{\text{pm}}(N) / M_{\text{peak,fib}}(N) \le 0.90$ (`DR-2`).
- [ ] **Element loads under `-endZones` (`LadrunoIMKBeam`):** positions are on the full L;
      each load splits into i-zone, clear and j-zone parts (`addLoadEndZones`). A zone part
      goes to its node as force + moment; the clear part gives q0 on Lc plus face reactions,
      whose lever arm dI / dJ goes into `dM0`, folded in by `effectiveBasic()`. Hinge
      responses report face moments. Oracle: a stiff-stub `elasticBeamColumn` member.
      Quirks: "`LadrunoIMKBeam` under `eleLoad` or a `LadrunoMembrane`".
- [ ] **Axial release under rigid diaphragms (`-axialRelease` / `axial_release`, Enhancement C):**
      When `axialRelease == 1`, release basic axial force ($N = 0$) — in `LadrunoDispBeamColumn`,
      iterate neutral-axis strain $\varepsilon_0(x_i)$ at each IP so $N(\varepsilon_0, \kappa) = N_{\text{target}}$
      and statically condense `ksOut(idxMZ, idxMZ) -= ks(idxMZ, idxP)*ks(idxP, idxMZ)/kPP`; in
      `LadrunoForceBeamColumn`, enforce `Ss(0) = 0` in the flexibility loop — while keeping `CrdTransf`
      geometric stiffness intact so $P\text{--}\Delta$ story shears remain exact.
- [ ] **Asymmetric RC column P–M interaction (`-pmBal P0c P0t Pbal Mbal_ratio` / `pm_bal`, `DR-3`):**
      Alongside symmetric steel `-pm P0 alpha`, support the 4-parameter $C^1$ Hermite spline
      `ladrunoIMKScalePMBal` / `ladrunoIMKScalePMBalDeriv` (`pmBalFlag=1`): linear tension decay
      $1 - P/P_{0t}$ ($P \ge 0$), quadratic compression rise $1 + (\mu_{\text{bal}}-1)(1 - u^2)$
      with $u = (P + P_{\text{bal}})/P_{\text{bal}}$ ($-P_{\text{bal}} \le P < 0$), and compression
      cap decay $\mu_{\text{bal}}(1 - u^2)$ with $u = (P + P_{\text{bal}})/(P_{0c} - P_{\text{bal}})$
      ($P < -P_{\text{bal}}$), clamped to $[0.05, 3.0]$.
- [ ] **Span-load section forces (`-spanLoad` / `-noSpanLoad` / `span_load`, `DR-1`):** Gate interior
      section force/curvature shifts (`computeSectionForces` on `LadrunoForceBeamColumn`, coupled
      $(\beta_P, \beta_Z)$ quartic bubble + Tier-2 $q_0^{\text{eff}} = q_0 + q_0^{\text{part}}$ on
      `LadrunoDispBeamColumn`) on `spanLoadMode`, and serialize `spanLoadMode` in `sendSelf`/`recvSelf`.
      `LadrunoForceBeamColumn` defaults to `spanLoadMode = 1`; `LadrunoDispBeamColumn` defaults to `0`.
- [ ] **Element-level `-implex` (`FB-10`, `FB-11`):** In `LadrunoIMKHinge.h`, when element-level
      `useImplex == true`, call `setImplex(false)` on the element's private hinge clones (`FB-10`)
      and call `ladrunoIMKInitAxis(EI_over_L, phi, dI, dJ, L, Kb)` before returning in
      `ladrunoIMKSolveAxis` (`FB-11`) so `getTangentStiff()` returns the exact initial elastic core
      tangent $\mathbf{K}_{c,0}$. Do not combine `LadrunoDispBeamColumn -nl` with `Corotational` on
      multi-element members (double-counts bowing).

## State and re-entrancy

- [ ] `static Matrix`/`static Vector` scratch returned by reference is non-re-entrant (matters
      under the OpenMP element loop). Quirks: "Returning `const Matrix &` from `getTangentStiff()`".
- [ ] Materials read `ops_TheActiveElement` (e.g. crack-band `lch`); it is a global written per
      element. Quirks: "`ops_TheActiveElement` is a mutable GLOBAL", "Crack-band materials read
      element size" (the base `getCharacteristicLength` is wrong for high-order elements).
- [ ] Never iterate the Domain from inside an element callback. Quirks: "`Domain::getElements()`
      is a SHARED singleton iterator".
- [ ] **[lint]** Never combine two element accessors (`getResistingForce*`, `getRayleighDampingForces`,
      `getTangentStiff`, `getMass`, ...) arithmetically in ONE expression: the call order is
      unspecified and they return references into storage the other calls overwrite (GCC
      recorded `inertialForce` = 0.0). Copy the first into an owned `Vector`, then apply the
      rest in separate statements. Quirks: "`Element::getResponse` `inertialForce` read three
      accessors in ONE expression".
- [ ] Size every `static Vector` in `getResponse` exactly: `Vector::operator()` is unchecked in
      release. Quirks: "`Vector::operator()` is UNCHECKED".
- [ ] `setResponse`: chain to `Element::setResponse` AFTER `output.endTag()`. Quirks:
      "`Element::setResponse` opens its OWN `ElementOutput` tag".
- [ ] Refuse degenerate geometry with a scale-free metric that also catches axis COLLAPSE, and
      test the refusal directly. Quirks: "A Jacobian degeneracy guard must normalize by the
      LARGEST column".

## Parser (`OPS_<Element>`)

- [ ] Never peek optional numeric tokens with `OPS_GetString` (returns the literal
      `"Invalid String Input!"`); a failed `OPS_GetIntInput` consumes the arg in Python but not
      in Tcl. Quirks: "`OPS_GetString` returns the literal", "A failed `OPS_GetIntInput`".
- [ ] Don't use `OPS_GetNDM()` as a dimension oracle. Quirks: "`OPS_GetNDM()` is NOT a safe".

## Validation

- [ ] Surface loads on quadratic/Bezier elements: corner weights can be negative, and the
      base-reaction identity cannot see the error. Quirks: "uniform surface pressure has NEGATIVE
      corner weights", "Lagrange-consistent surface loads on control DOFs".
- [ ] Break each new gate on purpose once (revert the fix, confirm it fails). Quirks: "A test can
      be GREEN because of the very bug".

Found a new trap? Write a quirks fragment (`Ladruno_implementation/ledger/quirks/WP-<nnn>-<slug>.md`;
never edit the generated `LEDGER_quirks.md`), then add one line here pointing to it. If the
trap has a greppable pattern, add a rule to `ci/check_quirk_patterns.py` instead.
