---
wp: WP-262
title: "A UniaxialMaterial without DDM methods contributes d(sigma)/d(theta) = 0 to a fiber beam, silently"
pr: "#1172"
date: 2026-11-28
status: "open"
---
### DDM sensitivity of a fiber-section beam ignores a fork fiber material: `sensNodeDisp` misses its whole contribution, no warning

- **Bites:** a DDM run (`parameter` + `sensitivityAlgorithm`) on a `dispBeamColumn`,
  `forceBeamColumn` or Ladruno beam-column with a `Fiber` section whose fibers are a
  material that does not override the sensitivity virtuals. `FiberSection2d/3d` call
  `getStressSensitivity(g, true)` and `commitSensitivity(...)` on every fiber. The
  `UniaxialMaterial` base returns `0.0` for every `get*Sensitivity` and `-1` from
  `commitSensitivity`, and nothing checks that return. So the material's
  contribution is zero. If the parameter belongs to that material,
  `sensNodeDisp` is zero. If it belongs to another one, the response sensitivity
  is wrong, because the stubbed fibers carry no history sensitivity. The run
  reports success either way.
- **Why:** the DDM interface is opt-in per class. A `setParameter` that accepts the
  name (as `LadrunoUniaxialJ2` always did, for `updateParameter` / staging) makes
  the parameter look supported. `activateParameter` storing an id that no
  sensitivity method reads made it look supported a second time.
- **Fix (WP-262), for `LadrunoUniaxialJ2`:** the return map moved into the templated
  `LadrunoUniaxialJ2Kernel.h`. Its double instantiation is bit-identical to the old
  in-class code, checked against a verbatim transcription in
  `tests/ladruno_uniaxialj2_dual_check.cpp`. `getStressSensitivity`,
  `getTangentSensitivity`, `getInitialTangentSensitivity` and `commitSensitivity`
  are each one `Dual<1>` pass. The pass seeds the active parameter and the stored
  history sensitivities (`SHV`, 12 doubles per gradient: εᵖ, p̄, D, ΔD, X_k), plus
  the strain gradient at commit. The local Newton is closed with the IFT step.
  Gates:
  - kernel DDM through history vs FD of the whole path, 1e-9 – 1e-12, for E, sig0,
    Qinf, b and Hiso, with damage and IMPL-EX;
  - dropping the history sensitivities fails by orders of magnitude;
  - end to end: `tests/test_ladrunoUniaxialJ2_ddm_fiber.py`, a cyclic fiber
    cantilever where `sensNodeDisp` equals the FD, with Steel01 as the harness
    control.
- **Still stubbed** (they return 0): every other fork uniaxial (`LadrunoCohesiveHinge`,
  `LadrunoBondSlip`, `LadrunoRebarBuckling`, …) and every fork nD material. Not
  differentiated in `LadrunoUniaxialJ2`: the damage constants and `lchRef`.
  `SHV` is not sent by `sendSelf`, so DDM across OpenSeesSP/MP repartitioning or a
  `database` save/restore is unsupported. Before trusting a DDM run, check that every
  material in the path implements the sensitivity methods.
- **`sensitivityAlgorithm -computeByCommand` is wrong for path-dependent materials**
  (measured error 1.0 for Steel01 and for `LadrunoUniaxialJ2` alike). It computes
  the sensitivities after `commit`, when the trial and committed states already
  coincide. Path-dependent DDM needs `-computeAtEachStep`.
- **A second trap found by the WP-262 review: the active element is stale in the
  DDM pass.** `ops_TheActiveElement` is set only inside `Domain::update`. Any
  sensitivity method that re-reads it (for a crack-band `lch`, say) gets the LAST
  element updated. Latch whatever the trial state used. `LadrunoUniaxialJ2`
  latches `lchScaleTrial`, with a truss-chain regression in
  `tests/test_ladrunoUniaxialJ2_ddm_fiber.py`.

#### Follow-up (WP-267)

The **Still stubbed** bullet above is WP-262's text, kept as history. It is out of
date for two materials. `LadrunoCohesiveHinge` and `LadrunoBondSlip` now implement
the four sensitivity methods by the same recipe (templated kernels
`LadrunoCohesiveHingeKernel.h`, `LadrunoBondSlipKernel.h`; PR #1176).
`LadrunoBondSlip` also gained the `setParameter` / `updateParameter` it never had.

Current list:
- **Still stubbed** (they return 0): `LadrunoRebarBuckling` (WP-264 owns the file
  this wave), every other fork uniaxial, and every fork nD material,
  `LadrunoCohesiveHingeBiaxial` included.
- **A material with DDM is not enough: its HOST must call it.**
  - `LadrunoDispBeamColumn2d` and `LadrunoForceBeamColumn2d` accept
    `parameter ... hinge Mc`, but their sensitivity methods never touch the hinge.
    `sensNodeDisp` is 0 with no warning (DDM 0 vs FD up to −7.06e-3; #1184).
  - `LadrunoIMKBeam` and `LadrunoEmbeddedRebar` (the `LadrunoBondSlip` host) have no
    sensitivity methods.
  - Only vanilla hosts such as `zeroLength` consume these two materials' DDM today.
    So the hinge's P-M constants (P0, alphaPM, P0t, Pbal, muBal) cannot have a
    non-zero sensitivity in any current host.
- **Not differentiated** in `LadrunoCohesiveHinge`: the parent beam's axial force
  `P_axial`.
- **Not sent by `sendSelf`**, in either material: `SHV` and the raw inputs (the
  user's penalty; the bond-slip raw backbone).
- **`LadrunoBondSlip` DDM valid range:** exact on the ascending, softening and
  residual branches and on elastic unload/reload off the cap. Not exact on the
  plateau or while sliding, where it warns once (quirk
  `WP-267-ddm-needs-the-consistent-tangent`).

#### Follow-up (WP-271)

The same silent zero existed one level up, in an ELEMENT. `LadrunoUP` accepted
`parameter … element <t> xPerm|yPerm|zPerm`, for `updateParameter`, but had no
sensitivity method. The `Element` base returns a zero `getResistingForceSensitivity`,
so `sensNodeDisp` was 0. WP-271 (PR #1189) implements the element's DDM methods by
the same `Dual<1>` recipe and adds the parameters `perm`, `biotAlpha`, `poro`, `Kf`
and `Ks`. It is exact on `-geom linear` and approximate, with a warning, on corot
and hypo (quirk `WP-271-up-ddm-lanes`).

Current list (this supersedes the WP-267 list above):
- **Still stubbed** (they return 0):
  - `LadrunoRebarBuckling`, every other fork uniaxial, and every fork nD material
    (`LadrunoCohesiveHingeBiaxial` included);
  - the vanilla `ElasticIsotropicPlaneStrain2D`. So a 2D `ElasticIsotropic`
    `LadrunoUP` skeleton `E` or `nu` gives 0. In 3D, `ElasticIsotropicThreeDimensional`
    differentiates them, through `getStressSensitivity` only;
  - `getRhoSensitivity`, for `rho`: among nD materials only `AcousticMedium` has
    one. So a skeleton `rho` (mass, body load, αM) is a silent zero with every
    usable skeleton;
  - `getTangentSensitivity` / `getInitialTangentSensitivity`: no usable skeleton
    has them (only `CapPlasticity` and `ConcreteMcftNonLinear7`). So the auto
    stabilization α and stiffness-proportional Rayleigh cannot follow a material
    parameter; LadrunoUP warns once (quirk `WP-271-up-ddm-lanes`).
- **Vanilla elements without DDM:** `FourNodeQuad` (`quad`) has no sensitivity
  method. Its `sensNodeDisp` is 0 for any parameter (found as a would-be control
  in WP-271).
- **Hosts that accept a parameter but do not differentiate it:**
  `LadrunoDispBeamColumn2d` / `LadrunoForceBeamColumn2d` with `hinge` (#1184).
  `LadrunoIMKBeam` and `LadrunoEmbeddedRebar` have no sensitivity methods.
- **Fork elements with DDM:** `LadrunoUP` (WP-271). Other fork elements still
  inherit the zero `Element` base. Check before trusting a DDM run.
