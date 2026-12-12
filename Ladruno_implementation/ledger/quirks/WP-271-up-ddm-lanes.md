---
wp: WP-271
title: "LadrunoUP DDM is exact only on -geom linear with -dynSeepage off; corot and hypo give an approximate sensNodeDisp"
pr: "#1189"
date: 2026-11-29
status: "open"
---
### `sensNodeDisp` of a LadrunoUP model disagrees with the FD of the run on `-geom corot` / `-geom hypo` or with `-dynSeepage on`, although the element's own sensitivity gates pass

- **Bites:** a DDM run (`parameter` + `sensitivityAlgorithm -computeAtEachStep`) on
  `LadrunoUP` with `-geom corot`, `-geom hypo` or `-dynSeepage on`. The first such
  element prints, once per process, `WARNING LadrunoUP (tag <t> and every other
  such element; printed once): DDM sensitivity is APPROXIMATE (...)`.
- **Why (corot, hypo):** the integrators assemble the sensitivity RHS for a residual
  of the form `F(U) + M·ü + C·v`, with `C = getDamp`. Under corot/hypo with Δt > 0,
  `getResistingForceIncInertia` replaces the whole p-row rate term by the
  INCREMENTAL form `[coupling(u, u_n) + (S + αH̃)(p − p_n)]/Δt` (ADR 78 §3.3).
  Three things then do not match:
  - the RHS term `−C·(a6·dU_n + a7·dV_n + a8·dA_n)` (Newmark, LadrunoHHT) is the
    velocity form's history term. With γ = β, a7 = 0 but a8 = Δt/2 ≠ 0, so even
    the #1180 workaround leaves a `−(Δt/2)·C_p·dA_n` term the incremental form
    does not have;
  - the solve uses the integrator's tangent, `K + c2·C`. On these lanes it drops
    blocks (WP-266: the hypo "dominant-term" tangent; corot's K_geo polar-Hessian
    terms) and, for γ ≠ β, scales the p-row rate block by c2 = γ/(βΔt) instead of
    1/Δt (quirk `WP-266-newmark-c2-vs-incremental-p-row`);
  - the material history sensitivity is not committed. corot's u_d and hypo's
    accumulated feed strain need the frame derivative, which the pass does not
    carry. So the result is exact only for a history-free skeleton, and for hypo
    only to first order in the strain: there the frozen u_n and feed_n terms
    cancel at small strain.
- **What the element does carry on these lanes:** the exact θ-partial of its
  residual at the converged trial state. That includes the incremental p-row at the
  LATCHED Δt; the latch is `incPRowLatched_`, set by `getResistingForceIncInertia`
  and cleared by `getResistingForce`, never re-read from the domain. The damp
  p-rows of `getDampSensitivity` are zero while that latch is set, so `−∂C/∂θ·v`
  is not applied to a term the residual never had.
- **Why (-dynSeepage on):** the seepage drive `b − ü` puts a `k̄ρ_f ∇N_pᵀ N_u`
  "mass" block in the residual. `getMass` has no p-rows, so neither the tangent
  nor the integrator's `−M·(…dU_n…)` RHS term sees it.
- **The exact lane:** `-geom linear` with `-dynSeepage off` (the parser default).
  Its p-row is the velocity form `Qᵀ·u̇ + (S + αH̃)·ṗ` with C constant, which is
  exactly what the integrators differentiate. Gates: `tests/test_ladruno_up_ddm.py`.
  - LoadControl and Newmark (any γ, β): exact under `constraints Plain`,
    `Transformation` and `Auto`.
  - LadrunoHHT and LadrunoGeneralizedAlpha: exact under `Plain` and `Auto` only
    (#1196, below).
  - `Penalty` and `Lagrange` SEGFAULT in the vanilla sensitivity pass, with any
    element (#1200). The SP constraint FEs have `myEle == 0`, and
    `FE_Element::commitSensitivity`, `addResistingForceSensitivity` and
    `addM_ForceSensitivity` dereference it. A null guard alone would turn the crash
    into a silent error: those FEs' `getResidual(Integrator*)` returns the
    constraint residual (the penalty reaction) into the sensitivity RHS too.
  - **No `loadConst` staging** (#1199, vanilla, every element). After `loadConst`,
    `LoadPattern::applyLoadSensitivity` applies the constant pattern's nodal loads
    with its REAL frozen factor where `dλ/dθ = 0` belongs. The review's
    gravity-then-dynamic deck: E off by 6.6e3–9.2e4 relative, against ≤ 1.9e-9
    without `loadConst`.
  - `sensitivityAlgorithm -computeByCommand` is wrong for path-dependent problems
    (quirk `WP-262-uniaxial-ddm-stubs-silent-zero`). On corot/hypo there is a second
    reason: after `commit`, Δp = p − p_n and Δu_d vanish, so the incremental p-row
    terms of the pass are zero.
- **LadrunoHHT / LadrunoGeneralizedAlpha with `constraints Transformation` (#1196),
  integrator-side, for every element:** their sensitivity residual adds the
  α-method history term `−(1−α)·K·dU_n` through `FE_Element::addK_Force`.
  `TransformationFE` overrides `addD_Force` and `addM_Force` (it maps through
  `modID` and `transformResponse`) but not `addK_Force` or `addKg_Force`.
  `TransformationFE::setID` fills only `modID`, and the base `myID` keeps its
  constructor zeros. So the inherited `FE_Element::addK_Force` reads `dU_n(0)` for
  EVERY DOF of the element before multiplying by the tangent. Only elements that
  touch a constrained node are TransformationFEs, so only they are hit. The
  review measured `Auto` exact (≤ 2.9e-8 / 3.8e-8).
  - The same model, measured on the MSVC build of `4fab36868`:
    - under `constraints Plain` or `Auto` the DDM is exact (worst 2.1e-8 at FD
      step 1e-4; `Auto` equal to `Plain` bit for bit on this deck);
    - under `Transformation` it is exact at step 1, where the history is zero, and
      off by 0.07–0.16 (HHT 0.9) and 0.15–0.37 (generalized-α 1, 0.8) after that.
  - The ADR-52 tests could not see it: they use `Plain`. Vanilla Newmark never
    calls `addK_Force`.
  - The element cannot detect the handler, so there is no element warning. Use
    `Plain` or `Auto`; the Transformation legs are xfail(strict) against #1196.
- **The measurement** (#1180 record) is `tests/test_ladruno_up_ddm.py::test_measure_corot_hypo_*`;
  run with `-s` for the `WP271-MEASURE` lines.
  - Deck: an H8 column, 1×1×4 with 4 elements, q/E = 0.01 (kept small for corot's
    unstable mode #1186), constant dt = 0.1, 30 steps, `-geom linear | corot | hypo`.
  - The FD step is rel 1e-6 on linear. On corot/hypo it is rel 1e-3, with Newton
    to |dU| 1e-9.
  - Results are DDM vs FD, the worst over steps and responses. MSVC build of
    `4fab36868`, 2026-11-29, log `%TEMP%\wp271\pytest.log`:

  | integrator | parameter | linear | corot | hypo |
  |---|---|---|---|---|
  | Newmark (0.6, 0.6), c2 = 1/Δt | zPerm | 3.8e-9 | 1.08e-1 | 1.09e-1 |
  | Newmark (0.6, 0.6) | biotAlpha | 2.5e-9 | 1.12e-1 | 1.12e-1 |
  | Newmark (0.6, 0.3025), c2 = 1.98/Δt | zPerm | 9.3e-9 | 1.28e-1 | 1.30e-1 |
  | Newmark (0.6, 0.3025) | biotAlpha | 3.0e-9 | 7.7e-2 | 7.9e-2 |
  | LoadControl (steady seepage + surcharge) | zPerm (lower half) | 4.5e-8 | 5.6e-7 | 1.2e-2 |
  | LoadControl | biotAlpha | 9.9e-8 | 1.0e-10 | 1.0 (p columns) |

  - **Transient:** the matched c2 of (0.6, 0.6) does not rescue corot/hypo DDM:
    the error is about 0.1 under either (γ, β). The dominant error is therefore
    the velocity-form history term of the RHS, `−C·(a6·dU_n + a7·dV_n + a8·dA_n)`,
    applied to a residual whose p-row is incremental. The c2 mismatch moves it by
    only ±0.03. Fixing #1180's tangent alone will not make the transient DDM exact
    on these lanes.
  - **Static corot** is exact to 6e-7: no rate terms, and its H, S and f_seep stay
    in the reference frame.
  - **Static hypo, biotAlpha, reads 1.0 on the p columns:** the FD has dp/dα ≠ 0
    through H_cur(u)·p, but the shipped hypo tangent has no ∂(H_cur·p − f_seep)/∂u
    block (WP-266's dropped p-u block), so the DDM gives dp/dα ≈ 1e-14. Its u
    columns agree to about 6e-3. This is the inexact tangent of the hypo lane, not
    a defect in the element's parameter derivative (kernel gate C).
- **Skeleton-material parameters:** these come through the GP material's
  `getStressSensitivity` (conditional), `getRhoSensitivity` and `commitSensitivity`
  (dε = B·dU). The last one is checked through `MultiYieldSurfaceClay`: DDM vs FD
  2.4e-4 (G) and 1.6e-4 (cohesion), the material's own accuracy, gated at 1e-3.
  - Vanilla `ElasticIsotropicThreeDimensional` implements `getStressSensitivity`
    ONLY. It has no `getTangentSensitivity`, no `getInitialTangentSensitivity` and
    no `getRhoSensitivity`.
  - Vanilla `ElasticIsotropicPlaneStrain2D`, what a 2D `ElasticIsotropic` LadrunoUP
    copies, has none of them, so its 2D `E` or `nu` gives 0 silently. Every fork nD
    material is stubbed too.
  - `rho` is a silent zero with every usable skeleton: among nD materials only
    `AcousticMedium` has `getRhoSensitivity`.
  - The auto stabilization α = α₀h²/(λ + 2G), from GP 0's initial tangent, and the
    stiffness-proportional Rayleigh terms (βK, βK0) are CARRIED through the
    material's `getInitialTangentSensitivity` / `getTangentSensitivity` when it
    provides them (`stabAlphaSens`, `solidKSens`). βKc never is: the material API
    has no committed-tangent sensitivity.
  - The usable skeletons provide neither. So with `-stab auto` (the element
    DEFAULT) or βK / βK0 / βKc ≠ 0, a material-parameter DDM is wrong. The first
    pass where a GP reports a non-zero stress sensitivity and the term cannot be
    carried prints, once per process,
    `WARNING LadrunoUP (...): DDM of a skeleton-material parameter is NOT exact here`.
  - Measured on H8, Newmark (0.6, 0.3025): E off by 1.7 (stab auto) and 0.25
    (βK = 0.01). The review's distorted H8 gave 0.57 / 1.21 (E / nu, stab auto) and
    0.24 / 0.22 (βK). The tests are xfail(strict).
  - Use `-stab off` or a manual value, and mass-proportional Rayleigh (exact).
  - Every ELEMENT parameter has an exactly zero derivative in α_stab and C_Ray, so
    those stay exact under the default `-stab auto` and any Rayleigh term (tested).
  - Live `updateParameter` of a material parameter also leaves the cached auto-α
    stale. It is pre-existing; the element co-registers only for
    `updateMaterialStage`.
- **Parameters (review folds, 2026-11-29):**
  - One Parameter may hold several ids of one element (`yPerm` +
    `addToParameter … xPerm`). `activateParameter` therefore keeps a MASK; the
    pre-fold code kept only the last id (0.89 off).
  - `perm` sets every k̄ᵢ = θ. It is refused, with a named error, on an anisotropic
    `-perm`: the element is not registered, so `updateParameter` and the DDM never
    reach it. The `parameter` COMMAND still succeeds, because `OPS_Parameter` (vanilla
    too) ignores `Parameter::addComponent`'s -1 (#1204). So check the printed error;
    the same silent acceptance hits any misspelt parameter name.
  - `xPerm`/`yPerm`/`zPerm` now set the Parameter value, so `getParamValue` reads
    it.
  - `updateParameter` refuses values outside the parser's 0 < n ≤ α ≤ 1, K_f > 0,
    k̄ ≥ 0. Under hypo it refreshes the per-evaluation caches (`updateHypo`).
- **FD lesson for the kernel check:** an FD of the WHOLE element residual cannot
  check ∂/∂K_f, ∂/∂K_s or ∂/∂n. Their effect, through S·ṗ ~ 1e-13, drowns in the
  round-off of H·p (measured 5e-6 to 3e-4 "errors"). Compare block by block, each
  FD rebuilt from the raw inputs. A block with no dependence then has an FD of
  exactly zero.
- **Harness lesson:** do not start a γ = β transient with a tiny first step. The
  1e-3 → 0.1 jump leaves a huge p-acceleration, and the velocity-form p-row of
  `-geom linear` carries it through `Δt(1 − γ/2β)·a_n`. On a pre-WP build that
  made |dp/dk| 25× larger on linear than on corot/hypo, where the incremental form
  ignores a_n.
- **FD step:** the binary tests use rel 1e-4. At 1e-6 the FD noise reached 4.7e-5
  on `Ks` (review); truncation at 1e-4 is about 1e-8 on these decks.

#### `getStress` and `getStressSensitivity` share one Vector in `ElasticIsotropicThreeDimensional`

`ElasticIsotropicThreeDimensional::getStressSensitivity` writes its result into the
member `sigma` and returns it. That is the same Vector `getStress` returned, so a
`const Vector &s = mat->getStress()` reference taken BEFORE the sensitivity call
then holds the sensitivity. Copy the stress first. `LadrunoUP::sensHypoBlocks`
does. The next `getStress` recomputes it, so the residual itself is unaffected.

#### Follow-up (WP-275)

- **The transient corot/hypo DDM error was mostly the history term, now element-side.**
  The WP-275 transient guard (#1180, #1208) zeroes `getDamp`'s p-rows while the
  incremental p-row is latched. So the integrators' velocity-form `−C_p·(a6 dU_n + a7 dV_n
  + a8 dA_n)` is gone, and `getResistingForceSensitivity` adds the element's own
  `−(1/Δt)·[Q_effᵀ·dU_n + (S + αH̃)·dp_n]` (`addIncPRowHistorySens`; the nodes still hold
  step n's sensitivities during the RHS).
- **Measured,** with this quirk's measurement tests: MSVC WP-275 build, 2026-11-29, same
  deck and FD steps as the table above.

  | integrator | parameter | corot (pre → WP-275) | hypo (pre → WP-275) |
  |---|---|---|---|
  | Newmark (0.6, 0.6) | zPerm | 1.08e-1 → 2.4e-7 | 1.09e-1 → 6.5e-3 |
  | Newmark (0.6, 0.6) | biotAlpha | 1.12e-1 → 1.2e-6 | 1.12e-1 → 5.8e-3 |
  | Newmark (0.6, 0.3025) | zPerm | 1.28e-1 → 2.4e-7 | 1.30e-1 → 6.5e-3 |
  | Newmark (0.6, 0.3025) | biotAlpha | 7.7e-2 → 1.1e-6 | 7.9e-2 → 5.5e-3 |

  Static lanes are unchanged (no rate terms). Static hypo dp/dα is still 1.0: the dropped
  p-u block.
- **What is left:**
  - **corot:** the committed-frame history is taken in the trial frame, O(rotation per
    step). It is invisible on this oedometer (R ≈ I). There is no material history
    sensitivity, so it is exact only for a history-free skeleton.
  - **hypo:** the dominant-term tangent (WP-266); the sensitivity solve uses it.
  - The one-time lane warning now names these two, not #1180.

