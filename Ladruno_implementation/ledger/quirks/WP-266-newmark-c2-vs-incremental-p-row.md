---
wp: WP-266
title: "LadrunoUP corot/hypo: Newmark scales the p-row rate block by gamma/(beta dt), the incremental residual by 1/dt"
pr: "#1177"
date: 2026-11-28
status: "fixed-by WP-275"
---
### LadrunoUP `-geom corot|hypo` under Newmark with γ ≠ β: hypo's Newton goes linear at 1 − β/γ, corot's fails

- **Bites:** anyone who runs a transient `LadrunoUP -geom hypo` or `-geom corot` deck under
  `integrator Newmark` with γ ≠ β. The hypo battery's `Newmark 0.6 0.3025` is one such case.
  - **hypo:** Newton on the p-rows converges linearly at about 1 − β/γ per iteration, whatever
    the element tangent. A better element Jacobian (wave-2 P4) does not change that.
  - **corot:** Newton fails at large strain. The mismatch forces ~20 iterations per step, and
    that exposes a separate, PRE-EXISTING unstable Newton mode (issue #1186).
  - **`-geom linear`:** not affected. It keeps the velocity-form p-row, which matches c2.
- **Why:** under corot / hypo, `getResistingForceIncInertia` replaces the whole p-row rate term
  by the INCREMENTAL form `[α Σ N_p tr(Δε) dv + (S + αH̃)(p − p_n)] / Δt` (corot:
  `[Qᵀ Δu_d + (S + αH̃)Δp]/Δt`). ADR 78 §3.3 adopted it to cure the chord defect and the
  mixed-scheme pump. Its derivative carries 1/Δt.
  - The integrator still builds the tangent as `K + c2·C`, with `getDamp`'s p-rows
    `[Q_curᵀ, S + αH̃]` and Newmark's c2 = γ/(βΔt).
  - At γ = 0.6, β = 0.3025 that is 1.98/Δt: the tangent's p-row rate block is twice the
    residual's derivative.
  - The code comment calls this "a uniform γ/β factor ... absorbed as an inexact-tangent term".
- **The arithmetic:** the WP-266 oracle table row "Newmark c2"
  (`tests/ladruno_up_hypo_dual_check.cpp`) is arithmetic, not a measurement. It gives
  ‖(c2 − 1/Δt)[Q_curᵀ, S + αH̃]‖/‖[J_pu J_pp]‖ = 0.94–1.00. That is larger than every
  dropped Jacobian block: 3× the fast-draining state's, 50–5000× the others.
- **The measurement** is the deck `tests/_testbed/up_hypo_consolidation_newton.py`. Its defaults
  are q/E = 0.2 and 40 steps of dt = 0.2. Corot and linear run without `-kozenyCarman`.
  Total Newton iterations, swept by the WP-266 out-of-family review (2026-11-28):

  | Newmark (γ, β) | c2·Δt | hypo | corot | linear |
  |---|---|---|---|---|
  | (0.6, 0.3025), the battery | 1.98 | 1045 | fails at step 2 | 40 |
  | (0.5, 0.5) | 1.00 | 385 | 40 | 40 |
  | (0.6, 0.6) | 1.00 | 368 | 40 | 40 |
  | (0.5, 0.25) | 2.00 | 1051 | fails at step 2 | 40 |
  | (0.75, 0.5) | 1.50 | 695 | fails at step 4 | 40 |

  - **hypo:** the per-iteration residual ratio is 0.49 under the battery and 0.22 under
    (0.5, 0.5). The 0.22 is what the dropped Jacobian blocks cost.
  - **corot under the battery:** step 1 converges in 20 iterations. In step 2 the residual
    reaches 7.3e-8, then grows ×1.52 per iteration to about 1e3, and the step fails after 96
    iterations. The pre-WP-266 engine gives the same norms, so WP-266 did not cause it.
  - **corot control:** Newmark(0.6, 0.6) forced to tol 1e-30 also grows ×1.66 per iteration once
    it reaches round-off. So an unstable Newton mode, seeded by round-off, exists with matched
    c2 too. It only matters when the c2 mismatch makes Newton iterate long enough to excite it.
    At q/E = 0.05 and 0.1, corot converges under the battery. Mechanism unknown: issue #1186.
- **Workaround:** for quasi-static consolidation on corot / hypo, use γ = β, i.e.
  `integrator Newmark 0.6 0.6`.
  - With γ = β, c2 = 1/Δt matches the incremental p-row, and γ = 0.6 keeps the battery's
    numerical damping.
  - Settlement / base p on the deck: (0.6, 0.6) −0.383943 / 943.86; battery −0.383942 / 943.82;
    (0.5, 0.5) −0.383880 / 940.47, 0.36 % off.
- **Open (the owner's call; not implemented in WP-266, a production change):** the integrator
  owns c2, and the Element API never exposes it, so the element cannot rescale `getDamp` by
  (1/Δt)/c2. The natural fix:
  - The incremental terms are functions of the trial displacement, so put (1/Δt)·[Q_curᵀ, S + αH̃]
    (corot: [Qᵀ, S + αH̃] on Δu_d) in `getTangentStiff`.
  - Zero `getDamp`'s p-rows while the incremental path is active.
  - This is exact for Newmark (c1 = 1), and for any integrator whose c1 = dU_trial/dU. The HHT
    variants are unchecked.
  - It needs a transient-context guard. `getTangentStiff` also serves static and eigen analyses,
    and `Domain::dT` is non-zero in statics (`Domain.cpp:2099`), so `dt > 0` alone does not mean
    "transient".
  - Tracked in issue #1180.

#### Follow-up (WP-269)

- **The #1186 mechanism, from a model:** the corot "unstable Newton mode" is the v2.0 tangent's
  dropped rotational lever Γᵀ W Γ (W = the element's total-stress virial), which scales with the
  pore pressure, not the strain. Quirk `WP-269-corot-v2-drops-rotational-lever`.
  - The leg-G model in `tests/ladruno_corot_dual_check.cpp` (the deck's column, undrained state)
    gives ρ(I − A_T⁻¹ A_J) = 1.97 at q/E = 0.2 under Newmark(0.6, 0.6) and 1.78 under the
    battery; 0.17 / 0.44 at q/E = 0.05 / 0.1. The issue saw ×1.66 / ×1.52, convergence at 0.05, 0.1.
  - With `-corotTangent consistent` the model gives 1e-15 (matched) and 0.485 = 1 − β/γ (battery):
    the c2 mismatch of this quirk is then all that is left.
  - Binary (MSVC d63dab7b1, Newmark(0.6, 0.6), step 2 forced to tol 1e-30): the default grows
    ×1.506 per iteration (1e-11 → 6e2 over ~75 iterations); `-corotTangent consistent` does not
    grow (×1.006 over 100 iterations, 3.5e-12 … 1.5e-11). Probe:
    `tests/_testbed/corot_consistent_newton.py --probe1186 --probe-iters 100`.
  - The model (1.97), the binary (1.506) and the issue (1.66) disagree by ~30 %; unexplained.
  - Under the battery integrator the flag lets the column run all 40 steps (default fails at
    step 2), at 18–20 iterations per step: this quirk's c2 contraction 1 − β/γ is all that is left.

#### Follow-up (WP-275)

- **Fixed element-side** by the transient guard (#1208). While the incremental p-row is
  latched and `Domain::getDT() > 0`:
  - `getTangentStiff` / `getInitialStiff` carry (1/Δt)·[Q_effᵀ, S + αH̃] on the p-rows;
  - `getDamp`'s p-rows are zero.

  The integrator now scales the block by c1 = dU_trial/dU: 1 for Newmark, α for
  LadrunoHHT / LadrunoGeneralizedAlpha. That is the exact derivative, so γ ≠ β no longer
  matters **under a residual-first algorithm** (Newton, ModifiedNewton, KrylovNewton,
  NewtonLineSearch, and their `-initial` forms). The α-methods were hit too (this quirk
  only named Newmark).
- **Measured** on the harness `tests/_testbed/up_transient_guard_newton.py` (this deck's
  column, 40 steps). Total Newton iterations, pre (`6b971dae9`) → post (the WP-275 build):

  | lane | Newmark (0.6, 0.3025) | (0.6, 0.6) | (0.5, 0.25) | LadrunoHHT 0.9 | GenAlpha (1, 0.8) |
  |---|---|---|---|---|---|
  | hypo | 1045 → 416 | 368 → 368 | 1051 → 506 | 901 → 427 | 733 → 383 |
  | corot (v2.0) | fails step 2 → 40 | 40 → 40 | fails step 2 → 40 | fails step 3 → 40 | fails step 2 → 40 |
  | corot consistent | 774 → 40 | 40 → 40 | 784 → 40 | 668 → 40 | 539 → 40 |
  | linear | 40 → 40 (bit-identical) | 40 | 40 | 40 | 40 |

  Every run that converged pre-WP lands on the same answer, to 7 digits on hypo and to
  ~1.5e-6 on corot. The pre-WP γ ≠ β corot runs stopped a linearly converging Newton at
  NormUnbalance 1e-8.
- **#1186 under the default tangent:** with the rate block exact, Newton converges in one
  iteration per step and never iterates long enough to excite the dropped-lever mode. The
  mode itself (v2.0 without ΓᵀWΓ) is unchanged: quirk `WP-269-corot-v2-drops-rotational-lever`.
- **What is left on hypo** (416 vs 368, about 10 iterations per step) is the dominant-term
  tangent of WP-266: its dropped blocks, contraction ~0.22. That is the hypo full-Jacobian
  follow-up, not c2.
- **The workaround** `integrator Newmark 0.6 0.6` is no longer needed under a
  residual-first algorithm.
- **Limits** (out-of-family review of #1208):
  - **Tangent-first algorithms** (`Linear`, `ExpressNewton`; `BFGS` / `Broyden` on their
    first pass) form K before the step's latch exists. They keep the pre-WP-275 c2-scaled
    block, so the γ = β workaround still applies to them. Their DDM left-hand side is the
    c2 form as well.
  - **Explicit integrators that assemble no K** (`NewmarkExplicit`, `HHTExplicit`,
    `HHTGeneralizedExplicit`, and their `_TP` variants) under a Newton algorithm get
    all-zero p-rows: a singular system that fails loudly. corot / hypo transients need an
    implicit integrator.
  - **HALL tangents** scale the block by cFactor + iFactor, which is exact only when that
    sum is 1. Vanilla `GeneralizedAlpha` HALL also omits αF.
- **The latch:**
  - it is stamped with `Domain::getCurrentTime()`;
  - it is cleared at `commitState` (before `Element::commitState`'s Kc snapshot) and at
    `revertToLastCommit`.

  So a static step whose clock coincides with the last transient step's (`loadConst -time 0`,
  then a static step to the same pseudo-time) is never guarded. Test:
  `test_linear_algorithm_after_transient_sees_no_stale_guard` (`same-clock` / `later-clock`).
