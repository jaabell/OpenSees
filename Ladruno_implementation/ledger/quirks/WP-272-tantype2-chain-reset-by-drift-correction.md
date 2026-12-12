---
wp: WP-272
title: "TanType 2 under IntScheme 1 is about TWICE the continuum tangent after any drift correction, and O(1) off the derivative of the map ModifiedEuler executes"
date: 2026-11-29
status: "open"
---
### `TanType 2` under `IntScheme 1` (the fork default pair) is ~2x the continuum tangent and O(1) off the map's derivative: `Stress_Correction` overwrites the running substep chain
- **Bites:** every `LadrunoSANISAND` / `ManzariDafalias` deck on `IntScheme 1`
  with `TanType 2` (the LadrunoSANISAND parser default since ADR-86b) hands the
  element a tangent that is neither the continuum tangent nor the algorithmic one.
  Newton converges linearly at best on a free-DOF problem, and nothing warns.
- **Why (verified on `abdcf1026`, `ManzariDafalias.cpp`):** `ModifiedEuler` builds
  `aCep_Consistent` as a substep chain, `aCep_Consistent = aCep_thisStep *
  (aD * aCep_Consistent + T * mIImix)` (`:2193`). But the accepted substep first
  calls `Stress_Correction`, which ENDS with `aCep_Consistent = aCep;` (`:3397`,
  the continuum tangent at the corrected state) whenever the substep left the
  yield surface by more than `TolF` -- i.e. on almost every plastic substep. The
  chain line then multiplies THAT: `thisStep * (aD * Cep + T I) ~ (1 + T) Cep`.
  A one-substep plastic increment hands out exactly `2 Cep` (shear entries
  6.745e4 vs `TanType 1`'s 3.373e4 at p = 107 kPa, `tests/ladruno_sanisand_kernel_check.cpp`
  `LSK_DUMP=fork_triax LSK_ID=4`).
- **And the continuum tangent is not the answer either.** The derivative of the
  map ModifiedEuler executes (WP-272's `Dual<6>`, = a direction-safe FD of the
  map to 1e-7) differs from both by O(1): the yield surface is tiny (radius
  `sqrt(2/3) m p`, 0.8 kPa at m = 0.01, p = 100), so a strain perturbation of
  `h` rotates the flow direction n by `~G h / (m p)` and the forward-evaluated
  plastic correction moves by `~ dGamma 2G G/(m p)` -- comparable to G once the
  increment exceeds `m p / G` (~3e-5). At an elastic->plastic transition the
  intersection factor adds `(Ce - Cep):d_eps * da/d_eps`, also O(G). Measured
  (`test_ladruno_sanisand_kernel_cpp.py::test_report_per_state_class`, ||T2 -
  D_fd|| / ||D_fd||, median): plastic 1.9, transition 1.3, reversal 1.0, multi-
  substep 2.6, low p 3.2 (max 196). The exact tangent can have NEGATIVE diagonal
  entries (dsigma_22/deps_22 = -2.3e4, dsigma_23/dgamma_23 = -5.4e4 on a triaxial
  state): unsymmetric AND indefinite.
- **Scope (measured on the 00b73f76b binary, `tests/test_ladruno_sanisand_dual_tangent.py`):**
  the doubling needs a PLASTIC substep that `Stress_Correction` pulls back to the
  surface. Where every substep takes `ModifiedEuler`'s `dGamma < 0` elastic branch
  and no correction succeeds (the e_conf = 3e-6 cube after its p_min clamp:
  stress far outside the surface, `meCalls` 2 / `accepted` 2 per update), the
  chain is `Ce (aD 0 + T I) = Ce`, exactly the map's derivative (7e-11) -- that
  state made the first binary break-the-gate leg fail. On plastic states the
  binary agrees with the g++ battery: mono 2.25, two steps after a reversal 2.23.
- **Seen in a global Newton:** `tests/_testbed/sanisand_newton_count.py cube_mono`
  (one stdBrick, drained triaxial to 2 % under LoadControl, full Newton, UmfPack,
  NormUnbalance 1e-2 kN) on the pre-WP engine f0b9a1df: TanType 2 needs 40.4
  iterations per step (4 steps rescued by line search), TanType 1 15.6.
- **Workaround/status (WP-272):** `-dualTangent on` (TanType 2, IntScheme 1)
  hands out the algorithmic tangent of the executed chain, with a conditioning cap:
  a dual tangent above 3 ||Ce|| (Frobenius) is replaced by the CONTINUUM tangent
  mCep (TanType 1). The review of #1195 binned the secant error by ||D||/||Ce||
  (median, |v| = 1e-6): <= 1.5 dual 3.1e-3 vs TanType 2 1.1; (1.5, 3] 0.25 vs 1.0;
  (3, 5] 1.3 vs 1.0; (5, 20] 7.8 vs 1.2; and TanType 1 beats TanType 2 in 72-93 %
  of the capped states. The cap fires on ~1-2.5 % of plastic updates under
  non-proportional loading. ONE identified source: a step that starts with
  alpha_in == alpha (the first plastic step after the stage flip under -flipAlphaIn
  init; a loading reversal), where (alpha - alpha_in):n is 0 at the first substep
  and a hair above the 1e-10 sentinel at the next, so d h / d eps ~ b0 / dot^2.
  The rest is NOT identified: most capped updates are far from any reset, and
  stripping d h / d eps for |dot| < 1e-2 leaves 393 of 401 still capped (the large
  derivatives are real: the FD reproduces them). The RATE is a property of the
  path, not of the material: on two random non-proportional strain-driven bricks
  (`test_cap_on_a_non_proportional_path`, 86f7ff652) seed 1 caps 20 of 160 steps
  (16 % of its 122 plastic steps), seed 2 none of 158. Seed 1's capped states are
  not the (3, 20] ||Ce|| band the lower cap adds (1 of 20; 10 in (20, 1e3], 9
  above 1e3, up to 5e10 ||Ce||), and its increments are all below 1e-4, so the
  review's 6.1 % for |d_eps| > 1e-3 does not explain it: seed 1 reverses or turns
  every 4-20 steps (9 alpha_in resets in 160), 10 of its capped steps fall within
  3 updates of a reset and 10 sit 4-14 updates after one. Opt-in; the default is
  byte-identical (owner decision pending on the P5 numbers). The vanilla chain is
  NOT fixed: `TanType 2` without the flag is unchanged.
#### Follow-up (WP-278)
- Since WP-278 (#1216) `LadrunoSANISAND` hands out the dual tangent by default on IntScheme 1
  and 2 with TanType 2 (no `-implex`): this tangent now bites `-dualTangent off` decks, vanilla
  `ManzariDafalias`, and the dual's fallbacks (non-finite, ME -> CPPM rescue, capped or
  abandoned substep chains). On the SFIM model it did not only slow Newton down: it converged to
  a different load path (#1215). Quirk WP-278-sanisand-default-tangent-is-dual.
