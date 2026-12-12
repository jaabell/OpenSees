---
wp: WP-282
title: "A zero-increment step keeps an initial stress outside the LadrunoHS failure surface (the tension cutoff is the only surface checked before the nil-step shortcut)"
pr: "#1237"
date: 2026-12-09
status: "open (kernel behaviour); projected at the flip for runtime-written points (WP-282 G04); returned at a zero step in the strength-reduction mode (WP-282 G06)"
---
### A zero-increment step keeps a LadrunoHS initial stress that lies outside the failure surface
- **Symptom:** `-sig03 10 100 10 -stage 0` (K0 0.1, below Ka 0.198 at phi 42) flipped to stage 1
  holds f_fail = Theta q - M_c (p + a) = +21.10 kPa, and a following `analyze 1` with no load and
  no displacement keeps that stress and reports regime 0 (WP-282 G04 spec probe). Only gamma_p was
  capped at the failure line by the flip. The same holds for a stage-0 gravity stress outside the
  cone (non-level ground, near walls and footing edges).
- **Why:** `return_map_3d_comp` (`LadrunoHSKernel.h:2278` on 23246fe27) returns `sig_tr = sig_n`
  unchanged as REGIME_ELASTIC whenever `norm_deps_sq <= 1e-30`, whatever the failure,
  shear-hardening and cap functions say. The tension cutoff is NOT behind that shortcut: it runs
  first (`p_tr <= p_cut`, `:2242`), so
  a nil step DOES return a stress below p_cut (the WP-282 G02 reset state of a c = 0 deck is the
  apex, syy = -0.1, not 0). Only failure, shear-hardening and cap violations survive a nil step; the
  first non-zero increment returns them, in one step.
- **Fix, partial (WP-282 G04, #1237):** a stress written at runtime (`K0y` / `K0z` /
  `initStressIJ`, stage 0) is projected onto the admissible set at the 0 -> 1 flip (and on a stage-1
  `revertToStart`): radially in the deviatoric plane at constant Lode angle and constant p, regime 2
  (or 6 below p_cut). `-sig0` / `-sig03` and stage-0 gravity are not projected, so existing decks stay
  bit-identical; making the projection unconditional moves those decks and needs a suite comparison
  (owner decision, G04 open question 1).
- **Rule:** do not read a nil step after the flip as proof that the initial state is admissible;
  check `Theta q - M_c (p + a)` from the `state` response, or write the state with the G04 tokens.

#### Follow-up (WP-282 G06): strength reduction
- **Same trap, other trigger:** lowering the strength at runtime makes a COMMITTED stress
  inadmissible without any strain increment. A phi-c reduction that follows each update with a
  zero-increment step (PLAXIS SumMsf, load held) would read the old stress as admissible.
- **Closed in the strength-reduction mode (WP-282 G06, #1237):** `Msf` (id 30) sets
  `HSParams::zero_step_return`, which removes `norm_deps_sq <= 1e-30` from the shortcut (the
  trial-state test `f_shear, f_fail <= 1e-12, f_cap <= 1e-10` still short-circuits an admissible
  point), so the next `analyze` returns the stress onto the reduced surfaces at deps = 0 (cube,
  `-sig0 100`, c 5, phi 35, simple shear to gamma 0.015, then Msf 1.5: before G06 f_MC(reduced)
  stayed +18.47 kPa through a zero step; now it is <= 1e-9 p after one, every Gauss point,
  `tests/test_wp282_hs_strength_reduction.py::test_msf_returns_at_zero_strain_increment`; kernel
  and oracle agree to 1e-12, `test_cpp17_kernel_zero_step_return_matches_oracle`). Plain
  `phi` / `c` updates keep the shortcut, so every deck without `Msf` is bit-identical (pinned by
  `test_plain_phi_c_update_keeps_the_nil_step_shortcut`); the G04 rule above still holds for them.
