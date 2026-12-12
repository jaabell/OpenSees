---
wp: WP-278
title: "The first push after a SANISAND stage flip is solved by NO tangent under a force test; off and TanType 1 pass it only because a loose displacement test stops them early"
date: 2026-12-03
status: "open"
---
### `-dualTangent on` fails the first push after a LadrunoSANISAND stage flip where `off` runs, yet none of the three tangents actually solves that step
- **Bites:** staged LadrunoSANISAND models (gravity on stage 0, `updateMaterialStage` to 1,
  then load). Measured on the review's plane-strain strip footing (12 x 8 `quad`, gravity plus
  20 kPa, flip, a hold, a 120 kPa strip load, 240 steps; tests/test_wp278_sanisand_safe_step.py):
  with an explicit `-dualTangent on` push step 1 fails; with `off` (TanType 2) it passes. That
  was the Windows build; on Linux the same commit passed it (quirk
  WP-278-staged-strip-pass-fail-differs-by-platform) -- which is the point of this entry.
- **What the step really does.** With a leftover-force test on push step 1 (the load added has a
  nodal norm of about 0.8 kN), 60 Newton iterations bring the leftover force down to: `off` 0.92
  kN, TanType 1 2.4 kN, the dual 9.2 kN and then it diverges. So none of the three solves the
  step. `off` and TanType 1 "pass" only because the displacement test (NormDispIncr 1e-4 m)
  stops them while the leftover force is still about the size of the load step. Their
  settlements still agree to about 1.5 %, with each other and with a run that switches to the
  dual from step 2 on; the dual alone stops instead of carrying on.
- **What WP-278 does about it:** the default (mode 2) hands out `off`'s tangent during each
  point's first real plastic step after the flip, then the dual (quirk
  WP-278-sanisand-default-tangent-is-dual). That reproduces `off`'s behaviour on that step,
  including its loose-test acceptance; it does not make the step solved. An explicit `on` keeps
  WP-272's behaviour and still fails there.
- **Open:** why the first plastic step after the flip is so hard (the `-flipAlphaIn init` reset
  puts alpha_in = alpha, where h ~ b0 / ((alpha - alpha_in) : n) is singular; WP-272 found the
  dual's conditioning cap firing there) is not settled, and neither is #1215's cause.
