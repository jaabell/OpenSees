---
wp: WP-278
title: "On the staged SANISAND strip at NormDispIncr 1e-4, which tangent passes which step differs between the Windows and Linux builds of the same commit"
date: 2026-12-04
status: "open"
---
### On a knife-edge SANISAND deck, Windows (MSVC) and Linux (gcc) builds of the same commit pass and fail different steps: never gate on which side a platform lands
- **Bites:** tests and claims built on the WP-278 review's staged plane-strain strip footing
  (tests/test_wp278_sanisand_safe_step.py: gravity, flip, hold, 120 kPa strip load,
  NormDispIncr 1e-4). No tangent solves its first push steps under a force test (quirk
  WP-278-first-plastic-step-after-the-flip-is-not-solved), so whether a step "passes" is decided
  by round-off. Zone-A (Ubuntu, run 47297055293, head `78d2e50d6`) against the Windows build of
  the same commit:
  - init, 60 steps: `off` runs 60/60 on both; the default failed at step 3 on Linux, none on
    Windows;
  - init, 240 steps: explicit `on` PASSED step 1 on Linux, failed it on Windows;
  - vanilla, 60 steps: the default landed 4.31 % from `off` on Linux, 0.35 % on Windows;
  - after a forced cut, the dual's next step passed on Linux and failed on Windows.
- **What WP-278 can promise on every platform:** the safe first step covers each point's first
  real plastic step after the flip (it runs on `off`'s tangent, bit for bit); later steps may
  still fail on some platforms; a failed step re-opens the safe step, so a retry of it runs on
  `off`'s tangent. The tests gate exactly that: one plain retry per failed step, both the
  default and `off` completing every step, the settlement within 10 % of `off`'s (printed),
  explicit `on` failing step 1 printed and not asserted, and the re-arm checked on a FORCED
  failure.
- **Rule:** on a deck where no tangent converges under a force test, a pass/fail or a 2 %
  settlement gate measures the platform's round-off, not the tangent. Gate the contract, force
  the failures a test needs, and print the rest.
