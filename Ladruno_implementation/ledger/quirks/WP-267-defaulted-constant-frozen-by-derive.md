---
wp: WP-267
title: "A default the constructor writes back into a member stops following its driver: the DDM of the driver then misses the FD of a rebuilt model"
pr: "#1176"
date: 2026-11-28
status: "fixed-by WP-267"
---
### DDM `sensNodeDisp` for one parameter is off by tens of percent while the kernel check passes: a defaulted constant (s0 = 0.1·s1) was frozen at construction

- **Bites:** a material whose derive step fills a default INTO the member it was given
  in, e.g. `LadrunoBondSlip::setDerived`: `if (s0 <= 0) s0 = 0.1*s1`. After
  construction `s0 > 0`, so every later re-derive (`updateParameter`, the DDM pass,
  `recvSelf`) keeps it fixed. The DDM wrt `s1` is then d/ds1 at fixed s0. An FD that
  rebuilds the model at s1 ± h, as the end-to-end tests do, moves s0 with s1. On the
  MSVC build of `9327199f5`, `test_ladrunoBondSlip_ddm.py[s1]` read DDM vs FD
  4.429e-01, while the kernel check passed. The check's FD used the same frozen
  semantics as the DDM, so it could not see the gap. With an explicit `-s0 0.1` the
  same leg gave 2.0e-9.
- **The same root, wider (the WP-267 review):** `setDerived` wrote EVERY clamp back
  into the member it read (`s0`, `s2`, `s3`). So `updateParameter` ratcheted:
  s1 1.0 → 1.3 → 1.0 left s2 = 1.3. The `LadrunoCohesiveHinge` analogue: a `-penalty`
  below the floor was clamped into `Kpen` with `userKpen` still true, so Kpen
  stopped following Mc and Gf (DDM vs rebuild FD off by 5.8e-3 to 1.0e-2).
- **Fix (WP-267):**
  - Both classes keep the RAW user inputs in separate members: the bond-slip
    backbone `*_u`, and the hinge's `KpenUser`.
  - The derive step starts from the raws, never from its own output. `updateParameter`
    sets a raw and re-derives; the DDM pass derives in Dual from the same raws.
  - Bit-identity is kept: construction derives once from the constructor arguments,
    as before. `getCopy` still constructs from the effective values, so a bond-slip
    copy records `derivedTwice` and derives `derive(derive(raw))`, the pre-WP values
    (issue #1178). A hinge copy's clamped penalty re-clamps to the same bits.
  - `recvSelf` takes the sent effective values as raws, since the raws are not
    serialized.
  - The kernel checks' FD now constructs from the raws at theta ± h.
- **Check for it:** when porting the DDM recipe, list every constant that the derive
  step defaults from another one. `LadrunoCohesiveHinge` already does this right: its
  `userKpen` flag re-derives the default `Kpen = penaltyRatio·Mc²/(2Gf)` from Mc and
  Gf. Make the kernel FD rebuild from the user's inputs rather than re-derive from
  stored ones, or it shares the DDM's blind spot.
