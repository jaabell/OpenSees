---
wp: WP-269
title: "Callers use SolidTransformation::globalizeStiff(k, 0) as a pure frame rotation"
date: 2026-11-29
status: "open"
---
### A consistent corot tangent must keep `globalizeStiff(k, zeroF)` a pure rotation R̄ k R̄ᵀ

- **Bites:** anyone who changes `SolidTransformationCorot::globalizeStiff`. Several callers
  pass a ZERO core force and rely on getting the bare rotation R̄ k R̄ᵀ back. Under corot
  (the parser allows only `-formulation std|bbar`, so these are the reachable ones):
  - `LadrunoBrick::getInitialStiff` and `BezierTet10::getInitialStiff` (after resetting the
    frame to the reference, R = I);
  - `LadrunoUP::getDamp` and the Rayleigh paths: "globalizeStiff with a zero core force is
    the pure rotation R̄CR̄ᵀ" — C is a damping matrix, not a tangent of the residual.
  The LadrunoBrick uri/ssp/eas paths also pass `zeroF` (the EAS singular-Kaa fallback, the
  `useInitialTangent` branches), but `-geom corot` refuses those formulations at parse time.
- **Why it matters:** the full consistent tangent d f/d u is NOT zero-force-only geometric.
  Its material-frame coupling R k (∂Rᵀ/∂u) x⁰ and the transpose partner carry k even at
  f_d = 0 whenever u_d ≠ 0. Fed a damping matrix, they would add spurious terms.
- **What WP-269 does:** `-corotTangent consistent` engages only on a valid frame with a
  non-zero core force. Every zero-force call keeps the v2.0 rotation, as does a degraded
  frame (R = I, Γ = 0 after a failed polar, the matched pair the force uses).
- **The switch sniffs a value** (`fCore(r) != 0.0` for some r): a genuine state with a core
  force that is EXACTLY zero while u_d ≠ 0 (all GP stresses exactly 0 after plastic flow,
  say) silently gets the v2.0 tangent, not the consistent one. It is not a wrong residual,
  only a slower Newton for that iteration. An explicit pure-rotation entry point
  (`rotateStiff(k)`) for the zero-force callers would remove the sniff; not done in
  WP-269 (it changes the seam API on three elements).
- **Grep:** `globalizeStiff(.*zero` in `SRC/element/`.

#### Follow-up (WP-276)

- `-corotTangent lever` (the LadrunoUP default; opt-in on Brick / Tet10) adds the
  rotational lever Γᵀ W Γ after G1 + G1ᵀ. It keeps the pure rotation: W = 0 when f_d = 0, and the lever step is also skipped outright on an
  all-zero core force (and on a degraded frame), so `globalizeStiff(k, zeroF)` stays
  R̄ k R̄ᵀ bit for bit. For the lever the value sniff costs nothing: an exactly-zero
  force has a zero lever anyway.
