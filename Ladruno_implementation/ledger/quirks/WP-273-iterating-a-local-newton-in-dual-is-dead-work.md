---
wp: WP-273
title: "With an exact implicit-function step after it, a local Newton iterated in Dual computes lanes nobody reads"
pr: "#1206"
date: 2026-11-29
status: "resolved in WP-273"
---
### The mortar dual tangent spends most of its time inside two 2x2 local Newtons whose derivative is thrown away

- **Bites:** a kernel that follows WP-262 rule 4 (converge, then ONE value-zeroed Newton step in
  Dual) but runs the iterations themselves in Dual too. After the step,
  ξ' = ξ'_in − A⁻¹(r_p + A ξ'_in) = −A⁻¹ r_p whatever lanes ξ carried in (A the EXACT Jacobian,
  r_p the residual's parameter derivative), so every lane the loop computed is discarded. In
  `LadrunoMortarKernel` that was the inverse isomap and the master projection at every Gauss
  point: 12 GPs × (2 – 5 iterations) of shape functions, interpolation and tangents in Dual<24>.
- **Fix (WP-273):** iterate on the values with the `double` instantiation (the same operations,
  so ξ is the same bits), then take only the IFT step in Dual, with N and ∂N evaluated in double
  (ξ has no lanes there, so they are constants). The lanes change only by round-off: ξ'_in = 0
  removes the `ξ'_in − A⁻¹Aξ'_in` cancellation. The FD oracle gates of
  `tests/ladruno_mortar_dual_check.cpp` pass at their WP-270 tolerances; old against new over 40
  warped-master states, the tangent moves by at most 1.5e-16 of max|K| (review E3). Measured
  (g++ 15.2 -O2, scratch bench, 2026-11-29, code 4d8befc7d): `pairNormalTangent` 100 → 48 µs.
- **Does not apply** where the map that executes IS the iterate (SANISAND's intersection
  factor: quirk WP-272-dual-differentiates-the-executed-iterate). There the lanes must ride the
  iterations.
