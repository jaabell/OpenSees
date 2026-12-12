---
wp: WP-273
title: "Half of a wide Dual pass was zero-filling lanes the operator then overwrote"
pr: "#1206"
date: 2026-11-29
status: "resolved in WP-273"
---
### A Dual<24> / Dual<30> tangent costs 40–130x its double call, and the profile shows memset in every operator

- **Bites:** anyone timing a wide dual pass (corot `Dual<24|30>`, mortar `Dual<24>`). Before
  WP-273 every LadrunoDual operator built its result as `Dual<N, S> r(value);`, and that
  constructor zero-fills all N lanes before the loop that writes every one of them. g++ -O2
  did not always drop the dead stores (`-fopt-info-vec-missed` reports
  `statement clobbers memory: __builtin_memset (_, 0, 192)` inside `LadrunoDual.h`), so each
  operation paid an extra N stores. Measured on g++ 15.2 -O2 (scratch benches, 2026-11-29): corot
  H8 `corotConsistentTangent<24>` 41 → 22 µs, mortar quad-quad `pairNormalTangent` 194 → 100 µs
  from this change alone; Dual<6> (SANISAND, RC) barely moves, because six lanes are cheap to clear.
- **MSVC is not g++ here (M0, the second review's point):** `cl /O2` (VS 2022 17.14, no /arch) already
  dropped most of these stores. The same pre-WP code costs 17–23 µs (corot H8) and 98 µs (mortar)
  under MSVC, against 41 and 194 µs under g++. So g++ benches OVERSTATE this lever; measure what
  ships (MSVC) before claiming a factor.
- **Fix (WP-273):** a tag constructor `Dual(uninit_t, value)` that leaves the lanes unwritten,
  used only by operators that write every lane next. Value and lane arithmetic are untouched;
  `tests/ladruno_dual_perf_check.cpp` leg P proves every operator equal to a verbatim copy of
  the pre-WP header bit for bit (value and every lane, N = 1 … 30, nested, specials).
- **Still true:** `Dual()` and `Dual(x)` zero their lanes, and must (kernels rely on `T x = 0.0`
  being a constant). An array `D a[n];` therefore still costs n zero-fills; in a hot loop
  over a big N, declare the scratch once, outside the loop. Measured on the corot seam: making
  its seven Dual<24> arrays `static thread_local` saved only ~1 µs of 15, so it was not kept.
