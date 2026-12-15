---
wp: WP-1312
title: "WP-1312 -- 1 vanilla row(s)"
pr: "#1313"
date: 2026-12-15
files: ["`SRC/material/uniaxial/ASDSteel1DMaterial.cpp`"]
table: "upstreamable"
---
| `SRC/material/uniaxial/ASDSteel1DMaterial.cpp` | WP-1312 (#1312): **`-implexControl` returned an uninitialized code and dropped the control error.** `setTrialStrain` declared `int retval;` and both `-implexControl` branches redeclared it (`int retval = steel_comp.compute(...)` without `-buckling`, `double retval = homogenize(false)` with it), shadowing the outer variable: the function returned the uninitialized outer value, so `-implex -implexControl` failed steps at random (even `-implexControl 1e9 1e9` on an elastic step), and the `EC_IMPLEX_Error_Control` (-10) set inside the block never reached the element. Now `retval = 0` and is never redeclared; without `-buckling` an implicit-companion failure is returned; in both branches the explicit pass's failure code is kept and the control error replaces only a success. Plain `-implex` and implicit paths unchanged. Audit: `ASDConcrete1D`, `ASDConcrete3D`, `LadrunoConcrete3D`, `LadrunoRCConcrete` have one initialized `retval`, no shadowing. Every edit marked `// Ladruno (WP-1312)`. Upstreamable. Gate: `tests/test_wp1312_asdsteel1d_implex_control.py`. | [#1313](https://github.com/nmorabowen/OpenSees/pull/1313) |
