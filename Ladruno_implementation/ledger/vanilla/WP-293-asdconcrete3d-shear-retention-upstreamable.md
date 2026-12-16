---
wp: WP-293
title: "WP-293 -- upstreamable-table row(s)"
date: 2026-12-11
pr: "#1282"
files: ["`SRC/material/nD/ASDConcrete3DMaterial.cpp`", "`SRC/material/nD/ASDConcrete3DMaterial.h`"]
table: "upstreamable"
---
| `SRC/material/nD/ASDConcrete3DMaterial.cpp` | `-shearRetention $beta0 $eps0` (J.A. Abell, jaabell/OpenSees `feat/asdconcrete3d-shear-retention` 9fa08ec8a + tests 75e13b270, cherry-picked with authorship): on the plane of the committed crack normal n (the direction of the largest tensile opening so far), restores β = β0/(1 + ⟨n·ε_commit·n⟩/ε0) of the shear stress lost to damage, `stress += β Ps(n) (S_eff − stress)`. n and β come from the committed state, so the update is linear in the effective stress within a step and the secant `(W + β Ps (I − W)) C0` is exact; works with `-implex`. β0 = 0 (default) skips the block: the original law, bitwise. sendSelf/recvSelf carry β0, ε0 and both normals (nv_dbl 131 → 139). Fork change on top: the three new work matrices are `static thread_local` (`// Ladruno WP-293`), as WP-192 did for the rest of the file, because ASDConcrete3D runs on the threaded element loops. Gated by `tests/test_asdconcrete3d_shear_retention.py` (bitwise at 0, objectivity, retained shear and its decay, bad arguments; implicit and IMPL-EX) and the shear-retention cases of `tests/test_wp192_threaded_element_loops.py`. Motivation: #1231, RW2 wall web. | #1282 |
| `SRC/material/nD/ASDConcrete3DMaterial.h` | WP-293 (J.A. Abell 9fa08ec8a): `setShearRetention(beta0, eps0)`, the `shear_retention` / `shear_retention_eps0` parameters, the trial and committed crack normals `sr_normal` / `sr_normal_commit`, and the static `shearRetentionProjector(n, P)` (shear traction on plane n, Voigt). Default 0 = the original law. | #1282 |
