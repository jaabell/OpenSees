---
wp: WP-293
title: "WP-293 — ASDConcrete3D -shearRetention (crack-plane shear transfer), ported from jaabell"
pr: "#1282"
date: 2026-12-11
status: "draft"
section: "table"
---
| **WP-293 — ASDConcrete3D `-shearRetention $beta0 $eps0`** — Ports J.A. Abell's shear retention (jaabell/OpenSees 9fa08ec8a, tests 75e13b270; cherry-picked, authorship kept): the rotating smeared crack passes no shear across an open crack, so on RW2 the cracked web carried ~0 of the storey shear and the compression boundary took 80–100 %. β = β0/(1 + ⟨ε_nn⟩/ε0) of the lost shear is restored on the committed crack normal; β0 = 0 is bitwise the original law. On RW2 (#1231) β0 = 0.1, ε0 = 5e-3 took the storey-1 shear deformation at ~160 kN from 9.3 to 6.0 mm (test 4.4) and the base-rotation ratio from 0.83 to 0.98. Fork changes: `static thread_local` work matrices (threaded element loops); tests moved onto `_testbed` + `zone_a`, retained-shear test also under IMPL-EX, and the WP-192 shell-frame thread-identity gate gains implicit/IMPL-EX shear-retention cases plus a check that the option changes that deck's answer. LadrunoConcrete3D has the same gap (material-point probe on #1231); its retention needs its own design and goes with V2. | ASDConcrete3D | — | `SRC/material/nD/ASDConcrete3DMaterial.{h,cpp}`, `tests/test_asdconcrete3d_shear_retention.py`, `tests/test_wp192_threaded_element_loops.py` | draft | #1282 |
