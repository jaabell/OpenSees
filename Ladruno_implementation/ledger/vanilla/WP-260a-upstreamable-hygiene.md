---
wp: WP-260a
title: "WP-260a (slim): upstreamable vanilla fixes (KrylovAccelerator dead loop, AcceleratedNewton::recvSelf tangent bug)"
pr: "#1316"
date: 2026-12-14
status: "shipped"
table: "upstreamable"
files: ["`SRC/analysis/algorithm/equiSolnAlgo/accelerator/KrylovAccelerator.cpp`", "`SRC/analysis/algorithm/equiSolnAlgo/AcceleratedNewton.cpp`"]
---
| `SRC/analysis/algorithm/equiSolnAlgo/accelerator/KrylovAccelerator.cpp` | Removed dead $O(k^2 N)$ triple nested cosine-diagnostic loop (`:200-216`) whose only consumer was commented out; compilers could not elide it under IEEE-precise FP modes (`sqrt` / division). | shipped ([#1316](https://github.com/nmorabowen/OpenSees/pull/1316)) |
| `SRC/analysis/algorithm/equiSolnAlgo/AcceleratedNewton.cpp` | Fixed `recvSelf` typo `tangent = data(0) = tangent;` -> `tangent = data(0);` (which discarded the received tangent code on `OpenSeesSP` subdomains) and fixed `sendSelf` error messages mislabelled `recvSelf()`. | shipped ([#1316](https://github.com/nmorabowen/OpenSees/pull/1316)) |
