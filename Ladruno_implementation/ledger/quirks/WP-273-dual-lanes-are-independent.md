---
wp: WP-273
title: "Dual lanes never mix: a pass over a subset of the directions returns those columns bit for bit"
pr: "#1206"
date: 2026-11-29
status: "resolved in WP-273"
---
### Seeding only the directions that carry equations changes no assembled number

- **What holds:** every LadrunoDual operation computes lane k from lane k of its operands and
  the values only (`r.d[k] = a.d[k]*b.v + a.v*b.d[k]`, and so on). So a `Dual<M>` pass seeded
  along a subset of the directions returns, in lane j, the bits the full `Dual<N>` pass returns
  in that direction's lane. A tangent column for a dof with a negative equation number never
  reaches the SOE (every `addA` skips it), so it need not be computed at all.
- **Used by WP-273:** `LadrunoMortarKernel::pairNormalTangent(..., eqn)` seeds only the columns
  with `eqn >= 0` and runs on `Dual<12>` when at most 12 are live (a fixed master, as in the
  WP-270 deck: 12 of 24). `LadrunoContactFE::addMortarTang` passes `myID`. Leg M of
  `tests/ladruno_dual_perf_check.cpp` checks the live columns bit for bit against the
  all-direction pass on 600 random pairs (Dual<12>, <18>, <24>), with an off-by-one-scatter and a
  wrong-seed mutant it must catch. Measured per quad-quad pair (24 → 12 directions): g++ 15.2 -O2
  48 → 23 µs, MSVC (VS 2022 17.14) cl /O2 42–53 → 19–25 µs (scratch benches, 2026-11-29, code 4d8befc7d).
- **Where it does not apply:** a decision that reads the whole derivative. SANISAND's
  conditioning cap compares the Frobenius norm of the full 6x6 dual tangent with ‖Ce‖, so a
  plane-strain `Dual<3>` pass (only εxx, εyy, γxy vary) would change which updates are capped.
  Not done; it would need the owner to accept a plane-strain-block cap.
- **Caution:** the contact FE exists only under `constraints LadrunoContact`, a Plain-style
  handler: SP-fixed dofs carry −1 and are skipped. A handler that gives constrained dofs an
  equation number (Penalty, Lagrange) would skip nothing, which is still correct. The FE-level
  gate is `tests/test_wp270_mortar_geomtan.py::test_wp273_geomtan_with_constrained_dofs_is_the_fd`
  (master fixed: 12 live columns; master and one slave dof fixed: 11).
