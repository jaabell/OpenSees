---
wp: WP-303
title: "A matrix-free mode-A MPM host has no particle elements: its materials live in the host, like mode F's"
pr: "#1305"
date: 2026-12-15
---
### `database save in mode A needs the particle elements` after a matrix-free `mpm analyze`

**Why.** Mode A on the assembled solver turns every particle into a `LadrunoMPMPoint` element at
its first step (`createElements`), and the elements own the materials, so `Domain::sendSelf`
saves them. WP-298's matrix-free driver (`analyzeMatrixFree`) never calls `createElements`: no
element and no grid node ever enters the Domain, and the materials stay in the host's `mats`, as in
mode F. Anything that asks "mode A?" to decide where materials live is wrong for it: before WP-303,
`sendSelf` refused the save outright, and the pack had no field to say which solver ran.

**Rule.** Ask `hostSendsMaterials()` (mode F **or** `useMatrixFree`), never `theMode`, for material
ownership. A Domain that holds only the host never stamps a change, so a restore without `wipe`
there goes through `Domain::clearAll` (a fresh host), not the live host. The same holds across
solvers: an assembled host's step re-seeds its elements (a Domain change) and a matrix-free-only
Domain never stamps one, so a restore in place from a pack of the other solver ALWAYS rebuilds the
Domain (`restoreProbe` [1, 0]; WP-303 G-X): elements vanish or come back with it. A live-host
restore across solvers is unreachable -- do not add a live-host solver-switch path expecting it to
run.

**Second trap, the fast scatter.** WP-260f2's scatter plan engages only on an SOE that implements
`locateEntry` (PARDISO). A restore gate run on UmfPack proves nothing about it: run it on
`system Pardiso` and check `LADRUNO_FAST_SCATTER_STATS=1` prints `fastScatter: nFE=`.
