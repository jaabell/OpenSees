---
wp: WP-301
title: "Mode-F MPM materials live in the host, and vanilla recvSelf restores no stress or tangent cache"
pr: "#1298"
date: 2026-12-14
---
### `particleResponse` / `sigZZ` differ right after an MPM restore, then agree after one step

**Why the host sends its materials.** In mode F the particle materials are owned by the
`LadrunoMPMPattern` host (`mats`), not by Domain elements, so `Domain::sendSelf` never reaches
them. The host's own `sendSelf` sends them after its payload (WP-301 D1: `hdr(7)` = N, an
`ID(2N)` of class and db tags, then each material on its own kept dbTag). Mode A's materials
travel inside its `LadrunoMPMPoint` elements instead. Any new host-owned object (a material, a
series) must be sent by the host, or a restart silently drops it.

**Why the material-derived queries lag one step.** Several vanilla `recvSelf` restore the
committed history but not the caches a query reads. `DruckerPrager::recvSelf`
(`SRC/material/nD/DruckerPrager.cpp`, around `:1187-1253`) restores the `_n` variables and the
strain but not `mSigma`, and sets `mCep = mCe`. `LadrunoJ2::recvSelf` zeroes its stress and
builds an elastic `Dtan`. So `mpm particleResponse stress|tangent` and `mpm particleData sigZZ`
answer from the caches right after a restore, and equal the uninterrupted run only after the next
step recomputes them. The host-held state (`particleData sig` included) is exact at the restore
point. WP-301 compares host-held items at the restore point and material-derived items after
every continued step (Round-1 Q2). Fixing the vanilla `sendSelf`s is deliberately not done.
