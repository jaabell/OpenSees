---
wp: WP-301
title: "A SANISAND recvSelf rebuilds mCe from the committed moduli, which the live mCe is not"
pr: "#1298"
date: 2026-12-14
---
### A restored SANISAND point reports a different `criticalTimeStep` with identical stress

**Why.** `ManzariDafalias::commitState` moves `mK, mG` to the committed stress
(`ManzariDafalias.cpp:615`, `this->GetElasticModuli(mSigma, mVoidRatio, mK, mG, D);`) and leaves
`mCe` as the last `integrate()` wrote it: `BackwardEuler_CPPM` builds it at the step's start
stress (`ManzariDafalias.cpp:2764-2765`) or takes its converged sub-step's `nCe` (`:3066`).
`ManzariDafalias::recvSelf` restores `mK, mG` from `data(94), data(95)` and then rebuilds
`mCe  = GetStiffness(mK, mG);` (`:916`), which is the stiffness one step later. `mCe` is what
`getInitialTangent()` hands out, so an explicit engine's stable step (and the next update's
loading-reversal test, `trialDirection = mCe * deps`) differs after a restore. Measured on the
WP-301 G3 soil column at step 16: `elasticTangent` differed at 159 of 160 points
(88024.53 live vs 91484.06 restored), stress and `state` identical.

**Fix, and how to extend a wire format without breaking old databases.** `LadrunoSANISAND`
keeps its LWIRE block exactly as before (tag 272.1) and sends `mCe` and the two censuses in a
SEPARATE extension Vector (`LWX_*`, its own tag 301.1, a size unlike 97 and `LWIRE_SIZE`: the
datastore keys vectors by size). `recvSelf` tries it last; a record without it restores the
pre-WP-301 way, with no refusal. **A pre-WP-301 restore prints**
`FileDatastore::recvVector() - failed` once per SANISAND point (and FileDatastore creates an
empty `<db>.VECs.69.<commitTag>` file): that line is the expected miss, not an error. Both are
vanilla FileDatastore behaviour (a read opens the file for writing, `FileDatastore.cpp` `.VECs.`
naming) and are left unpatched. Growing the LWIRE block instead (WP-151, WP-272) refuses every
older database.

**A stale extension.** FileDatastore keys a Vector by size and commit tag, so an older build
that re-saves the same tag into the same directory overwrites the LWIRE block but leaves this
build's extension file behind, and a naive restore would read it silently. The extension
therefore ends with a fingerprint of its record (`LWX_FP`: the base record's committed strain
and stress and a 32-bit FNV-1a of the LWIRE block; size 56 → 69); `recvSelf` ignores an
extension that does not match and restores the pre-WP-301 way. To make an old-form database in
a test, delete `<db>.VECs.69.<tag>` after the save (there is no switch in `sendSelf`).
