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
(88024.53 live vs 91484.06 restored), stress and `state` identical. Fix: `LadrunoSANISAND`'s
wire block carries `mCe` verbatim (`LWIRE_CE`) and assigns it last in `recvSelf`. Any other
material whose `recvSelf` rebuilds a tangent from moduli needs the same check.
