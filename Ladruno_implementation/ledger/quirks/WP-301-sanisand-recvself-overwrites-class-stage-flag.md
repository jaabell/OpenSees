---
wp: WP-301
title: "A SANISAND recvSelf overwrites the class-wide stage flag: assert it after the materials"
pr: "#1298"
date: 2026-12-14
---
### After a restore, SANISAND particles run elastic again (or re-run `Elastic2Plastic`)

**Why.** `ManzariDafalias::mElastFlag` is a class-wide static (`ManzariDafalias.h:557`), and
`ManzariDafalias::recvSelf` sets it from its own record (`ManzariDafalias.cpp:884`,
`mElastFlag = (int)data(25);`). Every received SANISAND material therefore rewrites the flag for
the whole process. The MPM host re-asserts its recorded stage
(`LadrunoSANISAND::ladrunoRestoreStageFlag(sanisandStage)`) when it unpacks its payload; in mode
A the elements, and their materials, are received before the load patterns, so that is last. In
mode F the host receives its materials itself, after its payload, so the host must assert the
flag again **after the material loop** (`LadrunoMPMPattern::recvSelf`, WP-301 Round-1 Q1). Any
host that receives SANISAND materials must order it the same way. `wipe` also zeroes the flag.
