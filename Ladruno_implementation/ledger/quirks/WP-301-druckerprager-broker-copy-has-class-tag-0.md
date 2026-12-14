---
wp: WP-301
title: "A broker-made DruckerPrager3D / DruckerPragerPlaneStrain reported class tag 0"
pr: "#1298"
date: 2026-12-14
---
### After a database restore, `getClassTag()` of a DruckerPrager material is 0

**Why.** The broker builds `DruckerPrager3D()` / `DruckerPragerPlaneStrain()` with their null
constructors, which called `DruckerPrager()` and so `NDMaterial()` = class tag 0; `recvSelf`
cannot set a class tag. `getCopy` hid it (it assigns `*clone = *this`, class tag included), so
only a restored or remotely received material lied: `mpm info materials` showed class 0, and a
second save of a restored model sent class tag 0, which no broker can rebuild. WP-301 gave
`DruckerPrager` a class-tag null constructor and the two subclasses pass their tags. Any other
`NDMaterial` subclass whose null constructor chains to a base null constructor has the same
hole: check `getClassTag()` after a restore, not after `getCopy`.
