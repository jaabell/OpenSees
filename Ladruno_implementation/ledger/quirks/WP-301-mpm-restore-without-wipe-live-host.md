---
wp: WP-301
title: "An MPM restore without wipe: when it reaches the live host, and what a failure leaves"
pr: "#1298"
date: 2026-12-14
---
### A `restore` without `wipe` usually rebuilds the MPM host instead of reaching the live one

**Why.** `Domain::recvSelf` rebuilds every component unless `currentGeoTag != 0`, the channel is
the one the last send used and the stamp matches (`Domain.cpp`, the `currentGeoTag == 0 ||
lastChannel != theChannel.getTag() || domainData(0) != currentGeoTag` test). A second `database
File` makes a new channel. A Domain holding only the mode-F host never stamps a change
(`addLoadPattern` calls `domainChange()` only for a pattern with SPs), and a mode-A step
re-seeds its particle elements, which is a change. So the live path (`recvSelf` on the host
object the Domain holds) needs the save's datastore, a stamped Domain (an FE model, or in a
test a fully fixed stray node) and no step that changes the Domain between save and restore.
`mpm debug restoreProbe` returns [recvSelf calls on this host object, own materials released].

**What the live path must handle.** The host survives the restore, so its state must never be
left half-written: a pack is checked (version, mode) before the first write, and a failure after
it marks the host restore-refused (`mpm analyze`, `mpm reset` and `criticalTimeStep` refuse until
a restore succeeds). Objects that point at the host (a soil-stage Parameter) stay registered;
Parameters that point into the replaced particle materials are cleaned and registered again with
the restored ones from their kept argv. A `Parameter::clean()` on a Parameter that stays in the
Domain leaves a tag that `updateParameter` reaches nothing through and that a re-issue refuses as
a duplicate: never clean a Parameter whose target survives.
