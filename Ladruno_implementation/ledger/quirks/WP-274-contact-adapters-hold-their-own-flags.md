---
wp: WP-274
title: "A contact's tangent flags live twice: in the LadrunoContactDomain record and in every live LadrunoContactFE adapter"
pr: "#1207"
date: 2026-11-30
status: "open"
---
### Changing a contact's `-geomtan` (or any per-contact option) on the record does nothing until the next `handle()`

- **Bites:** anyone who changes a contact option after the analysis has started (WP-274's
  `contactTangent`, a future runtime friction or penalty switch).
- **Why:** the handler (`LadrunoContactHandler::handle`) builds one `LadrunoContactFE` per pair and
  COPIES the record's options into it: NTS `consistentNormal` through the constructor, mortar
  `geomTan` through `fe->setMortarGeomTangent(true)`. The adapters persist until the next
  `handle()` (a `domainChange`, a re-emit re-sort, `wipeAnalysis`). The record feeds only the next
  `handle()` and the definitions stream (`sendSelf`); the live tangent reads the adapter's copy.
  And the adapters are FE_Elements of the AnalysisModel, not domain elements, so `setParameter`
  (which visits `Domain::getElements()`) can never reach them.
- **What WP-274 does:** `contactTangent` writes the record AND walks
  `(*OPS_GetAnalysisModel())->getFEs()`, flipping each `LadrunoContactFE` of that tag and lane
  (`isLadrunoMortar3D` / `isLadrunoSegment3D`; edge-edge, rigid-plane and 2D adapters are left
  alone). No `domainChange` is forced: a rebuild would renumber and re-size the SOE and is not a
  bit-identical no-op. The umbrella `exactTangent` cannot reach contacts for the same reason; the
  fallback recipe takes `("contact", tag)` targets instead.
- **The readback reads the record:** `contactTangent $tag` answers the record's flag. A contact
  declared `-smoothNormal -geomtan` at parse time reads 1, but its adapters suppress the faceted
  dn/du block (the handler warns once, WARN_SMOOTH_DOWNGRADE); a runtime switch to geomtan on it is
  refused.
- **OpenSeesSP:** not a supported build (owner, 2026-11-30); `contactTangent` and the four
  setParameter tokens are refused by name there.
- **Grep:** `getLadrunoContactTag` in `SRC/`.
