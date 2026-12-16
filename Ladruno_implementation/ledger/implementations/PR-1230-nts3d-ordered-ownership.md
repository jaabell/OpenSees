---
wp: PR-1230
title: "3D faceted NTS ordered ownership + end-cap (#1227, #1229)"
date: 2026-12-07
status: "draft"
pr: "#1230"
---
| **3D NTS ordered ownership + end-cap** (#1227, #1229; program #1156) — every 3D NTS slave has exactly ONE owner facet. The handler shares a `LadrunoNtsOwnerGroup` across a slave's per-candidate adapters; `LadrunoContactProjection::resolveOwner3D` picks the nearest closest point among in-bounds projections and end-caps (clamped footpoint within `NTS3D_CAP_REACH_TOL` = 5% of the reference median facet diagonal; flat extension, C0 across the edge), ties within `1e-10·lref` → committed owner → lowest segment ordinal. Only the owner evaluates, at the owner footpoint. Supersedes the `-smoothNormal` P2.1 shared-edge mask (#1229 silent pass-through) and loud-warns (`WARN_NTS3D_OWNER_REFUSED`) when an owner cannot form a normal. Committed owner double-buffered on `LadrunoContactDomain` (commit/revert/revertToStart); path state under ADR-78 P2 D3, not shipped. New query `ladrunoNtsOwner`. Gates: `tests/test_nts3d_ordered_ownership.py` (13 cases; 9 fail pre-fix); #1225 pound ×10/kn 1e9/dt 2e-4 58 → 0 rejected, footing kn 1.5e4 stalls at λ 0.973 → finishes. | fix (contact) | — | `SRC/domain/contact/LadrunoContactProjection.h`, `LadrunoContactDomain.{h,cpp}`, `SRC/analysis/handler/LadrunoContactFE.{h,cpp}`, `LadrunoContactHandler.cpp`, `SRC/interpreter/{LadrunoCommandTable.h,OpenSeesCommands.h,OpenSeesOutputCommands.cpp}`, `SRC/tcl/commands.{h,cpp}`, `tests/test_nts3d_ordered_ownership.py` | draft | #1230 |
