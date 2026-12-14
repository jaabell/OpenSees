---
wp: WP-292
title: "WP-292 — CI: Zone-A job time limit 80 → 100 minutes"
pr: "#1279"
date: 2026-12-11
status: "draft"
section: "table"
---
| **WP-292 — CI: Zone-A time limit 80 → 100 min** — `zone-a-ubuntu` `timeout-minutes` goes from 80 to 100. On a normal runner pytest now takes 44–50 min (6,100+ tests) plus ~9 min of build; on a slow runner every file ran 1.4× slower, Concrete3D-unrelated ones (SANISAND, MPM, contact, soil threads) included, and run 48804993814 (#1273) finished its last test at 16:01:07, one second before the 80-min cancel, with nothing failing. GitHub reports that as "cancelled", which branch protection treats as a failure. 100 covers 1.4× of today's suite with room to grow; a hung test still stops the job. Third bump of this limit (40 → 60 WP-250, 60 → 80 WP-258), each for a pass that was cancelled. | CI | — | `.github/workflows/ladruno.yml` | draft | #1279 |
