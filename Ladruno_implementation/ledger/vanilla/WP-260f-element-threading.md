---
wp: WP-260f
title: "Lint waivers in stock NDFiberSection3d for the bodies LadrunoNDFiberSection3d overrides"
pr: "#1232"
date: 2026-12-08
files: ["`SRC/material/section/NDFiberSection3d.cpp`", "`SRC/material/section/NDFiberSection3d.h`"]
---
| `SRC/material/section/NDFiberSection3d.cpp` | `// ladruno-lint: thread-ok` comments only (WP-260f), on the 15 function-scope statics of `setTrialSectionDeformation`, `getInitialTangent`, `revertToLastCommit` and `revertToStart`. The quirk lint scans an opting class's bases; LadrunoNDFiberSection3d overrides all four bodies, so no opting instance reaches them, and stock NDFiberSection3d does not opt in. No code change. | [#1232](https://github.com/nmorabowen/OpenSees/pull/1232) |
| `SRC/material/section/NDFiberSection3d.h` | `// ladruno-lint: thread-class-ok` comment only (WP-260f) on the class-static `code` (constant section codes, written only by constructors). No code change. | [#1232](https://github.com/nmorabowen/OpenSees/pull/1232) |
