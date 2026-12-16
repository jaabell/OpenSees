---
wp: WP-296
title: "ladrunoActivate: element activation that keeps the sparsity (ADR-296)"
pr: "#1286"
date: 2026-12-11
table: "main"
files: ["`SRC/analysis/fe_ele/FE_Element.cpp`", "`SRC/interpreter/OpenSeesCommands.cpp`", "`SRC/interpreter/OpenSeesCommands.h`", "`SRC/tcl/commands.cpp`", "`SRC/tcl/commands.h`", "`SRC/domain/domain/CMakeLists.txt`", "`SRC/domain/domain/Domain.cpp`"]
---
| `SRC/analysis/fe_ele/FE_Element.cpp` | `// Ladruno WP-296`: `addKtToTang` and `addKiToTang` gain an `else` branch for an INACTIVE element: `Ladruno::activationStamp` adds the diagonal stamp of the orphan DOFs it owns (none unless `ladrunoActivate` made it so; ADR-296 D3). Active elements and every other path are unchanged. | #1286 |
| `SRC/interpreter/OpenSeesCommands.cpp` | `// Ladruno WP-296`: `OPS_LadrunoActivate()` (the DL entry of `ladrunoActivate`, shared core `Ladruno::activateCommand`) + its include. | #1286 |
| `SRC/interpreter/OpenSeesCommands.h` | `// Ladruno WP-296`: declaration of `OPS_LadrunoActivate`. | #1286 |
| `SRC/tcl/commands.cpp` | `// Ladruno WP-296`: classic-Tcl bridge `ladrunoActivate` (resets the Tcl result, then the shared core) + include. Upstream's `elementActivate`/`elementDeactivate` procs are left as they are (defined, never registered). | #1286 |
| `SRC/tcl/commands.h` | `// Ladruno WP-296`: declaration of the classic bridge. | #1286 |
| `SRC/domain/domain/CMakeLists.txt` | `# Ladruno WP-296`: `LadrunoActivation.cpp/.h` added to `OPS_Domain`. | #1286 |
| `SRC/domain/domain/Domain.cpp` | `// Ladruno WP-296`: `calculateNodalReactions` skips inactive elements (`isActive()`), so an element switched off by `ladrunoActivate` no longer puts its resisting force (e.g. its body force) into `nodeReaction`. Upstream bug in the activation feature, reachable only through WP-296 (no interpreter could deactivate an element before), so no existing result changes. | #1286 |
