---
wp: PR-1230
title: "ladrunoNtsOwner query registration (3D NTS ordered ownership, #1227)"
date: 2026-12-07
pr: "#1230"
table: "main"
files: ["`SRC/interpreter/OpenSeesCommands.h`", "`SRC/interpreter/OpenSeesOutputCommands.cpp`", "`SRC/tcl/commands.h`", "`SRC/tcl/commands.cpp`"]
---
| `SRC/interpreter/OpenSeesCommands.h` | `// Ladruno #1227`: declare `OPS_LadrunoNtsOwner()`: the `ladrunoNtsOwner contactTag slaveTag` query of the 3D NTS owner facet (committed, trial) | [#1230](https://github.com/nmorabowen/OpenSees/pull/1230) |
| `SRC/interpreter/OpenSeesOutputCommands.cpp` | `// Ladruno #1227`: define `OPS_LadrunoNtsOwner()` next to `OPS_LadrunoContactForce()`: reads `LadrunoContactDomain::getNtsOwnerCommitted/Trial` | [#1230](https://github.com/nmorabowen/OpenSees/pull/1230) |
| `SRC/tcl/commands.h` | `// Ladruno #1227`: declare the classic-Tcl wrapper `ladrunoNtsOwner(...)` | [#1230](https://github.com/nmorabowen/OpenSees/pull/1230) |
| `SRC/tcl/commands.cpp` | `// Ladruno #1227`: `extern OPS_LadrunoNtsOwner` + the classic-Tcl wrapper `ladrunoNtsOwner(...)` (same shape as `ladrunoContactForce`) | [#1230](https://github.com/nmorabowen/OpenSees/pull/1230) |
