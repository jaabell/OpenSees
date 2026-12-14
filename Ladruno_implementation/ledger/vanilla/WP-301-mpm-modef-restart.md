---
wp: WP-301
title: "WP-301: MPM mode-F restart -- vanilla rows"
pr: "#1298"
date: 2026-12-14
table: "main"
files: ["`CMakeLists.txt`", "`SRC/interpreter/OpenSeesOutputCommands.cpp`", "`SRC/tcl/commands.cpp`", "`SRC/tcl/tclMain.cpp`", "`SRC/interpreter/PythonModule.cpp`"]
---
| `CMakeLists.txt` | ADR-87 D2 mutation plumbing: `LADRUNO_MUTATE_MODE` gains RSTFRESH, RSTNOTALLY and RSTNOROWS (codes 7–9, the MPM restart mutants of G1m), MPM only like 232m's contact modes (any other family is a configure-time FATAL_ERROR). Marked `# Ladruno WP-301`. | WP-301 [#1298](https://github.com/nmorabowen/OpenSees/pull/1298) |
| `SRC/interpreter/OpenSeesOutputCommands.cpp` | `ladrunoMutation`'s mode-name table names modes 7–9. Marked `// Ladruno WP-301`. | WP-301 [#1298](https://github.com/nmorabowen/OpenSees/pull/1298) |
| `SRC/tcl/commands.cpp` | The same twin table, in classic Tcl's `ladrunoMutation`. Marked `// Ladruno WP-301`. | WP-301 [#1298](https://github.com/nmorabowen/OpenSees/pull/1298) |
| `SRC/tcl/tclMain.cpp` | Generated, not hand-edited: `Ladruno_scripts/patch_banner.py` regenerated the Ladruno `FEATURES-START/END` block with the WP-301 banner line. | WP-301 [#1298](https://github.com/nmorabowen/OpenSees/pull/1298) |
| `SRC/interpreter/PythonModule.cpp` | Generated, not hand-edited: the same `FEATURES-START/END` regeneration. | WP-301 [#1298](https://github.com/nmorabowen/OpenSees/pull/1298) |
