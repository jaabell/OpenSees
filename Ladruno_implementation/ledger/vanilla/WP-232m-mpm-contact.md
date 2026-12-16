---
wp: WP-232m
title: "WP-232m: MPM multi-body contact -- vanilla rows"
pr: "#1220"
date: 2026-12-04
table: "main"
files: ["`CMakeLists.txt`", "`SRC/interpreter/OpenSeesOutputCommands.cpp`", "`SRC/tcl/commands.cpp`", "`SRC/tcl/tclMain.cpp`", "`SRC/interpreter/PythonModule.cpp`"]
---
| `CMakeLists.txt` | ADR-87 D2 mutation plumbing: `LADRUNO_MUTATE_MODE` gains NOAPPROACH, NORMALFLIP and NOFRICTION (codes 4–6, the MPM contact mutants of C10). A contact mode with any family other than MPM is a configure-time FATAL_ERROR, because that build would otherwise be silently unmutated. Marked `# Ladruno WP-232m`. | WP-232m [#1220](https://github.com/nmorabowen/OpenSees/pull/1220) |
| `SRC/interpreter/OpenSeesOutputCommands.cpp` | `ladrunoMutation`'s mode-name table names modes 4–6, and its bound is derived from the table size. Before, it printed `?` for them. Marked `// Ladruno WP-232m`. | WP-232m [#1220](https://github.com/nmorabowen/OpenSees/pull/1220) |
| `SRC/tcl/commands.cpp` | The same twin table, in classic Tcl's `ladrunoMutation`. Marked `// Ladruno WP-232m`. | WP-232m [#1220](https://github.com/nmorabowen/OpenSees/pull/1220) |
| `SRC/tcl/tclMain.cpp` | Generated, not hand-edited: `Ladruno_scripts/patch_banner.py` regenerated the existing Ladruno `FEATURES-START/END` block with the WP-232m banner line. | WP-232m [#1220](https://github.com/nmorabowen/OpenSees/pull/1220) |
| `SRC/interpreter/PythonModule.cpp` | Generated, not hand-edited: the same `FEATURES-START/END` regeneration. | WP-232m [#1220](https://github.com/nmorabowen/OpenSees/pull/1220) |
