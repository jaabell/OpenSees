---
wp: WP-303
title: "WP-303: MPM mode-A matrix-free restart -- vanilla rows"
pr: "#1305"
date: 2026-12-15
table: "main"
files: ["`CMakeLists.txt`", "`SRC/interpreter/OpenSeesOutputCommands.cpp`", "`SRC/tcl/commands.cpp`"]
---
| `CMakeLists.txt` | ADR-87 D2 mutation plumbing: `LADRUNO_MUTATE_MODE` gains RSTNOMF (code 10, G-MUT: drops a restored matrix-free solver record), MPM only like WP-301's RST* modes. Marked `# Ladruno WP-303`. | WP-303 [#1305](https://github.com/nmorabowen/OpenSees/pull/1305) |
| `SRC/interpreter/OpenSeesOutputCommands.cpp` | `ladrunoMutation`'s mode-name table names mode 10. Marked `// Ladruno WP-303`. | WP-303 [#1305](https://github.com/nmorabowen/OpenSees/pull/1305) |
| `SRC/tcl/commands.cpp` | The same twin table, in classic Tcl's `ladrunoMutation`. Marked `// Ladruno WP-303`. | WP-303 [#1305](https://github.com/nmorabowen/OpenSees/pull/1305) |
