---
wp: WP-306
title: "WP-306: MPM hardening -- vanilla rows"
pr: "#1322"
date: 2026-12-15
table: "main"
files: ["`SRC/domain/domain/Domain.cpp`", "`CMakeLists.txt`", "`SRC/interpreter/OpenSeesOutputCommands.cpp`", "`SRC/tcl/commands.cpp`"]
---
| `SRC/domain/domain/Domain.cpp` | #1301: `recvSelf`'s rebuild branch, on a datastore, prints one WARNING naming every Parameter tag and the recorder count before `clearAll()` deletes them (neither is in a database). Print only; skipped under the MPM mutant RSTSILENT, for which it includes `Ladruno_mutation.h`. Marked `// Ladruno WP-306 (#1301)`. Follow-up (owner ruling 2026-12-16): the warning text is FE-neutral; the MPM clause ("an MPM soil stage switch is a Parameter") moved to the MPM guide. | WP-306 [#1322](https://github.com/nmorabowen/OpenSees/pull/1322), [#1344](https://github.com/nmorabowen/OpenSees/pull/1344) |
| `CMakeLists.txt` | ADR-87 D2 mutation plumbing: `LADRUNO_MUTATE_MODE` gains GVSTARTLESS (11) and RSTSILENT (12), MPM only like the RST* modes. Marked `# Ladruno WP-306`. | WP-306 [#1322](https://github.com/nmorabowen/OpenSees/pull/1322) |
| `SRC/interpreter/OpenSeesOutputCommands.cpp` | `ladrunoMutation`'s mode-name table names modes 11 and 12. Marked `// Ladruno WP-306`. | WP-306 [#1322](https://github.com/nmorabowen/OpenSees/pull/1322) |
| `SRC/tcl/commands.cpp` | The same twin table, in classic Tcl's `ladrunoMutation`. Marked `// Ladruno WP-306`. | WP-306 [#1322](https://github.com/nmorabowen/OpenSees/pull/1322) |
