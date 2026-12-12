---
wp: WP-270
title: "contact -mortar -geomtan arms the consistent mortar tangent (was refused)"
pr: "#1188"
date: 2026-11-29
files: ["SRC/interpreter/OpenSeesOutputCommands.cpp"]
---
| `SRC/interpreter/OpenSeesOutputCommands.cpp` | WP-270: `contact ... -mortar -geomtan` no longer refuses with "the mortar geometric tangent is separately deferred". Instead it warns that the consistent mortar tangent is non-symmetric (the same solver warning as `-consistanttan`). `-tie -geomtan` is refused by name with the other pre-add `isTie` checks, so a refusal leaves no contact under the tag. After `addMortarContact` the parser calls `LadrunoContactDomain::setMortarGeomTangent`, which keeps the `-tie` refusal for the unpack path. All three edits carry `// Ladruno WP-270`. | #1188 |
