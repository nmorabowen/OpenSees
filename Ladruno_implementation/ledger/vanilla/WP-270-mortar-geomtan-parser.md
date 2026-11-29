---
wp: WP-270
title: "contact -mortar -geomtan arms the consistent mortar tangent (was refused)"
pr: "#1188"
date: 2026-11-29
files: ["SRC/interpreter/OpenSeesOutputCommands.cpp"]
---
| `SRC/interpreter/OpenSeesOutputCommands.cpp` | WP-270: `contact ... -mortar -geomtan` no longer refuses ("the mortar geometric tangent is separately deferred"); it warns that the consistent mortar tangent is non-symmetric (the `-consistanttan` solver warning) and, after `addMortarContact`, calls `LadrunoContactDomain::setMortarGeomTangent` (which refuses `-tie` by name). Both edits carry `// Ladruno WP-270`. | #1188 |
