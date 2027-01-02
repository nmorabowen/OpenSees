---
wp: WP-1764
title: "SectionTest: the command, its declaration and its cleanup in wipe"
date: 2027-01-01
pr: "#1780"
files: ["`SRC/interpreter/OpenSeesNDTestCommands.cpp`", "`SRC/interpreter/OpenSeesCommands.h`", "`SRC/interpreter/OpenSeesCommands.cpp`"]
table: "main"
---
| `SRC/interpreter/OpenSeesNDTestCommands.cpp` | `// Ladruno WP-1764` the command `SectionTest`, appended; `NDTest` above it is as it was. | #1764 |
| `SRC/interpreter/OpenSeesCommands.h` | `// Ladruno WP-1764` declares `OPS_SectionTest` and `OPS_clearAllSectionTest`. | #1764 |
| `SRC/interpreter/OpenSeesCommands.cpp` | `// Ladruno WP-1764` `wipe` frees the sections that `SectionTest` holds, before the sections of the model. | #1764 |
