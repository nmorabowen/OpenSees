---
wp: WP-1648
pr: "#1691"
title: "A database holds the node masses without the added part of a lumped mass scaling"
date: 2026-12-28
table: "main"
files: ["`SRC/database/FE_Datastore.cpp`", "`SRC/interpreter/OpenSeesCommands.cpp`", "`SRC/tcl/commands.cpp`", "`SRC/recorder/RemoveRecorder.cpp`", "`SRC/analysis/integrator/CMakeLists.txt`"]
---
| `SRC/database/FE_Datastore.cpp` | #1648: `commitState` takes the mass that a live lumped mass scaling added off the nodes before `Domain::sendSelf` and puts it back after it, also when it fails. `restoreState` puts it back at its end on every node that has a mass of the same size, also after a restore that failed. Without lumped mass scaling two pointer tests. Marked `// Ladruno #1648`. | #1691 |
| `SRC/interpreter/OpenSeesCommands.cpp` | #1648: `wipeAnalysis` ends a mass scaling that is still there after it deleted the analyses. A transient integrator that lost its analysis to `analysis Static` is not deleted there: the mass of a lumped one stayed on the nodes, and the energy recorder went on with the part of a consistent one. Marked `// Ladruno #1648`. | #1691 |
| `SRC/tcl/commands.cpp` | #1648: the same in `wipeAnalysis`, which `wipe` calls first; and in `integrator`, where a new transient integrator takes the place of an old one that no analysis has, so that nobody deletes it. Marked `// Ladruno #1648`. | #1691 |
| `SRC/recorder/RemoveRecorder.cpp` | #1648: `updateNodalMasses` (`recorder Collapse -mass`) reads, changes and writes the node masses while the mass that a lumped mass scaling added is off. Marked `// Ladruno #1648`. | #1691 |
| `SRC/analysis/integrator/CMakeLists.txt` | #1648: `LadrunoAddedNodeMass.h` in the list of headers. | #1691 |
