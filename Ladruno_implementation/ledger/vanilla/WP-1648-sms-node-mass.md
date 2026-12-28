---
wp: WP-1648
pr: "TBD"
title: "A database holds the node masses without the added part of a lumped mass scaling"
date: 2026-12-28
table: "main"
files: ["`SRC/database/FE_Datastore.cpp`", "`SRC/analysis/integrator/CMakeLists.txt`"]
---
| `SRC/database/FE_Datastore.cpp` | #1648: `commitState` takes the mass that a live lumped mass scaling added off the nodes before `Domain::sendSelf` and puts it back after it, also when it fails. `restoreState` puts it back at its end on the nodes that have the bare mass, also after a restore that failed. Without lumped mass scaling two pointer tests. Marked `// Ladruno #1648`. | TBD |
| `SRC/analysis/integrator/CMakeLists.txt` | #1648: `LadrunoAddedNodeMass.h` in the list of headers. | TBD |
