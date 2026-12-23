---
wp: WP-1424
title: "MultiLinear no longer moves its bounds when a strain repeats"
pr: "#1425"
date: 2026-12-21
files: ["`SRC/material/uniaxial/MultiLinear.cpp`"]
---
| `SRC/material/uniaxial/MultiLinear.cpp` | `tSlope = 0` in `commitState` once the bounds have moved, and in `revertToLastCommit`. `setTrialStrain` returns early on a repeated strain and left `tSlope` at the last yielding segment, so the next commit moved the bounds a second time. A history in which no strain repeats keeps its bits. Marked `// Ladruno WP-1424`. | #1425 |
