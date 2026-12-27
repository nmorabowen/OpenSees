---
wp: WP-1491
title: "ASDEmbeddedNodeElement: right weights on a triangle of any plane"
pr: "#1491"
date: 2026-12-24
table: "upstreamable"
files: ["`SRC/element/CEqElement/ASDEmbeddedNodeElement.cpp`"]
---
| `SRC/element/CEqElement/ASDEmbeddedNodeElement.cpp` | `// Ladruno WP-1491`: `TRI_3D_U` and `TRI_3D_UP` zeroed the third column of the inverse Jacobian (`invJ(i, 2) = 0.0`) before `tri::localCoord`, which dropped the z distance of the constrained node. The weights were right on a horizontal triangle only: 0.75, 0.25, 0 instead of 0.5, 0.25, 0.25 on a vertical one, and a node on corner 3 followed corner 1. The line is removed; the third column of the Jacobian is the unit normal, so the inverse is right as it is. `TRI_3D_UR` (`-rot`) works in local axes and was right. Same line in upstream `master`. Gate: `tests/test_asd_embedded_node_triangle_planes.py`. | [#1491](https://github.com/nmorabowen/OpenSees/pull/1491) |
