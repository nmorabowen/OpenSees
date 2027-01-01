---
wp: WP-1647
title: "H5DRM: the nearest-station fallback serves the layer of the box only, by geometry instead of a fixed limit"
date: 2026-12-31
pr: "#1685"
files: ["`SRC/domain/pattern/drm/H5DRMLoadPattern.cpp`"]
table: "upstreamable"
---
| `SRC/domain/pattern/drm/H5DRMLoadPattern.cpp` | `// Ladruno #1647` `do_intitialization()`: the fallback of ADR-88 gave every corner node within 10 length units of a station the motion of that station, so a brick above the edge of the box, or a footing on it, was loaded. An element with unmatched corner nodes now takes part only if it **(1)** reaches into the box of the stations (in the frame of the box, so a turned box works), **(2)** has nodes nearest to both shells, and **(3)** has no node farther from its station than its diagonal plus that of one cell of the layer. Decided per element before any node is added, so the order of the elements does not matter. Nodes of more than 6 dof are left out, as in the direct matching. The log gives the number of these elements and the farthest station. Loads and motion of 19 models (matched, coarser, finer, 8- and 20-node bricks, tetrahedra, turned box) are bit-identical to before. Gate: `tests/test_wp1647_h5drm_fallback.py` (19 of 33 red before; the rest hold the use of ADR-88). | [#1685](https://github.com/nmorabowen/OpenSees/pull/1685) |
