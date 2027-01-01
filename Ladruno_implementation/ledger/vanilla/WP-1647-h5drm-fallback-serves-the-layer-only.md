---
wp: WP-1647
title: "H5DRM: every element that joins the two sides of the layer is loaded, loose bodies are not, and lost input gives a warning"
date: 2026-12-31
pr: "#1685"
files: ["`SRC/domain/pattern/drm/H5DRMLoadPattern.cpp`"]
table: "upstreamable"
---
| `SRC/domain/pattern/drm/H5DRMLoadPattern.cpp` | `// Ladruno #1647` `do_intitialization()`: the fallback of ADR-88 served every corner node within 10 length units of a station, so a loose brick above the edge of the box was loaded, a wall across the layer was cut at 10 units, and a model in millimetres got nothing. Now an element with unmatched corner nodes takes part if it has nodes nearest to both shells **and** its body is joined to the layer. A body = elements that hang together by shared nodes or MP constraints; it is joined if one of its nodes is matched or if a station lies inside one of its elements (in the box of all stations too, seen in the axes of `T`, so what only touches the surface does not count). No limit on the distance, so no unit of length. The bodies are found before any element is taken: the order does not matter. WARNING on `opserr`: no element joins the sides (serial run); a body across the layer that is not joined (no load in a serial run; loaded in a partitioned one, where the joint may be in another process); elements across the layer with nodes of other than 3 DOF (no load). The log gives the number of elements and the farthest station. Loads and motion of 19 models (matched, coarser, finer, 8- and 20-node bricks, tetrahedra, turned box) are bit-identical to before. Gate: `tests/test_wp1647_h5drm_fallback.py` (21 of 96 red before; a uniform translation of the free field must come out exactly). | [#1685](https://github.com/nmorabowen/OpenSees/pull/1685) |
