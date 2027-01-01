---
wp: WP-1674
title: "LadrunoBeamLoadSensitivity: DDM derivatives of beam element loads"
date: 2026-12-31
pr: "#1688"
status: "shipped"
section: "table"
---
| **LadrunoBeamLoadSensitivity: DDM derivatives of beam element loads** (#1674) — `LadrunoFixedEndSensitivity` gives the derivative of the fixed-end forces of a uniform, point or partial load, 2-D and 3-D, with the releases of `elasticBeamColumn`; `LadrunoPartialLoadSensitivity` gives the reactions and section forces of a partial load for the force-based beams. Both run the formulas of `addLoad` in `Dual<1>`. Used by `elasticBeamColumn`, `dispBeamColumn`, `forceBeamColumn` and `LadrunoForceBeamColumn`. On any other element an active load parameter warns once per element class and load type (`ladrunoWarnLoadSensitivity`). Gated by `tests/test_wp1674_ddm_element_loads.py`. | helper | — | `SRC/element/LadrunoBeamLoadSensitivity.{h,cpp}`, `SRC/element/LadrunoElementLoadSupport.{h,cpp}`, `SRC/element/ladrunoForceBeamColumn/LadrunoForceBeamColumn{2d,3d}.{h,cpp}` | shipped | [#1688](https://github.com/nmorabowen/OpenSees/pull/1688) |
