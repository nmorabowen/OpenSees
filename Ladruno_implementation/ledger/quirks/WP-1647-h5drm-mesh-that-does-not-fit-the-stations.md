---
wp: WP-1647
date: 2026-12-31
pr: "#1685"
title: "H5DRM with a mesh that does not fit the stations: nodes take the motion of the nearest station; a mesh finer than the stations is far off and only the log says so"
---
### `pattern H5DRM` runs with a mesh that does not fit the stations, and the motion can be far off
- **Bites:** a corner node without a station takes the motion of its nearest station (ADR-88), without a phase
  correction. The run goes through and looks normal. Error of the motion at the free surface, over its peak, for a vertical
  shear pulse of 40 m wave length:

  | Stations | Mesh | Error |
  |---|---|---|
  | 1 m | 1 m | 0.00 |
  | 1 m | 1.5 m | 0.03 |
  | 1 m | 2 m | 0.11 |
  | 1 m | 3 m | 0.17 |
  | 2 m | 1.5 m | 0.34 |
  | 2 m | 1 m | 0.63 |

- **Why the finer mesh is worse:** several nodes of one element share a station, so the free field is a step
  function: the layer gets the forces of false strains.
- **How to see it:** the line `ADR-88: resolved N additional node(s) ... PRIMARY via nearest-station fallback in M element(s)`
  at the start. If M is not 0, the mesh does not fit. Make the mesh on the grid of the stations, or ask for stations on
  the grid of the mesh.
- **What is not loaded (WP-1647):** an element that does not reach into the box of the stations. Before, all within
  10 length units of a station were, whatever the unit of length.
- **For a new rule:** the demand that an element shares a matched node looks natural and is wrong. At 1.5 m on 1 m no
  node of the layer is matched, and a footing on the layer shares four.
