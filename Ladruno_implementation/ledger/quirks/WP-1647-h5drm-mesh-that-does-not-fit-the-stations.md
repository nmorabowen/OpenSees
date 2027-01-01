---
wp: WP-1647
date: 2026-12-31
pr: "#1685"
title: "H5DRM with a mesh that does not fit the stations: nodes take the motion of the nearest station; what joins the two sides of the layer needs its load, a footing too"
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
- **What is loaded (WP-1647):** every element with nodes of both sides that is joined to the soil by shared nodes or
  constraints, also a footing, fill or a wall on the layer, whatever its height. A loose body is not. Its load is right:
  a boundary node carries the total motion and an outside node only the scattered motion, so an element between them
  that gets no load acts on a jump of the whole free field (a footing of 25 GPa: 51 % error inside the box). #1647 took
  the 2.4 MN at the top of a footing for a false force, and a first repair took them away. It was wrong.
- **Check a rule like this with a uniform translation:** all stations move by u0, statically, the outer soil is fixed.
  Inside everything has to move by u0 and outside everything has to rest, to round-off, for any mesh and any stations.
  "The forces on the soil did not change" proves nothing.
- **Not loaded, with a WARNING:** a body across the layer that only a contact surface holds, and elements with nodes of
  4 or 6 DOF (beams, shells, u-p): `CalculateBoundaryForces` reads 3 DOF per node. Keep both inside the box.
- **A file in kilometres read without `crd_scale`** gives a cloud of stations inside one brick, which looks like a very
  coarse mesh: there is load and no warning. The distance to the farthest station in the log shows it.
