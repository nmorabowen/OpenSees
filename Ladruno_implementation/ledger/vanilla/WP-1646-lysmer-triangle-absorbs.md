---
wp: WP-1646
title: "LysmerTriangle: right matrix, damping force in the residual, input as the velocity of the far end, restore"
date: 2026-12-31
pr: "#1678"
files: ["`SRC/element/absorbentBoundaries/LysmerTriangle.{h,cpp}`", "`SRC/domain/load/LysmerVelocityLoader.h`", "`SRC/actor/objectBroker/FEM_ObjectBrokerAllClasses.cpp`"]
table: "upstreamable"
---
| `SRC/element/absorbentBoundaries/LysmerTriangle.{h,cpp}` | `// Ladruno #1646` The element absorbed nothing in converged implicit runs and in explicit runs, and its matrix mixed x, y and z. **(a)** `addFacet` forms `(A/3)[ct (I - n n') + cn n n']` per node; the old `T'BT` used a 9x3 `Bmat` where a 3x9 one is needed, and shares that summed to 2.25. **(b)** `getResistingForceIncInertia()` adds `C v` with the trial velocity (it had `0*v`). **(c)** The input enters as `-C v_g`, so the soil receives `C (v_g - v)`; the sign was the opposite. **(d)** The spring force of stages 1 and 2 is in the residual; it was in the tangent only, so gravity did not converge. **(e)** Stage 3 holds the spring force of the moment of the switch, and no force function changes the state. **(f)** `sendSelf` sends one Vector; three of size 9 under one tag overwrote each other in a file database. **(g)** A stage outside 0..3 is refused, and the length can be given without a stage. Gate: `tests/test_wp1646_lysmer_triangle.py` (95 of 95 red before). | [#1678](https://github.com/nmorabowen/OpenSees/pull/1678) |
| `SRC/domain/load/LysmerVelocityLoader.h` | Comment only: the load is the velocity `v_g` of the far end of the dashpots; an incident wave `v_in` needs `v_g = 2 v_in`. | [#1678](https://github.com/nmorabowen/OpenSees/pull/1678) |
| `SRC/actor/objectBroker/FEM_ObjectBrokerAllClasses.cpp` | `// Ladruno #1646` `LysmerTriangle` and `LysmerVelocityLoader` registered: a restore into a new model, and a partitioned model, could not create them. | [#1678](https://github.com/nmorabowen/OpenSees/pull/1678) |
