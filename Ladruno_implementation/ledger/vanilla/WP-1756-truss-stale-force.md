---
wp: WP-1756
title: "A 2-D truss no longer gets the force of an earlier 3-D truss as an end moment"
date: 2027-01-01
pr: "#1757"
files: ["`SRC/element/truss/Truss.cpp`", "`SRC/element/truss/TrussSection.cpp`", "`SRC/element/truss/Truss2.cpp`", "`SRC/element/truss/InertiaTruss.cpp`", "`SRC/element/truss/N4BiaxialTruss.cpp`"]
table: "upstreamable"
---
| `SRC/element/truss/Truss.cpp` | `// Ladruno #1756` **A 2-D truss with 3 DOFs per node got the vertical force of an earlier 3-D truss as an end moment, with return code 0.** `getResistingForce()` returns a class-static vector that all trusses with the same number of DOFs share, and wrote only the translations; entries 2 and 5 kept the last 3-D force, also after `wipe`. WP-228 had cleared the matrix only, which turned a stop (-3) into a silent wrong answer. Now the vector is cleared first, in `Print` too. Gate: `tests/test_wp1756_truss_stale_force.py`. **Upstreamable.** | [#1757](https://github.com/nmorabowen/OpenSees/pull/1757) |
| `SRC/element/truss/TrussSection.cpp` | The same fault and repair. **Upstreamable.** | [#1757](https://github.com/nmorabowen/OpenSees/pull/1757) |
| `SRC/element/truss/Truss2.cpp` | The same fault and repair. **Upstreamable.** | [#1757](https://github.com/nmorabowen/OpenSees/pull/1757) |
| `SRC/element/truss/InertiaTruss.cpp` | The same fault and repair; here the inertia force stayed, after a dynamic step. **Upstreamable.** | [#1757](https://github.com/nmorabowen/OpenSees/pull/1757) |
| `SRC/element/truss/N4BiaxialTruss.cpp` | The same fault and repair, with the vector of 12 entries; `Print` clears the one of 6. **Upstreamable.** | [#1757](https://github.com/nmorabowen/OpenSees/pull/1757) |
