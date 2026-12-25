---
wp: PR-1553
title: "OpenSeesMP, OpenSeesSP and openseesmp run as one rank without a launcher"
date: 2026-12-25
pr: "#1553"
files: ["`SRC/actor/machineBroker/MPI_MachineBroker.cpp`"]
table: "main"
---
| `SRC/actor/machineBroker/MPI_MachineBroker.cpp` | `// Ladruno (#1550)` Linux: a process that no launcher started asks Intel MPI for shared memory only during `MPI_Init`, then restores the user's `I_MPI_FABRICS`. It crashed there before. Gated by `tests/test_wp1550_mp_direct_start.py`. | [#1553](https://github.com/nmorabowen/OpenSees/pull/1553) |
