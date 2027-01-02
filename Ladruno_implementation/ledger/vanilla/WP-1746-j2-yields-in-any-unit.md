---
wp: WP-1746
title: "J2Plasticity yields in any unit, also steel in Pa"
date: 2027-01-02
pr: "#PRNUM"
files: ["`SRC/material/nD/J2Plasticity.cpp`", "`SRC/material/nD/J2PlasticityThermal.cpp`", "`SRC/material/nD/J2PlateFiber.cpp`"]
---
| `SRC/material/nD/J2Plasticity.cpp` | `// Ladruno WP-1746`: the return mapping runs at least once (`do ... while`). From a yield stress of 1e8 on, every steel in Pa, its first residual of 1.0 was inside the tolerance and the law stayed elastic. Same bits in every unit where it ran. Upstreamable. | [#PRNUM](https://github.com/nmorabowen/OpenSees/pull/PRNUM) |
| `SRC/material/nD/J2PlasticityThermal.cpp` | The same, and `eta/dt` is taken only for `eta > 0` and `dt > 0`, as in `J2Plasticity`: after a commit `dt` is 0, and reading the reactions of a shell that had yielded gave nan. Upstreamable. | [#PRNUM](https://github.com/nmorabowen/OpenSees/pull/PRNUM) |
| `SRC/material/nD/J2PlateFiber.cpp` | The loop that closes the stress across the layer also stops when its correction is only round-off of the strains. Its tolerance is 1e-8 in any unit, below the round-off in Pa: 26 passes and a warning in each trial. Same bits in N-mm. Upstreamable. | [#PRNUM](https://github.com/nmorabowen/OpenSees/pull/PRNUM) |
