---
wp: WP-260r
title: "WP-260r: opt-in IMPL-EX clock in the three ASD materials"
pr: "#1413"
date: 2026-12-21
files: ["`SRC/material/nD/ASDConcrete3DMaterial.cpp`", "`SRC/material/nD/ASDConcrete3DMaterial.h`", "`SRC/material/uniaxial/ASDConcrete1DMaterial.cpp`", "`SRC/material/uniaxial/ASDConcrete1DMaterial.h`", "`SRC/material/uniaxial/ASDSteel1DMaterial.cpp`", "`SRC/material/uniaxial/ASDSteel1DMaterial.h`"]
---
| `SRC/material/nD/ASDConcrete3DMaterial.cpp` | WP-260r: opt-in `-implexClock step\|pseudo`. With the flag `compute` takes the IMPL-EX ratio from `LadrunoImplexClockOption`; without it the old `dtime_n / dtime_n_commit * implex_alpha` runs. The clock reopens in `commitState`, `revertToLastCommit` and `revertToStart`. The mode packs into the integer slot of the `implex` flag (0 / 1 without the flag, as before). New response `implexClock`. | #1413 |
| `SRC/material/nD/ASDConcrete3DMaterial.h` | WP-260r: `implex_clock` member, `setImplexClock`, `getImplexClock` | #1413 |
| `SRC/material/uniaxial/ASDConcrete1DMaterial.cpp` | WP-260r: as `ASDConcrete3D` | #1413 |
| `SRC/material/uniaxial/ASDConcrete1DMaterial.h` | WP-260r: as `ASDConcrete3D` | #1413 |
| `SRC/material/uniaxial/ASDSteel1DMaterial.cpp` | WP-260r: as `ASDConcrete3D`, no alpha; both places that form the ratio (`setTrialStrain` and `homogenize`, the `-buckling` RVE) use the clock; the hand-written copy constructor copies it | #1413 |
| `SRC/material/uniaxial/ASDSteel1DMaterial.h` | WP-260r: as `ASDConcrete3D` | #1413 |
