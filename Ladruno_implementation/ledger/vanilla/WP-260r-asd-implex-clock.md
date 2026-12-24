---
wp: WP-260r
title: "WP-260r: opt-in `-implexClock step` in the three ASD materials"
pr: "#1413"
date: 2026-12-21
files: ["`SRC/material/nD/ASDConcrete3DMaterial.cpp`", "`SRC/material/nD/ASDConcrete3DMaterial.h`", "`SRC/material/uniaxial/ASDConcrete1DMaterial.cpp`", "`SRC/material/uniaxial/ASDConcrete1DMaterial.h`", "`SRC/material/uniaxial/ASDSteel1DMaterial.cpp`", "`SRC/material/uniaxial/ASDSteel1DMaterial.h`"]
---
| `SRC/material/nD/ASDConcrete3DMaterial.cpp` | WP-260r: opt-in `-implexClock step`. With the flag `compute` takes `implex_alpha` as the IMPL-EX factor (ratio 1), or 0 in the update after a failed step (`ladrunoFailedStepRevert`, WP-278); without it the old `dtime_n / dtime_n_commit * implex_alpha` runs. The flag packs into the integer slot of the `implex` flag (0 / 1 without it, as before). | #1413 |
| `SRC/material/nD/ASDConcrete3DMaterial.h` | WP-260r: `implex_clock_step` member, `setImplexClockStep` | #1413 |
| `SRC/material/uniaxial/ASDConcrete1DMaterial.cpp` | WP-260r: as `ASDConcrete3D` | #1413 |
| `SRC/material/uniaxial/ASDConcrete1DMaterial.h` | WP-260r: as `ASDConcrete3D` | #1413 |
| `SRC/material/uniaxial/ASDSteel1DMaterial.cpp` | WP-260r: as `ASDConcrete3D`, no alpha; both places that form the ratio (`setTrialStrain`, and `homogenize` for the `-buckling` RVE) take 1 with the flag, or 0 after a failed step | #1413 |
| `SRC/material/uniaxial/ASDSteel1DMaterial.h` | WP-260r: `implex_clock_step` in `InputParameters` | #1413 |
