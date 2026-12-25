---
wp: WP-260r
title: "WP-260r: opt-in `-implexClock step` in the three ASD materials"
pr: "#1413"
date: 2026-12-21
files: ["`SRC/domain/domain/Domain.cpp`", "`SRC/analysis/analysis/StaticAnalysis.cpp`", "`SRC/interpreter/OpenSeesUniaxialMaterialCommands.cpp`", "`SRC/interpreter/OpenSeesNDTestCommands.cpp`", "`SRC/modelbuilder/tcl/TclUniaxialMaterialTester.cpp`", "`SRC/modelbuilder/tcl/TclPlaneStressMaterialTester.cpp`", "`SRC/modelbuilder/tcl/TclSectionTester.cpp`", "`SRC/material/nD/ASDConcrete3DMaterial.cpp`", "`SRC/material/nD/ASDConcrete3DMaterial.h`", "`SRC/material/uniaxial/ASDConcrete1DMaterial.cpp`", "`SRC/material/uniaxial/ASDConcrete1DMaterial.h`", "`SRC/material/uniaxial/ASDSteel1DMaterial.cpp`", "`SRC/material/uniaxial/ASDSteel1DMaterial.h`"]
---
| `SRC/material/nD/ASDConcrete3DMaterial.cpp` | WP-260r: opt-in `-implexClock step`. With the flag `compute` takes `implex_alpha` as the IMPL-EX factor (ratio 1), or 0 where no time passes (`ladrunoAtCommittedState`); without it the old `dtime_n / dtime_n_commit * implex_alpha` runs. The flag packs into the integer slot of the `implex` flag (0 / 1 without it, as before). | #1413 |
| `SRC/material/nD/ASDConcrete3DMaterial.h` | WP-260r: `implex_clock_step` member, `setImplexClockStep` | #1413 |
| `SRC/material/uniaxial/ASDConcrete1DMaterial.cpp` | WP-260r: as `ASDConcrete3D` | #1413 |
| `SRC/material/uniaxial/ASDConcrete1DMaterial.h` | WP-260r: as `ASDConcrete3D` | #1413 |
| `SRC/material/uniaxial/ASDSteel1DMaterial.cpp` | WP-260r: as `ASDConcrete3D`, no alpha; both places that form the ratio (`setTrialStrain`, and `homogenize` for the `-buckling` RVE) take 1 with the flag, or 0 where no time passes | #1413 |
| `SRC/material/uniaxial/ASDSteel1DMaterial.h` | WP-260r: `implex_clock_step` in `InputParameters` | #1413 |
| `SRC/domain/domain/Domain.cpp` | WP-260r: one line where `dT` is written keeps the flag behind `ladrunoAtCommittedState()` (`LadrunoMaterialStatus.h`): true if `dT` is 0 up to round-off, false after `clearAll`. `revertToStart` needs none, its `applyLoad` sets it. Only materials that ask for it read it, so nothing else changes | #1413 |
| `SRC/analysis/analysis/StaticAnalysis.cpp` | WP-260r: a `LadrunoStepScope` around `newStep` and `solveCurrentStep` when the load factor is an unknown (`ladrunoStepScopeOf`), and one around `Integrator::domainChanged()`, whose load probes must see one law | #1413 |
| `SRC/interpreter/OpenSeesUniaxialMaterialCommands.cpp` | WP-260r: `setStrain` strains a material while no Domain time passes; a `LadrunoStepScope` says that it is a step | #1413 |
| `SRC/interpreter/OpenSeesNDTestCommands.cpp` | WP-260r: the same for `NDTest SetStrain` | #1413 |
| `SRC/modelbuilder/tcl/TclUniaxialMaterialTester.cpp` | WP-260r: the same for `strainUniaxialTest` | #1413 |
| `SRC/modelbuilder/tcl/TclPlaneStressMaterialTester.cpp` | WP-260r: the same for `setStrain` of `model testPlaneStress` | #1413 |
| `SRC/modelbuilder/tcl/TclSectionTester.cpp` | WP-260r: the same for `strainSectionTest` | #1413 |
