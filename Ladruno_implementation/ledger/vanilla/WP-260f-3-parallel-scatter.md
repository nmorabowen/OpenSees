---
wp: WP-260f
title: "WP-260f3: Bit-identical row-owned parallel tangent scatter -- vanilla rows"
pr: "#1341"
date: 2026-12-16
status: "shipped"
files: ["`SRC/system_of_eqn/linearSOE/LinearSOE.h`", "`SRC/system_of_eqn/linearSOE/LinearSOE.cpp`", "`SRC/system_of_eqn/linearSOE/pardiso/PARDISOGenLinSOE.h`", "`SRC/system_of_eqn/linearSOE/pardiso/PARDISOGenLinSOE.cpp`", "`SRC/analysis/integrator/TransientIntegrator.cpp`", "`SRC/analysis/integrator/IncrementalIntegrator.cpp`"]
---
| `SRC/system_of_eqn/linearSOE/LinearSOE.h` | Replaced `addAMapped` (`R19-5`) with Contract #4 bucket-scatter hooks: `supportsParallelScatter()`, `getScatterValuesPtr()`, `needsSymmetryCheck()`, `scatterCheckSymmetry()`, and `scatterReportMissing()`. | shipped ([#1341](https://github.com/nmorabowen/OpenSees/pull/1341)) |
| `SRC/system_of_eqn/linearSOE/LinearSOE.cpp` | Removed `LinearSOE::addAMapped` stub (`R19-5`). | shipped ([#1341](https://github.com/nmorabowen/OpenSees/pull/1341)) |
| `SRC/system_of_eqn/linearSOE/pardiso/PARDISOGenLinSOE.h` | Replaced `addAMapped` with overrides for `supportsParallelScatter()`, `getScatterValuesPtr()`, `needsSymmetryCheck()`, `scatterCheckSymmetry()`, and `scatterReportMissing()`. | shipped ([#1341](https://github.com/nmorabowen/OpenSees/pull/1341)) |
| `SRC/system_of_eqn/linearSOE/pardiso/PARDISOGenLinSOE.cpp` | Replaced `addAMapped` with `scatterCheckSymmetry()` master-thread element-order symmetry check hook (`R18-4`, `R19-5`). | shipped ([#1341](https://github.com/nmorabowen/OpenSees/pull/1341)) |
| `SRC/analysis/integrator/TransientIntegrator.cpp` | Switched 1T fast-scatter loop from `addAMapped` to `ladrunoGetFastScatterPlan(..., 1)` + `ladrunoScatterElementSerial()`. | shipped ([#1341](https://github.com/nmorabowen/OpenSees/pull/1341)) |
| `SRC/analysis/integrator/IncrementalIntegrator.cpp` | Switched 1T fast-scatter loop from `addAMapped` to `ladrunoGetFastScatterPlan(..., 1)` + `ladrunoScatterElementSerial()`. | shipped ([#1341](https://github.com/nmorabowen/OpenSees/pull/1341)) |
