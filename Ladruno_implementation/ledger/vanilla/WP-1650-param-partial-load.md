---
wp: WP-1650
title: "updateParameter cannot move a beam load off the member"
date: 2026-12-28
pr: "#1658"
files: ["`SRC/domain/component/Parameter.h`", "`SRC/domain/component/Parameter.cpp`", "`SRC/domain/component/RVParameter.cpp`", "`SRC/domain/component/TclParameterCommands.cpp`", "`SRC/interpreter/OpenSeesParameterCommands.cpp`", "`SRC/domain/domain/Domain.h`", "`SRC/domain/domain/Domain.cpp`", "`SRC/domain/domain/partitioned/PartitionedDomain.cpp`", "`SRC/domain/load/Beam2dPartialUniformLoad.h`", "`SRC/domain/load/Beam2dPartialUniformLoad.cpp`", "`SRC/domain/load/Beam3dPartialUniformLoad.h`", "`SRC/domain/load/Beam3dPartialUniformLoad.cpp`", "`SRC/domain/load/Beam2dPointLoad.cpp`", "`SRC/analysis/analysis/VariableTimeStepDirectIntegrationAnalysis.cpp`", "`SRC/reliability/analysis/analysis/FOSMAnalysis.cpp`", "`SRC/reliability/analysis/analysis/ImportanceSamplingAnalysis.cpp`", "`SRC/reliability/analysis/designPoint/SearchWithStepSizeAndStepDirection.cpp`", "`SRC/reliability/analysis/gradient/FiniteDifferenceGradient.cpp`", "`SRC/reliability/analysis/hessian/FiniteDifferenceHessian.cpp`"]
table: "main"
---
| `SRC/domain/component/Parameter.h` | `// Ladruno #1650` `LADRUNO_PARAMETER_REFUSED`, the code of an object that refuses a value and keeps the old one. | [#1658](https://github.com/nmorabowen/OpenSees/pull/1658) |
| `SRC/domain/component/Parameter.cpp` | `// Ladruno #1650` `update(double)` passes that code on instead of adding it up, takes the old value back and prints it. | [#1658](https://github.com/nmorabowen/OpenSees/pull/1658) |
| `SRC/domain/component/RVParameter.cpp` | `// Ladruno #1650` `update` asks the parameter first and returns that code; the random variable then keeps its value too. `setValue` calls `update`. | [#1658](https://github.com/nmorabowen/OpenSees/pull/1658) |
| `SRC/domain/component/TclParameterCommands.cpp` | `// Ladruno #1650` classic Tcl `updateParameter` fails on that code. Every other code is ignored as before. | [#1658](https://github.com/nmorabowen/OpenSees/pull/1658) |
| `SRC/interpreter/OpenSeesParameterCommands.cpp` | `// Ladruno #1650` the same in `OPS_updateParameter`. | [#1658](https://github.com/nmorabowen/OpenSees/pull/1658) |
| `SRC/domain/domain/Domain.h` | `// Ladruno #1650` `ladrunoLoadNotApplied()`: a load that cannot be applied says so, because `applyLoad` is void. `ladrunoIsLoadMissing()` tells an analysis that this is why the step failed. | [#1658](https://github.com/nmorabowen/OpenSees/pull/1658) |
| `SRC/domain/domain/Domain.cpp` | `// Ladruno #1650` `update()` then returns an error and `commit()` refuses before anything has committed; `applyLoad()` and `clearAll()` clear it. | [#1658](https://github.com/nmorabowen/OpenSees/pull/1658) |
| `SRC/domain/domain/partitioned/PartitionedDomain.cpp` | `// Ladruno #1650` `updateParameter(int, double)` passes the refused code on. | [#1658](https://github.com/nmorabowen/OpenSees/pull/1658) |
| `SRC/domain/load/Beam2dPartialUniformLoad.h` | `// Ladruno #1650` `applyLoad(double)`. | [#1658](https://github.com/nmorabowen/OpenSees/pull/1658) |
| `SRC/domain/load/Beam2dPartialUniformLoad.cpp` | `// Ladruno #1650` an end off the member is refused in `updateParameter`; `getData` gives the member's end for round-off; a pair reversed at `applyLoad` fails the step. | [#1658](https://github.com/nmorabowen/OpenSees/pull/1658) |
| `SRC/domain/load/Beam3dPartialUniformLoad.h` | `// Ladruno #1650` `applyLoad(double)`. | [#1658](https://github.com/nmorabowen/OpenSees/pull/1658) |
| `SRC/domain/load/Beam3dPartialUniformLoad.cpp` | `// Ladruno #1650` the same as in 2-D; `setParameter` on an end also gives the parameter its present value, which it did in 2-D only. | [#1658](https://github.com/nmorabowen/OpenSees/pull/1658) |
| `SRC/domain/load/Beam2dPointLoad.cpp` | `// Ladruno #1650` the same check and snap for `x`. | [#1658](https://github.com/nmorabowen/OpenSees/pull/1658) |
| `SRC/analysis/analysis/VariableTimeStepDirectIntegrationAnalysis.cpp` | `// Ladruno #1650` a step that failed because a load cannot be applied ends the analysis; it was retried without end. Every other failure is retried as before. | [#1658](https://github.com/nmorabowen/OpenSees/pull/1658) |
| `SRC/reliability/analysis/analysis/FOSMAnalysis.cpp` | `// Ladruno #1650` stops when a mean value is refused. | [#1658](https://github.com/nmorabowen/OpenSees/pull/1658) |
| `SRC/reliability/analysis/analysis/ImportanceSamplingAnalysis.cpp` | `// Ladruno #1650` stops when a sample is refused. | [#1658](https://github.com/nmorabowen/OpenSees/pull/1658) |
| `SRC/reliability/analysis/designPoint/SearchWithStepSizeAndStepDirection.cpp` | `// Ladruno #1650` stops when a trial point is refused. | [#1658](https://github.com/nmorabowen/OpenSees/pull/1658) |
| `SRC/reliability/analysis/gradient/FiniteDifferenceGradient.cpp` | `// Ladruno #1650` stops when the perturbed value is refused. | [#1658](https://github.com/nmorabowen/OpenSees/pull/1658) |
| `SRC/reliability/analysis/hessian/FiniteDifferenceHessian.cpp` | `// Ladruno #1650` stops when a perturbed value is refused. | [#1658](https://github.com/nmorabowen/OpenSees/pull/1658) |
