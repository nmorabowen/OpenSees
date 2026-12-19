---
wp: WP-260p
title: "260p: constrained elements updated once per domain update, not twice (#1162)"
pr: "#1366"
date: 2026-12-19
files: ["`SRC/analysis/handler/ConstraintHandler.h`", "`SRC/analysis/handler/ConstraintHandler.cpp`", "`SRC/analysis/handler/TransformationConstraintHandler.h`", "`SRC/analysis/handler/TransformationConstraintHandler.cpp`", "`SRC/analysis/model/AnalysisModel.h`", "`SRC/analysis/model/AnalysisModel.cpp`", "`SRC/analysis/integrator/DisplacementControl.cpp`"]
---
| `SRC/analysis/handler/ConstraintHandler.h` | New virtual `ladrunoApplyLoadBeforeDomainUpdate()`: applyLoad for a caller that runs `Domain::update()` next. Marked `// Ladruno WP-260p`. | [#1366](https://github.com/nmorabowen/OpenSees/pull/1366) |
| `SRC/analysis/handler/ConstraintHandler.cpp` | Its default: plain `applyLoad()`, so every other handler behaves as before. | [#1366](https://github.com/nmorabowen/OpenSees/pull/1366) |
| `SRC/analysis/handler/TransformationConstraintHandler.h` | Overrides the hook; `enforceSPs(bool updateElements = true)`; member `ladrunoUpdateTwice` (`LADRUNO_ENFORCESPS_TWICE=1` restores the upstream double update, the test's A/B oracle). | [#1366](https://github.com/nmorabowen/OpenSees/pull/1366) |
| `SRC/analysis/handler/TransformationConstraintHandler.cpp` | The hook sets the SP values without the `updateElement()` loop (the WP-220 error report on that loop is unchanged when it runs); the switch is read once in the constructor. | [#1366](https://github.com/nmorabowen/OpenSees/pull/1366) |
| `SRC/analysis/model/AnalysisModel.h` | Declares `ladrunoApplyLoadUpdateDomain(double)`. | [#1366](https://github.com/nmorabowen/OpenSees/pull/1366) |
| `SRC/analysis/model/AnalysisModel.cpp` | `updateDomain(t, dT)` calls the hook instead of `applyLoad()`; new `ladrunoApplyLoadUpdateDomain(lambda)` = `applyLoadDomain(lambda)` + `updateDomain()` with the hook. | [#1366](https://github.com/nmorabowen/OpenSees/pull/1366) |
| `SRC/analysis/integrator/DisplacementControl.cpp` | `newStep` and `update` call `ladrunoApplyLoadUpdateDomain` in place of their `applyLoadDomain(); updateDomain();` pair. `domainChanged` is unchanged (it reads the residual right after `applyLoadDomain`). | [#1366](https://github.com/nmorabowen/OpenSees/pull/1366) |
