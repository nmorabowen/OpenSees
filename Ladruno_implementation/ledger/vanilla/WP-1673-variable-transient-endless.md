---
wp: WP-1673
title: "VariableTransient and PFEM end when a step keeps failing"
date: 2026-12-31
pr: "#1687"
files: ["`SRC/analysis/analysis/VariableTimeStepDirectIntegrationAnalysis.cpp`", "`SRC/analysis/analysis/PFEMAnalysis.cpp`"]
table: "main"
---
| `SRC/analysis/analysis/VariableTimeStepDirectIntegrationAnalysis.cpp` | `// Ladruno #1673` the step after a failed one is always shorter (half, where `Jd`/iterations does not shorten it), so dtMin is reached and the error returned; it was repeated without end. A failure also ends the analysis when the next dt is below the round-off of the domain time or of the time asked for, or when 1000 failures gained less than a millionth of a step; a step that is zero, negative or NaN is refused; the sensitivities are not computed after a failed step, whose error they replaced. | [#1687](https://github.com/nmorabowen/OpenSees/pull/1687) |
| `SRC/analysis/analysis/PFEMAnalysis.cpp` | `// Ladruno #1673` a failed step that the ratio does not shorten returns -1; a ratio of 1 or more, and dtmin 0, repeated it without end. | [#1687](https://github.com/nmorabowen/OpenSees/pull/1687) |
