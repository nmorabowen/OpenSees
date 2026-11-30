---
wp: WP-274
title: "WP-274 -- 5 vanilla row(s)"
pr: "#1207"
date: 2026-11-30
files: ["`SRC/interpreter/OpenSeesParameterCommands.cpp`", "`SRC/tcl/commands.cpp`", "`SRC/tcl/commands.h`", "`SRC/interpreter/OpenSeesOutputCommands.cpp`", "`SRC/interpreter/OpenSeesCommands.h`"]
table: "main"
---
| `SRC/interpreter/OpenSeesParameterCommands.cpp` | WP-274 (#1204 sibling): `OPS_setParameter` no longer builds a transient `ElementStateParameter` (whose `setDomain` discarded every `updateParameter` result); it runs the same element loop through `ladruno_tangent_switch::applyElementState` and returns `verdict()`: -1 when a claimed object refused (update < 0) or a WP-274 switch token was claimed by no element. Also: with no `-ele`/`-eleRange` selector the first token is put back (`OPS_ResetCurrentInputArg(-1)`), so `setParameter -val v name` reaches every element instead of being a silent no-op. `// Ladruno WP-274`. | #1207 |
| `SRC/tcl/commands.cpp` | WP-274: the classic-Tcl `setParameter` (a SEPARATE implementation from `OPS_setParameter`) gets the same helper and verdict (TCL_ERROR on a refusal), an `argc` guard, and the domain-wide form when no selector is given (it did nothing before). The `ladrunoContactTangent` classic bridge for `contactTangent` (the shared OPS_ form: `OPS_GetAnalysisModel`/`OPS_GetStaticIntegrator` resolve to this engine through `elementAPI_TCL.cpp`) and its `extern`. `// Ladruno WP-274`. | #1207 |
| `SRC/tcl/commands.h` | WP-274: declaration of the `ladrunoContactTangent` classic bridge (the command table names it). | #1207 |
| `SRC/interpreter/OpenSeesOutputCommands.cpp` | WP-274: `OPS_LadrunoContactTangent` (`contactTangent $tag ?mode?`) next to the other contact commands, and its includes (`AnalysisModel.h`, `FE_EleIter.h`, `LadrunoContactFE.h`, `LadrunoTangentSwitch.h`). | #1207 |
| `SRC/interpreter/OpenSeesCommands.h` | WP-274: declaration of `OPS_LadrunoContactTangent`. | #1207 |
