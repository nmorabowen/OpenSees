---
wp: WP-274
title: "WP-274 -- 5 vanilla row(s)"
pr: "#1207"
date: 2026-11-30
files: ["`SRC/interpreter/OpenSeesParameterCommands.cpp`", "`SRC/tcl/commands.cpp`", "`SRC/tcl/commands.h`", "`SRC/interpreter/OpenSeesOutputCommands.cpp`", "`SRC/interpreter/OpenSeesCommands.h`"]
table: "main"
---
| `SRC/interpreter/OpenSeesParameterCommands.cpp` | WP-274 (#1204 sibling), **WP-274 scope only** (owner, 2026-11-30; the general fix is #1204's follow-up): when the arguments name a WP-274 switch token (`dualTangent`, `cornerSens`, `corotTangent`, `exactTangent`), `OPS_setParameter` runs the element loop through `ladruno_tangent_switch::applyElementState` and returns `verdict()`: -1 when a claimed object refused (update < 0) or no element claimed the token. With no `-ele`/`-eleRange` selector a token is put back (`OPS_ResetCurrentInputArg(-1)`) so it reaches every element. Every other name keeps the vanilla `ElementStateParameter` path verbatim (refusals discarded; the no-selector form still drops the name). `// Ladruno WP-274`. | #1207 |
| `SRC/tcl/commands.cpp` | WP-274: the classic-Tcl `setParameter` (a SEPARATE implementation from `OPS_setParameter`) gets the same token-scoped verdict (TCL_ERROR on a token's refusal, a token with no selector reaches every element); every other name keeps the vanilla path (nothing without `-ele`, refusals discarded). An `argc` guard (vanilla read `argv[argc]` for `setParameter -val v`). The `ladrunoContactTangent` classic bridge for `contactTangent` (the shared OPS_ form: `OPS_GetAnalysisModel`/`OPS_GetStaticIntegrator` resolve to this engine through `elementAPI_TCL.cpp`) and its `extern`. `// Ladruno WP-274`. | #1207 |
| `SRC/tcl/commands.h` | WP-274: declaration of the `ladrunoContactTangent` classic bridge (the command table names it). | #1207 |
| `SRC/interpreter/OpenSeesOutputCommands.cpp` | WP-274: `OPS_LadrunoContactTangent` (`contactTangent $tag ?mode?`) next to the other contact commands, and its includes (`AnalysisModel.h`, `FE_EleIter.h`, `LadrunoContactFE.h`, `LadrunoTangentSwitch.h`). | #1207 |
| `SRC/interpreter/OpenSeesCommands.h` | WP-274: declaration of `OPS_LadrunoContactTangent`. | #1207 |
