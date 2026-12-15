---
wp: WP-302
title: "ladrunoSnapshot: port of J.A. Abell's in-memory snapshot (WP-302)"
pr: "#TBD"
date: 2026-12-14
table: "main"
files: ["`SRC/material/nD/ASDConcrete3DMaterial.cpp`", "`SRC/material/nD/ASDConcrete3DMaterial.h`", "`SRC/material/nD/ASDPlasticMaterial3D/ASDPlasticMaterial3D.h`", "`SRC/interpreter/OpenSeesCommands.cpp`", "`SRC/interpreter/OpenSeesCommands.h`", "`SRC/tcl/commands.cpp`", "`SRC/tcl/commands.h`"]
---
| `SRC/material/nD/ASDConcrete3DMaterial.cpp` | `// Ladruno`: `setParameter` / `updateParameter` answer `ladrunoSaveState / ladrunoRestoreState / ladrunoClearState [slot]` (whole state, trial and committed, IMPL-EX history, `-shearRetention` normal) and vouch on `ladrunoSnapshotProbe` (J.A. Abell e1386636d + 3636b583c). | #TBD |
| `SRC/material/nD/ASDConcrete3DMaterial.h` | `// Ladruno`: `SnapSaved` + `SnapHolder` (copies not shared by `getCopy`), include of `LadrunoStateSlots.h`. | #TBD |
| `SRC/material/nD/ASDPlasticMaterial3D/ASDPlasticMaterial3D.h` | `// Ladruno`: the snapshot names (ids 25-27) and the probe answered at the top of `setParameter` / `updateParameter`, before the catch-all that claims every unknown name and its debug prints; `SavedState` map by slot (J.A. Abell 197874e71 + c3ef1dffc). | #TBD |
| `SRC/interpreter/OpenSeesCommands.cpp` | `// Ladruno WP-302`: `OPS_LadrunoSnapshotCmd()` (DL entry; shared core `Ladruno::snapshotCommand`) + include. | #TBD |
| `SRC/interpreter/OpenSeesCommands.h` | `// Ladruno WP-302`: declaration of `OPS_LadrunoSnapshotCmd`. | #TBD |
| `SRC/tcl/commands.cpp` | `// Ladruno WP-302`: classic-Tcl bridge `ladrunoSnapshot` + include. | #TBD |
| `SRC/tcl/commands.h` | `// Ladruno WP-302`: declaration of the classic bridge. | #TBD |
