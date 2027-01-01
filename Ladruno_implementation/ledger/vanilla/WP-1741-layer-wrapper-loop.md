---
wp: WP-1741
title: "PlaneStressMaterial, PlateFiberMaterial, BeamFiberMaterial: the strain across a layer is found in every unit and with shear across (#1741, #1644)"
date: 2027-01-01
pr: "#PRNUM"
files: ["`SRC/material/nD/PlateFiberMaterial.cpp`", "`SRC/material/nD/PlaneStressMaterial.cpp`", "`SRC/material/nD/BeamFiberMaterial.cpp`", "`SRC/material/nD/CMakeLists.txt`"]
---
| `SRC/material/nD/PlateFiberMaterial.cpp` | `// Ladruno WP-1741`: the loop of `setTrialStrain()` is replaced by the search in `LadrunoStressFreeStrain.h`. It starts from the last commit, so the state of a trial does not depend on the trials before it. Warns once if a layer stays open. Upstreamable with the header. | [#PRNUM](https://github.com/nmorabowen/OpenSees/pull/PRNUM) |
| `SRC/material/nD/PlaneStressMaterial.cpp` | `// Ladruno WP-1741`: the loop ends by its last correction, not by the stress alone, with the same accuracy in every unit. If it is still open after 7 passes, or ran away, the same search runs from the last commit. A singular `dd22` no longer puts the stress into the strain. Warns once if a layer stays open. Upstreamable with the header. | [#PRNUM](https://github.com/nmorabowen/OpenSees/pull/PRNUM) |
| `SRC/material/nD/BeamFiberMaterial.cpp` | `// Ladruno WP-1741`: the same end of the loop, from the last commit, up to 300 passes (21 before). No search: it has three strains across. Upstreamable with the header. | [#PRNUM](https://github.com/nmorabowen/OpenSees/pull/PRNUM) |
| `SRC/material/nD/CMakeLists.txt` | lists the header. | [#PRNUM](https://github.com/nmorabowen/OpenSees/pull/PRNUM) |
