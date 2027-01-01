---
wp: WP-1741
title: "PlaneStressMaterial, PlateFiberMaterial, BeamFiberMaterial: the strain across a layer is found in every unit and with shear across (#1741, #1644)"
date: 2027-01-01
pr: "#1747"
files: ["`SRC/material/nD/PlateFiberMaterial.cpp`", "`SRC/material/nD/PlaneStressMaterial.cpp`", "`SRC/material/nD/BeamFiberMaterial.cpp`", "`SRC/material/nD/PlateFiberMaterial.h`", "`SRC/material/nD/PlaneStressMaterial.h`", "`SRC/material/nD/BeamFiberMaterial.h`", "`SRC/material/nD/CMakeLists.txt`"]
---
| `SRC/material/nD/PlateFiberMaterial.cpp` | `// Ladruno WP-1741`: the loop of `setTrialStrain()` is replaced by the search in `LadrunoStressFreeStrain.h`. It starts from the last commit, along the tangent of then, so the state of a trial does not depend on the trials before it. A code of the law that is not `LADRUNO_MATERIAL_REFUSED` counts where the layer is closed. `sendSelf()` sends 11 numbers, 1 before: a database of an older build cannot be read. `commitState()` warns once if a layer stays open. Upstreamable with the header. | [#1747](https://github.com/nmorabowen/OpenSees/pull/1747) |
| `SRC/material/nD/PlaneStressMaterial.cpp` | `// Ladruno WP-1741`: the loop ends by its last correction, not by the stress alone, with the same accuracy in every unit. If it is still open after 7 passes, or ran away, the same search runs from the last commit, and after 21 passes the one for three strains. A strain that the law refused is not the start of the next trial. A singular `dd22` no longer puts the stress into the strain. `commitState()` warns once if a layer stays open. Upstreamable with the header. | [#1747](https://github.com/nmorabowen/OpenSees/pull/1747) |
| `SRC/material/nD/BeamFiberMaterial.cpp` | `// Ladruno WP-1741`: the loop of `setTrialStrain()` is replaced by the search for three strains in `LadrunoStressFreeStrain.h`, from the last commit. `commitState()` warns once if a layer stays open. Upstreamable with the header. | [#1747](https://github.com/nmorabowen/OpenSees/pull/1747) |
| `SRC/material/nD/PlateFiberMaterial.h` | `// Ladruno WP-1741`: members `Cstrain` and `Cratio` for the start of the next trials, and `leftOpen` for the warning. `leftOpen` is not sent: a restored layer is closed or warned already. | [#1747](https://github.com/nmorabowen/OpenSees/pull/1747) |
| `SRC/material/nD/PlaneStressMaterial.h` | `// Ladruno WP-1741`: member `leftOpen`, as above. | [#1747](https://github.com/nmorabowen/OpenSees/pull/1747) |
| `SRC/material/nD/BeamFiberMaterial.h` | `// Ladruno WP-1741`: member `leftOpen`, as above. | [#1747](https://github.com/nmorabowen/OpenSees/pull/1747) |
| `SRC/material/nD/CMakeLists.txt` | lists the header. | [#1747](https://github.com/nmorabowen/OpenSees/pull/1747) |
