---
wp: WP-1797
title: "LayeredShellFiberSection keeps one state"
date: 2027-01-02
pr: "#1814"
files: ["`SRC/material/section/LayeredShellFiberSection.h`", "`SRC/material/section/LayeredShellFiberSection.cpp`", "`SRC/material/section/ElasticMembranePlateSection.h`", "`SRC/material/nD/PlateFromPlaneStressMaterial.h`", "`SRC/material/nD/PlateRebarMaterial.h`", "`SRC/domain/component/Parameter.h`", "`SRC/material/Material.h`", "`SRC/interpreter/OpenSeesNDTestCommands.cpp`"]
table: "main"
---
| `SRC/material/section/LayeredShellFiberSection.h` | `// Ladruno WP-1797`: `strainCommit`, whether the layers have the strain that is shown, what they promise about threads, `ladrunoResponseStored()`; `parameterSeen` is gone. | #1797 |
| `SRC/material/section/LayeredShellFiberSection.cpp` | `// Ladruno WP-1797`: the section stands in a `Parameter` behind its layers; the initial tangent is made once, copied and sent; commit, revert and restore keep the strain that is shown; a strain that is not finite is refused; one code for several refusals; the record has its kind in the third number of the `ID` and 72 numbers more. The old body of `setParameter` is `setLayerParameter`, unchanged. Upstreamable: the initial tangent in `getCopy`, the strain after a revert. | #1797 |
| `SRC/material/section/ElasticMembranePlateSection.h` | `// Ladruno WP-1797`: `ladrunoResponseStored()` true (elastic, its own numbers and strain). | #1797 |
| `SRC/material/nD/PlateFromPlaneStressMaterial.h` | `// Ladruno WP-1797`: `LayeredShellFiberSection` is a friend, so that its sums ask the wrapped law directly (`addDirectStress`, `addDirectTangent`). | #1797 |
| `SRC/material/nD/PlateRebarMaterial.h` | `// Ladruno WP-1797`: the same. | #1797 |
| `SRC/domain/component/Parameter.h` | `// Ladruno WP-1797`: `getNumObjects()`. | #1797 |
| `SRC/material/Material.h` | The comment on `ladrunoResponseStored()` says what a section has to do about a parameter. | #1797 |
| `SRC/interpreter/OpenSeesNDTestCommands.cpp` | `SectionTest stored h`: does the section promise stored answers? | #1797 |
