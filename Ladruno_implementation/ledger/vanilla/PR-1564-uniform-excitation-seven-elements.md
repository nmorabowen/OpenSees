---
wp: PR-1564
title: "UniformExcitation: right ground acceleration on seven shell and quad elements"
date: 2026-12-26
pr: "#1564"
files: ["`SRC/element/shell/ShellDKGQ.cpp`", "`SRC/element/shell/ShellDKGT.cpp`", "`SRC/element/shell/ShellNLDKGT.cpp`", "`SRC/element/shell/ShellNLDKGTThermal.cpp`", "`SRC/element/shell/ShellNLDKGTThermal.h`", "`SRC/element/fourNodeQuad/EnhancedQuad.cpp`", "`SRC/element/fourNodeQuad/ConstantPressureVolumeQuad.cpp`", "`SRC/element/fourNodeQuad/NineNodeMixedQuad.cpp`"]
table: "main"
---
| `SRC/element/shell/ShellDKGQ.cpp` | `// Ladruno (#1562)` `addInertiaLoadToUnbalance` filled R*a_g with the node index instead of the direction. Gated by `tests/test_uniform_excitation_element_mass.py`. | [#1564](https://github.com/nmorabowen/OpenSees/pull/1564) |
| `SRC/element/shell/ShellDKGT.cpp` | `// Ladruno (#1562)` same. | [#1564](https://github.com/nmorabowen/OpenSees/pull/1564) |
| `SRC/element/shell/ShellNLDKGT.cpp` | `// Ladruno (#1562)` same, and it multiplied the mass by a vector it never filled, so the load was zero. | [#1564](https://github.com/nmorabowen/OpenSees/pull/1564) |
| `SRC/element/shell/ShellNLDKGTThermal.cpp` | `// Ladruno (#1562)` as `ShellNLDKGT`; all 8 entries of `residThermal` are zeroed in both constructors. | [#1564](https://github.com/nmorabowen/OpenSees/pull/1564) |
| `SRC/element/shell/ShellNLDKGTThermal.h` | `// Ladruno (#1562)` `residThermal` has 8 entries, not 6: Gauss point 4 read past the end. | [#1564](https://github.com/nmorabowen/OpenSees/pull/1564) |
| `SRC/element/fourNodeQuad/EnhancedQuad.cpp` | `// Ladruno (#1562)` node index instead of direction, also past the end of the nodal vector. | [#1564](https://github.com/nmorabowen/OpenSees/pull/1564) |
| `SRC/element/fourNodeQuad/ConstantPressureVolumeQuad.cpp` | `// Ladruno (#1562)` same. | [#1564](https://github.com/nmorabowen/OpenSees/pull/1564) |
| `SRC/element/fourNodeQuad/NineNodeMixedQuad.cpp` | `// Ladruno (#1562)` same. | [#1564](https://github.com/nmorabowen/OpenSees/pull/1564) |
