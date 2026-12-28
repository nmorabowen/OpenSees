---
wp: WP-260s
title: "WP-260s: opt-in `-nativePlaneStress` in ASDConcrete3D"
pr: "#1538"
date: 2026-12-25
files: ["`SRC/material/nD/ASDConcrete3DMaterial.cpp`", "`SRC/material/nD/ASDConcrete3DMaterial.h`", "`SRC/material/nD/PlateFromPlaneStressMaterial{,Thermal}.cpp`", "`SRC/material/nD/CMakeLists.txt`", "`SRC/actor/objectBroker/FEM_ObjectBrokerAllClasses.cpp`", "`SRC/classTags.h`", "`SRC/{tcl/tclMain.cpp,interpreter/PythonModule.cpp}`"]
---
| `SRC/material/nD/ASDConcrete3DMaterial.cpp` | WP-260s: option `-nativePlaneStress`, refused without `-implex`. With the flag `getCopy("PlaneStress")` returns `LadrunoASDConcretePS`; a copy of the 3D law gives one warning. `HardeningLaw::regularize`, `serialize` and `deserialize` can leave the original law and its storage by tag out (default as before; the storage is #1575). The flag is one more bit of the integer slot of the `implex` flag; without it the record is as before. The IMPL-EX error diagnostics of `commitState` moved into `ladrunoAddImplexError`, same code, so both classes feed the same maximum and average. | #1538 |
| `SRC/material/nD/ASDConcrete3DMaterial.h` | WP-260s: `setNativePlaneStress`, the three static functions of the IMPL-EX error, two members, and `LadrunoASDConcretePS` as a friend (it reads the options) | #1538 |
| `SRC/material/nD/PlateFromPlaneStressMaterial{,Thermal}.cpp` | WP-260s: the parser refuses a material that gives no plane-stress copy; the null pointer crashed the first section | #1538 |
| `SRC/material/nD/CMakeLists.txt` | WP-260s: the new class | #1538 |
| `SRC/actor/objectBroker/FEM_ObjectBrokerAllClasses.cpp` | WP-260s: broker case of `LadrunoASDConcretePS` | #1538 |
| `SRC/classTags.h` | WP-260s: `ND_TAG_LadrunoASDConcretePS` 33033 | #1538 |
| `SRC/{tcl/tclMain.cpp,interpreter/PythonModule.cpp}` | WP-260s: banner line, written by `patch_banner.py` | #1538 |
