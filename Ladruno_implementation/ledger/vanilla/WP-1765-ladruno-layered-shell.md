---
wp: WP-1765
title: "#1765: section LadrunoLayeredShell, registrations and the question to the layer adapters"
date: 2027-01-01
files: ["`SRC/material/nD/PlateFromPlaneStressMaterial.h`", "`SRC/material/nD/PlateRebarMaterial.{h,cpp}`", "`SRC/material/{section/CMakeLists.txt,section/Makefile,nD/CMakeLists.txt}`, `SRC/Makefile`", "`SRC/material/section/TclModelBuilderSectionCommand.cpp`", "`SRC/interpreter/OpenSeesSectionCommands.cpp`", "`SRC/runtime/commands/modeling/section.cpp`", "`SRC/actor/objectBroker/FEM_ObjectBrokerAllClasses.cpp`, `SRC/runtime/runtime/TclPackageClassBroker.cpp`", "`SRC/classTags.h`", "`SRC/{tcl/tclMain.cpp,interpreter/PythonModule.cpp}`"]
---
| `SRC/material/nD/PlateFromPlaneStressMaterial.h` | #1765: answers the question `LadrunoPlateLayer::ladrunoInside()` (what is in this layer), inline | #1765 |
| `SRC/material/nD/PlateRebarMaterial.{h,cpp}` | #1765: the same question: the uniaxial material and its direction | #1765 |
| `SRC/material/{section/CMakeLists.txt,section/Makefile,nD/CMakeLists.txt}`, `SRC/Makefile` | #1765: the new section and its kernel | #1765 |
| `SRC/material/section/TclModelBuilderSectionCommand.cpp` | #1765: `section LadrunoLayeredShell` | #1765 |
| `SRC/interpreter/OpenSeesSectionCommands.cpp` | #1765: the same for Python | #1765 |
| `SRC/runtime/commands/modeling/section.cpp` | #1765: the same for the runtime | #1765 |
| `SRC/actor/objectBroker/FEM_ObjectBrokerAllClasses.cpp`, `SRC/runtime/runtime/TclPackageClassBroker.cpp` | #1765: broker case | #1765 |
| `SRC/classTags.h` | #1765: `SEC_TAG_LadrunoLayeredShell` 33002 | #1765 |
| `SRC/{tcl/tclMain.cpp,interpreter/PythonModule.cpp}` | #1765: banner line, written by `patch_banner.py` | #1765 |
