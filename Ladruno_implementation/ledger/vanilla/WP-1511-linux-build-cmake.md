---
wp: WP-1511
title: "CMake edits for the Linux build"
pr: "#1511"
date: 2026-12-25
table: "main"
files: ["`CMakeLists.txt`", "`SRC/api/CMakeLists.txt`", "`SRC/system_of_eqn/eigenSOE/sparsePython/CMakeLists.txt`", "`SRC/system_of_eqn/linearSOE/sparsePython/CMakeLists.txt`"]
---
| `CMakeLists.txt` | On Linux, link `OpenSeesPy` and `OpenSeesPyMP` with version scripts exporting only `PyInit_opensees` / `PyInit_openseesmp` (`local: *;`), preventing glibc `STB_GNU_UNIQUE` TLS/BSS symbol interposition when stock `openseespy` is loaded in the same Python process. | [#1511](https://github.com/nmorabowen/OpenSees/pull/1511) |
| `SRC/api/CMakeLists.txt` | `OPS_Api` gets `LINKER_LANGUAGE CXX`: outside Windows it holds headers only, and Ninja refuses a target whose language it cannot tell. | [#1511](https://github.com/nmorabowen/OpenSees/pull/1511) |
| `SRC/system_of_eqn/eigenSOE/sparsePython/CMakeLists.txt` | On Linux, link `Python3::Module` instead of `Python3::Python`, so the module takes its Python symbols from the interpreter. Other platforms unchanged. | [#1511](https://github.com/nmorabowen/OpenSees/pull/1511) |
| `SRC/system_of_eqn/linearSOE/sparsePython/CMakeLists.txt` | Same change as in `eigenSOE/sparsePython`. | [#1511](https://github.com/nmorabowen/OpenSees/pull/1511) |
