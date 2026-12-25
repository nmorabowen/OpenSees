---
wp: WP-1511
title: "CMake edits for the Linux build"
pr: "#1511"
date: 2026-12-25
table: "main"
files: ["`SRC/api/CMakeLists.txt`", "`SRC/system_of_eqn/eigenSOE/sparsePython/CMakeLists.txt`", "`SRC/system_of_eqn/linearSOE/sparsePython/CMakeLists.txt`"]
---
| `SRC/api/CMakeLists.txt` | `OPS_Api` gets `LINKER_LANGUAGE CXX`: outside Windows it holds headers only, and Ninja refuses a target whose language it cannot tell. | [#1511](https://github.com/nmorabowen/OpenSees/pull/1511) |
| `SRC/system_of_eqn/eigenSOE/sparsePython/CMakeLists.txt` | On Linux, link `Python3::Module` instead of `Python3::Python`, so the module takes its Python symbols from the interpreter. Other platforms unchanged. | [#1511](https://github.com/nmorabowen/OpenSees/pull/1511) |
| `SRC/system_of_eqn/linearSOE/sparsePython/CMakeLists.txt` | Same change as in `eigenSOE/sparsePython`. | [#1511](https://github.com/nmorabowen/OpenSees/pull/1511) |
