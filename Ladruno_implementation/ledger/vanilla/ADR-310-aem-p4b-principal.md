---
wp: ADR-310
title: "Domain::commit hook and CMake wiring for AEM P4b block-stress pass"
pr: "#1489"
date: 2026-12-24
table: "main"
files: ["`SRC/domain/CMakeLists.txt`", "`SRC/domain/domain/Domain.h`", "`SRC/domain/domain/Domain.cpp`"]
---
| `SRC/domain/CMakeLists.txt` | Add `add_subdirectory(aem)` to compile the `OPS_Domain` AEM P4b block-stress helper (`LadrunoAEMBlockStress`). | [#1489](https://github.com/nmorabowen/OpenSees/pull/1489) |
| `SRC/domain/domain/Domain.h` | Forward-declare `LadrunoAEMBlockStress` and add nullable owned pointer `theAEMBlockStress`. | [#1489](https://github.com/nmorabowen/OpenSees/pull/1489) |
| `SRC/domain/domain/Domain.cpp` | Initialize `theAEMBlockStress` in the four constructors, delete it in `~Domain()` and `clearAll()`, mark it dirty in `domainChange()`, invoke `theAEMBlockStress->preCommit(...)` at the top of `Domain::commit()` before the node/element commit loops (so a refused volume leaves the model unchanged; inline 3-comparison no-op while the model does not change), and invoke `theAEMBlockStress->postCommit(this)` once after the element loop and refusal check (inline 1-comparison no-op when no `-principal` AEM face exists). | [#1489](https://github.com/nmorabowen/OpenSees/pull/1489) |
