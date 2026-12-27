---
wp: PR-1554
title: "The membrane caches and the relativeMassDamping registry outlive theDomain"
date: 2026-12-25
pr: "#1554"
status: "shipped"
section: "table"
---
| **Membrane caches (WP-222) and `relativeMassDamping` registry (WP-182) are never destroyed** (#1549, #1551) — `exit()` used to destroy them before `theDomain`, and deleting the model then wrote into freed memory: OpenSeesMP crashed while closing. Gated by `tests/test_membrane_exit_teardown.py`. | fix | — | `SRC/element/ladrunoMembrane/LadrunoMembrane.cpp`, `SRC/domain/node/RelativeMassDamping.cpp` | shipped | [#1554](https://github.com/nmorabowen/OpenSees/pull/1554) |
