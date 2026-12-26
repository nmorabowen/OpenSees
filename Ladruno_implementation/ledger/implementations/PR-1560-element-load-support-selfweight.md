---
wp: PR-1560
title: "LadrunoElementLoadSupport covers self weight"
date: 2026-12-26
pr: "#1560"
status: "shipped"
section: "table"
---
| **LadrunoElementLoadSupport: self weight** (#1527) — a row for `LOAD_TAG_SelfWeight`: 86 classes that have a density and drop `-selfWeight`, each with what to use instead. `tests/test_eleload_refuse_dropped_selfweight.py` fails when an element class of the sources is in no group. | helper | — | `SRC/element/LadrunoElementLoadSupport.{h,cpp}` | shipped | [#1560](https://github.com/nmorabowen/OpenSees/pull/1560) |
