---
wp: PR-1545
title: "LadrunoElementLoadSupport: which elements drop which element load"
date: 2026-12-25
pr: "#1545"
status: "shipped"
section: "table"
---
| **LadrunoElementLoadSupport** — one table of the element classes known to drop an element load, asked by `eleLoad` before it adds one. Covers `Beam3dPartialUniformLoad` on 16 classes; another load type is one more row. `tests/test_eleload_refuse_dropped_partial.py` compares the table with the element sources. | helper | — | `SRC/element/LadrunoElementLoadSupport.{h,cpp}` | shipped | [#1545](https://github.com/nmorabowen/OpenSees/pull/1545) |
