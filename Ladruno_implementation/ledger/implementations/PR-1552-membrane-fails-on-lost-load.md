---
wp: PR-1552
title: "LadrunoMembrane fails the step instead of losing slab load"
date: 2026-12-25
pr: "#1552"
status: "shipped"
section: "table"
---
| **`LadrunoMembrane` fails the step when slab load would be lost** (#1546) — a frame that cannot carry a partial beam load, ignores element loads or does not exist, or a load type the membrane does not know. `LadrunoElementLoadSupport` gains a 2-D row and a list of classes that ignore every element load; only the membrane asks them. Frames are looked up by tag, so one can be removed or replaced. Gated by `tests/test_membrane_refuse_lost_frame_load.py`. | element | 33022 | `SRC/element/ladrunoMembrane/LadrunoMembrane.{h,cpp}`, `SRC/element/LadrunoElementLoadSupport.{h,cpp}` | shipped | [#1552](https://github.com/nmorabowen/OpenSees/pull/1552) |
