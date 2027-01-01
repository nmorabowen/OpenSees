---
wp: WP-1619
title: "LadrunoElementLoadSupport checks the ends of a partial beam load"
date: 2026-12-27
pr: "#1632"
status: "shipped"
section: "table"
---
| **LadrunoElementLoadSupport: the ends of a partial beam load** (#1619) — `ladrunoCheckLoadSpan` (commands) and `ladrunoSnapLoadSpan` (C++) put an end that misses the member by round-off on its end and refuse the rest, because the elements drop such a load without a message. Asked by `eleLoad` in Python and Tcl, 2-D and 3-D, and by `LadrunoMembrane`, which fails the step. A load whose position is a parameter asks `ladrunoMoveLoad`, `ladrunoSpanOnMember` and `ladrunoLoadSpanApplies` (#1650), gated by `tests/test_wp1650_param_partial_load.py`. The rest is gated by `tests/test_wp1619_partial_load_position.py`, which also fails when a new C++ file makes a partial load without the check. | helper | — | `SRC/element/LadrunoElementLoadSupport.{h,cpp}`, `SRC/element/ladrunoMembrane/LadrunoMembrane.cpp` | shipped | [#1632](https://github.com/nmorabowen/OpenSees/pull/1632) |
