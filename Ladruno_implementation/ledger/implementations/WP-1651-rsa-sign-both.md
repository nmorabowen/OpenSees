---
wp: WP-1651
title: "responseSpectrumAnalysis -increment -sign both: the odd part of a mode in every recorder"
date: 2026-12-28
pr: "#1659"
status: "draft"
---
| **WP-1651 — `responseSpectrumAnalysis -increment -sign both`** (issue #1651) — records two rows per mode, committed + u and then committed − u, with `-mode k` or for all modes in one call. Half their difference is the odd part of whatever the recorder reads: linear in the mode with `geomTransf PDelta` members, where one row less the committed state holds dP·dΔ/L (592.43 and 584.77 in two equal columns that carry 588.60). The rows are bit for bit those of `-sign 1` and `-sign -1`, so the update sequence of each sign is the old one (#1587). Same committed time on both rows; the state left is the last row's; `-revert` as before; a failed sign is an error, reverts the model and names the row without a pair. The odd part itself is not checked for cubic terms or kinks. Python and classic Tcl share the parser; the copy in `SRC/runtime` is not built and has no `-increment`. Guide: `LadrunoModalResponse_guide.md`. Gate `tests/test_wp1651_rsa_sign_both.py`. No classTag. | Analysis command option | — | `SRC/analysis/analysis/ResponseSpectrumAnalysis.{h,cpp}`, `tests/test_wp1651_rsa_sign_both.py`, `Ladruno_implementation/LadrunoModalResponse_guide.md` | draft | [#1659](https://github.com/nmorabowen/OpenSees/pull/1659) |
