---
wp: WP-1651
title: "responseSpectrumAnalysis -increment -sign both: a row at +u and a row at -u for every mode"
date: 2026-12-28
pr: "#1659"
table: "main"
files: ["`SRC/analysis/analysis/ResponseSpectrumAnalysis.{h,cpp}`"]
---
| `SRC/analysis/analysis/ResponseSpectrumAnalysis.{h,cpp}` | `// Ladruno #1651`: `-sign` takes `both` too. The three steps of a mode (`beginMode`, `solveMode`, `endMode`), written twice upstream, are in `runMode()`, which runs them for +u and then for -u when `m_both_signs` is set; a failure there reverts the domain and says that the last row has no pair. `setIncrement()` has a third argument, false by default. The usage text says that `-increment` alone is not linear in the mode with P-Delta members. Without `both`: byte-identical. | [#1659](https://github.com/nmorabowen/OpenSees/pull/1659) |
