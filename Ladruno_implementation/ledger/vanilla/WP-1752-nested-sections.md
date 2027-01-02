---
wp: WP-1752
title: "SectionAggregator and ParallelSection keep their matrices per object"
date: 2027-01-01
files: ["`SRC/material/section/SectionAggregator.cpp`", "`SRC/material/section/SectionAggregator.h`", "`SRC/material/section/ParallelSection.cpp`", "`SRC/material/section/ParallelSection.h`"]
table: "main"
---
| `SRC/material/section/SectionAggregator.cpp` | `// Ladruno #1752` Strains, forces, stiffness, flexibility and codes are kept per object (`setUpWorkArea`), not in one static array, so an aggregator inside an aggregator keeps its stiffness. `setResponse` fills the codes before it looks for a component. | [#1778](https://github.com/nmorabowen/OpenSees/pull/1778) |
| `SRC/material/section/SectionAggregator.h` | `// Ladruno #1752` `workArea` is a member, `codeArea` is gone. | [#1778](https://github.com/nmorabowen/OpenSees/pull/1778) |
| `SRC/material/section/ParallelSection.cpp` | `// Ladruno #1752` The same. Two different `ParallelSection`s in one model no longer share their component codes and deformations. | [#1778](https://github.com/nmorabowen/OpenSees/pull/1778) |
| `SRC/material/section/ParallelSection.h` | `// Ladruno #1752` `workArea` is a member, `codeArea` is gone. | [#1778](https://github.com/nmorabowen/OpenSees/pull/1778) |
