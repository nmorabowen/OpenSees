---
wp: WP-1697
title: "ladrunoSectionFlexibility: a soft section where the stiffness is singular"
date: 2027-01-01
status: "draft"
section: "table"
---
| **ladrunoSectionFlexibility** (#1697) — the flexibility of a section for an element that iterates on its section deformations. Where `getSectionFlexibility()` is not the inverse of the section stiffness (checked on the diagonal of `ks fs`), it gives the inverse of `ks + 1e-6 ks0`. Components without any stiffness are set apart and get 1e14. Used by `ForceBeamColumn2d`, `ForceBeamColumn3d` and, since #1754, `ForceBeamColumn2dThermal` and `ForceBeamColumn3dThermal`, also in their DDM. Gated by `tests/test_wp1697_plastic_sections.py` and `tests/test_wp1754_thermal_section_balance.py`. | helper | — | `SRC/element/forceBeamColumn/LadrunoSectionFlexibility.h` | draft | [#1724](https://github.com/nmorabowen/OpenSees/pull/1724) |
