---
wp: WP-1725
pr: "#1740"
title: "constraints Transformation: no memory lost when the domain changes"
date: 2027-01-01
status: "shipped"
section: "table"
---
| **`constraints Transformation` loses no memory when the domain changes (#1725)**. An element above 64 DOFs that touches a constrained node lost one matrix and one vector at every change of the domain: `8 n^2 + 8 n + 56` bytes for n DOFs, 53,192 for 81. The implicit MPM on the assembled solver changes the domain at every step, so a 3D run with `gimp` or a B-spline basis grew at every step (512 particles, `bspline2`: 6.7 MB a step). `TransformationFE::setID()` now keeps the pair while the number of DOFs is the same and frees it when it changes. No number of a result changes. Also: the message that refuses `constraints Plain` with a moving `mpm gridvel`, and the guide, name `constraints Auto` too: same bits as `Transformation` for particles alone, three exceptions with finite elements beside them. Exceptions, measured losses and what to do in an older build: see the quirk | bug fix | none | `SRC/analysis/fe_ele/transformation/TransformationFE.cpp`, `SRC/domain/pattern/ladrunoMPM/LadrunoMPMImplicit.cpp`, `tests/test_wp1725_transformationfe_memory.py`, `Ladruno_implementation/232_ladruno_mpm_guide.md` | shipped | #1740 |
