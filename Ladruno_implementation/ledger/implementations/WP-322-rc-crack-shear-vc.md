---
wp: WP-322
title: "WP-322: LadrunoRCConcrete -crackShearLaw vc, crack shear capped with the compression term"
pr: "#1463"
date: 2026-12-23
status: "draft"
section: "table"
---
| **WP-322 — crack-shear law `vc`** (stacked on WP-321). The shipped interlock leaves the compression across the crack out of its limit, counts elastic strain as sliding in its wear, and with `-cyclic` replaces the damaged shear by one that grows with the elastic modulus, which makes PV19 and PV20 7-9 % stronger. `-crackShearLaw vc` (opt-in; default `legacy`, bit-identical) caps instead the shear the material already carries on two orthogonal crack planes, fixed when tension damage starts, at Vecchio & Collins (1986) Eq. 28 with the live width and the live compression before tension stiffening. The cut grows with the tensile strength the crack has lost since it formed. No slip state, no wear, no iteration; exact with `-dualTangent`. In plane stress it never adds strength at a given strain. MPa and mm only, with range checks. It is a strength cap: shear loops at constant amplitude dissipate nothing. Above fc of about 42 MPa it weakens a crack that has closed again (0.78 fc at 60 MPa, crack at 45 degrees). Refuses `-cyclic`, `-xcrack`, wear, `-shearRetention`, `-implex`, `-addonPlane spatial`, `-crackGate strain`. Wire: RC schema v12. | nDMaterial option | 33015 | `SRC/material/nD/LadrunoRCKernel.h`, `LadrunoRCConcrete.cpp`, `LadrunoRCFiniteStrain.cpp`, `SRC/material/LadrunoOptSpec.h`; `tests/test_ladrunoRCConcrete_wp322_crack_shear.py`, `tests/_testbed/rc_crack_shear_vc_gpp.cpp` | draft | #1463 |
