---
wp: PR-1503
title: "MPM landing: DruckerPrager's kinematic modulus, read by the MPM host"
date: 2026-12-25
pr: "#1503"
files: ["`SRC/material/nD/UWmaterials/DruckerPrager.h`"]
table: "main"
---
| `SRC/material/nD/UWmaterials/DruckerPrager.h` | `ladrunoKinematicModulus()`: the kinematic hardening modulus (1 - θ)H, read only. The MPM host uses it to warn at the restore of a database older than the repair of the back stress. Marked `// Ladruno #1457`. | #1503 |
