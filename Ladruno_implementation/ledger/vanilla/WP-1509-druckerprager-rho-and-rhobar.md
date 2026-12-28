---
wp: WP-1509
pr: "#1579"
title: "MPM: DruckerPrager's rho and rhoBar, read by the MPM host"
date: 2026-12-25
files: ["`SRC/material/nD/UWmaterials/DruckerPrager.h`"]
table: "main"
---
| `SRC/material/nD/UWmaterials/DruckerPrager.h` | `ladrunoRho()` and `ladrunoRhoBar()`: the two numbers as they are now, read only. The MPM host refuses a symmetric-storage system when they differ, because the tangent is unsymmetric then. Marked `// Ladruno #1509`. | |
