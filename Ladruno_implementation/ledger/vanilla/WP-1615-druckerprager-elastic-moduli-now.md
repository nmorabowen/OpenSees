---
wp: WP-1615
title: "DruckerPrager: the elastic moduli of the next update"
pr: "#1771"
date: 2027-01-01
files: ["`SRC/material/nD/UWmaterials/DruckerPrager.h`"]
table: "main"
---
| `SRC/material/nD/UWmaterials/DruckerPrager.h` | `// Ladruno #1615`: one read-only function, `ladrunoElasticModuliNow(K, G)`, for the step limit of the MPM route S. In stage 1 the first update after the walk takes K and G from the stress and keeps them (`updateElasticParam`), and `getInitialTangent()` knows them only after it. No number of the law changes | #1771 |
