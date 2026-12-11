---
wp: WP-294
title: "FluidSolidPorous forwards the response keys it does not own to its soil (gap G12)"
pr: "#1281"
date: 2026-12-11
files: ["`SRC/material/nD/soil/FluidSolidPorousMaterial.cpp`"]
table: "main"
---
| `SRC/material/nD/soil/FluidSolidPorousMaterial.cpp` | `// Ladruno WP-294 (G12)`: `setResponse` forwards every key it does not own to the soil copy (`theSoilMaterial->setResponse`, as the `backbone` branch already did; guarded by `theSoilMaterial != 0`). Before, any key other than `stress`/`stresses`, `strain`/`strains`, `tangent`, `backbone`, `pressure` returned 0, so the wrapped soil's outputs could not be read through the undrained wrapper (LadrunoHS `gamma_p`, `state`, `regime`, `preconsolidationPressure`, `K0nc`, `G_sec`: empty lists), and in 2D (3-component `stress`) neither could p'. The keys FSP owns keep their meaning; the returned Response is bound to the soil copy, so `FluidSolidPorousMaterial::getResponse` is not involved. Outputs only: `setTrialStrain`, `getStress`, `getTangent`, `commitState`, the copies and the wire are untouched; the FSP CIU decks (3D 4000 steps, 2D 4000 steps, the no-flip 500 steps) are sha256-identical per step to the build before. Affects every soil under FSP (a key that used to give no response now gives the soil's). Upstreamable. Gates: `tests/test_wp294_g12_hs_undrained_routes.py::test_fsp_forwards_hs_responses`, `::test_fsp_plane_strain_p_prime_from_forwarded_state`; `tests/test_fspm_over_manzari_family.py` and `tests/test_ladruno_sanisand.py` unchanged. | [#1281](https://github.com/nmorabowen/OpenSees/pull/1281) |
