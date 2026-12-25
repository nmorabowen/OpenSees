---
wp: WP-307
title: "WP-307 — recorder ladruno: threaded element collect"
pr: "#1324"
date: 2026-12-16
status: "draft"
section: "table"
banner: "Ladruno recorder — threaded element collect (WP-307)"
---
| **WP-307 — recorder ladruno: threaded element collect.** `ElementResultSource::evaluate` runs maximal runs of opted-in rows through `ladruno_parallelFor`; rows are disjoint, so the bytes equal the serial walk. A row is opted in when its response is an `ElementResponse` and its element answers `Element::ladrunoThreadSafeResponse(id)` (default false); forwarded material/section responses stay serial. Gates as WP-196: `ladrunoThreads > 1`, `LADRUNO_THREADS_LOOPS` bit 32 (default mask 31 → 63), a plain Domain, no deep profiler. Size-mismatch warnings are printed after the loop on the solver thread. stdBrick opted in (force, stresses, strains, stress3D6, strain3D6); strains also need `Material::ladrunoThreadSafeStrain()`, true on the eight audited 3D materials. | recorder performance | **none — no new classes** | `SRC/recorder/Ladruno_ElementResults.{h,cpp}`, `SRC/utility/LadrunoThreads.{h,cpp}`, `SRC/element/{Element.h, brick/Brick.{h,cpp}}`, `SRC/material/Material.h`, `SRC/recorder/response/ElementResponse.h`, `SRC/material/nD/{LadrunoConcrete3D,LadrunoRCConcrete,LadrunoHS,LadrunoSANISAND3D,ElasticIsotropicThreeDimensional,ASDConcrete3DMaterial,UWmaterials/DruckerPrager3D,UWmaterials/ManzariDafalias3D}.h`, `tests/test_ladruno_recorder_threaded_collect.py`, `Ladruno_implementation/307_ladruno_recorder_threaded_collect.md` | draft | [#1324](https://github.com/nmorabowen/OpenSees/pull/1324) |
