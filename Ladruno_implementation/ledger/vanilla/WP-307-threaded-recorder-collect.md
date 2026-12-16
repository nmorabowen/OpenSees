---
wp: WP-307
title: "WP-307: per-response thread-safety opt-in for the threaded recorder collect"
pr: "#1324"
date: 2026-12-16
files: ["SRC/element/Element.h", "SRC/material/Material.h", "SRC/recorder/response/ElementResponse.h", "SRC/element/brick/Brick.h", "SRC/element/brick/Brick.cpp", "SRC/material/nD/ElasticIsotropicThreeDimensional.h", "SRC/material/nD/ASDConcrete3DMaterial.h", "SRC/material/nD/UWmaterials/DruckerPrager3D.h", "SRC/material/nD/UWmaterials/ManzariDafalias3D.h"]
---
| `SRC/element/Element.h` | WP-307: `virtual bool ladrunoThreadSafeResponse(int responseID) const` (default false, NOT the form answer) | #1324 |
| `SRC/material/Material.h` | WP-307: `virtual bool ladrunoThreadSafeStrain() const` (default false): getStrain is not on any form path | #1324 |
| `SRC/recorder/response/ElementResponse.h` | WP-307: `ladrunoElement()` / `ladrunoResponseID()` accessors, read by the threaded collect's per-row opt-in | #1324 |
| `SRC/element/brick/Brick.h` | WP-307: declares `ladrunoThreadSafeResponse(int)` | #1324 |
| `SRC/element/brick/Brick.cpp` | WP-307: `ladrunoThreadSafeResponse`: ids 1/2/3/6/195 on the form answer, 4/7 also need every material's `ladrunoThreadSafeStrain`, 5 (damping) never | #1324 |
| `SRC/material/nD/ElasticIsotropicThreeDimensional.h` | WP-307: `ladrunoThreadSafeStrain()` true (getStrain returns the `epsilon` member) | #1324 |
| `SRC/material/nD/ASDConcrete3DMaterial.h` | WP-307: `ladrunoThreadSafeStrain()` true (getStrain returns the `strain` member) | #1324 |
| `SRC/material/nD/UWmaterials/DruckerPrager3D.h` | WP-307: `ladrunoThreadSafeStrain()` true (getStrain returns the `mEpsilon` member) | #1324 |
| `SRC/material/nD/UWmaterials/ManzariDafalias3D.h` | WP-307: `ladrunoThreadSafeStrain()` true (getStrain returns `mEpsilon_M`, thread_local since WP-258) | #1324 |
