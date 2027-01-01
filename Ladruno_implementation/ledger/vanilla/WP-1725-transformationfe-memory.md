---
wp: WP-1725
pr: "#1740"
title: "TransformationFE::setID(): the matrix and the vector of an element above 64 DOFs are made once"
date: 2027-01-01
table: "upstreamable"
files: ["`SRC/analysis/fe_ele/transformation/TransformationFE.cpp`"]
---
| `SRC/analysis/fe_ele/transformation/TransformationFE.cpp` | `// Ladruno` at two places in `setID()` (#1725). The function runs twice for each set-up (`DOF_Numberer::numberDOF`, then `TransformationConstraintHandler::doneNumberingDOF`). Above `MAX_NUM_DOF` = 64 rows it made a new `modTangent` and `modResidual` at each call and lost the old pair. Now the pair stays while the size is the same, and is freed when the size changes; up to 64 rows nothing changes. Upstream candidate: master `ca9f0e7da` has the same lines and grows the same. Test: `tests/test_wp1725_transformationfe_memory.py`. | #1740 |
