---
wp: WP-1649
title: "ASDAbsorbingBoundary3D makes its vertical input series from its own tags after a restore"
date: 2026-12-31
pr: "#1676"
files: ["`SRC/element/absorbentBoundaries/ASDAbsorbingBoundary3D.cpp`"]
table: "upstreamable"
---
| `SRC/element/absorbentBoundaries/ASDAbsorbingBoundary3D.cpp` | `// Ladruno #1649` `recvSelf` made the `-fz` series with the class tag and the database tag of the `-fy` series (`tsz_classtag` and `tsz_dbtag` were read and never used). After a restore the base was shaken along z by the record of y, without a message; with `-fz` and no `-fy` the restore failed. Two words changed. What `sendSelf` writes was right and stays as it is, so older databases become readable. Gate: `tests/test_wp1649_asd_restore_series.py` (12 of 19 red before). | [#1676](https://github.com/nmorabowen/OpenSees/pull/1676) |
