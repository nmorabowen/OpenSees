---
wp: WP-1424
title: "MultiLinear no longer moves its bounds when a strain repeats"
pr: "#1425"
date: 2026-12-21
status: "draft"
section: "table"
---
| **MultiLinear repeated-strain fix (WP-1424)**: `setTrialStrain` returns early when the strain moved less than `DBL_EPSILON` and left `tSlope` at the segment of the last yielding trial, so `commitState` moved the bounds again. After a positive yield that ran the negative branch: the elastic range became `[e, e + 2 e1]`. `revertToLastCommit` did not restore `tSlope` either, so an abandoned trial past yield followed by a still step corrupted a spring that had never yielded, on either side. `tSlope` is now 0 after both. A history in which no strain repeats is unchanged to the bit (120,000 rows of 400 random laws, against `5444bed77`); with held steps the old law was wrong on 30 of 30 histories, the new one on none. Vanilla row in `vanilla/WP-1424-multilinear-repeated-strain.md`, quirk "`MultiLinear` goes wrong after a held load". | bug fix | — (existing `MultiLinear` tag) | `SRC/material/uniaxial/MultiLinear.cpp` (vanilla), `tests/test_multilinear_repeated_strain.py` | draft | #1425 |
