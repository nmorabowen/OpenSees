---
wp: WP-319
title: "WP-319: MPM contact, the closest-point normal: specification, oracle and gates"
date: 2026-12-23
status: "in-progress"
section: "table"
---
| **WP-319 — MPM contact, the closest-point normal** (program #1075; fixes #1330) — specification, oracle and gate tests; no engine code yet. Amendment 3 of `tests/mpm_contact_interface.md` replaces K4″: the normal is the line between the closest points of the convex hulls of the two bodies' particle centres at the node (2D and 3D, no angle search), with a counted fallback for overlapping hulls, an ellipsoid half-extent in the gap test, and held components dropped from the result. New tallies 16 to 20 of `mpm debug contact` (`Ed`, `EdCum`, `nFbGradient`, `nFbCentroid`, `nFallbackCum`) and two optional global series (`contactDissipation`, `contactFallback`; format minor stays 5). | MPM / contact | — | `Ladruno_implementation/319_mpm_contact_normal.md`, `tests/mpm_contact_interface.md` (Amendment 3), `tests/mpm_contact_reference.py`, `tests/mpm_contact_cases.txt`, `tests/mpm_contact_normal_decks.py`, `tests/test_ladruno_mpm_contact_normal.py`, `Ladruno_scripts/ladruno_recorder_tests/ladruno_format.py` | in-progress | — |
