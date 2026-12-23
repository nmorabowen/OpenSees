---
wp: WP-320
title: "WP-320: MPM -- soil that opens remembers the gap (brief, oracle and gates; no C++ yet)"
pr: "pending"
date: 2026-12-23
status: "draft"
section: "table"
---
| **WP-320 — MPM: the memory of the opening, `mpm opening off\|closed`** (program #1075, issue #1339; brief `Ladruno_implementation/320_mpm_opening_memory.md`, Amendment 1 of 2026-12-23). **This entry covers the brief, the oracle and the gates. The C++ is not written.** The law: a `DruckerPrager` point that passes the apex of its cone keeps the opening as a gap `g` apart from its plastic strain, carries no shear while open, and closes the gap before it builds pressure again. The entry step is split at the apex. A closing step keeps the closed fraction of its shear, and its tangent is unsymmetric. Off by default. `LadrunoHS` and `LadrunoSANISAND` are refused by name under `closed`. **Measured before the C++** (numpy point, and a scratch copy of the engine headers): one-point cycle 19 kPa to 19.0000 kPa, against 9.5 MPa today; a thrown block 0.9996 V₀ against 1.047 V₀ today (mode F); V1 with F-bar +1.0 to +5.3 % total volume and under 0.01 % solid volume; the closing tangent within 9e-8 of finite differences. **Expected miss:** O6, the undrained column, loses 9 % of its false effective pressure and not 80 %, because the water holds the volume of a cell and not of each particle. | brief, numpy oracle, gate tests (no new class) | — | `Ladruno_implementation/320_mpm_opening_memory.md`, `tests/mpm_opening_reference.py`, `tests/mpm_opening_cases.txt`, `tests/test_mpm_opening_reference.py`, `tests/ladruno_mpm_opening_harness.py`, `tests/test_ladruno_mpm_opening_off.py`, `tests/test_ladruno_mpm_opening_gates.py`, `tests/test_ladruno_mpm_opening_long.py` | draft | pending |
