---
wp: WP-1419
title: "Bilin no longer returns NaN stress and tangent with a success code"
date: 2026-12-21
status: "draft"
section: "table"
---
| **Bilin NaN fix (WP-1419)**: `Bilin::setTrialStrain` made a NaN from a finite history in three ways and returned 0. (1) `pow` of a negative energy ratio to a non-integer exponent (`betak` on both reversals, `betas`, `betad`): beta is now 0, no energy spent being no deterioration. (2) A residual ratio of exactly 1 divided by zero in the capping slope's reduction: the residual branch is now taken. (3) Zero hardening met at zero force made `RSE` 0/0: the area is now 0. Any other non-finite trial returns -1. A step whose history is finite and that upstream leaves finite is unchanged to the bit (1.93 M rows of 12,000 random laws, against `5444bed77`). The `asym` peaks pinned in `tests/test_ladrunoIMKBeam2d_bilin_coarse_steps.py` had been recorded from NaN hinge histories and are re-recorded (up to 9e-4). Vanilla row in `vanilla/WP-1419-bilin-nan-energy-ratio.md`, quirk "`Bilin` returns NaN and says it succeeded". Not touched: the same `pow` in `Bilin02`, `ModIMKPeakOriented`, `ModIMKPeakOriented02`, `ModIMKPinching`, `ModIMKPinching02`, and the unguarded betaK of `IMKBilin`, `IMKPeakOriented`, `IMKPinching` (#1419). | bug fix | — (existing `Bilin` tag) | `SRC/material/uniaxial/Bilin.cpp` (vanilla), `tests/test_bilin_nan_energy_ratio.py`, `tests/test_ladrunoIMKBeam2d_bilin_coarse_steps.py` | draft | #1419 |
