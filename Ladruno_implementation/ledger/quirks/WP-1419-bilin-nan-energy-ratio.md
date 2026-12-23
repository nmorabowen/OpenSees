---
wp: WP-1419
title: "Bilin returns NaN stress and tangent with a success code after small random cycles"
pr: "#1421"
date: 2026-12-21
status: "fixed-by WP-1419"
---
### `Bilin` returns NaN and says it succeeded: `pow` of a negative energy ratio

- **Bites:** any `Bilin` law with a non-integer `Cs`, `Cd` or `Ck`, under small cycles (earthquake
  coda, a nearly elastic hinge). On `5444bed77`, 40 random walks of 300 steps within ±6e-4: 8 reach
  NaN with only `Ck` = 1.7, 24 with only `Cd` = 1.4, 10 with only `Cs` = 1.3, none with all 1.
- **Two ways it hides.** `setTrialStrain` returned 0, so the NaN was committed. And the NaN can sit in
  the history alone (`ekunload`, `RSE`, `prodBeta`) for many steps: every comparison with it is
  false, so the law takes a wrong branch and returns a finite, wrong force. A finite output is not
  evidence of a finite history. Reference data recorded from such a run is wrong too: check it.
- **Where:** `beta_i = (E_i/(E_t - sum E_j))^C` in `Bilin::setTrialStrain`. The capacity left is
  positive; `E_i` is slightly negative, by round-off on an elastic reversal or because the half cycle
  gives back elastic energy stored before `Enrgc` was last reset. Two rarer causes: a residual ratio
  of exactly 1 with an odd integer `Cs`, and zero hardening met at zero force.
- **The refusal is not seen everywhere:** `setTrialStrain` now returns -1 for a non-finite trial, but
  `LadrunoIMKHinge.h` and the `setStrain` tester command ignore the code. `zeroLength` honours it.
- **Same `pow`, not fixed (#1420):** `Bilin02`, `ModIMKPeakOriented`, `ModIMKPeakOriented02`,
  `ModIMKPinching`, `ModIMKPinching02`; and betaK of `IMKBilin`, `IMKPeakOriented`, `IMKPinching`,
  whose `betaK < 0 ? 0` test does not catch a NaN. With `Ck` = 1.7 those last three reach NaN on 35
  to 40 of 40 such walks, so moving a law from `Bilin` to `IMKBilin` does not avoid it.
- **Workaround/status:** **fixed** in `Bilin` by WP-1419. Elsewhere, use integer exponents. Gate:
  `tests/test_bilin_nan_energy_ratio.py`.
