---
wp: WP-317
title: "A hinge law that loses its reload point returns a moment many times its strength, with a success code"
pr: "#PRNUM"
date: 2026-12-23
status: "fixed-by WP-317"
---
### `Bilin`, `ModIMKPeakOriented` and `Hysteretic` can return a moment many times the strength, and say they succeeded

- **Bites:** a hinge that turns back after losing strength, at some step counts and not at others. `Bilin` with
  `Ke` 1e5, `My` 600, `As` 0.02, θp 0.03, θpc 0.1, residual 0.3, θu 0.4 and no deterioration, taken to
  0.146, −0.113 and 0.058, gave **10,944 for a strength of 660** at 50 steps a leg, 10,818, 10,729 and 10,852 at 49,
  51 and 52, and the right moment at 20, 100, 200 and 1000. `setTrialStrain` returned 0.
- **Rare, and small steps do not cure it.** Of 2,000 random hinges with deterioration, 81, 56, 45, 41
  and 40 passed their strength at 10, 20, 50, 100 and 300 steps a leg.
- **Where:** after a reversal the law looks for the point where the elastic line meets the envelope of the other
  side. `Bilin` could use one from an older leg, or miss that there was none, and then followed the elastic
  line as far as the rotation went. `ModIMKPeakOriented` kept an old zero crossing when a side without strength
  reversed at exactly zero force. `Hysteretic` with `damfc2 > 0` moved its reload point back when a step across a yield
  plateau made the energy negative.
- **Workaround/status:** **fixed** by WP-317. On an older build, look for |M| above the capping moment
  `My + As·Ke·θp` in every hinge history. A run without one was not hit by the overstrength, but a reversal could also
  drop the moment to zero early, and that leaves no such trace.
- **The common form is smaller.** A `Bilin` hinge with stiffness deterioration that turned back on the step after its moment
  changed sign went from about 0 to nearly its full strength (−0.87 to 634.86 for a strength of 660), at any step size.
- **Changes results:** `Bilin` hinges that turn back at zero force or right after the moment changed sign, without hardening
  across zero, or on the cap line with the other side's hardening line behind them; pulses that return to exactly zero;
  `ModIMKPeakOriented` hinges that reverse at exactly zero force, keep an old zero crossing ahead of the force or overspend
  the stiffness capacity; and `Hysteretic` with `damfc2 > 0` and a negative energy, which strong hardening reaches at
  any step size. A corrected reload point also enters the
  energy of the stiffness deterioration, so later moments of a deteriorating hinge can move in the seventh digit (the
  control of `tests/test_bilin_nan_energy_ratio.py`, re-recorded, says why). No other class of step was seen to change.
- **Left as it was:** with `LamdaD` other than `LamdaS`, 0.6 to 1.5 % of random `Bilin` hinges still pass their strength, at any
  step size and with a success code (more did before); with equal lambdas none did. Check |M| in those runs. `envHitsZero` can still end a `Bilin` strength for good on a coarse step across zero (about 2 % of
  random hinges at 10 steps a leg). `Bilin` with a hardening line steeper than its spent unloading stiffness, and
  `ModIMKPeakOriented` with a negative half-cycle energy and an integer `C`, can still pass their strength. The mirror
  differences of #1362 and #1363 remain. `BraceMaterial`, `Trilinwp2`, `Trilinwpd` and `LimitStateMaterial` carry
  the damage formula of `Hysteretic` without this guard (read, not run).
