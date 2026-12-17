---
wp: WP-286
title: "SAS-ME at TolR 1e-4 is unstable in the asymmetric lateral mode at axisymmetric states, and its FD oracle must keep the decision record"
date: 2026-12-10
status: "open"
---
### The SAS-ME update is piecewise smooth, and at TolR 1e-4 one of its derivative directions is not the material's
- **Bites:** anyone checking a tangent of `LadrunoSANISAND` IntScheme 129 (SAS-ME) by finite
  differences, and anyone reading a Newton plateau on a SAS-ME deck at the adopted `TolR 1e-4`.
- **Piecewise smooth:** the drift correction fires when `|f| > TolF` after a substep, and an FD
  step of `h` moves `f` by about `G·h`, so for `h·|Δε| ~ TolF / G` the `+h` and `−h` replays take
  different branches (drift / no drift, one more or one fewer substep, a re-seat or not). A
  central difference across such a switch is garbage, not a tangent. **Do:** record the decision
  sequence of the base update (substep accept/reject codes, re-seats, H-floor and soft-cap hits,
  drift kind, predictor path) and keep a column only when both replays reproduce it; try several
  `h` (1e-6, 1e-7, 1e-8 of `|Δε|`) and Richardson-extrapolate, `(9·D(h/3) − D(h)) / 8`; plain
  central FD leaves O(h²) truncation of ~2.5e-5 relative on cyclic states. The step-size
  controller is part of the map: freezing it (`freezeStepSize`) is a different function and
  misses the FD by up to 0.3 relative.
- **The asymmetric mode:** at axisymmetric compression states (`σ_yy = σ_zz`), the derivative
  of the update along the antisymmetric lateral strain `ε_yy − ε_zz` is about −1e10 at TolR 1e-4
  (steps 3–10 of a drained triaxial), where it is about +1.4e4 at TolR 1e-6 and 1e-8. The FD
  agrees with the dual: the executed map really has that slope. Likely mechanism: the explicit
  substeps integrate a stiff alpha-relaxation mode under the H floor (`h = b0 / eps`) that the
  alpha-aware error estimate does not see, so the step-size controller accepts substeps for which
  the mode is unstable. The dual tangent is the derivative of what ran; above the conditioning
  cap (`3·||Ce||`) the material hands out the continuum tangent instead. **Do:** treat a SAS-ME
  Newton plateau at TolR 1e-4 as integration noise first; TolR 1e-6 removes the mode. Findings
  table: the side-session notes `sasme_dual_wp286_finding_2026-12-10.md`.
- **A re-seat-lanes mutant is equivalent on these paths:** alpha_in re-seats at the first
  substep (`Tt = 0`), copying the COMMITTED alpha, whose derivative is zero; under the H floor
  `h = b0 / eps` does not read alpha_in at all. Dropping a re-seat's lanes changes no bit of the
  tangent (tried at the step start, stage 1 and the substep end, with and without the floor), so
  the oracle (`tests/test_wp286_sasme_dual_cpp.py`) has no such mutant.
