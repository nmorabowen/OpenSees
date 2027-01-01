---
wp: WP-1646
date: 2026-12-31
pr: "#1678"
title: "An element whose getDamp() is right and whose residual lacks C v damps only under algorithm Linear; a converged or an explicit run has no damping at all"
---
### An element with a right `getDamp()` still does not damp: `C v` must be in `getResistingForceIncInertia()`
- **Bites:** a dashpot or an absorbing boundary that does nothing. `LysmerTriangle` kept the full reflection under
  Newton and under every explicit integrator, and took out about half the energy under `algorithm Linear`, which
  looked like a weak dashpot instead of a missing one.
- **Why:** for an element, every integrator of the fork takes the damping force from `getResistingForceIncInertia()`.
  `getDamp()` goes into the tangent only, and a converged Newton run does not depend on the tangent. The calls that
  take `C v` from `getDamp()` (`addD_Force`) are for nodes and for sensitivities.
- **Use the trial velocity** (`getTrialVel()`): `CentralDifference` passes its history through it, so the committed
  velocity gives a wrong motion there.
- **Explicit runs:** a dashpot that works shrinks the stable step, and `criticalTimeStep` does not know it (#946). At
  the base of a column of 1 m bricks with `LysmerTriangle` the limit falls to 0.71 of the undamped one with
  `CentralDifferenceLadruno` and `ExplicitDifference`, and to 0.45 with `ExplicitBathe`.
- **How to test a dashpot:** one element under a rigid mass M with an initial velocity must follow `exp(-c t / M)`. Run it
  converged and run it explicit. `HHT_TP` gives a wrong motion from an initial velocity with any dashpot, so use a
  constant input there.
