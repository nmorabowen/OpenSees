---
wp: WP-1788
title: "DDM of a density: wrong with alphaM and a stiffness term of Rayleigh damping, and with UniformExcitation -fact"
date: 2027-01-02
pr: "#1815"
status: "fixed-by WP-1788"
---
### `sensNodeDisp` of a density or a mass is a few to 30 % off, and every `analyze` returns 0

- **Repaired, alphaM with a stiffness term:** `rayleigh` with `alphaM` and any of `betaK`, `betaK0`, `betaKc`, even
  1e-12. `Element::getDampSensitivity` added `alphaM dM/dh` into a matrix of the class-wide pool, and the base
  `get*StiffSensitivity` zero and return that same matrix. Measured: 6 to 28 % with `bbarBrickWithSensitivity`, 5 % with a
  `Truss -doRayleigh`. The beams were hit in the same way (`dispBeamColumn`, `forceBeamColumn`, the Ladruno beams).
- **Repaired, the other side of it:** `Truss`, `Truss2`, `TrussSection` and `zeroLength` have no Rayleigh damping without
  `-doRayleigh`, but their `getDampSensitivity` was the one of `Element`. With `alphaM` alone a truss was 5 % off; with a
  stiffness term too, the first fault hid it. An element whose `getDamp` leaves Rayleigh out must say so in
  `getDampSensitivity` too.
- **Repaired, `UniformExcitation -fact`:** the factor was not in `applyLoadSensitivity` (7 to 9 % off at 1.7), nor were the
  translations of a rotation about an axis.
- **The rule:** a routine that returns a matrix of the pool (`theMatrices[index]`) must not add into that matrix while it
  calls another one that may return it.
- **Old results:** only sensitivities are affected. The response of a run never was.

#### Still open

- **The mass of an element under a ground motion.** `addInertiaLoadSensitivityToUnbalance` is missing in
  `dispBeamColumn`, `forceBeamColumn`, the Ladruno beams and `LadrunoUP`, and the base class drops the term without a
  message. `Truss`, `Truss2` and `TrussSection` have it with the wrong sign, and keep only the last pattern. The size
  depends on the model: 56 % for one bar, 290 % in a net of four bars, 53 % in a frame of `dispBeamColumn` or
  `forceBeamColumn`. `bbarBrickWithSensitivity` is right.
- **The mass of a node with `alphaM`.** `Node::getDampSensitivity` returns 0: 12 % off under a nodal load, 31 % under a
  ground motion (two masses on springs).
- **Any transient sensitivity after `loadConst`.** `LoadPattern::applyLoadSensitivity` puts the whole held nodal load on
  the right-hand side as if it were a derivative. Gravity, `loadConst` and then a dynamic run on one truss: the error of
  `dU/dE` is 81 to 98 times its largest right value, for any parameter and without a message. Under a held ground motion
  the sensitivity goes on with the time (87 % off in one run). Static `LoadControl` is right.
- **`E` or `nu` with `betaK`, `betaK0` or `betaKc`.** Most elements have no derivative of the stiffness. The program says
  so once per process.
- **`TrussSection -cMass`.** Its density sensitivity is 50 % off, because the derivative of the lumped mass is used.
- **`MultiSupport`** has no load sensitivity (read in the source, not run).
