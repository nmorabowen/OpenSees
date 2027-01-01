---
wp: WP-1674
title: "DDM leaves element loads to the element, and an element that does nothing gave a silent 0"
date: 2026-12-31
pr: "TBD"
---
### `sensNodeDisp` is 0 for a parameter of an element load

- **Bites:** a beam element without the derivative of its load. Until #1674 that was `elasticBeamColumn` and
  `dispBeamColumn` for every load and `forceBeamColumn` for a partial one, without a message.
- **Why:** `LoadPattern::applyLoadSensitivity` takes only nodal loads. The derivative of an element load has to come out of
  `Element::getResistingForceSensitivity`.
- **Fix (#1674):** the load tells its element when one of its parameters is active (`Element::ladrunoLoadSensitivity`,
  with the load factor). The element returns 0 when it covers the load; the default returns -1 and the load warns.
- **New element or new load parameter:** override that function, and call `ladrunoActivate(paramID)` at the end of the
  load's `activateParameter`. Without the call there is neither a derivative nor a warning.
- **Still without it, and they say so:** `LadrunoDispBeamColumn`, `LadrunoIMKBeam`, `timoshenkoBeamColumn`,
  `ElasticTimoshenkoBeam`, `mixedBeamColumn`, `dispBeamColumnNL` and the other beams that are not listed in the message.
- **`-beamUniform` and `-beamPoint` in 3-D** have no parameters over the full span; `parameter` prints an error.

#### The sensitivity of a force-based beam was right at load factor 1 only

- **Bites:** `computeReactionSensitivity` and `computeSectionForceSensitivity` took the load with a factor of 1.0. At load
  factor 2 the gradient was half the right one. Fixed in all nine copies (#1674).
- **3-D with a uniform `wz`:** the load itself was added to the gradient of every parameter, also of one that has nothing
  to do with the load (-1.2e-2 instead of -7.1e-5 in the probe). Fixed (#1674).

#### Nodal loads still leave the load factor out in a static analysis

- **Bites:** `sensNodeDisp` for a `loadAtNode` parameter under `LoadControl` is the derivative divided by the load factor.
  `LoadPattern::getExternalForceSensitivity` has no factor. Not touched by #1674: at load factor 1 it is right.

#### Other DDM faults seen while testing #1674, not repaired

- **The tangent of the model** solves for the sensitivity. In `PDelta` it is not the derivative of the forces, so every
  sensitivity carries that error, for nodal loads too (up to 8 % in a 3-D frame). In 3-D `Corotational` the rotations
  depend on the iterations: their sensitivities were off by up to 1 %, the translations agree.
- **`DisplacementControl`:** `sensNodeDisp` does not agree with differences, for nodal loads either. The controlled
  displacement gets a sensitivity other than 0.
- **`forceBeamColumnCBDI` in 3-D:** its DDM is a copy of the 2-D one, with vectors of 3 entries where the 3-D
  transformation reads 6. A load in local z still disturbs the gradients of other parameters. In 2-D its response leaves
  `wx` out, so the sensitivity to `wx` is not that of the response.
- **Node coordinates:** `dispBeamColumn` in 2-D leaves out how the fixed-end forces change with the length. In 3-D the
  beams tried gave 0. Right for `forceBeamColumn` and `LadrunoForceBeamColumn` in 2-D.
- **`parameter ... elementLoad <ele>`** reaches only the first load on that element in the pattern.
- **`sensSectionForce` in Python** returns as many values as the section has, from the asked one on, and so reads past the
  end for any but the first. Only the first value returned is the answer.

#### An integration point makes the gradient one-sided

- **Bites:** `x` of a point load, `aOverL` or `bOverL` exactly on an integration point of a force-based beam. The
  response has a kink there, so the DDM and a central difference disagree. Move the load or the difference off the point.
- `aOverL == bOverL`: the load carries nothing, but its derivative with respect to an end is that of a load that grows.
