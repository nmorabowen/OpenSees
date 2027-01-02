---
wp: WP-1791
title: "The 2-D thermal beams dropped a partial or trapezoidal uniform load, with analyze 0"
date: 2027-01-01
---
### `forceBeamColumnThermal` or `dispBeamColumnThermal` in 2-D: the member carries nothing under a partial load

- **Bites:** `eleLoad ... -beamUniform` with `aOverL`, `bOverL` or end intensities, and `-beamUniformMoment` in Python. The
  load adds nothing to reactions and displacements, `eleLoad` and `analyze` report success, and the only sign is "load type
  unknown" in stderr. Full uniform and point loads were carried, so a fire run could lose part of its gravity load.
  `LadrunoMembrane` refused these two elements as frames in 2-D.
- **Why:** they are copies of `forceBeamColumn` and `dispBeamColumn` from before those learned the two loads. In 2-D
  `eleLoad` does not ask `LadrunoElementLoadSupport` whether the element knows the load, as it does in 3-D.
- **Fix:** both elements carry the two loads, with the formulas of `forceBeamColumn` and `dispBeamColumn`. Without heat and with
  the same section they give the same numbers, bit for bit; `Steel01Thermal` fibres against `Steel01` agree to round-off.
  Sensitivity (DDM) to the parameters of a partial load works in `forceBeamColumnThermal`; `dispBeamColumnThermal` has none for
  any member load, and says so.
- **Still lost by both, as by `forceBeamColumn` and `dispBeamColumn`, with `analyze` 0:** `-beamTemp` (only
  `elasticBeamColumn` knows it; the thermal beams want `-beamThermal`), and every mechanical member load inside a classic Tcl
  `pattern Fire`. Put gravity in a `pattern Plain`. The other 2-D beams in `noBeam2dPartial[]` still drop a partial load.
- **`-beamUniformMoment` is still lost in two more places, with `analyze` 0:** in classic Tcl it has no effect on any beam, and no
  message says so, because that `eleLoad` does not know the option; use Python. In 3-D `forceBeamColumn`, `dispBeamColumn` and both
  thermal beams drop it, with only a line in stderr. So do `elasticBeamColumn` in 3-D and
  `forceBeamColumnCBDI` in 2-D and 3-D; `LadrunoForceBeamColumn` in 3-D drops it without even that line.
- **Rule:** an element made as a copy of another does not get its later loads. Compare the `LOAD_TAG_` branches of the two.
