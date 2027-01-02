---
wp: WP-1746
title: "J2Plasticity was elastic for steel in Pa: a loop that starts from resid = 1.0 and compares it with a tolerance in units of stress"
date: 2027-01-02
pr: "#1796"
---
### A law can be right in MPa and elastic in Pa: a fixed first residual against a tolerance that scales with the stress

- **Bites (until WP-1746):** `J2Plasticity` in every view, with a yield stress above 1e8 in model units. A cube of
  420 MPa steel in N and m carried 9.5 times its strength at a strain of 2 %. Every step converged and nothing was
  printed. With 99 MPa the same model was right.
- **Why:** `resid = 1.0; while (fabs(resid) > 1e-8*sigma_0)`. From 1e8 on the loop does not run once, so the plastic
  multiplier stays 0. `J2PlasticityThermal` has the same loop, and the modulus of steel in Pa written in it, so its
  users could not avoid it.
- **Its counterpart is a fixed tolerance:** `J2PlateFiber` closes the stress across the layer to 1e-8 in any unit. In Pa
  the round-off of that stress is larger, so two of three trials took all 26 passes and printed a warning. A tolerance
  times the yield stress would have moved the results in MPa. Comparing the **correction** with the round-off of the
  strains has no unit. In N-mm it changes no bit while the yield stress is
  positive, and in kPa no stress by more than 1e-12 of the yield stress.
  **Take the plastic strain into that round-off:** the first version took the total strain only, and back at zero strain
  the correction stalled at up to 339 times epsilon times the strain, but at 9 times with the plastic strain.
- **Also in `J2PlasticityThermal`:** `eta/dt` without a guard. `dt` is 0 after a commit, so the law gave nan to the first
  one who asked again, for example `reactions`, and the next step failed.
- **With `eta > 0` read the stress of the section or the material first** (both laws, before and after): `eleForce` and
  `reactions` ask the law again after the commit, and lose the viscous part: 1.55 and 1.05 times the yield stress for a
  step that had 1.71.
- **`J2PlasticityThermal` is for Pa only once a temperature is applied:** its hardening and the thermal force of the
  section come from a modulus of 2e11, whatever was given. The test here runs it cold.
- **Check for a law or an element:** run one model in Pa, kPa and MPa and compare stress over strength, for a strength on
  both sides of 1e8. `tests/test_wp1746_j2_units.py` does it for six views. In your own model: compare the largest
  stress with the yield stress before you believe a result.
