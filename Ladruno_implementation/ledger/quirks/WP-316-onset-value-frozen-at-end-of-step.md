---
wp: WP-316
title: "A history value frozen at an event (crack onset) must be evaluated at the event, not at the end of the step that contains it"
date: 2026-12-23
status: "fixed-by WP-316 (membrane plane)"
pr: "#1431"
---
### A history value frozen at an event (crack onset) must be evaluated at the event, not at the end of the step that contains it

- **Bites:** any irreversible latch that stores a stress or a strain "at onset": the tension-stiffening
  onset scale `tsScale` of the RC kernel, crack normals, reference openings.
- **Seen:** PV19 panel, `-crackGate damage -crackedNu 0`: peak shear 3.55 / 3.88 / 4.08 MPa with 100 /
  200 / 400 steps. `tsScale` was 0.24 at 100 steps and 1 at 400, and it stays for the rest of the run.
- **Why:** the scale is q/sigma_ts, and q was read after the softening of the same step. The coarser the
  step, the further q had dropped. The run converges at every step, so nothing reports it.
- **Fix:** find the fraction of the strain increment at which the event happens and evaluate the map
  itself there. Do not rescale the end-of-step stress: a first version did, and it was wrong by up to
  49 % with axial compression held before the shear (the path is not proportional), put the tensile
  damage factor on the compressive part, and under IMPL-EX returned ~ft at any positive strain, because
  the extrapolated threshold is not reached by the trial strain.
- **Tangent:** a value read at the event depends on the trial strain on that step. A tangent that takes it
  as constant can have the wrong sign there (K_xx < 0 against ~E), and Newton then cycles around a root at
  every step size. Give the exact derivative, or leave the term out on that step.
- **Test:** an oracle that bisects the step with the feature off, one step against a thousand on a
  non-proportional path, and a step that ends at the event (no jump).
- **Not changed:** the `spatial` plane and the BeamFiber view still use the end of the step, and there
  an unset scale still pins a compressive q to zero.
