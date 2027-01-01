---
wp: WP-1741
title: "A layer that carries nothing closes at any strain across: absolute stress tolerances in wrappers of a 3D law"
date: 2027-01-01
pr: "#PRNUM"
---
### A bent slab loses its whole reaction in one converged step, or a wall gives other forces in kN-mm than in N-mm

- **Bites (until WP-1741):** concrete laws whose tension strength ends at or near zero under
  `PlateFiber`, `PlaneStress` and `BeamFiber`, and with them `LayeredShell`. A cantilever strip
  of 200 mm with `ASDConcrete3D` straight in the section fell from 26 kN to 4e-5 kN at 0.7 mm,
  and the step converged. The right value is 26 to 33 kN up to 1.5 mm.
- **Why, 1 (#1741).** The loop for the strain across ended when the stress across was below an
  **absolute 1e-8**. Concrete that has lost its strength is below that at **any** strain across,
  and sooner in kN-mm, where 1e-8 is 1e-5 MPa. The loop took its first evaluation, at the strain
  of the trial before. In N and m 1e-8 is below round-off, and it always used all its passes.
- **Why, 2 (#1644).** With shear across the layer and a secant tangent the steps can be a million
  times too small. 21 passes, or 400, end anywhere, and a small step proves nothing. The loop
  then returned success.
- **Rule for such loops:** end by the size of the **step**, and by the stress only as a part of
  the elastic tangent. Where Newton does not close, enclose the answer and bisect. Start from the
  **last commit**: a start from the last trial makes the result depend on the trials before, and
  after one wild trial it is far off. That start needs a search without a small limit of passes;
  with 21 passes it is worse than the other one.
- **Keep the strain that the stress was computed at,** not that strain plus the last correction.
  A restored model asks each layer once more, and with the correction added the stresses of a
  cracked wall came back off by 3e-10 (`test_wp1499_asdshell_state.py` allows 1e-12).
- **An exact tangent can throw the strain to 1e17,** where round-off makes the stress across
  exactly zero. Nothing farther than a strain of 1 from the last commit may count as closed.
- **`ASDConcrete3D` has a switch at zero.** A principal stress above 1e-6 of the smallest stress step
  in its table counts as tension, below it does not. In biaxial compression a stress across of
  1e-6 MPa instead of 1e-8 MPa in one step moved the next one by 0.37 MPa. So a wrapper has to
  close the layer well below that.
- **What changes for a model:** slabs with such a law now crack step by step, which takes more
  iterations, and a step may be refused where it used to converge to nothing.
- **Still open:** `BeamFiberMaterial2d`, `BeamFiberMaterial2dPS` and `PlateFiberMaterialThermal`
  have the old loop. `BeamFiberMaterial` has no search, only more passes.
