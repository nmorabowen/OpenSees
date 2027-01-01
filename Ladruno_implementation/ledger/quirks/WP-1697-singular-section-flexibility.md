---
wp: WP-1697
title: "getSectionFlexibility returns the stiffness of a section on its plateau"
pr: "#1724"
date: 2027-01-01
---
### `getSectionFlexibility()` of a section on its plateau returns the stiffness, and says nothing

- **Bites:** force-based elements with perfectly plastic fibres (`ElasticPP`, `Steel01` with b = 0), or a cracked
  section with yielded bars. A steel cantilever pushed to 4 % drift carried 1.156 of its plastic moment by
  statics, with 1.000 in the section and `analyze` 0. Small steps do not help.
- **Why:** `SectionForceDeformation::getSectionFlexibility` ignores the error of `Matrix::Invert`. That returns
  early when the matrix is singular, and has copied the stiffness into the result by then. With `ks = 0` the
  flexibility is 0: the element takes the section for a rigid one, and any energy with `fs` is 0. Close to
  singular, the result is noise.
- **Fix (`ForceBeamColumn2d/3d`):** `ladrunoSectionFlexibility` checks `ks fs = 1` on the diagonal. Where that
  fails it inverts `ks + 1e-6 ks0`. Only the iteration uses it, the section forces stay as they are. The element
  then finds the curvature on the plateau, and a pushover ends on the plastic moment.
  The DDM functions of the two elements use it too: the gradient at a full hinge came out as 0 before.
- **Components without any stiffness** (an `Elastic` of E = 0 for `T`, `My` or `Vz`) have a zero row in `ks0` too.
  The helper sets them apart and gives them 1e14, as `SectionAggregator` does; the others get the value they have
  without them.
- **Open:** in 3-D the element itself uses `Vz` and `T`. With E = 0 for `Vz` the flexibility of that plane is
  singular within round-off, and a right run can stop openly at any step, by chance. With E = 0 for `T` one of 360
  models needed 526 iterations instead of 16. Give the component about 1e-6 of a real stiffness instead of 0.
- **Bound on the reference:** the energy of the section forces grows without limit with the curvature. At
  rotations of 1e14, which `KrylovNewton` reaches beyond the plastic moment, 1e-8 of it hides any unbalance. So
  it counts no more than a strain of 1 or a curvature of 10 rad over the element.
- **Not fixed:** every other user of `getSectionFlexibility()`, `LadrunoForceBeamColumn` among them (the same
  1.156).
- **Rule:** check what an inverse returns. A force check weighted with a stiffness or flexibility is blind where
  that is zero.
