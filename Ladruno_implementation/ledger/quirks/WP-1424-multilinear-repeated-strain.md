---
wp: WP-1424
title: "MultiLinear goes wrong after a held load or a failed step"
pr: "#1425"
date: 2026-12-21
status: "fixed-by WP-1424"
---
### `MultiLinear` goes wrong after a held load: a repeated strain moves its bounds twice

- **Bites:** p-y, t-z and any other spring on `MultiLinear`, in upstream and in every fork build before
  WP-1424. (1) A step that repeats the strain after a **positive** yield: a held load, a stage in which the
  spring does not move, `LoadControl 0`. (2) A failed step whose trial was past yield, followed by a step in
  which the spring does not move: this one needs no earlier yield and acts on either side.
- **How it looks:** the held step itself is right. The next one loads on along the first slope instead of
  the curve, so the force climbs past the capacity (up to 17 times it in random histories), with no message.
  The error is one-sided: the same model loaded the other way is right.
- **Where:** `setTrialStrain` returned early with `tSlope` as the last yielding trial left it, and
  `commitState` moves the bounds whenever `tSlope != 0`. `revertToLastCommit` did not restore it.
- **How to tell whether a stored run is affected:** a strain that repeats to less than `DBL_EPSILON`
  (absolute) in a spring that has yielded in the positive direction, or right after a failed step. Without
  either, the results are right to the bit. A force above the last point's extrapolation is proof.
- **The pattern to look for elsewhere:** an early return in `setTrialStrain` beside a `commitState` that
  moves the history from trial members, instead of copying trial to committed. Of 20 uniaxial laws run with
  and without held steps on `5444bed77`, only this one is corrupted by them. `PySimple1` and `QzSimple1` also
  answer differently after a step near `y50` or larger, for the opposite reason: their local iteration ran
  out on the step and returned 0, and the held step finishes it. Not fixed here.
- **Workaround/status:** **fixed** by WP-1424. On an older build, do not hold a load on these springs.
  Gate: `tests/test_multilinear_repeated_strain.py`.
