---
wp: WP-314
title: "RC PlateFiber: the sigma_33 secant loop is only linear under transverse shear, and its gate could not see it"
date: 2026-12-21
status: "fixed-by WP-314"
pr: "#1411"
---
### LadrunoRCConcrete shell: `sigma_33 condensation did not converge (|s33|=1.309e-10)` on a cracked, sheared layer

- **Bites:** a layered shell of LadrunoRCConcrete with transverse shear in cracked layers, in every
  tangent mode. The trial is refused a hair above the tolerance and the step fails.
- **Seen (#1410):** one ASDShellQ4 cracked to exx = 1e-3, then gxz ramped to 1e-3: step 35 of 40
  refused, EAS on or off, default or `-dualTangent`.
- **Why:** without transverse shear eps_33 is a principal strain, so sigma_33 is a positive factor times
  an affine function of eps_33 and one secant step lands on the root. With transverse shear the factor
  rotates, the secant leaves that out, and the loop is a fixed-point iteration whose rate can be close
  to 1. Twenty-five steps are then not enough, although the iteration does converge.
- **Fix (WP-314):** `condenseSigma33Rescue`, run only where the loop fails: a bracket from the committed
  eps_33, then Illinois.
- **Three roots.** On a damaged point sigma_33(eps_33) can cross zero three times, all with a positive
  slope at the outer two. A bracket whose steps double jumps over the first pair and returns the far
  root (0.3 % of the rescues), a different state from the one the loop was heading to. Steps sized by the
  secant fall short of the first root and avoid it (3 of 65,000).
- **Rules:**
  - A gate for a condensed view must exercise EVERY strain the view carries. A sweep with the
    transverse shears at zero tests the one case where the solve is trivial.
  - A bracket finds *a* root. Check that it is the one the replaced iteration would have reached.
  - A slope can be negative (`-addonPlane spatial`): never clamp it to a tiny positive number, which
    turns the step into a jump out of the bracket. Fall back to the elastic one.
- **Still refused, correctly:** a jump of sigma_33 across zero (`-addonPlane spatial`, onset of the
  tension-stiffening floor). There is no state to return.
- **Not changed:** `LadrunoRCConcrete::condenseTangent` returns the uncondensed tangent, silently, when
  |d22| < 1e-300. Not reached in any sweep.
