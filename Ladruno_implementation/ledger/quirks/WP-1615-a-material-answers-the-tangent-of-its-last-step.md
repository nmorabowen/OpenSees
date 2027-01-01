---
wp: WP-1615
title: "after updateParameter a material answers the tangent of its last step"
pr: "TBD"
date: 2026-12-28
status: "fixed in MPM"
---
### After `updateParameter` a material still answers the tangent of its last step

- **Symptom.** A number made from `getTangent()` right after an update (a critical time step, a preconditioner) has the old
  stiffness. The explicit MPM route S let a run go at 3 times its limit, with return code 0.
- **Why.** An update changes the parameters; the tangent changes at the next strain. No material tells its element.
- **`getInitialTangent()` is not safe either.** LadrunoSANISAND keeps its elastic tangent in a member, and an update left it
  old until the next step. With IntScheme 1 also the two moduli from the last commit are old, so that the first step after
  the update runs with the old stiffness and answers an old tangent again (both repaired here). LadrunoHS in stage 0 is linear
  elastic with its own Poisson ratio, which `getInitialTangent()` does not know, and in stage 1 it answers at least the
  stiffness at p_ref: use `ladrunoElasticTangentNow()`. The difference in the step limit is 1.10 (phi 38) to 1.48 (phi 20)
  in stage 0, and up to 7 under a small stress in stage 1.
- **An equal elastic tangent does not mean an equal stiffness.** With LadrunoHS c, m, phi and E50 do not show in
  `getInitialTangent()` under a small stress, nor Eur beside a larger G0. Compare the parameters of the law.
- **Where the elastic tangent is a member, do not compute it anew at the present stress.** Right after a stage change that
  stress may be zero while the member still has the value of stage 0: an update to the same value then raised the limit
  ten times. Multiply by the moduli after over those before the update.
- **For a test.** Ask for the limit of the second step too, and for a ratio below 1 at a point that yields: an update that is
  never forgotten passes every test that compares two elastic limits. In a pure MPM model `restore` makes the model
  anew; only with an FE node in it does the live host receive, so a test of a restore in place needs one.
