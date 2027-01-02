---
wp: WP-1615
title: "the tangent that a material answers is the one of its last step: no step limit"
pr: "#1771"
date: 2027-01-01
status: "fixed in MPM"
---
### The tangent that a material answers is the one of its last step: no step limit

- **Symptom.** An explicit run whose step limit is made from `getTangent()` is unstable below that limit, with return code 0.
  The MPM route S ran a soil with small strain at 3.3 times its limit as soon as something moved.
- **Why.** Soil that yields answers a soft tangent. When the strain turns, the next step has the elastic one, and with
  LadrunoHS `-smallStrain` that is the larger G0. No material tells its element that its stiffness changes: not by a load that raises the stress,
  not by `updateParameter`, not by a stage walk. Take the elastic stiffness at the committed stress, and compare it in every step.
- **`getInitialTangent()` is not that stiffness for every law.** It is right for ElasticIsotropic and LadrunoJ2.
  - LadrunoSANISAND: a member that the last update wrote. After the walk to stage 1 it is still the one of stage 0.
  - DruckerPrager: in stage 1 the first update takes K and G from the stress and keeps them, so it is old between the walk and that update.
  - LadrunoHS: in stage 1 not below the value at p_ref; in stage 0 without the Poisson ratio of K0nc that its stresses have
    (limit 1.10 times too long with phi 38, 1.48 with phi 20).

  Each of the three has `ladrunoElasticModuliNow(K, G)` for it. A law that the MPM host admits later needs one too, or a line that
  says that `getInitialTangent()` is right (`LadrunoMPMPattern::elasticNow`).
- **When to make the limit anew.** No eigenvalue grows more than the largest ratio r of K and G does, so the old limit over √r is safe.
  A new limit whenever a modulus rose by 10 % is too often: under a small stress a few soft particles do that in almost every step
  (16 % of the steps in one deck, 1 % with the √r rule).
- **LadrunoSANISAND after `updateParameter`.** With IntScheme 1, the default, the first step after an update of G0, nu or the void
  ratio still had the old stiffness, in finite elements too: the two moduli from the last commit are members. Repaired here.
- **For a test.** A limit that is compared with another output of the same function passes with the wrong stiffness. Compare
  with a pencil that is made by hand, and the result with a run of a tenth of the step.
- **LadrunoSANISAND with IntScheme 1 or 2: single particles jump (#1785).** The two schemes re-seat alpha_in once per step, by a test on
  the trial stress, and often miss the reversal. Then h = b0/((alpha - alpha_in):n) is huge or negative, and a change of 1e-15 of the
  weight moves single particles of a shaken layer by about 1 mm in 8. The same layer with LadrunoHS or elastic soil repeats to 1e-11 mm. Part of
  the difference between two step sizes is a true effect of the step. So do not judge a time step by the worst particle or by the largest speed of
  one particle: with the first start of this layer an unstable run with 1.9 times the step had a largest speed of only 1.07 and 1.16 times
  that of the finer run, and an rms speed of 1.53 and 1.69 times. Compare the rms
  speed of all particles and the moves of 90 % of them. That no longer sees a fault in less than a tenth of the particles.
- **Change the stage of LadrunoSANISAND at a stress that sand can carry.** With a load sideways before the full weight some particles were in
  tension or outside the strength surface at `mpm stage` 1. The law then raises their M_c for the rest of the run (1.33 up to 381), with a WARNING.
  Bring in the weight first, then the stage, then the load sideways.
