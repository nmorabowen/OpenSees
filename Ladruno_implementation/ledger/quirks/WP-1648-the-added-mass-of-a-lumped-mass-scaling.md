---
wp: WP-1648
pr: "TBD"
title: "A lumped mass scaling is not the only one that writes a node mass"
date: 2026-12-28
status: "open"
---
### Negative, missing or doubled node masses after `restore`, `mass` or a new node with `CentralDifferenceSMS` or `ExplicitBatheSMS`

- **Bites:** `CentralDifferenceSMS`, `ExplicitBatheSMS`, `ExplicitBatheLNVDSMS` and `ExplicitBathe -sms` without `-consistent`,
  in builds before WP-1648. All of it with return code 0. A chain of trusses, node mass 0.05, 3.45 with the added part:

| What the script does | Before | Right |
|---|---|---|
| `save` before the first step, run, `restore`, run | displacement 1.6e69 | 0.038 |
| the same, then `wipeAnalysis` or another integrator | node mass -3.35 | 0.05 |
| `save` in mid run, `restore` under a new analysis or in a new process | mass 6.85 in the run, displacement 0.0254 | 3.45, 0.0080 |
| `eigen` after that `restore` | the first eigenvalue is 0.162 of the right one | |
| `mass 3 0.1` in the run | 0.1 in the run, -3.3 at the end | 3.5, 0.1 |
| node 3 removed and made again with mass 0.07 | -3.33 at the end | 0.07 |

- **Why:** the integrator added mass to the nodes at its set-up and subtracted the same amount at the next one, whatever the
  node had by then. And `save` wrote the added part into the database, which does not say what was added.
- **Now:** the integrator keeps the mass that it found and the one that it wrote, and puts the first one back only where the
  node has the second one bit for bit. Any other mass is taken as the new bare mass. A database holds the bare masses.
- **A database that an older build wrote in mid run** has the added mass in it. A restore that keeps the analysis is right.
  Under a new analysis, after `wipe` or in a new process the added part is there twice, as before (6.85 for 3.45, displacement
  0.0254 for 0.0080). Nothing can tell it from a mass of the model: write the save again, or give `mass` for every node after
  the `restore` and before the analysis (then 0.0080, exact).
- **Who reads a node mass in the run, changes it and writes it back** gives the added part to the model. A script with
  `mass 3 [expr [nodeMass 3 1] + 0.1]` has 6.95 for 3.55 in the run and 3.55 for 0.15 at the end; `recorder Collapse ... -mass` has
  148.9 for 49.9 and 99.4 for 0.4 in one deck. Both were right before WP-1648. Give the bare mass: `mass 3 0.15`. For
  `recorder Collapse` with `-mass` there is no way around it with a lumped variant; the consistent ones do not touch the node mass.
- **For code that writes a node mass:** `MassScalingEnergyRegistry::instance().nodalMass(theDomain)` gives the added mass of this
  Domain or 0; `hide()` before and `show()` after, as in `FE_Datastore::commitState`.
- `nodeMass` answers the mass with the added part while the integrator lives, as before.
