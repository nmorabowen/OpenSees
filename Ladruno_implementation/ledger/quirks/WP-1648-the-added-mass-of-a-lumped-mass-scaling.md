---
wp: WP-1648
pr: "TBD"
title: "A lumped mass scaling is not the only one that writes a node mass"
date: 2026-12-28
status: "open"
---
### Negative, missing or doubled node masses after `restore`, `mass` or a new node with `CentralDifferenceSMS` or `ExplicitBatheSMS`

- **Bites:** `CentralDifferenceSMS`, `ExplicitBatheSMS`, `ExplicitBatheLNVDSMS` and `ExplicitBathe -sms` without `-consistent`,
  in builds before WP-1648. All of it with return code 0. A chain of trusses, node mass 0.05, 3.45 with the added part (the
  body: a frame of bars, 0.5 and 4.18):

| What the script does | Before | Right |
|---|---|---|
| `save` before the first step, run, `restore`, run | displacement 1.6e69 | 0.038 |
| the same, then `wipeAnalysis` or another integrator | node mass -3.35 | 0.05 |
| `save` in mid run, `restore` under a new analysis or in a new process | mass 6.85 in the run, displacement 0.0254 | 3.45, 0.0080 |
| `eigen` after that `restore` | the first eigenvalue is 0.162 of the right one | |
| `mass 3 0.1` in the run | 0.1 in the run, -3.3 at the end | 3.5, 0.1 |
| node 3 removed and made again with mass 0.07 | -3.33 at the end | 0.07 |
| `analysis Static` after the run, then `wipeAnalysis` | 3.45 stays, and 6.85 in the next run with mass scaling | 0.05, 3.45 |
| the same with a consistent variant, then `wipe` and a model without mass scaling | its energy table has a column `KE_ms`, and `KE_ele` 0.0192 | no column, 0.0106 |
| a `LadrunoRigidBody` of four nodes made in the run, and removed | the body has mass 16.7; 4.18 at a node at the end | 2.0; 0.5 |

- **Why:** the integrator added mass to the nodes at its set-up and subtracted the same amount at the next one, whatever the
  node had by then. And `save` wrote the added part into the database, which does not say what was added. `analysis Static`
  deletes the transient analysis but not its integrator, and nobody deletes that one later.
- **Now:** the integrator keeps the mass that it found and the one that it wrote, for each direction of each node, and puts the
  first one back only where the direction has the second one, bit for bit. Any other mass stays, and is the bare mass of the next
  set-up; `updateParameter` of `parameter 1 node 3 mass 3` changes one direction, and the others keep their added part. A database
  holds the bare masses. After a restore that keeps the analysis every node of the last set-up gets its added part again, on the
  bare mass that the save has. `wipeAnalysis` and `wipe` end the mass scaling in every case, also a consistent one;
  `analysis Static` alone keeps it, because `analysis Transient` takes the same integrator again.
- **`nodeMass` and `eigen` see the added mass** while the integrator lives, also after a restore that keeps the analysis: until the
  next step the added part is the one of the last set-up (before: the bare mass, for a save from before the first step). For the
  eigenvalues of the model give `wipeAnalysis` before `eigen`; without it the first one is 0.162 of the right one.
- **`mass` or `updateParameter` of a node mass in the run: give `domainChange` right after it, always.** Without it the run keeps
  the old masses at best, and `nodeMass` shows the new bare one. Before the first step after `integrator` or after the first
  `eigen`, or with `-noMassCache` of `ExplicitBathe`, the run takes the new mass without the added part and can blow up: 2e48 for
  0.0076 with `CentralDifferenceSMS`, return code 0.
- **A database that an older build wrote in mid run** has the added mass in it. With the analysis kept it is right where the run
  that is there has the same masses and the same added mass (compared to 1e-12, relative). Under a new analysis (also after `wipe`
  or in a new process), or with other masses, the added part of the file counts as mass of the model and the new one comes on top:
  6.85 for 3.45, displacement 0.0254 for 0.0080. Nothing can tell the two apart: write the save again, or give `mass` for every
  node after the `restore` and before the analysis (then 0.0080, exact).
- **The price of that:** a restore that keeps the analysis takes a mass equal to the scaled one of the last set-up, in the same
  direction, for the scaled one, also where it is a bare mass by chance. A node without mass that has 3.4 with the added part, then
  `mass 3 3.4` in the run, `domainChange`, `save` and `restore` before the next step: 3.4 for 6.8 in the run and 0 for 3.4 at the
  end. Without the `restore` it goes wrong only when the number is the same in every bit, as with an added part of exactly 3 and
  `mass 3 3`: 3 for 6 in the run and 0 for 3 at the end. A `dtTarget` that differs in the sixth digit avoids both.
- **A script that reads a node mass in the run, changes it and writes it back** gives the added part to the model, in the
  directions that have one: `mass 3 [expr [nodeMass 3 1] + 0.1]` has 6.95 for 3.55 in the run and 3.55 for 0.15 at the end (right
  before WP-1648). Give the bare mass: `mass 3 0.15`. A direction that it writes back unchanged is right, as the first two of
  `mass 3 [nodeMass 3 1] [nodeMass 3 2] 0.03`. Not so in classic Tcl for a mass below 1e-4 (N, mm, t): `nodeMass` prints 20
  decimals there, so the last digits are lost, and the added part is in the model twice. Use `updateParameter` for one direction.
- **For code that writes a node mass:** `MassScalingEnergyRegistry::instance().nodalMass(theDomain)` gives the added mass of this
  Domain or 0; `hide()` before and `show()` after, as in `FE_Datastore::commitState`, `RemoveRecorder::updateNodalMasses` and
  `LadrunoRigidBody`.
