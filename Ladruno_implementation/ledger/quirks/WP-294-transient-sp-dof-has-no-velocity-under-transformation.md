---
wp: WP-294
title: "Transient u-p under constraints Transformation (or Plain): a DOF moved by sp keeps velocity 0, so the storage row never sees the prescribed motion and a displacement-controlled undrained test drains"
pr: "#1281"
date: 2026-12-11
status: "open (documented and pinned by WP-294 G12; the framework is unchanged; follow-up #1392: a LadrunoUP warning or an option-gated incremental storage row)"
---
### Transient u-p under `constraints Transformation`: a DOF moved by `sp` keeps velocity 0, so a displacement-controlled "undrained" test drains with rc 0
- **Bites:** any element whose residual reads nodal VELOCITIES, run in a `Transient` analysis with
  a non-zero `sp` on a displacement DOF under `constraints Transformation` (or `Plain`). Every u-p
  element is one: the pore-pressure row integrates $Q^T\dot{\mathbf u}$ (brickUP, bbarBrickUP,
  SSPbrickUP, quadUP, LadrunoUP). A closed-drainage CIU with the top face prescribed (the obvious
  way to shear an undrained u-p specimen) then sees only the free nodes' motion. Measured (WP-294
  G12, LadrunoHS soft clay, total cell pressure 100 kPa, eps_a to 40 % in 4000 steps): brickUP
  under Transformation returns rc 0 at every step with eps_v = 37 % and u = -63 940 kPa at the end
  (Penalty: eps_v = 2.3e-5, u = +51.3 kPa, the isochoric row to 0.05 %); LadrunoUP follows the same
  wrong path until Newton fails (rc -3 after 3103 steps). Under `Plain` the non-zero `sp` is
  ignored (warning) and the top does not move at all.
- **Why:** the Transformation handler imposes an `sp` by writing the trial DISPLACEMENT of the node
  (`TransformationDOF_Group::enforceSPs`, `myNode->setTrialDisp(value, i)`); `SP_Constraint` carries
  no velocity or acceleration. The prescribed DOF has no equation (`loc < 0`), and the integrator
  sets velocities through `DOF_Group::setNodeVel`, which writes only `loc >= 0` entries
  (`SRC/analysis/dof_grp/DOF_Group.cpp`, `setNodeVel`). So the prescribed DOF keeps the velocity it
  had at the start (0): in the G12 probe the top node's `nodeDisp(5, 3)` ran -1e-4, -2e-4, -3e-4
  while `nodeVel(5, 3)` stayed 0.0 exactly. Under Penalty and Lagrange the DOF is an equation, so
  Newmark gives it a velocity (-0.79, -0.024, -0.75 over the first three steps, the Newmark response
  to the ramp) and the storage row is exact.
- **What is right:** run a displacement-controlled transient u-p model under
  `constraints Penalty 1e12 1e12` (or `Lagrange`); keep Transformation for models whose `sp` are
  all zero (fixities). The fork's LadrunoUP guide already said the same for a prescribed pressure
  head added mid-analysis (§4); WP-294 extends it to prescribed displacements (§3).
- **Pinned:** `tests/test_wp294_g12_hs_undrained_routes.py::test_transient_sp_dof_has_no_velocity_under_transformation`
  (brickUP and LadrunoUP, five steps: velocity 0.0 under Transformation, non-zero under Penalty;
  brickUP drains, eps_v >= 0.9 eps_a). It asserts the PRESENT defect, so a framework or element fix
  flips it on purpose: update this entry and the pin together. The CIU gates of the same file run
  under Penalty.
- **Open:** not fixed in WP-294 (owner question 3: pin and document now). Candidates for the
  follow-up (#1392): a LadrunoUP warning at analysis start when a Transient analysis under Transformation
  or Plain drives one of its u-DOFs by a non-zero `sp`; or an option-gated incremental storage row
  ($Q^T\Delta\mathbf u/\Delta t$) on the linear lanes, as the corot lane already has.
