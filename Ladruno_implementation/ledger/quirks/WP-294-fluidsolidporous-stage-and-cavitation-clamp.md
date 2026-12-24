---
wp: WP-294
title: "FluidSolidPorous stays drained until its OWN tag is flipped (a flip of the wrapped soil's tag reaches the soil only), and its cavitation clamp keeps the fluid tangent, so Newton stalls in dilatant undrained shear"
pr: "#1281"
date: 2026-12-11
status: "open (stage trap documented and pinned by WP-294 G12; the clamp, pAtm and the per-matN state are a follow-up, #1393; response forwarding fixed by WP-294 G12)"
---
### FluidSolidPorous over LadrunoHS stays drained (u = 0) after `updateMaterialStage -material $hsTag`; and with psi > 0 its suction clamp stalls Newton
- **Bites (stage):** FluidSolidPorous (FSP) switches to undrained on ITS OWN stage
  (`updateMaterialStage -material $fspTag -stage 1`, the static `loadStagex[matN]`). A stage request
  aimed at the wrapped soil's tag is forwarded to the soil (`FluidSolidPorousMaterial::setParameter`)
  and leaves FSP at stage 0, drained, with no message. Measured (WP-294 G12, LadrunoHS soft clay CIU
  at 100 kPa, 500 steps to eps_a = 5 %): no flip, or only the HS tag flipped: u = 0.0 exactly,
  eps_v = 2.1 %, q = 84.7 kPa (the drained path); the FSP tag flipped: u = 40.4 kPa,
  eps_v = 1.8e-5, q = 62.7 kPa (the undrained path). A staged model (LadrunoHS stage 0 gravity,
  then stage 1) needs both flips: the HS tag for the material, the FSP tag for the fluid.
- **Bites (clamp, psi > 0):** FSP limits the excess pore pressure (tension positive) to
  `pAtm - initMaxPress` (`getStress`), with `initMaxPress` the most compressive normal stress of
  the FIRST TRIAL after the flip (not the committed one), and keeps `+Qbar` on the normal block of
  `getTangent` while the clamp holds. A dilatant point that reaches the clamp therefore has a
  tangent that no longer matches its stress, and Newton stalls. Measured (dense Hostun, psi 14,
  CIU at 100 kPa, Qbar 2.2e6): FSP and brickUP (no clamp) agree to 1e-6 up to a suction of about
  200 kPa; FSP clamps at 206.9 kPa (not 101 + 100 = 201) and stops with rc -3 at eps_a = 5.49 %,
  while brickUP reaches 10 % (u = -713 kPa, q = 2906 kPa).
- **Bites (units, process-wide):** `pAtm` is a static shared by every FSP; each FSP constructor
  writes it (the last one built wins), the default 101 assumes kPa, and it is not on the wire.
- **Code reading, not probed:** `revertToStart` resets only the soil (not `currentExcessPressure`,
  `currentVolumeStrain`, `e2p`, `initMaxPress`); `recvSelf` writes `ndmx[matN]`, `loadStagex[matN]`
  and `combinedBulkModulusx[matN]` into static arrays sized by this process's own FSP count.
- **Fixed in WP-294 G12 (D2):** FSP answered only `stress`, `strain`, `tangent`, `backbone` and
  `pressure`; every other key returned no response, so the soil's state (`gamma_p`, `state`,
  `regime`, `preconsolidationPressure`, ...) could not be read through the wrapper, and in 2D
  (3-component `stress`) neither could p'. FSP now forwards every key it does not own to the soil
  copy (vanilla ledger `WP-294-fluidsolidporous-forwards-responses`).
- **What is right:** flip the FSP tag (and the HS tag too when HS is staged). Use psi = 0 for an
  undrained-A analysis through FSP (PLAXIS gives the same advice for Undrained A: psi > 0 makes
  large tensile pore pressures, inventory `undrained-a`), or a u-p element for dilatant undrained
  shear. Give `pAtm` in model stress units, the same in every FSP. `material k stress` through FSP
  is the effective (soil) stress, the element `stresses` are total; read p' in 2D from `state`.
- **Pinned:** `tests/test_wp294_g12_hs_undrained_routes.py::test_fsp_is_drained_until_its_own_stage_flip`
  (the stage trap; it asserts the present behaviour, so a change flips it on purpose). The clamp is
  not pinned (scratch probe P7 of WP-294 G12); the follow-up (#1393) covers an option-gated fix (zero
  the bulk tangent while clamped, the clamp level from the committed stress at the flip) and tests.
