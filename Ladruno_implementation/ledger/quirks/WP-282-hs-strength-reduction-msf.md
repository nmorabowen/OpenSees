---
wp: WP-282
title: "LadrunoHS phi-c strength reduction: Msf must reach every element at each step, and a database restore ends the reduction"
pr: "#1237"
date: 2026-12-09
status: "open (by design: documented limits of the WP-282 G06 strength-reduction mode)"
---
### LadrunoHS strength reduction with `Msf` reduces only the Gauss points it reaches, and a restore ends it
- **What it is (WP-282 G06):** `Msf` (aliases `SRF`, `strengthReductionFactor`; setParameter id 30)
  is PLAXIS SumMsf: at the first update the point captures phi, c, psi and sigma_t as references,
  then tan(phi) = tan(phi_ref)/F, c = c_ref/F, sigma_t = sigma_t_ref/F, psi = min(psi_ref, phi);
  the cap (alpha, beta) and K0nc stay frozen (no recalibration, no fail-closed), and the kernel's
  nil-step shortcut is off at that point (`HSParams::zero_step_return`), so the next `analyze`
  returns a committed stress the reduction made inadmissible even at a zero strain increment.
  Plain `phi` / `c` updates are not this: they redefine the material (Jaky K0nc, cap
  recalibrated) and keep the nil-step shortcut (quirk "A zero-increment step keeps a LadrunoHS
  initial stress").
- **Trap 1, reach:** `parameter <k> element <e> Msf` binds the Gauss points of element `e` only.
  A BVP needs every element at each step, e.g. `setParameter -val $F -eleRange 1 $nEle Msf` (add the
  material tag to filter a mixed mesh), or one `parameter` per element. Elements that do not
  forward setParameter (bbarQuad, 20NodeBrick, NineNodeMixedQuad, LadrunoSolidShell until WP-281 /
  G01) are not reduced, and `strengthReduction` reads state 0 there. Elements created during the
  reduction copy the unreduced prototype, as for phi today.
- **Trap 2, refusals are silent to the script:** while the reduction is on, `c`, `phi`, `psi`,
  `sigmat` ("is reduced through Msf during strength reduction") and `Eoed`, `K0nc` ("is frozen
  during strength reduction") are refused, and `updateParameter` / plain `setParameter` still return
  normally (#1204). Read `updateRefusals` ([count, last refused id], per Gauss point; every
  recognised refusal of every id is counted) to see it.
- **Trap 3, restore:** the factor and the references are NOT on the database wire (77 doubles kept;
  slot 30 bit 3 only says "reduction active"). A point restored from a database written during the
  reduction keeps the reduced strengths, the frozen cap and K0nc and the zero-step return, reads
  `strengthReduction` state -1, and refuses `Msf` ("Msf cannot continue after a restore"): restart
  the reduction from the unreduced material. The refusal counters reset on a restore.
- **Not PLAXIS Safety:** HS shear and cap hardening and the stress-dependent stiffness stay on
  during the reduction; PLAXIS runs advanced models as Mohr-Coulomb in a Safety phase. The factor of
  safety is set by the reduced failure surface, but with non-associated flow the collapse path (and
  the F at which it is reached) can differ. There is no way to leave the mode: `Msf 1` restores the
  reference strengths with the cap still frozen. IMPL-EX sees the reduced strength one step late.

#### Follow-up (WP-317)
- **Trap 1, the range is of element TAGS.** `-eleRange 1 $n` with the number of elements misses the higher tags, and the tag filter compares with LadrunoHS's own tag, not a `StagedStrain` or `FluidSolidPorous` wrapper's. A soil that is missed keeps its full strength with no message: 1.50-1.55 instead of 1.35-1.40 with a third of a slope missed, "5.0" with the wrapper's tag. Read `strengthReduction` on every soil (first value 1).
- **Trap 1 is narrower and has one more case.** `bbarQuad`, `20NodeBrick`, `NineNodeMixedQuad` and `LadrunoSolidShell` forward since WP-281. `TenNodeTetrahedron` passes `Msf` to its first Gauss point only (read F 1.5 / 1 / 1 / 1): use `BezierTet10`.
- **Trap 4, the convergence test:** `NormDispIncr` accepts false steps; use `NormUnbalance` (quirk `WP-317-displacement-test-accepts-a-parameter-update-step`).
- **Trap 5, the element past failure:** `stdBrick`, `bbarBrick`, `SSPbrick`, `SSPquad` and `enhancedQuad` drop the material's refusal, so on a single element the static step past failure passes the force test with displacements of 1e9 m or more and is refused at commit (rc -4); the state is then lost. In a slope `bbarBrick` ended with rc -3 and could go on. `quad`, `LadrunoQuad`, `LadrunoCST`, `bbarQuad`, `tri31` and `LadrunoBrick` return -3. The transient march (trap 7) works on both kinds.
- **Trap 6, `-implex`:** in a static loop it gives no failure signal: a triaxial point with closed form 1.739 reaches factor 5 with rc 0. In the transient march it does.
- **Trap 8, a small displacement limit calls a stable model collapsed:** with 1 % of the height a phi 0 slope of exact factor 1.47 read 1.45-1.50 at E50 = 600 cu but 1.20-1.25 at 60 cu, and a 3 m embankment on soft clay (limit equilibrium 1.62) "did not stand", because F = 1 first releases the elastic stage-0 stress. The march uses 10 % of the height per F, and the height itself at F = 1.
- **Trap 7, a static loop stops where Newton stops:** the factor falls with the mesh (1.39 / 1.375 / 1.31 / 1.125 on 16 x 8 to 40 x 20 where the slope stands to 1.35 to 1.40 on all four). Give the model mass and march in time at each F: it comes to rest or it keeps moving (210 plan, "Strength reduction").
