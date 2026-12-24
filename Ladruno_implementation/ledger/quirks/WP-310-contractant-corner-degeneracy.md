---
wp: WP-310
title: "A contractant flow rule (sin psi_m < 0) can make the HS shear+cap corner and the failure return singular: the flow determinant 1 + c_gam (eta / alpha^2) sin psi_m and the regime-2 denominator reach 0 for a large negative psi with a small alpha, and no return exists"
date: 2026-12-11
status: "guarded in WP-310 G11 (admissibility check at parse, runtime update and Msf; runtime guards behind -contractancy)"
pr: "#1280"
---
### Contractant psi_m can leave the shear+cap corner without a return
- **Bites:** the HS corner returns (regime 4 shear+cap, regime 5 failure+cap) and the failure return (regime 2)
  were written for $\sin\psi_m \ge 0$. With a contractant $\psi_m$ the cap's plastic volumetric strain and the
  shear's add instead of cancel: the regime-4 flow determinant $D = 1 + c_\gamma(x)\,(\eta/\alpha^2)\,
  \sin\psi_m$ (with $\eta = q/\hat p$ on the corner, $c_\gamma$ the Lode factor) and the regime-2 denominator
  $1 + M_c (K_{ur}/G_{ur}) \sin\psi\, c_\gamma/(3\Theta)$ fall toward 0 as $\psi$ goes negative, faster for a
  small cap $\alpha$ (soft, high-K0nc sets) and a high nu. At D = 0 the Newton on the corner has no root, and
  near it the tangent blows up. The default never reaches this: the shipped rule is never contractant.
- **How it showed up:** WP-310 G11 (`-contractancy psi | liDafalias`). On the glacial-till-like set (phi 28,
  K0nc 0.8, alpha 0.5156, nu 0.29) the grid gives $D_{min}$ 0.711 at psi -2, 0.429 at -4, 0.291 at -5 and
  0.154 at -6; at phi 30, nu 0.45 the regime-2 quantity binds first (psi -6 refused, -5 accepted, while nu 0.2
  takes psi -6). The PLAXIS manual (not at hand) gives no bound.
- **What is right:** check admissibility outside `finalize` (finalize must keep accepting every default set),
  over the whole domain the rule can reach: `HSParams::contractancy_admissible` takes the minimum of both
  quantities on a Lode x stress-ratio grid (x = -1..1 by 0.1, s = sin phi j / 100) and the material refuses
  $D_{min} < \kappa = 0.25$ at parse, after a runtime parameter update (the set is restored and the refusal
  counted) and at each `Msf`; the message names psi, `-alphaCap` and nu, the three levers. Behind the option
  only, the regime-2 solve and `finalize_r4_sens` refuse below $\kappa/2$ at runtime (a state the grid
  missed fails the call; the step is cut). `recvSelf` must honour `finalize` and the admissibility check:
  before G11 it called `finalize()` and ignored the verdict, so a patched database ran with an invalid set.
  Gates: kernel_check exit 35 (grid vs a transcription, the boundary at $\kappa \pm 0.02$ accepted / refused),
  `test_wp293_g11_hs_contractancy.py::test_corner_admissibility_*` and `::test_wire_fails_closed`.
- **Generalises to:** any flow-rule option that changes the sign of a plastic volumetric term in a
  multi-surface return (corner determinants written for one sign), and any `recvSelf` that re-derives
  parameters: a validation it runs must decide whether the restore succeeds.

#### Follow-up (WP-324)
`-contractancy liDafalias` runs a rule that contracts more at the default K0nc, so $D_{min}$ falls a little. The grid check and
$\kappa = 0.25$ stay as they are. At phi 35, psi 0 the smallest accepted cap $\alpha$ rises from 0.232 to 0.279. Newly refused:
1 of 20000 random loose-sand sets (its $\alpha$ is 0.28), none of 20000 each of soft clay, till and dense sand. An older database
whose set falls below the bound with the new rule is refused at restore, with the message of the check.
