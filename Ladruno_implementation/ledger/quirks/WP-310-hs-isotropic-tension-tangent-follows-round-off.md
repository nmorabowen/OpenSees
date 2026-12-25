---
wp: WP-310
title: "At an isotropic tension trial from a gamma_p-virgin state the LadrunoHS tangent follows the round-off of q_tr: an exactly isotropic strain and one 1 ulp off give different tangents (C[3][3] 3619 vs 1638 kPa on a phi 30 deck)"
date: 2026-12-12
status: "fixed at phi = 0 by WP-310 G13 for q_tr <= 1e-12 (owner decision Q1(a), 2026-12-12; the threshold is absolute, so a Pa deck's round-off q_tr misses it: review round 1 of G13, kept by the owner 2026-12-18 with follow-up issue #1375); pre-existing on the default branch (phi > 0), issue to be filed (a fix there moves default bits)"
pr: "#1280"
---
### Isotropic tension tangent follows the round-off of q_tr
- **Bites:** a tension return (regime 6) whose trial is isotropic up to round-off, from a committed state with
  $\gamma^p = 0$ (an isotropic `-sig0` start, the first extension steps). The tension block picks its $q$ mode from
  the shear residual at $q_{tr}$: at $q_{tr} = 0$ exactly $q$ is elastic (mode 0, deviatoric scale 1); at
  $q_{tr} \approx 10^{-15}$, which a stdBrick produces when strain components differ by 1 ulp, any $q > 0$ activates
  shear hardening (mode 1), and the isotropic branch of the reconstruction ($q_{tr} \le 10^{-12}$) takes the shear
  root's $\partial q/\partial q_{tr}$. Stress and $\gamma^p$ agree to round-off; the tangent's deviatoric block does not.
- **How it showed up:** WP-310 G13 part 3, the phi = 0 oracle parity tests (T5, T7 tension): at the isotropic
  tension steps the binary's deviatoric block was $1/(1 + A) = 0.5517$ of the oracle's (deck SU,
  $A = 3 G_{ur} c_{hyp,0} \Theta_\sigma / c_\gamma = 0.8125$; the oracle zeroes $q < 10^{-12}$ and always took mode 0).
  The same on the default branch, header at 888e116 (scratch probe `probe_default_iso_tension`): phi 30, c 10,
  `-sigmat 5`, isotropic 10 kPa, an extension of 4e-3 per normal: regime 6 and $\sigma = -5\,\mathbf 1$ both ways,
  $C_{33}$ 3619.25 (exactly isotropic strain) vs 1637.74 (two components 1 ulp off), $C_{00}$ 4825.67 vs 2183.65.
- **What is right:** at a kink the tangent is a one-sided limit; choose it by rule, not by the mode the root finder
  takes at a round-off $q_{tr}$. WP-285 G15 (issue 1201) did this for the isotropic cap (the limit along TXC, the
  kernel's $q = 0$ Lode convention). WP-310 G13 does it for the phi = 0 tension block: the tangent uses $1/(1 + A)$
  whenever $q_{tr} \le 10^{-12}$ and the committed $\gamma^p \le 10^{-12}$, whatever the mode (kernel_check exit 37
  `G13 ISO` rows: exactly isotropic, one component 1 ulp off and 1e-17 off all equal
  $(\mathbf C_e - K_e \mathbf m\mathbf m^T)/(1 + A)$ to 1.65e-16; dual_check `PHI0ISO` rows against the one-sided dual
  chain and FD2). The default tension corner keeps the round-off dependence: a fix there changes the tangent of every
  default deck that starts isotropic and extends, so it waits for an issue and an owner decision.
  The 1e-12 on $q_{tr}$ is absolute (owner-approved as such). Review round 1 of G13 (deck SU with every
  modulus and c times 1000, a Pa deck): the round-off $q_{tr}$ of an isotropic extension is 1.8e-11 to 4.4e-11,
  above the switch, so the general reconstruction runs with a noise direction $n_s$: deviatoric scale 1 at one
  perturbation, $C_{00}/1000$ = -4.8e6 to -5.8e6 at others (elastic 1.0e4), through the
  $\partial x/\partial\sigma \sim 1/q_{tr}$ column; only $q_{tr} = 0$ gives the one-sided limit. The stress is
  right. A threshold relative to the trial (or dropping the x column at round-off $q_{tr}$) was G13R1-1; the owner
  kept the absolute value in WP-310 (2026-12-18, "Approve all four"), with one follow-up issue for both branches (#1375);
  give phi = 0 decks in kPa. The default tension corner shows the same pattern in Pa.
- **Generalises to:** any return map that switches branch on a computed invariant at a kink ($q = 0$, an apex, a
  corner). A strain path that is symmetric on paper is not symmetric in floating point once an element interpolates
  it, and a threshold on $q_{tr}$ alone sends the tangent down either branch. Test the exact point AND a 1-ulp
  neighbour, and compare their tangents, not only their stresses. And a threshold on $q_{tr}$ is a round-off
  test only in the stress unit it was tuned in: scale it to the trial ($\lvert p_{tr}\rvert$, $q_f$) or count
  ulps of $\max\lvert\sigma_{tr}\rvert$, and test the same point in Pa as well as kPa.
