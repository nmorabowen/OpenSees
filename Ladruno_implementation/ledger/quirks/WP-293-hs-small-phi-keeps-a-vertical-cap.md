---
wp: WP-293
title: "A small friction angle is not phi = 0: a normally consolidated LadrunoHS at phi 1e-3 or 1e-4 deg keeps a vertical hardening cap p = p_p, and E50 stays 4.35 % low however small phi gets"
date: 2026-12-12
status: "avoided by WP-293 G13 (phi = 0 is its own branch, without a cap); 0 < phi < 0.01 deg with c > 0 warns at parse"
pr: "#1280"
---
### A small phi keeps a vertical cap: give phi = 0
- **Bites:** emulating an undrained-strength (su, PLAXIS Undrained B) soil with a tiny friction angle instead of
  phi = 0 (refused before WP-293 G13). As $\varphi \to 0$ the apex $a = c\cot\varphi \to \infty$ and the cap
  $f_c \approx 2a(p - p_p) + q^2/\alpha^2$ turns into the vertical plane $p = p_p$, still hardening. A normally
  consolidated point sits on it, so every path whose mean stress rises compacts plastically.
- **How it showed up:** WP-293 G13 design probe (deck SU: E50ref 6000, Eurref 18000, m 1, c 30, psi 0, `-sig0 200`,
  NC, drained TXC to 15 %): $E_{50}^{sec}$ against 6000 is -4.37 % at 0.1 deg, -4.35 % at 0.01, -4.352 % at 1e-3 and
  at 1e-4 deg, while $q_{max}$ converges to 2c (+0.0013 % at 1e-4). With the cap pushed away (phi 0.01, `-OCR 2`)
  the error is -0.003 % and $p_p$ stays 400. Below about 1e-6 deg $a^2$ swamps the cap arithmetic.
- **What is right:** give phi = 0 (WP-293 G13: $s = 1$, $\Theta q = 2c$, no cap, $p \ge -\sigma_t$; 210 plan,
  "phi = 0"). The parser warns for 0 < phi < 0.01 deg with c > 0 and runs the phi > 0 model as given.
- **Generalises to:** a formulation's value at a limit is not its limit when a term scales like $1/\varphi$ (here
  $c\cot\varphi$). Check that the surfaces built on the vanishing parameter vanish too: a cap or an apex that runs
  off to infinity can leave a finite residue (here a vertical, hardening cap).
