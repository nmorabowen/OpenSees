---
wp: WP-315
title: "A finite output does not prove a finite input: a tension-dead point took a strain of 1e100 and came back undamaged"
date: 2026-12-23
status: "fixed-by WP-315 (LadrunoConcrete3D wrapper); the kernel is unchanged"
---
### A wild but finite trial heals a dead point, and one accepted wild trial poisons every plane-stress retry
- **Bites:** `LadrunoConcrete3D` at a tension-dead point accepted a strain of 1e100 (MPa) with success, a finite stress and
  omega_t back from 0.999999 to 0. In implicit plane stress a trial of 1e10, accepted, made every later trial of the
  same step refuse, however ordinary.
- **Why (1):** the predictor (~1e104) is finite but its cubic invariants are not. The drive strain is NaN, the history maxima
  are written `a > b ? a : b`, which lets the NaN in, and `NaN > eps0` is false, so the damage is solved as if nothing had
  cracked. A test on the returned stress, or `isfinite` on the predictor, sees nothing wrong.
- **Why (2):** the sigma_22 = 0 loop starts from the last iterate of eps_22, also when that trial was refused.
- **Rule:** bound the INPUT, before the kernel, with a stress of the material (`|sigma_tr| <= 1e30 fc`), written so that NaN
  fails it (`!(x <= bound)`). A bound at the overflow of a double is a strain limit that moves with the stress unit. After a
  refusal, restart internal unknowns from the commit.
- **Left:** the first retry after an ACCEPTED wild trial can still refuse once in implicit plane stress; the next converges.
  An ordinary accepted iterate matters too: near a cracked point sigma_22 = 0 can have several roots, and the same final strain
  can be accepted with another stress, or refused, depending on the iterate before it (not new, not changed here).
