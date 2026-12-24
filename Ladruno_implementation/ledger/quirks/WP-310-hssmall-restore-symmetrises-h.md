---
wp: WP-310
title: "A LadrunoHSSmall run restored from a database drifts from the uninterrupted run at round-off: the live HSsmall history H is asymmetric at round-off and the wire carries its upper triangle, symmetrised in recvSelf"
date: 2026-12-11
status: "pre-existing since WP-210; traced in WP-310 G17 (strict xfail), fix is an owner decision (it moves default bits); issue #1369"
pr: "#1280"
---
### A restored HSsmall point is not bit for bit the uninterrupted one
- **Bites:** `save` / `restore` (FileDatastore, or any sendSelf / recvSelf copy) of a LadrunoHSSmall model, then
  the same steps as an uninterrupted run: the results drift at round-off. On a 12-step general 3D strain path saved
  at step 6, `smallStrainHistory` differs at step 7 by 4.3e-19 and `stress`, `state`, $\gamma^p$, `G_sec` from
  step 8 (stress 5.7e-14). Plain LadrunoHS continues bit for bit. A restart test that compares bits fails; a
  regression pin that crosses a restart moves.
- **How it showed up:** WP-310 G17's T10 (b) (continue after restore, float.hex) missed on HSsmall; the same drift is
  measured on the build before G17 with the pre-G17 keys only (a probe of the G17 work, not kept), so it is not
  caused by G17. A kernel replay of the path (a probe, not kept): after step 6 $|H_{01} - H_{10}|$ = 4.337e-19, the
  step-7 difference exactly.
- **What is right:** the cause is two facts together. (1) `hssmall_predictor` forms `H_new[i][j]` and `H_new[j][i]`
  as $\sum_{a,b} V_{ia}\hat H_{ab}V_{jb}$ in different summation orders, so the stored H is asymmetric by about an
  ulp. (2) `LadrunoHS::sendSelf` writes 6 of its 9 entries (the upper triangle) and `recvSelf` sets
  `H[1][0] = H[0][1]`, etc. Either symmetrise H in the kernel after the rotation (one line, moves default bits by
  round-off on every HSsmall path) or send all 9 entries (a wire change, +3 doubles). Until then compare HSsmall
  restarts with a round-off tolerance, never bit for bit. Gate: `tests/test_wp293_g17_hs_state_responses.py::test_restore_continues_bit_for_bit`
  (`[hs]` passes bit for bit; `[hssmall]` is a strict xfail that fails once the cause is removed).
- **Generalises to:** any material that sends a symmetric tensor as its 6 independent entries: the restore is exact
  only if the live tensor is exactly symmetric. Build symmetric tensors symmetric (fill one triangle, mirror it),
  or send what is stored.
