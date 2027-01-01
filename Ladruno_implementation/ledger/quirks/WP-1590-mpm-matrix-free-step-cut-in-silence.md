---
wp: WP-1590
title: "A matrix-free MPM step was cut without a message, and the counters left out the lost work"
pr: "#1626"
date: 2026-12-28
status: "fixed-by WP-1590"
---
### One step of a matrix-free MPM run takes many times longer than the others, and its counters look normal

- **Bites:** implicit and quasi-static MPM with `-matrixFree` on builds before #1626, near collapse or with friction.
- **How it looks:** the time of one step jumps while `mfNewtonIters` and `mfKrylovIters` do not. On a shaken slope with
  friction the lost attempt had cost 60 Newton and 23,410 Krylov iterations that no counter showed. Only
  `mpm info retries` grew.
- **Why:** the solver cut the step without a message and added up the counters after acceptance only.
- **Not like the assembled solver:** there a cut dt holds to the end of the `mpm analyze` call and `<maxCuts>` counts per
  call; here both are per step. `mpm info dtHistory` holds the steps of all calls here, and `mpm reset` does not clear
  it (#1635).
- **Workaround/status:** **fixed** by WP-1590. On an older build read `mpm info retries` after every call, or give
  `mpm cut 2 0`, which turns a failed step into an error.
- **For a test:** `mpm debug failAttempt` does nothing in this solver and says nothing; use `mpm debug failTrial <id>`. A
  test that counts work must hold `retries` at 0: one that did not had lost an attempt unnoticed since WP-1478.
