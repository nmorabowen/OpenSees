---
wp: WP-1435
title: "A command drops the arguments it did not read and answers success"
date: 2026-12-23
---
### A command drops the arguments it did not read and answers success

- **Bites:** nothing in the elementAPI checks that a command read all its arguments. `mpm fix ymin x y`
  fixed x only, `mpm gravity 0 0 -10` in 2D ran with no gravity, `mpm stress 1 uniform a b c d` took the
  third value as shear. All returned success.
- **Why:** `OPS_Get*Input` moves a cursor, and the bridges ignore what is left when the command returns.
- **Workaround:** test `OPS_GetNumRemainingInputArgs()` after the last read and before anything is
  applied. `mpm` does it in one place (`refuseLeftover`, `OPS_LadrunoMPM.cpp`). Three traps when the
  message must quote the rest: Python's `OPS_GetString` cannot read a number; `OPS_GetStringFromAll` can,
  and writes a float with 20 decimals; the DL Tcl interpreter has no `getStringFromAll`, returns null and
  leaves the cursor where it was, so a loop over it never ends.
- Learned 2026-12-23 (WP-1435, from the MPM deep review).
