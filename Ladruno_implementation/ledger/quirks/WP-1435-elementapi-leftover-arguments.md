---
wp: WP-1435
title: "A command drops the arguments it did not read and answers success"
pr: "#1466"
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
- **The same trap in a slot that keeps its text:** in Python `mpm output 7.0`, and `mpm output path` with
  a `pathlib.Path`, answered success and wrote a file named `Invalid String Input!`; `mpm units` stored
  it as the unit. `mpm` now has one reader of a text (`readText`, over the only call of `OPS_GetString`),
  refuses a number where a file name or a unit belongs, and refuses an argument that is neither a text
  nor a number before any sub-command reads it (`firstUnreadable`). To show a float as it was typed, read
  it again with `OPS_GetDoubleInput`: the 20 decimals of `OPS_GetStringFromAll` turn 1e-30 into 0.
- **An empty text is the same trap:** `mpm fix ymin ""` looped over no letter, fixed nothing and answered
  success; `units m N s -system ""` stored nothing. It is usually an unset variable. A usage check that
  counts arguments does not see it, so the reader refuses it and names the slot. Python's bridge trims
  white space and classic Tcl does not (`{ }` arrives as a blank), so test for a blank text, not `empty()`.
  A query that classic Tcl answers from its own `argv` never meets the reader and needs the check too.
- **A word read by its first letter** (`comp[0] - 'x'`) takes `xy` and `xfoo` for x. Compare the whole word.
- Learned 2026-12-23 (WP-1435, from the MPM deep review).
