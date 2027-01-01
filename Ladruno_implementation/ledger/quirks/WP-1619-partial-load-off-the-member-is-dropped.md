---
wp: WP-1619
title: "A partial beam load whose end is off the member is dropped, even by round-off"
date: 2026-12-27
pr: "#1632"
---
### A partial beam load whose end is off the member is dropped, even by round-off

- **Bites:** any `Beam2dPartialUniformLoad` / `Beam3dPartialUniformLoad` with `aOverL < 0` or `bOverL > 1`, such as
  `(1.1 + 2.2) / 3.3 = 1.0000000000000002`. The whole load is gone, `analyze` returns 0 and nothing is printed.
- **Why:** every beam's `addLoad` has a line like `if (ell <= 0.0 || a < 0.0 || b > L) return 0;`.
- **Fix (#1619):** `eleLoad` and `LadrunoMembrane` pass the ends through `SRC/element/LadrunoElementLoadSupport.cpp`:
  an end that passes the member's end by up to 1e-9 is put on it, anything farther off the member is an error. A load
  of no length (`aOverL == bOverL`) is accepted and carries nothing. C++ code that makes such a load must do the same.
- **Trap in the fix:** do not move an end that is already on the member by a fixed distance. With `aOverL = 1e-9` and
  `bOverL = 1.1e-9` that makes the load 11 times as long and as large. It moves only within 1e-9 of the load's own length.

#### Follow-up (WP-1650)

- `updateParameter` on `aOverL` or `bOverL`, and on `x` of a 2-D point load, wrote any value, so the load could still be
  lost that way (#1650). A value off the member by more than 1e-9 is now an error and the old one stays. Round-off is
  kept in the parameter, and `getData` gives the elements the member's end.
- A pair that is reversed when the load is applied fails the step. Two parameters are updated one at a time, so the
  update itself cannot judge it.
- Finite differences at `bOverL` = 1 step off the member: FOSM gave a standard deviation of 15000 instead of 0.3. It now
  stops with the error.
