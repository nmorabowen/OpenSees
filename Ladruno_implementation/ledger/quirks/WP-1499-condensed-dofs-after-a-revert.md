---
wp: WP-1499
title: "An element that condenses internal DOFs moves them in the update() that follows a revert, unless it also reverts its condensation data"
date: 2026-12-27
pr: "#1570"
---
### An element with condensed internal DOFs is not back at the commit after a refused step

- **Bites:** `ASDShellQ4` with enhanced strains until WP-1499 (#1499): after one refused
  step the section stresses of a wall were up to 8 % off, the next load factor 1.4 % off,
  and `reset` left stresses in an unloaded wall. No warning.
- **Why:** `Domain::revertToLastCommit()` and `revertToStart()` call `update()` on every
  element after the reverts, and a database restore updates every received element once.
  An element that updates its internal DOFs as `Q -= Kqq^-1 (Kqu dU - R)` reads R, Kqq and
  Kqu of the **last evaluation**, which is the rejected one. With dU = 0 it still moves Q.
- **Fix/status:** fixed. The element keeps the data that the first update after the commit
  found, puts them back in the revert, and skips the internal update when the displacements
  are the committed ones, bit for bit. Two more traps of the same revert: the sections still
  hold the **rejected strain** until that update, so the revert must not read it as the
  committed one; and `recvSelf` must restore every mode flag, not only the data it switches on.
- **Test it on stresses.** Right after the refusal the element forces agreed to 1e-16: the
  condensed forces hide the error of the internal DOFs. Learned 2026-12-27.
