---
wp: WP-1499
title: "Default ASDShellQ4 with nonlinear layers: the converged answer depends on the algorithm, Newton never closes the equilibrium of the enhanced strains"
date: 2026-12-27
pr: "#1570"
---
### Two algorithms converge to different answers with the default `ASDShellQ4`

- **Bites:** a wall of default `ASDShellQ4` (enhanced strains) on cracking concrete:
  `Newton` and `KrylovNewton` differ by 0.5 % in the load factor (static push) and by 0.2 to
  6 % in the largest displacement (Newmark), at any tolerance. `-noeas` agrees to 1e-6.
- **Why:** `calculateAll()` clears `m_eas->Q_residual` on every call and fills it only when
  forces are asked for. `Newton` asks for the tangent right before it updates, so the
  internal DOFs are corrected with a residual of zero. With `-corotational` the tangent call
  forms the forces too, and the two algorithms agree.
- **Consequence for tests:** the path after a refused step is that of an uninterrupted run to
  1e-9 with `-noeas` or `-corotational`, but only to 1e-4 by default, because the open
  residual makes the forces depend on the section tangent.
- **Fix/status:** open, issue #1573. It changes every nonlinear result with the default
  element, so it is the owner's decision. Workaround: `-noeas`, or an algorithm that does
  not form a tangent before each update. Learned 2026-12-27.
