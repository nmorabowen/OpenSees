---
wp: WP-302b
title: "A query after a commit moves an element's trial guess (LadrunoSolidShell EAS alpha), so a bitwise rerun needs the same queries and a snapshot must save the trial guess"
pr: "#1304"
date: 2026-12-14
status: "documented (WP-302b saves the trial alpha)"
---
### A `reactions()` or `eleResponse` between steps changes the next step's answer in its last bits (LadrunoSolidShell trial EAS alpha)
- **Bites:**
  - bitwise comparisons of two runs, such as the `ladrunoSnapshot` save -> run -> restore ->
    rerun tests and any regression baseline taken with `float.hex`;
  - restore hooks that reset a trial guess to its committed value.
- **Why:**
  - `LadrunoSolidShell::formANS` solves its enhanced-strain unknown `alpha` by an inner Newton
    that takes at least one step on every pass (its convergence check requires `count >= 1`),
    starting from the trial `alpha`.
  - Every resisting-force or tangent formation is such a pass: `reactions()`, `eleResponse`,
    `getTangentStiff`.
  - So the trial `alpha` after a commit depends on how many queries followed it, and the next
    step's first iteration starts from that value.
  - Two runs that query differently, or a restore that sets `alpha = alphaCommit`, differ by a
    few ulps, and the difference grows once the steps need several iterations.
- **Do:**
  - In a snapshot hook, save and restore the trial guess as it stands at the save. LadrunoSolidShell,
    LadrunoQuad and LadrunoBrick save `alpha` next to `alphaCommit` (WP-302b).
  - In a bitwise test, query the elements identically in both runs.
  - Letting the inner loop stop at `count == 0` when the residual is already zero would remove the
    query dependence. That is an element change, not made here.
