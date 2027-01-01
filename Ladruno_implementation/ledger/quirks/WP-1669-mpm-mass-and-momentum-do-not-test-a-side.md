---
wp: WP-1669
title: "A wrong periodic side keeps mass and momentum, and a level site hides it"
date: 2027-01-01
---
### A grid boundary that is coded wrongly passes the conservation tests and the level site test

- **Bites:** whoever tests a tied side, or another rule that maps grid nodes onto each other.
- **Why:** particle-to-grid and back keep mass and momentum for any map of the node numbers, a wrong period too: the drift was
  1e-15 with a period of n + 1. In a level site all columns are alike, so a neighbour that is wrong looks right. With
  the support beyond the side dropped the settlement changed by 3e-4 mm.
- **What finds it** (wrong against right, in a program outside the fork):
  - the spread of stress within one row of particles over the largest stress: 3e-3 to 9e-1 against 2e-9;
  - a block that slides through the side five times against the same block on a long grid: stress off by 0.2 to 0.9 against
    1e-10. It sees a support that is cut at the side. It does not see a wrong period, because the block is shorter than the
    ring;
  - one check against a closed form, so that an error shared by both programs shows.
- **A lost F-bar corner** (the corner at node n that is not mapped to node 0) changes little but the spread: 2e-2 and more.
