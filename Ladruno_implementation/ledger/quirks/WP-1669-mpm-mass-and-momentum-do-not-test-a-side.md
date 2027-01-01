---
wp: WP-1669
title: "A wrong periodic side keeps mass and momentum, and the settlement of a level site can hide it"
date: 2027-01-01
---
### A grid boundary that is coded wrongly passes the conservation tests, and a mild mistake passes the level site test

- **Bites:** whoever tests a tied side, or another rule that maps grid nodes onto each other.
- **Why:** particle-to-grid and back keep mass and momentum for any map of the node numbers, a wrong period too: the drift was
  1e-15 with a period of n + 1. In a level site all columns are alike, so a neighbour that is only a little wrong looks
  right: in a program outside the fork that lost the node beyond the side, and kept the one on it, the settlement changed by
  3e-4 mm. A harder mistake breaks a level site of 4 cells at once: with a wrong period, or without both nodes, the fork
  settles by 70 to 400 mm instead of 4 to 6, or stops.
- **What finds the mild ones:**
  - the spread of stress within one row of particles over the largest stress: 3e-3 to 9e-1 against 2e-9;
  - a block that slides through the side five times against the same block on a long grid. It sees a support that is cut at
    the side. It does not see a wrong period while it is shorter than the ring; a block whose halves are seeded at the two
    sides does;
  - one check against a closed form, so that an error shared by both programs shows.
- **A lost F-bar corner** (the corner at node n that is not mapped to node 0) changes little but the spread: 2e-2 and more.
