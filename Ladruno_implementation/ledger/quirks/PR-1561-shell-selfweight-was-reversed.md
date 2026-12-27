---
wp: PR-1561
title: "-selfWeight on ShellMITC4 and ShellDKGT was reversed before #1559"
date: 2026-12-26
---
### `-selfWeight` on `ShellMITC4` and `ShellDKGT` was reversed before #1559

- **Bites:** a deck written for an older build may pass `+9.81` to push these shells down. It now pushes them up.
- **Fix:** the factors are an acceleration in global axes: `0 0 -9.81` pushes down with rho\*h\*A\*9.81.
- **Older results:** on `ShellDKGT` the load was also twice the weight. The code dates from 2019, so official OpenSees
  probably has both faults (not checked).
