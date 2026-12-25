---
wp: PR-1552
title: "An element that refuses a load must fail at commit too: some integrators ignore update()'s code"
date: 2026-12-25
---
### An element that refuses a load must fail at commit too: some integrators ignore `update()`'s code

- **Bites:** `ArcLength1`, `HSConstraint`, `CentralDifferenceNoDamping` and `CentralDifferenceAlternative` call
  `updateDomain()` and ignore the result, so an error that only `update()` returns does not stop them.
- **Fix:** also call `ladrunoNoteCommitRefusal()` from `commitState()`, as `LadrunoMembrane` does (#1546).
