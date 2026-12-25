---
wp: PR-1552
title: "An element that keeps a pointer to another element must look it up again by tag"
date: 2026-12-25
---
### An element that keeps a pointer to another element must look it up again by tag

- **Bites:** `remove element` deletes the other element and does not call `setDomain` on the one that points to it, so
  the next `analyze` can crash.
- **Fix:** compare `getElement(tag)` with the pointer before using it, as `LadrunoMembrane::addLoad` does (#1546).
