---
wp: PR-1545
title: "An element that does not know a load type drops it, and analyze() still returns 0"
date: 2026-12-25
---
### An element that does not know a load type drops it, and `analyze` still returns 0

- **Bites:** any `eleLoad` on an element without a branch for that load type. The load is missing from the results, and
  the only sign is a "load type unknown" line on stderr, sometimes not even that.
- **Why:** `ElementalLoad::applyLoad` is `void` and ignores the code `addLoad` returns. An `eleLoad` issued before its
  element exists is lost too: it never attaches later.
- **Status (2026-12-25):** `eleLoad` refuses the pairs listed in `SRC/element/LadrunoElementLoadSupport.cpp` (#1545: 3-D
  trapezoidal and partial-span loads). Any other pair still only warns, such as self weight on beams (#1527). Compare the
  reactions with the applied load.
