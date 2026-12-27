---
wp: PR-1554
title: "A static container that an element destructor uses is already dead when theDomain is destroyed"
date: 2026-12-25
---
### A static container that an element destructor uses is already dead when `theDomain` is destroyed

- **Bites:** OpenSeesMP crashes while closing, after a good analysis, when the deck ends without `wipe` or `exit`. An XML
  recorder file can be left empty.
- **Why:** `exit()` destroys statics in reverse order of construction. `theDomain` is a global built before `main`, so a
  function-local static dies first, and a file-level one can too. OpenSeesMP does not empty the Domain at the end of a deck.
- **Fix:** allocate such a store with `new` and never delete it (`LadrunoMembrane`, `RelativeMassDamping`, `Ladruno_Sinks`).
- **To test:** set both `GLIBC_TUNABLES=glibc.malloc.tcache_count=0` and `MALLOC_PERTURB_=165`. With only the first, a
  double free can go unnoticed. Preloading `libasan.so.8` on a normal build shows the cause.
