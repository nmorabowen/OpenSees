---
wp: WP-283
title: "An element that caches another element's Element* dangles when that element is removed and re-added under the same tag"
date: 2026-12-09
status: "fixed"
---
### A LadrunoMembrane (or any element) that keeps a raw `Element*` to another element writes into freed memory after `remove element` + re-add with the same tag
- **Bites:** decks that rebuild elements in place, such as the YOO RevB beam-hinge replay (frame end segments removed and re-added under the same tags), when another element resolved them once and kept the pointer. Up to WP-283 the `LadrunoMembrane` slab cached `Element*` per supporting frame at its first resolve and called `frame->addLoad()` through it at every `Domain::applyLoad`.
- **Why it looked fine:** `Domain::removeElement` deletes the frame; the re-added frame of the same class is usually allocated in the very block just freed, so the stale pointer happens to land on the new object. A re-add as another class (other size), or any allocation in between, sends the slab load into freed memory: a silent load loss or a crash.
- **Rule:** never cache another DomainComponent's pointer across analysis steps. Keep its tag and resolve it with `Domain::getElement(tag)` / `getNode(tag)` at the point of use (one map lookup), and detect a changed definition by comparing what the cache was built on (here, the frame's end-node tags).
- **Threads (WP-192):** an element that writes into another element may opt in to the threaded loops only if that write never happens inside one. `addLoad` / `zeroLoad` run on the serial `Domain::applyLoad` path, so the membrane's write is outside every threaded loop. A lazy resolve that reads other elements on the update / form path must make the opt-in answer false until it has run (state-dependent opt-in).
- **Workaround/status:** **fixed** in WP-283 for `LadrunoMembrane` (`lookupFrames`); test `tests/test_wp283_membrane_threads.py` re-adds a loaded beam as `elasticBeamColumn` and checks equilibrium.
