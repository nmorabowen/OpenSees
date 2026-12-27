---
wp: WP-1528
title: "restore and reset: kept-analysis traps, multistep integrators, and pointer-reuse identity"
pr: "#1589"
date: 2026-12-27
---
### `restore` and `reset`: kept-analysis traps, multistep integrators, and pointer-reuse identity

**`reset` and `InitialStateAnalysis off` leave stale integrator state unless a domain change is announced.** `Domain::revertToStart()` resets nodal displacements, velocities, and element histories to zero, but `reset` and `InitialStateAnalysis off` previously never called `domainChange()`. Transient integrators that cache previous vectors or half-step states (`CentralDifferenceLadruno`, `CentralDifferenceSMS`, `ExplicitBathe`, `HHT`, `GeneralizedAlpha`, `WilsonTheta`) then started the second run from leftover values. The commands now call `Domain::ladrunoAfterRevertToStart(transientClassTag)` after `revertToStart()`.

**`TRBDF2`, `BackwardEuler`, and `Houbolt` cannot be repaired by `domainChange()` after `reset`.** Those three multi-step integrators hold history from earlier steps that `domainChanged()` does not clear; announcing a change actually makes `Houbolt` 10x to 100x worse instead of 20% off. When one of those three is active, `reset` and `InitialStateAnalysis off` do not announce a domain change and print a one-line warning telling the user to rebuild the analysis after `reset`.

**`Domain::recvSelf` on a database must separate the analysis change stamp from the database list key.** `Domain::recvSelf()` previously set `currentGeoTag = domainData(0)`. Restoring an earlier save with a kept analysis object could therefore leave `currentGeoTag` equal to `DirectIntegrationAnalysis::domainStamp`, so `domainChanged()` never ran (#1540), or overwrite an earlier database list keyed on the same `currentGeoTag` (#1541). Conversely, bumping `currentGeoTag` alone breaks repeated `restore(k)` of the same save because `recvSelf` also compares `domainData(0)` against the current tag to decide whether to skip `clearAll()` (and upstream `clearAll()` zeroed `lastChannel` after it was assigned, forcing an extra rebuild on the next restore). Separating `dbGeoTag` (database list key) from `currentGeoTag` (`max(old, restored) + 1` after every database restore) and restoring `lastChannel` after `clearAll()` keeps repeated restores rebuild-free while guaranteeing every restore notifies a kept analysis.

**`Node::sendSelf` does not serialize nodal `alphaM` (`rayleigh`), and `FileDatastore` does not implement `Parameter::sendMsg`.** When a `restore()` rebuilds the domain (different `dbGeoTag`), nodal mass-proportional damping `alphaM` is dropped and must be re-applied with `rayleigh` if needed. In addition, saving a model that owns a `Parameter` through `FileDatastore` still hits upstream `FileDatastore::sendMsg() - not yet implemented`.

**Never use raw object pointers (`uintptr_t`) as identity in recorders or caches.** After `remove element <tag>` followed by `element ... <tag>`, the C++ allocator frequently returns the exact same `Element*` address for the replacement object, fooling pointer-based fingerprints (`LadrunoRecorder::topologyFingerprint`) and element-pointer caches (`EnergyBalanceRecorder`). Use the monotonic `Domain`-assigned serial number (`getLadrunoSerial()`), which never resets across `wipe` or `restore`, instead of pointers or `ladrunoEleGeneration`.
