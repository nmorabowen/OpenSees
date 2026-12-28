---
wp: WP-1505
title: "OpenSeesSP: a database held no elements"
date: 2026-12-27
status: "fixed-by WP-1505"
---
### OpenSeesSP with one process: `save` works, and after `wipe` and `restore` the model has no elements

- **Why:** `PartitionedDomain` keeps its elements in a container of its own. `Domain::sendSelf` counted the ones of `Domain`:
  none. Ask `getNumElements()`, which is virtual, never `theElements->getNumComponents()`, in a method that both classes use.
- **Restore in place** gave every element the state of the last one.
- **An OpenSeesSP database of an older build says "0 elements"** and cannot be told from a model without elements: it still
  restores without them and without a message.
- **With two or more processes** a partitioned model cannot be saved at all (`ShadowSubdomain::sendSelf` is not written); the
  save is refused.
