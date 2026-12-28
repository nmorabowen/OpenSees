---
wp: WP-282
title: "A File database that holds two or more element parameters fails to restore: ElementParameter sends under dbTag 0, so they all come back with one tag"
pr: "#1237"
date: 2026-12-09
status: "fixed-by WP-1505"
---
### `restore` fails with "parameter with tag N already exists" when the saved domain had several `parameter ... element` objects
- **Symptom:** a cube with `parameter 2 element 1 Msf`, `parameter 3 element 1 phi`,
  `parameter 4 element 1 Eoed`, then `database File ...`, `save 1`, a fresh model, `restore 1`:
  stderr shows "FileDatastore::sendMsg() - not yet implemented", "Parameter::addComponent 4 -- no
  objects were able to identify parameter", "Domain::addParameter - parameter with tag 4 already
  exists in model", "Domain::recv - could not add Parameter with tag 4 into the Domain", and
  `restore` fails (OpenSeesPy raises). With ONE element parameter the restore succeeds but the
  parameter comes back unbound (its argv is garbage) and holds its tag, so a later
  `parameter <same tag> ...` fails "already exists" (WP-282 G06, first run of
  `tests/test_wp282_hs_strength_reduction.py::test_msf_freezes_updates_and_restore_ends_srf`).
- **Why:** `ElementParameter::sendSelf` / `recvSelf` (`SRC/domain/component/ElementParameter.cpp`)
  send the ID data and the element tags under dbTag 0 instead of `getDbTag()`, so FE_Datastore,
  which keys by (dbTag, commitTag, size), keeps only the last parameter's data and every restored
  ElementParameter reads the last tag. The argv goes through `sendMsg`, which FileDatastore does
  not implement, so the names are never restored. `Parameter::sendSelf` (plain `parameter <tag>`)
  is not implemented at all.
- **Rule:** remove the `parameter` objects (`remove parameter <tag>`) before `save`, and declare
  them again after `restore`. The material state does not depend on them. A fix belongs in vanilla
  (own dbTags per parameter, argv through a Vector/ID): not done in WP-282.

#### Follow-up (WP-1505): a database holds no Parameters (#1252)

Nothing useful ever came back from a database, so `Domain` now stores 0 Parameters there and reads none, also from a database
of an older build. The rule above is no longer needed:

- You need not remove a Parameter before `save`. Saves of an older build that could not be opened come back.
- **A restore in place keeps your Parameters**: the tag and what they act on, also of one that you gave after the save. Before,
  they all got the tag of the last one, and the next `save` or `wipe` could end the process. `getParamValue` shows the last value
  that you gave, but the model has the one of the save. A Parameter on an object that such a restore makes anew has to be
  removed and given again: the quirk of WP-1505 on what a restore does not bring back has the list.
- **After `wipe` or in a new process there are none.** Give them again. `updateParameter` on a tag that is not there is an error in
  Python; classic Tcl prints two WARNINGs and goes on. `getParamValue` is an error in both; in classic Tcl it ended the process
  (#1630), and also with a value of more than 39 characters, such as 1e25.
- Between processes (MPI) nothing changed: the faults of `ElementParameter::sendSelf` are still there.
