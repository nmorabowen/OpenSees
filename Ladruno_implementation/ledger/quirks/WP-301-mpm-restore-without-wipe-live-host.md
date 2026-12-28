---
wp: WP-301
title: "An MPM restore without wipe: when it reaches the live host, and what a failure leaves"
pr: "#1298"
date: 2026-12-14
---
### A `restore` without `wipe` usually rebuilds the MPM host instead of reaching the live one

**Why.** `Domain::recvSelf` rebuilds every component unless `currentGeoTag != 0`, the channel is
the one the last send used and the stamp matches (`Domain.cpp`, the `currentGeoTag == 0 ||
lastChannel != theChannel.getTag() || domainData(0) != currentGeoTag` test). A second `database
File` makes a new channel. A Domain holding only the mode-F host never stamps a change
(`addLoadPattern` calls `domainChange()` only for a pattern with SPs), and a mode-A step
re-seeds its particle elements, which is a change. So the live path (`recvSelf` on the host
object the Domain holds) needs the save's datastore, a stamped Domain (an FE model, or in a
test a fully fixed stray node) and no step that changes the Domain between save and restore.
`mpm debug restoreProbe` returns [recvSelf calls on this host object, own materials released].
The rebuild is harmless for the numbers (measured on 6c4419ab6: a mode-A host stepped past the
save and restored without `wipe` equals `wipe` + restore and the uninterrupted run bit for bit,
`test_g4_mode_a_restore_without_wipe_after_steps`), but `Domain::clearAll` also deletes every
recorder and Parameter, exactly as `wipe` does, and silently: the user re-issues them.

**What the live path must handle.** The host survives the restore, so its state must never be
left half-written: a pack is checked (version, mode) before the first write, and a failure after
it marks the host restore-refused (`mpm analyze`, `mpm reset` and `criticalTimeStep` refuse until
a restore succeeds). Objects that point at the host (a soil-stage Parameter) stay registered;
Parameters that point into the replaced particle materials are cleaned and registered again with
the restored ones from their kept argv. A `Parameter::clean()` on a Parameter that stays in the
Domain leaves a tag that `updateParameter` reaches nothing through and that a re-issue refuses as
a duplicate: never clean a Parameter whose target survives.

#### Follow-up (WP-306)

The rebuild is no longer silent: on a datastore, `Domain::recvSelf` prints one WARNING naming the
Parameter tags and the recorder count it deletes (#1301); they still have to be re-issued.

#### Follow-up (WP-1509)

"Harmless for the numbers" held only for an analysis built again after the restore. The rebuilt Domain takes the saved
stamp, so an analysis that was kept could see no change and use deleted nodes: a segmentation fault when exactly one step
had followed the save (#1512). `mpm analyze` now raises the stamp in that case. The plain finite element case is in the quirk
"`restore` without `wipe` and with the same transient analysis".

**Repaired (#1539): the grid conditions doubled when no step followed the save.** The restore then reaches the live host, and
`unpackState` cleared `hostSPTags` and left the SP_Constraints in the pattern, where no one owned them. The next step added
its own. In assembled mode A, for a new analysis as for a kept one, on builds before WP-1509 too:

- a wrong answer without a message where a `gridvel` moves (Transformation, Penalty) or ends (Penalty): velocities off by
  their own size;
- too many equations, a singular matrix, under Lagrange;
- under Penalty and Lagrange the process ends (`exit(-1)`) once the node of an old constraint is retired, as `mpm reset` does.

On a build without the repair, `wipe` before the restore avoids it, and so does a step between the save and the restore: the
Domain is then rebuilt. A `mpm timeSeries` given after the save stayed too, in every mode, when the saved host had none.

**For code that restores into a live host:** a list that names objects in the Domain or in the pattern says what is there, not
what the record holds. Emptying it loses the objects. Deleting them inside `recvSelf` is no better: the analysis the user kept
still points at them (Penalty, Lagrange, Transformation), and nothing tells it, because raising the Domain's stamp there would
send the next restore through `Domain::clearAll`. So the host keeps the tags, and the next step removes the constraints before
it makes its own and raises the stamp.

#### Follow-up (WP-1505)

An assembled mode-A host links its elements and materials when the restore ends, in place or after `wipe` (`linkRestored`,
#1578), not at the next `mpm analyze`. Before, every command in between met a host without materials: `parameter`,
`criticalTimeStep` or `mpm rayleigh` ended the process or did nothing, and `save` was refused (#1465). The live path is also left when
the components of the Domain are not the ones of the save (#1541).
