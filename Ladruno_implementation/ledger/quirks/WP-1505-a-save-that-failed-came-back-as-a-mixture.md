---
wp: WP-1505
title: "database File: a save that failed, or a second save after going back, came back as a mixture of two states"
date: 2026-12-27
status: "fixed-by WP-1505"
---
### `restore` returns a wrong state without a message: a cut file, a refused save, or a save after going back

- **Bites (builds before WP-1505):** `database File`, Python and Tcl.
  - A full disk or a killed process leaves a file short; a file short by 8 bytes was accepted (#1505).
  - A save was refused half way and the number was saved again: the files held every record twice, and the state of the
    refused save came back (#1577).
  - `save 1`, a change, `save 2`, `restore 1`, another change, `save 3`: save 2 came back with the elements of save 3
    (#1541).
  - A load and an `sp` in one pattern could not be restored after `wipe` (#1544).
- **Why:** the lists of components were stored once under the Domain's change stamp, not under the number of the save, and
  a `restore` sets the stamp back, so two models could share one stamp. A refused save left its files open with an old
  header, and the next save wrote behind it. Few errors of a stream were looked at.
- **Now:** `<database>.save.<n>` says `unfinished` or `finished`. Copy it with the other files of a save: without it the save
  is read with a WARNING.
- **What a user should still know:**
  - A save over a good number loses that number when it fails. **Alternate two numbers** in a long run.
  - A build before WP-1505 refuses a new database (`failed to recv the node ID`). Old databases open in new builds.
  - The path of every `Path` series goes with every save. 200 series of 5000 points and 30 saves need 244 MB, 11.8 MB before.
  - An old database in which a refused number was then saved well **once** still comes back wrong, as in the old build: the
    files do not say which copy is the good one. One WARNING per restore says so. After two good saves it is right.
- **For code that has a `recvSelf`:** return a negative number when a receive fails. `Node::recvSelf` returned the 0 of the
  receive before, so a lost displacement was zero. The datastore now makes the restore fail when a file could not be
  read, but a record that is not there is only refused by the one that asks for it.
- **For code that restores in place:** an object that the save does not hold must be set back to zero by hand. The live
  object still has the state of the run left behind (velocity, acceleration, mass of a node).
