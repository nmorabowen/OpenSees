---
wp: WP-237f
title: "H5Ocopy of HDF5 1.14.0 ends the process when a read or a write fails inside it"
pr: "#1813"
date: 2027-01-02
---
### `H5Ocopy` of HDF5 1.14.0 ends the process when a read or a write fails inside it

The HDF5 that the fork links gives no error there: a full disk or a damaged chunk index of the source is an access violation (0xC0000005), and no
`catch` runs. So whoever copies old contents into a new file writes the **new** contents first, calls `H5Fflush`, and copies last; then the file on
the disk is readable whatever the copy does. `writeResult` of `limitAnalysis` also compares the free space with the size of the old file before it
copies. Tested by letting every single write of a results file fail once: the old file stayed unchanged in all cases, and the new result was readable
in `.partial` in every crash. A second trap of the same kind: when `H5Fclose` fails, the file stays open inside the library, and the process can end
with a stack overflow (0xC00000FD) at its very end, after all its work.
