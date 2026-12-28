---
wp: WP-1505
title: "A frame after a restore: 2D Linear and PDelta lost a rotation, 3D Corotational the triads, warping all but one element"
date: 2026-12-27
status: "fixed-by WP-1505"
---
### A frame is wrong after `wipe` and `restore`, without a message: the coordinate transformation did not come back

- **Bites (builds before WP-1505, upstream too):**

  | `geomTransf` | When | What was lost |
  |---|---|---|
  | `Linear`, `PDelta` in 2D | after `wipe`, an element that was added to nodes that had moved | the rotation that node I had at that moment: a loop ended at 7 instead of 8 |
  | `Corotational` in 3D | after `wipe`, **always** | the triads of both nodes: `setDomain()` calls `initialize()` after `recvSelf()`, and that wrote the undeformed ones over them |
  | `CorotWarping` in 2D and 3D | in place, more than one element | the record was stored under `getTag()`, which the copies of all elements share. In 2D node J was read from the wrong place too, four numbers into an array of three |

- **Seen:** displacements 27 to 80 % off in small frames, `analyze` returns 0.
- **Lesson for `recvSelf` of a transformation, section or material:** the owner calls its set-up (`initialize`, `setDomain`)
  *after* `recvSelf`, so a set-up must not write over what was received. And send under `getDbTag()`: `getTag()` is the
  number the user gave, and many copies have it.
- **Old databases come back right** for the first two rows: the numbers were always in the files.
- Elements with warping still cannot be restored after `wipe`: the broker does not make them, and the restore is refused.
