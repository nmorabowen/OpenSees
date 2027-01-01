---
wp: WP-1464
title: "stdBrick and bbarBrick keep their mass type through a save and a restore"
date: 2027-01-01
pr: "#1717"
files: ["`SRC/element/brick/Brick.cpp`", "`SRC/element/brick/BbarBrick.cpp`"]
table: "upstreamable"
---
| `SRC/element/brick/Brick.cpp` | `// Ladruno #1464` The element did not save `massType` (consistent, or `-lumped`), and the empty constructor that a restore uses left it as the memory was. A restored brick came back with the other mass matrix, now and then and without a message; implicit runs then needed more iterations or did not converge. Now the constructor sets it to consistent, and entry 25 of the record, which was written and never read, holds the mass type as a second bit. The record keeps its length. A database written before is readable, and its bricks come back consistent: save a model with `-lumped` again. Gate: `tests/test_wp1464_brick_restore_mass.py`. | [#1717](https://github.com/nmorabowen/OpenSees/pull/1717) |
| `SRC/element/brick/BbarBrick.cpp` | `// Ladruno #1464` The same fault and the same repair. Its record has no free entry, so a lumped mass is the class tag of the first material with a minus sign. A build from before the repair stops at such a record with a message. | [#1717](https://github.com/nmorabowen/OpenSees/pull/1717) |
