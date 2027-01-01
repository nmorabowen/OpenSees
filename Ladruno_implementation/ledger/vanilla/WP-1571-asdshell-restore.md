---
wp: WP-1571
title: "ASDShellQ4 and ASDShellT3: database restore with -pDelta, -corotational, -damp and into a live model; dampingStresses of the Q4 (#1571, #1572, #1581, #1624)"
date: 2027-01-01
pr: "#@@PR@@"
files: ["`SRC/element/shell/ASDShellQ4.cpp`", "`SRC/element/shell/ASDShellQ4.h`", "`SRC/element/shell/ASDShellQ4CorotationalTransformation.h`", "`SRC/element/shell/ASDShellT3.cpp`", "`SRC/element/shell/ASDShellT3.h`", "`SRC/element/shell/ASDShellT3CorotationalTransformation.h`"]
---
| `SRC/element/shell/ASDShellQ4.cpp` | `// Ladruno WP-1571`. **#1571:** `sendSelf` and `recvSelf` go on behind the data of the transformation, so the `-pDelta` block no longer overwrites the initial displacements. **#1581:** `recvSelf` ends with `setDomain()` when the element is in a domain; the new transformation had no nodes. `-damp`: a received damping gets its domain and its size in `setDomain()`, and is always a new one. **#1624:** `dampingStresses` has the offset of the Gauss point. A database of a `-pDelta` model written before has lost its initial displacements and stays wrong. #1624, #1581 and `-damp` are upstreamable. | [#@@PR@@](https://github.com/nmorabowen/OpenSees/pull/@@PR@@) |
| `SRC/element/shell/ASDShellQ4.h` | `// Ladruno WP-1571`: one flag, from `recvSelf()` to the next `setDomain()`. | [#@@PR@@](https://github.com/nmorabowen/OpenSees/pull/@@PR@@) |
| `SRC/element/shell/ASDShellQ4CorotationalTransformation.h` | `// Ladruno WP-1571` (#1572): `restoreInternalData` no longer steps the position three times in the arguments of one call. The record was right, so older databases restore right too. Upstreamable. | [#@@PR@@](https://github.com/nmorabowen/OpenSees/pull/@@PR@@) |
| `SRC/element/shell/ASDShellT3.cpp` | `// Ladruno WP-1571`: as `ASDShellQ4.cpp`, without #1624. | [#@@PR@@](https://github.com/nmorabowen/OpenSees/pull/@@PR@@) |
| `SRC/element/shell/ASDShellT3.h` | `// Ladruno WP-1571`: the same flag. | [#@@PR@@](https://github.com/nmorabowen/OpenSees/pull/@@PR@@) |
| `SRC/element/shell/ASDShellT3CorotationalTransformation.h` | `// Ladruno WP-1571` (#1572): the same. Upstreamable. | [#@@PR@@](https://github.com/nmorabowen/OpenSees/pull/@@PR@@) |
