---
wp: WP-1571
title: "ASDShellQ4 and ASDShellT3: database restore with -pDelta, -corotational, -damp and into a live model; dampingStresses of the Q4 (#1571, #1572, #1581, #1624)"
date: 2027-01-01
pr: "#1743"
files: ["`SRC/damping/SecStifDamping.cpp`", "`SRC/damping/URDDamping.cpp`", "`SRC/damping/URDDampingbeta.cpp`", "`SRC/damping/UniformDamping.cpp`", "`SRC/element/shell/ASDShellQ4.cpp`", "`SRC/element/shell/ASDShellQ4.h`", "`SRC/element/shell/ASDShellQ4CorotationalTransformation.h`", "`SRC/element/shell/ASDShellT3.cpp`", "`SRC/element/shell/ASDShellT3.h`", "`SRC/element/shell/ASDShellT3CorotationalTransformation.h`"]
---
| `SRC/damping/SecStifDamping.cpp` | `// Ladruno WP-1571`: `setDomain()` deletes its vectors before it makes new ones. A second call comes after a restore into the live model, and leaked them. Upstreamable. | [#1743](https://github.com/nmorabowen/OpenSees/pull/1743) |
| `SRC/damping/URDDamping.cpp` | the same | [#1743](https://github.com/nmorabowen/OpenSees/pull/1743) |
| `SRC/damping/URDDampingbeta.cpp` | the same | [#1743](https://github.com/nmorabowen/OpenSees/pull/1743) |
| `SRC/damping/UniformDamping.cpp` | the same | [#1743](https://github.com/nmorabowen/OpenSees/pull/1743) |
| `SRC/element/shell/ASDShellQ4.cpp` | `// Ladruno WP-1571`. **#1571:** `sendSelf` and `recvSelf` go on behind the data of the transformation, so the `-pDelta` block no longer overwrites the initial displacements. **#1581:** `recvSelf` ends with `setDomain()` when the element is in a domain; the new transformation had no nodes. It keeps the sections, the transformation and the damping of the same class, so recorders and Parameters go on after a restore into the live model. `-damp`: a received damping gets its domain and its size in `setDomain()`. That a shell is held (WP-1573) is in the record: 3 instead of 1 in the place of the enhanced strains, so older databases can be read. A shell without damping can be asked for it. **#1624:** `dampingStresses` has the offset of the Gauss point. A database of a `-pDelta` model written before has lost its initial displacements and stays wrong. #1624, #1581 and `-damp` are upstreamable. | [#1743](https://github.com/nmorabowen/OpenSees/pull/1743) |
| `SRC/element/shell/ASDShellQ4.h` | `// Ladruno WP-1571`: one flag, from `recvSelf()` to the next `setDomain()`. | [#1743](https://github.com/nmorabowen/OpenSees/pull/1743) |
| `SRC/element/shell/ASDShellQ4CorotationalTransformation.h` | `// Ladruno WP-1571` (#1572): `restoreInternalData` no longer steps the position three times in the arguments of one call. The record was right, so older databases restore right too. Upstreamable. | [#1743](https://github.com/nmorabowen/OpenSees/pull/1743) |
| `SRC/element/shell/ASDShellT3.cpp` | `// Ladruno WP-1571`: as `ASDShellQ4.cpp`, without #1624 and without the held shell. | [#1743](https://github.com/nmorabowen/OpenSees/pull/1743) |
| `SRC/element/shell/ASDShellT3.h` | `// Ladruno WP-1571`: the same flag. | [#1743](https://github.com/nmorabowen/OpenSees/pull/1743) |
| `SRC/element/shell/ASDShellT3CorotationalTransformation.h` | `// Ladruno WP-1571` (#1572): the same. Upstreamable. | [#1743](https://github.com/nmorabowen/OpenSees/pull/1743) |
