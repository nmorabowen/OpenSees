---
wp: WP-1499
title: "ASDShellQ4, ASDShellT3 and LayeredShellFiberSection: four state and drilling bugs (#1498, #1499, #1331, #1415)"
date: 2026-12-27
pr: "#1570"
files: ["`SRC/element/shell/ASDShellQ4.cpp`", "`SRC/element/shell/ASDShellQ4.h`", "`SRC/element/shell/ASDShellT3.cpp`", "`SRC/material/section/LayeredShellFiberSection.cpp`", "`SRC/material/section/LayeredShellFiberSection.h`", "`SRC/material/Material.h`"]
---
| `SRC/element/shell/ASDShellQ4.cpp` | `// Ladruno WP-1499`. **#1498:** the drilling matrix at the centre computes its own Jacobian; it used the one the last shell on the thread had left (`-noeas` only; the lumped-mass reuse of WP-308 now covers `-noeas` too). **#1499:** a revert puts back the condensation data of the commit, and the update that follows a revert or a restore leaves the enhanced DOFs alone; `reset` clears them; the `-drillingNL` reference is no longer overwritten in the revert; `recvSelf` sets `m_drill_mode`. **#1415:** `-drillingNL` reads a damage only from components with more than 1e-6 of the elastic energy of the increment. **#1331:** `getInitialStiff` leaves the condensation data as it found them and takes no drilling damage. Upstreamable. | [#1570](https://github.com/nmorabowen/OpenSees/pull/1570) |
| `SRC/element/shell/ASDShellQ4.h` | `// Ladruno WP-1499`: `EASData` keeps the condensation data of the last commit and two flags; `AGQIupdate` returns whether they stay. Upstreamable. | [#1570](https://github.com/nmorabowen/OpenSees/pull/1570) |
| `SRC/element/shell/ASDShellT3.cpp` | `// Ladruno WP-1499`: the `-drillingNL` reference in the revert and `m_drill_mode` in `recvSelf` (#1499), the energy share (#1415), no drilling damage in the initial stiffness (#1331). Upstreamable. | [#1570](https://github.com/nmorabowen/OpenSees/pull/1570) |
| `SRC/material/section/LayeredShellFiberSection.cpp` | `// Ladruno WP-1499` (#1331): `getInitialTangent()` sums the initial tangents of the layers (`formTangent`, shared with `getSectionTangent`), kept under the switch of WP-308. Upstreamable without the stored copy. | [#1570](https://github.com/nmorabowen/OpenSees/pull/1570) |
| `SRC/material/section/LayeredShellFiberSection.h` | `// Ladruno WP-1499` (#1331): members of the above; the inline `getInitialTangent()` that returned the current tangent is gone. | [#1570](https://github.com/nmorabowen/OpenSees/pull/1570) |
| `SRC/material/Material.h` | `// Ladruno WP-1499`: comment only. `ladrunoResponseStored()` true also promises a constant `getInitialTangent()`. | [#1570](https://github.com/nmorabowen/OpenSees/pull/1570) |
