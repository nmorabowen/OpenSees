---
wp: WP-1494
title: "ops_TheActiveElement no longer points to a deleted element"
date: 2027-01-01
pr: "#1782"
files: ["`SRC/element/Element.cpp`"]
---
| `SRC/element/Element.cpp` | `// Ladruno WP-1494`: `~Element()` sets `ops_TheActiveElement` to 0 if it points to the element that goes. After `wipe` or `remove element` the first trial of a material with a crack band, or of `ASDSteel1D`, asked a deleted element for its size, and the process crashed. Upstreamable: upstream has the same pointer. | [#1782](https://github.com/nmorabowen/OpenSees/pull/1782) |
