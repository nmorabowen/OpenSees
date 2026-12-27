---
wp: WP-317
title: "A load pattern that names a removed node or element segfaults the next analyze"
pr: "#1434"
date: 2026-12-23
status: "open (documented; no source change)"
---
### A load pattern that names a removed node or element segfaults the next `analyze`
- **Bites:** the second lift of a staged excavation. The equivalent-force ramp of lift 1 loads nodes that lift 2 removes; the ramp is at 0 by then, but the next `analyze` kills the process (exit 139). It bites the FIRST lift when the original ground's gravity is one pattern for all elements, as `eleLoad -range 1 $n -type -selfWeight` or as nodal weights. OpenSeesPy takes the whole Python session with it.
- **Why:** `NodalLoad` keeps `myNodePtr` from its first use and `ElementalLoad` keeps `theElement` from `setDomain`; both apply the load through that pointer. `remove node` / `remove element` delete the object and tell no load pattern. The load factor does not matter: `applyLoad` runs at factor 0 too.
- **Do this:** remove every pattern that names the object before the next `analyze`. For an excavation: `remove loadPattern` the ramp when it has reached 0, and give each excavated block its own gravity pattern, with only the weight of the elements removed with it, or put the weight in the element (`b1 b2` of `quad`), which needs no pattern.
- **Measured (WP-317, six-quad LadrunoHS column, two lifts):** one shared pattern of `eleLoad`, and one of nodal weights: exit 139 at lift 1. One pattern per lift, and `b1 b2`: rc 0 at all 20 steps, base stress at its own weight. `tests/test_wp317_hs_documented_recipes.py` runs the clean route; the crash is not reproduced in a test because it kills the interpreter.
- **Same family:** `WP-294-element-recorder-on-removed-element-segfaults`.
