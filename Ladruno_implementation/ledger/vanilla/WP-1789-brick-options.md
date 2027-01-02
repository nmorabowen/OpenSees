---
wp: WP-1789
title: "stdBrick, bbarBrick, bbarBrickWithSensitivity: one reader for the words after the material tag"
date: 2027-01-01
pr: "#1815"
files: ["`SRC/element/brick/Brick.{cpp,h}`", "`SRC/element/brick/TclBrickCommand.cpp`", "`SRC/element/brick/BbarBrick.cpp`", "`SRC/element/brick/BbarBrickWithSensitivity.cpp`"]
table: "upstreamable"
---
| `SRC/element/brick/Brick.{cpp,h}` | `// Ladruno #1789` `OPS_BrickOptions` reads three body forces, `-lumped` and `-damp <tag>` in any order, for the three bricks, in Python and in classic Tcl. A word it does not know, an option without its value, one or two body forces and `-damp` on a B-bar brick, which takes no damping object, are errors that name the element. Classic Tcl dropped them without a message, and Python dropped the words it did not know and a fourth number. Python still takes one or two body forces right after the material tag, with zero for the rest, but not after an option (`-damp 7 8`). Gate: `tests/test_wp1789_brick_options.py`. | [#1815](https://github.com/nmorabowen/OpenSees/pull/1815) |
| `SRC/element/brick/TclBrickCommand.cpp` | `// Ladruno #1789` Calls it. The command knew `-lumped` as the last word only, and the rest only when it was 2, 3 or 5 words long. | [#1815](https://github.com/nmorabowen/OpenSees/pull/1815) |
| `SRC/element/brick/BbarBrick.cpp` | `// Ladruno #1789` The Python parser calls it. | [#1815](https://github.com/nmorabowen/OpenSees/pull/1815) |
| `SRC/element/brick/BbarBrickWithSensitivity.cpp` | `// Ladruno #1789` The Python parser calls it. | [#1815](https://github.com/nmorabowen/OpenSees/pull/1815) |
