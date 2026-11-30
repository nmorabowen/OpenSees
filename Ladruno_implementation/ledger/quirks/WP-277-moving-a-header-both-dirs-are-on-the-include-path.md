---
wp: WP-277
title: "Moving a fork header: every SRC directory with a .h is on the MSVC include path, so the old and new copies both resolve"
pr: "#1211"
date: 2026-11-30
status: "resolved in WP-277"
---
### `<LadrunoDual.h>` resolves to whichever directory the CMake glob lists first

- **How the include path is built:** the root `CMakeLists.txt` runs `file(GLOB_RECURSE ...
  ${OPS_SRC_DIR}/*.h)` and adds every directory that holds a header to `include_directories`.
  A header-only fork file needs no CMake list entry to be found.
- **So a move must leave a forwarding stub.** WP-277 moved `LadrunoDual.h` from
  `SRC/material/nD/` to `SRC/utility/`. Both directories stay on the include path, so
  `<LadrunoDual.h>` can resolve to either one. The stub at the old path does only
  `#include "../../utility/LadrunoDual.h"`, under its own guard (`LadrunoDual_forward_h`), so
  either resolution yields the same single definition. Never put code in the stub: a
  translation unit that reaches the other copy first would not see it. The g++ checks that
  pass `-I SRC/material/nD` reach the stub; new ones pass `-I SRC/utility`.
- **CMake header lists:** `LadrunoDual.h` was in no `target_sources` list before the move and is
  in none after it. `SRC/utility/CMakeLists.txt` is an upstream file, and listing the header
  there would be a vanilla edit for an IDE-only effect, so WP-277 leaves it unlisted.
- **Both copies need a stamp:** both paths are in `Ladruno_scripts/stamp_headers.py` `GLOBS`,
  and `--check` fails on an unstamped stub.
