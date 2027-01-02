---
wp: WP-237f
title: "State that is not a material's is cleared in the two `wipe` commands, not in OPS_clearAllNDMaterial()"
date: 2027-01-01
---
### State that is not a material's is cleared in the two `wipe` commands, not in OPS_clearAllNDMaterial()

- **Bites:** `OPS_clearAllNDMaterial()` in `SRC/material/nD/NDMaterial.cpp` looks like the one place that every `wipe` reaches. But the tests
  `test_wp260s_asd_ps_kernel_cpp.py`, `test_wp278_sanisand_dual_window_cpp.py` and `test_wp279_sanisand_lazy_dual_cpp.py` compile that file alone
  with a few materials, so a call to anything else there leaves an undefined symbol and they stop linking. The full build does not show it.
- **These tests skip without a C++ compiler.** Some compute nodes of Esmeralda have no `g++`, and a full run there skips about 290 tests and looks
  clean. Check for `g++` on the node before such a run is believed.
- **Workaround:** call the reset in `OpenSeesCommands::wipe()` (`SRC/interpreter/OpenSeesCommands.cpp`) and in `wipeModel()`
  (`SRC/tcl/commands.cpp`).
- Learned 2027-01-01 (WP-237f), from the full Linux suite of #1696.
