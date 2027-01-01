---
wp: WP-1675
title: "PythonStream prints to the C stderr once Python has shut down (#1612)"
date: 2026-12-31
pr: "#1689"
files: ["`SRC/interpreter/PythonStream.h`"]
---
| `SRC/interpreter/PythonStream.h` | `// Ladruno #1612`: `err_out` also takes the C `stderr` path of WP-258 when `!Py_IsInitialized()`. The module's `Py_AtExit` cleanup wipes the model after Python has shut down; a destructor that prints there (`~LadrunoFactorReuse`, final statistics of `KrylovNewton -reuseFactor`) reached `PySys_FormatStderr` without a thread state, because `PyGILState_Check()` answers 1 once Python is finalized. Segmentation fault at the exit of every such script without `wipe` (Linux, Python 3.11). Prints while Python runs are unchanged. Upstream code; not filed. | [#1689](https://github.com/nmorabowen/OpenSees/pull/1689) |
