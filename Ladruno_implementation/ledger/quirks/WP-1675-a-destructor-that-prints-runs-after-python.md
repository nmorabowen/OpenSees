---
wp: WP-1675
title: "A destructor that prints can run after Python has shut down"
date: 2026-12-31
pr: "#1689"
---
### A destructor that prints can run after Python has shut down

- **Bites:** a Python script that ends without `ops.wipe()` finishes, prints its results and then dies with a
  segmentation fault (exit code 139, -11 in `subprocess`). Seen on Linux with Python 3.11 whenever
  `KrylovNewton -reuseFactor` is alive at the exit (#1612); Windows with Python 3.12 printed and ended with 0.
- **Why:** the model is wiped in a `Py_AtExit` function, which Python calls at the end of its own shutdown.
  `~LadrunoFactorReuse` prints its final statistics to `opserr`, and under openseespy that is a call into Python.
  `PyGILState_Check()` does not protect it: it answers 1 once Python is finalized.
- **Workaround/status:** repaired in `PythonStream` (#1689), which writes to the C `stderr` after the shutdown. With an
  older engine end the script with `ops.wipe()`. A new destructor may print, but must not call Python in another way.
- **Test:** `tests/test_wp1612_print_at_exit.py`; a child process that compares results must check its exit code too.
