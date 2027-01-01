---
wp: WP-1653
title: "WP-1653 — CI: Zone-A runs the classic Tcl tests"
date: 2026-12-28
pr: "#1654"
status: "draft"
section: "table"
---
| **WP-1653 — CI: Zone-A runs the classic Tcl tests** — Zone-A built `build/Release/OpenSees` and then skipped 300 cases in 53 files, because they look for the program in `dist/bin` (#1653 counted 102, from the log, where `pytest -v` cuts the reasons). The pytest step now sets `LADRUNO_TCL_EXE`, and so does `build.sh test`. Files with a path of their own (`test_wp188`, `189`, `193` through 188, `197`, `213`, `215`, `216`, `223`, `test_ladruno_hs_material`, `test_ladruno_force_beam_column`, the two `test_eigen_*`, `test_membrane_exit_teardown`, `test_ladruno_sanisand`) read the variable, most through the new `tests/_tcl_exe.py`. The guard is in `tests/conftest.py`: while the program is there, a skip whose reason names `OpenSees` is a failure (self-test `tests/test_tcl_skip_guard.py`). Two skips are new and true: FEAST needs MKL (`test_wp183`), and the wall-time comparison of `test_wp193` does not run on a shared CI machine. | CI | — | `.github/workflows/ladruno.yml`, `Ladruno_scripts/build.sh`, `tests/conftest.py`, `tests/_tcl_exe.py`, `tests/test_tcl_skip_guard.py`, 15 `tests/test_*.py` | draft | [#1654](https://github.com/nmorabowen/OpenSees/pull/1654) |
