---
wp: WP-1675
title: "WP-1675 — tests: one lookup of the Python engine, also on Linux"
date: 2026-12-31
pr: "#1689"
status: "draft"
section: "table"
---
| **WP-1675 — tests: one lookup of the Python engine, also on Linux** — 26 test files looked for `dist/bin/opensees.pyd` and were skipped whole in Zone-A, which has `opensees.so` in `tests/` and `build/Release`. `engine_dir()` in `tests/_engine.py` now finds the engine for all of them, and `bind_worktree_engine()` takes a byte-for-byte copy of the loaded module for the same build, so it is never imported twice. 100 zone_a cases run on Linux for the first time: `test_ladruno_up_ddm`, `test_wp133`, `test_wp135`, `test_pdmy01_plastic_strain`, 18 cases of `test_wp260c2`, 4 of the 8 of `test_wp305` (the others need PARDISO) and one of `test_relative_mass_damping`; the zone_b files keep their mark. The guard of #1653 in `tests/conftest.py` covers the engine and files skipped at import. `test_wp133` and `test_wp135` compare with their recordings on the arithmetic of the recordings, in a child process, on Windows only; the claims about the brake run everywhere, with Newton, and those about the substep cap with bounds that hold on any arithmetic. Self-test: `tests/test_wp1675_engine_lookup.py`. | CI | — | `tests/_engine.py`, `tests/conftest.py`, `tests/test_wp1675_engine_lookup.py`, 38 other `tests/` files, `Ladruno_scripts/ci_run_pytest.py`, `Ladruno_scripts/wp260c2_gbyte.py` | draft | [#1689](https://github.com/nmorabowen/OpenSees/pull/1689) |
