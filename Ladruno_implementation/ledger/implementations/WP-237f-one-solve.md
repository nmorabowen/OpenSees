---
wp: WP-237f
title: "limitAnalysis solve: one conic program through a solver adapter, its value and the .ladruno file (part 2a)"
pr: "#1813"
date: 2027-01-02
status: "draft"
section: "table"
class_tags: ["ELE_TAG_LadrunoLimitTet10=33030"]
---
| **WP-237f — the limit-analysis engine, part 2a: one solve.** `limitAnalysis solve` builds the program of one query and one formulation, gives it to a conic solver, takes the fields out of the solution, recomputes the value from the stored fields (contract 17.4 step 6, never the solver's objective) and stores the result in `<stem>.ladruno` as [[237f_limit_results]] says. The solver is a shared library behind a small versioned C interface (`LadrunoLimitAdapter.h`), found by `-adapter`, by `LADRUNO_LIMIT_ADAPTER` or beside the program; the fork links none, and without one the command refuses and says what is missing. Settings, attempts and statuses follow [[237f_solve_steps]]: a time limit gives no number, and a solve without a value never removes an earlier one and is reported. A Lower is solved in units of its own, tested, and gets the interior field that the checker needs when there are fixed loads. Every value is an estimate until the independent checker has certified it. Tested without a solver: a fake adapter gives back stored vectors (`tests/test_limit_engine_solve.py`). | command | 33030 | `SRC/analysis/limit/LadrunoLimitAdapter.h`, `SRC/analysis/limit/LadrunoLimitSolver.*`, `SRC/analysis/limit/LadrunoLimitLower.*`, `SRC/analysis/limit/LadrunoLimitResult.*`, `SRC/analysis/limit/LadrunoLimitRecord.h`, `SRC/analysis/limit/LadrunoLimitAssembler.*`, `SRC/analysis/limit/LadrunoLimitIO.*`, `SRC/analysis/limit/OPS_LadrunoLimit.cpp`, `tests/ladruno_limit_fake_adapter.c`, `tests/test_limit_engine_solve.py` | draft | WP-237f [#1813](https://github.com/nmorabowen/OpenSees/pull/1813) |
