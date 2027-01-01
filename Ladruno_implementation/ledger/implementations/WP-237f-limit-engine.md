---
wp: WP-237f
title: "limitAnalysis: the C++ engine of certified limit analysis, part 1 (the program, without a solver)"
pr: "#1696"
date: 2027-01-01
status: "draft"
section: "table"
---
| **WP-237f — the limit-analysis engine, part 1.** The command `limitAnalysis` (`problem`, `export`, `info`, `reset`; Python and classic Tcl, refused in SP and MP) reads a problem from `<stem>.la.h5`, refuses it with the contract's codes, rebuilds its hash, and writes the conic program of one query and one formulation to `<stem>.<query>.<formulation-id>.program.h5`: `lower.p1d-vertex.v0`, `upper.p2c-vertex.v0` or `upper.p2d-jump-bernstein.v0`. Von Mises and Drucker-Prager, in a registry of its own. No solver yet. 41,154 tetrahedra with the jump Upper (3.7 million variables) assemble in 1.7 s with 0.4 GiB. Known fields through every row, the stored results in the exported rows, `validate_program` on every P0 case, a malformed file for every refusal code a file can reach, and mutation family `LIMIT`. Guide: [[237_ladruno_limit_analysis_guide]]; files: [[237f_limit_files]]. | command | — | `SRC/analysis/limit/*`, `Ladruno_implementation/237_ladruno_limit_analysis_guide.md`, `Ladruno_implementation/237f_limit_files.md`, `tests/limit_problem_file.py`, `tests/test_limit_problem_file.py`, `tests/test_limit_engine.py`, `tests/test_limit_engine_command.py`, `tests/ladruno_limit_engine_harness.py`, `tests/ladruno_limit_bad_files.py` | draft | WP-237f [#1696](https://github.com/nmorabowen/OpenSees/pull/1696) |
