---
wp: WP-237f
title: "limitAnalysis: the C++ engine of certified limit analysis, part 1 (the program, without a solver)"
date: 2027-01-01
status: "draft"
section: "table"
---
| **WP-237f — the limit-analysis engine, part 1.** The layout of its two files and their converter: the problem `<stem>.la.h5`, which stands for the contract's problem record and keeps its hash, and the exported program `<stem>.<query>.<formulation-id>.program.h5`. Every P0 case and stored problem goes through the problem file and back with the same hash, and every refusal code has a malformed file. No engine code yet. | contract | — | `Ladruno_implementation/237f_limit_files.md`, `tests/limit_problem_file.py`, `tests/test_limit_problem_file.py` | draft | — |
