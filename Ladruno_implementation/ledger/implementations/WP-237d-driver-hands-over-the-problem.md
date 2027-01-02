---
wp: WP-237d
title: "Limit-analysis solver study: older certificates count again, with their problem"
pr: "#1807"
date: 2027-01-02
status: "draft"
section: "table"
---
| **WP-237d — the solver study driver hands the problem to the checker.** Since checker 0.3.3 (#1773) a certificate of 0.3.1 or 0.3.2 counts only together with its problem (`problem_missing`). `solver_study.py` did not pass it, so its table refused every older certificate: too much, never too little. `read_gate` and the `bracket` call now pass the problem that the worker stored with the result, and `certify` passes the one it has just checked. Without a problem file the older certificates are refused and those of 0.3.3 count alone; a file that is empty or cut is listed in `file_notes` and does not stop the table. On the stored study of 2026-12-24 (214 rows) the table reads 159 of 159 current certificates again, each with its recorded value, and forms 99 brackets; before, none. No gate verdict changes, because the contract's evaluator always held each record against the problem that it builds itself. | `Ladruno_files/testbed/limit_analysis/solver_study.py`, `test_solver_study.py` | tests: both older versions and the current one, with the problem whole, lost, empty and cut; a mixed pair; a problem file that is not the certificate's |
