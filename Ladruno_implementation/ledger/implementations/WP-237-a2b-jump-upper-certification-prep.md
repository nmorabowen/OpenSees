---
wp: WP-237
title: "WP-237b A2b — robust, fast certification preparation of the frictional jump Upper"
pr: "#1122"
date: 2026-12-05
status: "PR open (draft)"
section: "table"
---
| **WP-237b A2b — jump-Upper certification preparation** (reference assembler, producer side only; the problem and the checker are unchanged). Track E (#1118) found fixed and roller phi20 left estimates past about 3k tets and fixed phi30 timing out. (1) `result_document` polishes the stored Upper field and its interior field onto the 17.4 step-2 rows augmented by the declared face `Z` (`polish_upper_field`, at most `POLISH_MAX_MOVE = 1e-4`); the value is the polished field's, `objective` stays the solver's `c^T x`. (2) The apex clearance field of `find_apex_zero` is reused as the interior field when it clears every raised condition by `INTERIOR_REUSE_MIN = 1e-5` of its scale (else the full construction runs), and is scaled to the candidate when the rows are homogeneous (`scale_interior_field`). (3) The clearance program runs on faer (`CLEARANCE_SOLVE_METHOD`) with a proximal term (`CLEARANCE_REGULARIZATION = 1e-3`); the second solve retries every condition below its cap (`SECOND_SOLVE_PASSES`). Also carries 237d's f82014c05 (retries, `Z_APEX_ARGUMENT_REL = 1e-4`, partial second solve). Evidence (Clarabel 0.11.1 faer, esmeralda 32 threads): fixed phi20 3,421 tets 20.581 to 20.606, 7,946 tets 18.875 (was estimate 18.85); roller phi20 7,987 tets 18.892; fixed phi30 3,495 tets 45.716 in 3,111 s, peak 3.55 GB (was a 2 h timeout). | producer tooling | **none — no new classes** | `tests/limit_reference.py`, `tests/test_limit_reference.py` | PR open (draft) | [#1122](https://github.com/nmorabowen/OpenSees/pull/1122) |
