# WP-260f4 raw evidence (adaptive chunk in `ladruno_parallelFor`)

First part: Windows workstation (16 hardware threads), not quiet, no timing claim. The timing is in the last section.
Binary: `b6d6395a5` from a full 5-target `Ladruno_scripts\build.bat`. Later commits on the branch touch no SRC file.
Interpreter: CPython 3.12. The tests ran through `ci_run_pytest.py -S --expect-sha`, so the engine stamp was asserted.

| File | What |
|---|---|
| `bitcheck_threads.py` | Driver. Per (deck, threads), a child builds the WP-260 harness deck (`Ladruno_scripts/wp260_profiles/decks.py`, smoke size), runs it, and hashes every node displacement and element force as `float.hex`. `MKL_NUM_THREADS=1` (quirk WP-260f MKL dgesv), `OMP_NUM_THREADS` = threads. `threaded` = the loop announced THREADED. |
| `bitcheck_threads_b6d6395a5.txt` | d1a / d1b / d3c / d5 at 1 / 2 / 4 / 8 threads: one hash per deck, 16 / 16 IDENTICAL. d5 (4 elements) now announces THREADED at 2 / 4 / 8. The d1a and d3c hashes equal the WP-260f record (`../wp260f/bitcheck_8de09c23a.txt`, 1T). |
| `gate_d5_b6d6395a5.txt` | `test_wp260f_element_threads.py -k d5 -v`: `d5` and the new `d5_4` (the profiled 4 elements), 1 vs 2 / 4 / 8 bit-identical, 2 / 2 passed. |
| `tests_b6d6395a5.log` | Every `tests/test_*.py` that names `ladrunoThreads` (26 files): 523 passed, 1 xfailed, 3 failed. All 3 failures reproduce on `db34119fe` (WP-311 on the same base, without this change). `test_ladruno_imk_beam_3d_simultaneous_biaxial_and_shear_hinge_softening` is #1169 / #1214. The two `test_ladruno_mpm_contact_engine` refusal tests are #1357 (MSVC encodes the `§` in the message as 0xA7). |

## After merging ladruno (WP-260f3 row-owned scatter), build dc9c413dc

`bitcheck_threads_dc9c413dc.txt`: 16/16 IDENTICAL at 1/2/4/8T, with the same four hashes as b6d6395a5. The merge brought two new `ladruno_parallelFor` callers that the adaptive chunk now reaches, the per-chunk FE compute and the fast-scatter stencil fill. Neither moves a result. `test_threaded_equal_serial[d5]` and `[d5_4]` pass on this build.

## Timing and bit identity on Linux (2026-12-27)

One exclusive cluster node, opened by the owner. Before = `4b82b4f8b`, the `ladruno` commit in this branch; after = `16d507220`.

- `timing_16d507220.txt`: **d5 (4 elements) 3.1x at 4 and at 8 threads** (8.81 s to 2.87 s at 8), 1.00x at 1 thread. d3a 1.16x at 8 threads, not predicted, cause not traced. d1a, d1b, d3c and d6a are unchanged at 8 threads (within 2 %).
- `bitcheck_linux_16d507220.txt`: both builds, d1a / d1b / d3c / d5 / d6a (smoke) and d3a / d3b (S) at 1 / 2 / 4 / 8 threads, 28 / 28 IDENTICAL, one hash per deck. d3a and d3b print `threaded: false` because only part of their loops is threaded, and the driver looks for the full message.
