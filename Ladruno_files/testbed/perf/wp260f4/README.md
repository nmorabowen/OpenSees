# WP-260f4 raw evidence (adaptive chunk in `ladruno_parallelFor`)

Windows workstation (16 hardware threads), not quiet. Nothing here is a timing claim.
Binary: `b6d6395a5` from a full 5-target `Ladruno_scripts\build.bat`. Later commits on the branch touch no SRC file.
Interpreter: CPython 3.12. The tests ran through `ci_run_pytest.py -S --expect-sha`, so the engine stamp was asserted.

| File | What |
|---|---|
| `bitcheck_threads.py` | Driver. Per (deck, threads), a child builds the WP-260 harness deck (`Ladruno_scripts/wp260_profiles/decks.py`, smoke size), runs it, and hashes every node displacement and element force as `float.hex`. `MKL_NUM_THREADS=1` (quirk WP-260f MKL dgesv), `OMP_NUM_THREADS` = threads. `threaded` = the loop announced THREADED. |
| `bitcheck_threads_b6d6395a5.txt` | d1a / d1b / d3c / d5 at 1 / 2 / 4 / 8 threads: one hash per deck, 16 / 16 IDENTICAL. d5 (4 elements) now announces THREADED at 2 / 4 / 8. The d1a and d3c hashes equal the WP-260f record (`../wp260f/bitcheck_8de09c23a.txt`, 1T). |
| `gate_d5_b6d6395a5.txt` | `test_wp260f_element_threads.py -k d5 -v`: `d5` and the new `d5_4` (the profiled 4 elements), 1 vs 2 / 4 / 8 bit-identical, 2 / 2 passed. |
| `tests_b6d6395a5.log` | Every `tests/test_*.py` that names `ladrunoThreads` (26 files): 523 passed, 1 xfailed, 3 failed. All 3 failures reproduce on `db34119fe` (WP-311 on the same base, without this change). `test_ladruno_imk_beam_3d_simultaneous_biaxial_and_shear_hinge_softening` is #1169 / #1214. The two `test_ladruno_mpm_contact_engine` refusal tests are #1357 (MSVC encodes the `§` in the message as 0xA7). |

**Not yet run:** the d5 timing at 1T and 8T on the WP-260 cluster node. It needs an owner-opened window: one exclusive node, `run_profiles.py --full`, `--max-load 10.0`.

## After merging ladruno (WP-260f3 row-owned scatter), build dc9c413dc

`bitcheck_threads_dc9c413dc.txt`: 16/16 IDENTICAL at 1/2/4/8T, with the same four hashes as b6d6395a5. The merge brought two new `ladruno_parallelFor` callers that the adaptive chunk now reaches, the per-chunk FE compute and the fast-scatter stencil fill. Neither moves a result. `test_threaded_equal_serial[d5]` and `[d5_4]` pass on this build.
