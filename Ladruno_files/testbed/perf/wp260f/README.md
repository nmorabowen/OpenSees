# WP-260f raw evidence (review-protocol §0 rule 1)

Windows, nmb, not quiet; nothing here is a timing claim (the `seconds` columns are operator wall clock).

| File | What | Binary (`ladrunoBuild`) | Provenance |
|---|---|---|---|
| `gate_a3c2d3bf5.txt` | determinism gate, `pytest -v` result lines (grep of PASSED/FAILED), 18 / 18 | `a3c2d3bf5` | original run, kept |
| `race_stress_a3c2d3bf5.json` | race stress, 9 decks x 10 at 8 threads, 0 mismatches. Its `d4` is the 2D refused (serial) deck; the three decks added after (d4_3d, d4dp, brick_sas, 0 / 30) were printed to the console only and that output was **not kept** | `a3c2d3bf5` | original run, kept |
| `mutation_stiff_static_diffstat.txt` | the mutant's `git diff --stat` (LadrunoBrick.h:293, LadrunoBrick.cpp:86: `stiff` a plain static) as the build log recorded it | mutant on `3d8cac4ae` | original build log head |
| `mutation_stiff_static_gate.txt` | gate on the mutant, `pytest -v` result lines (grep): 10 failed, 8 passed. The full failure tracebacks were **not kept** | mutant | original run, kept |
| `gate_3d8cac4ae.log` | determinism gate, full `pytest -v` output, 18 / 18 | `3d8cac4ae` | **regenerated** for this commit (the original final run kept only its summary line, `18 passed`) |
| `race_stress_3d8cac4ae.json`, `.log` | race stress, 11 decks x 10 at 8 threads, 0 / 110 | `3d8cac4ae` | **regenerated** for this commit (the original final run kept only `TOTAL mismatches: 0`) |
| `d1a_thread_snapshot_3d8cac4ae.txt` | process OS threads at OMP = MKL = 1 vs 8 (Pardiso and BandGeneral: the OpenMP pool) (`Ladruno_scripts/wp260f_threadcount.py`) | `3d8cac4ae` | **regenerated** (the original run was console only; same numbers: 4 vs 11) |

| `gate_8441d035b.log` | determinism gate after merging origin/ladruno (WP-279 lazy dual), full `pytest -v`, 18 / 18 | `8441d035b` | original run |
| `race_stress_8441d035b.json`, `.log` | race stress after the merge, 11 decks x 10 at 8 threads, 0 / 110 | `8441d035b` | original run |
| `wp279_tests_8441d035b.log` | WP-279's own tests on the merged build: `test_wp279_sanisand_lazy_dual_threads.py`, `test_wp279_sanisand_lazy_dual.py`, `test_wp279_sanisand_lazy_dual_cpp.py`, `test_ladruno_sanisand_kernel_cpp.py`, full `pytest -v`, 53 / 53 | `8441d035b` | original run |

The `3d8cac4ae` files predate the merge of origin/ladruno at `ec0b6b700`; the `8441d035b` files
are the current build (5-target `build.bat`, `ladrunoBuild` = `8441d035b` on OpenSees.exe and
opensees.pyd). Later commits that touch no SRC file leave that binary the code at HEAD.

The d1a thread snapshot (4 vs 11 threads) shows the same 11 with `system BandGeneral`: the extra
threads are the OpenMP pool's workers, not PARDISO-specific.
