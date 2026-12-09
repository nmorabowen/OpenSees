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
| `d1a_thread_snapshot_3d8cac4ae.txt` | process OS threads at OMP = MKL = 1 vs 8 (`Ladruno_scripts/wp260f_threadcount.py`) | `3d8cac4ae` | **regenerated** (the original run was console only; same numbers: 4 vs 11) |

`3d8cac4ae..HEAD` touches no SRC file, so the `3d8cac4ae` binary is the code at HEAD.
