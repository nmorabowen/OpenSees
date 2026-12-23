# WP-260q: constrained elements updated once — measured gain (2026-12-19/20)

One binary, `448b16c5f` (the code of this PR; later commits change only the id, tests and
docs). A/B inside one job on one exclusive Linux node: `LADRUNO_ENFORCESPS_TWICE=1`
restores the upstream double update ("twice"), unset is the fix ("once"). The two arms run
interleaved per deck, so drift hits both. `--max-load 10.0`; every record's outside load
was at most 0.22 %.

## Whole-run gain (twice / once, median wall time)

| Deck | Integrator path | 1 thread [L] / [S] | 8 threads [L] / [S] | Source |
|---|---|---|---|---|
| d1b brick, Concrete3D | DisplacementControl | **1.35x / 1.44x** | **2.92x / 3.03x** | job 17850, profiler off, 3 reps |
| d3b CPML, ExplicitBathe | `updateDomain(t, dT)` | 1.21x / 1.26x | 1.34x / 1.57x | job 17850, profiler off, 3 reps |
| d3a CPML, CentralDifferenceLadruno | `updateDomain(t, dT)` | 1.16x / 1.21x | 1.20x / 1.32x | job 17850, profiler off, 3 reps |
| d2 CPML wave, Newmark | `updateDomain(t, dT)` | 1.07x / 1.15x | 1.15x / 1.36x | job 18552, profiled `coarse` (the harness builds d2's H5DRM input; `time_off.py` cannot), 2 runs x 3 reps |

- **The 8-thread gain is larger than the 1-thread one:** the handler's element updates ran
  serially, outside the threaded `Domain::update()`, so at 8 threads they were a much
  larger share of the run. d1b[L] now scales 5.0x from 1 to 8 threads (it scaled 2.5x
  on the WP-260w1 re-baseline).
- **The removed share** (`upd_constrained`, profiled table on the fix, job 17850): d1b
  0.5 % / 0.3 % (was 26.4 % / 32.6 % on `RESULTS_325bac210.md`), d3a 3.7 % / 1.8 %
  (18.2 / 19.7), d3b 4.6 % / 2.0 % (26.3 / 30.1), d2 8.2 % / 10.5 % (14.1 / 22.1). The
  column counts all time between `newStep`/`update` and `Domain::update`, not only element
  updates. On d1b the test's deep probe counts 0 handler element updates on the fix; what
  is left on d2 (and d3a/d3b) is not broken down here.
- **Nodes:** job 17850 ran on a 16-core Zen 3 node, job 18552 on the 16-core Zen 5 node of
  the WP-260 tables. Each gain compares arms within one job; absolute times are not
  comparable across the two nodes or with `RESULTS_325bac210.md`.
- **Answers unchanged:** `tests/test_wp260q_enforcesps_once.py` checks node displacements
  (and velocities) byte for byte on all four decks, twice vs once.

## Files (`timing/`)

Host paths replaced by `<campaign>` / `<job-tmp>`, node names by `<node>`.

- `job17850_off_ab.records.json` — every profiler-off record of d1b/d3a/d3b, both arms
  (`arm`: twice/once); the d2 attempts in it are the failed ones (`ok: false`).
- `job17850_table_448b16c5f.manifest.json` — the profiled table on the fix (d1b, d2, d3a, d3b).
- `job18552_d2_{twice,once}_r{1,2}.manifest.json` — the d2 A/B.
