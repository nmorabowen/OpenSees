# WP-260w1: the profiler's own cost, before and after (2026-12-12)

One exclusive Linux node (the node of the #1158 table), 3 reps per mode, median, `--max-load 10.0`, harness `run_profiles.py` at #1158's `d9828b215` (`1t_deep`, `1t_coarse`, `nt_coarse` at 8 threads) plus `time_off.py` (the same decks with the profiler off). Builds: `f559ab0f6` (parent, `ladruno`) and `9cb9a1322` (the fix: per-scope CPU opt-in, SAS-ME sub-stage scopes deep-only). The code under test is identical to `5c6d8431e`; `9cb9a1322` only adds docs.

## Profiler share of the run (profiled time / unprofiled time − 1)

| Deck | Mode | Before | After |
|---|---|---|---|
| d1a[L] | 1 thread, coarse | 68.97 s vs 15.45 s off: **+346 %** | 15.80 s vs 15.40 s off: **+2.6 %** |
| d1a[L] | 8 threads, coarse | 33.72 s vs 2.38 s off: **+1316 %** | 2.46 s vs 2.38 s off: **+3.7 %** |
| d1a[S] | 1 thread, coarse | 19.38 s vs 4.02 s off: +383 % | 4.06 s vs 4.01 s off: +1.4 % |
| d1a[S] | 8 threads, coarse | 9.69 s vs 0.57 s off: +1591 % | 0.59 s vs 0.57 s off: +3.9 % |
| d1a[L] | 1 thread, deep | 69.25 s: +348 % | 24.90 s: +62 % (deep is opt-in and now holds the 200 M sub-stage scopes) |

- **The fix does not change the solver:** profiler off, d1a is 1.00x at 1 and 8 threads.
- **d1b is unchanged** (1.00-1.02x in every mode): its profiled runs make well under 0.1 M scopes, so the profiler was never most of its time.
- **The profiler cost was worst at 8 threads:** profiled d1a[L] took 33.7 s there, against 2.4 s unprofiled. In this build 260f's threaded element loop runs the SAS-ME scopes on 8 threads at once, and each old clock read walked every live thread. (#1242 traced the #1158 table's 0.90x at 8 threads, on an older binary with serial loops, to the same clock read; this run does not re-measure that binary.)

## Full table

| pkg | deck | size | mode | before s (n) | after s (n) | G = before/after | spread b/a | max ext load % | threaded (after) |
|---|---|---|---|---|---|---|---|---|---|
| w1 | d1a_brick_sanisand | L | 1t_coarse | 68.969 (3) | 15.802 (3) | 4.36x | 0.3% / 0.4% | 0.0 | no (1T) |
| w1 | d1a_brick_sanisand | L | 1t_deep | 69.245 (3) | 24.899 (3) | 2.78x | 0.3% / 0.2% | 0.0 | no (1T) |
| w1 | d1a_brick_sanisand | L | 1t_off | 15.447 (3) | 15.400 (3) | 1.00x | 0.3% / 0.4% | 0.0 | no (1T) |
| w1 | d1a_brick_sanisand | L | nt_coarse | 33.724 (3) | 2.464 (3) | 13.68x | 2.0% / 1.2% | 0.04 | yes (8T) |
| w1 | d1a_brick_sanisand | L | nt_off | 2.382 (3) | 2.375 (3) | 1.00x | 0.7% / 1.1% | 0.08 | yes (8T) |
| w1 | d1a_brick_sanisand | S | 1t_coarse | 19.384 (3) | 4.062 (3) | 4.77x | 1.7% / 0.4% | 0.01 | no (1T) |
| w1 | d1a_brick_sanisand | S | 1t_deep | 19.280 (3) | 6.722 (3) | 2.87x | 0.3% / 1.0% | 0.01 | no (1T) |
| w1 | d1a_brick_sanisand | S | 1t_off | 4.016 (3) | 4.006 (3) | 1.00x | 0.7% / 0.1% | 0.02 | no (1T) |
| w1 | d1a_brick_sanisand | S | nt_coarse | 9.689 (3) | 0.592 (3) | 16.36x | 1.0% / 2.4% | 0.05 | yes (8T) |
| w1 | d1a_brick_sanisand | S | nt_off | 0.573 (3) | 0.570 (3) | 1.01x | 2.1% / 0.5% | 0.05 | yes (8T) |
| w1 | d1b_brick_concrete3d | L | 1t_coarse | 13.198 (3) | 13.183 (3) | 1.00x | 0.3% / 0.2% | 0.0 | no (1T) |
| w1 | d1b_brick_concrete3d | L | 1t_deep | 13.468 (3) | 13.283 (3) | 1.01x | 0.2% / 0.1% | 0.0 | no (1T) |
| w1 | d1b_brick_concrete3d | L | nt_coarse | 5.410 (3) | 5.419 (3) | 1.00x | 0.4% / 1.0% | 0.04 | yes (8T) |
| w1 | d1b_brick_concrete3d | S | 1t_coarse | 1.905 (3) | 1.898 (3) | 1.00x | 0.3% / 0.9% | 0.01 | no (1T) |
| w1 | d1b_brick_concrete3d | S | 1t_deep | 1.934 (3) | 1.912 (3) | 1.01x | 0.1% / 0.2% | 0.04 | no (1T) |
| w1 | d1b_brick_concrete3d | S | nt_coarse | 0.946 (3) | 0.931 (3) | 1.02x | 1.2% / 3.2% | 0.31 | yes (8T) |
