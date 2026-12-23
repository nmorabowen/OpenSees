---
wp: WP-260f
title: "A profiler scope's CPU clock costs O(threads): getrusage(RUSAGE_SELF) per scope (fixed WP-260w1)"
date: 2026-12-08
---
### A hot profiled material looks slower at 8 threads even with its element loop serial — the per-scope CPU clock walks every thread (WP-260f)

- **Symptom.** WP-260 d1a (LadrunoBrick + LadrunoSANISAND SAS-ME) profiled 0.90x at 8 threads
  on Linux while its element loops were still SERIAL; all the extra time sat inside the SAS-ME
  scopes as a near-constant 17–21 ns per scope call (≈ 200 M coarse scopes per L run). Decks
  with fewer, coarser scopes (d1b, d5) showed no change.
- **Why (hypothesis, code reading).** `ScopedTimer` reads `PerfClock::cpu_ns()` at entry and
  exit; on Linux that is `getrusage(RUSAGE_SELF)`, which sums over every thread of the process
  under the sighand lock. With `OMP_NUM_THREADS = MKL_NUM_THREADS = 8` the first parallel region
  (in d1a the first PARDISO solve) leaves the OpenMP pool's 7 workers alive for the rest of
  the run, so every scope pays a walk of 8 threads. Threaded element
  loops would add lock contention on top. Not timed here (D8).
- **Measured (WP-260w1, 2026-12-12).** A microbenchmark of the clock reads on the cluster
  head node: `getrusage(RUSAGE_SELF)` 471 / 494 / 546 / 775 ns at 1 / 4 / 11 / 32 threads,
  `clock_gettime(CLOCK_THREAD_CPUTIME_ID)` 380 ns flat, `getrusage(RUSAGE_THREAD)` 254 ns flat,
  `steady_clock::now()` 21 ns. So the thread walk is real (~5 ns per thread), but every CPU
  source is a system call: a per-thread clock fixes the scaling and keeps most of the cost.
  The bigger cause was the scope count: 200 M of d1a[L]'s 204 M coarse scopes were five SAS-ME
  per-substep scopes.
- **Fixed (WP-260w1, #1289).** Per-scope CPU is opt-in (`profiler start -cpu`); without it a
  scope reads only the wall clock and every node's `cpu_ns` is 0 (the run-level `cpu_ms_total`
  is still read once at start/stop). The five SAS-ME sub-stage scopes are
  `OPS_PROFILE_SCOPE_DEEP`. Rule for new scopes: a scope called per Gauss point or per
  substep belongs in the DEEP tier.
