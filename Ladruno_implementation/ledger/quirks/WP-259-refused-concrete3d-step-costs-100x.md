---
wp: WP-259
title: "A refused LadrunoConcrete3D step costs ~100x a converged one; a short outer timeout reads it as a hang"
date: 2026-12-15
---
### A refused LadrunoConcrete3D step costs ~100x a converged one, and a short outer timeout reads it as a hang (WP-259)

- **Symptom.** A full-suite run of `pytest tests/ -q` hit its 90-minute limit, and the hang was
  pinned on `test_wp259_concrete_threads.py::test_fe_threaded_equal_serial[c3d-ps]` by matching
  `-q` progress dots against `--collect-only` order. That mapping was off by a few positions, and
  a 300 s `timeout` on the whole file exited 124. Nothing hangs: `c3d-ps` passes in ~2 s (30/30
  on 49778ba5d). With `-v --durations=0` the file took 715 s, and two cases took 666 s of it:
  `c3d_verbose-3dcr` 366 s and `c3d-3dcr` 300 s.
- **Mechanism.** `3dcr` pushes a 96-element stdBrick prism past the crush. Past it, every Gauss
  point whose return map fails runs the deterministic sub-increment ladder, then the adaptive
  rescue (`maxSubAttempts` 64, up to 100 Newton iterations each, plus the bracketed 1-D
  fallbacks). That bounded worst case is deliberate (concrete3d-hang-diagnosis). On nmb, one
  1-thread child timed steps 0-5 at 0.1-0.3 s each and the three refused steps 6, 7 and 8 at
  29, 61 and 29 s (186 s in all, 38 s at 8 threads). The WP-259 record had `c3d-3dcr` at ~12 s
  per 8-thread run (`race_stress_7c01546a3.json`) and WP-260c2 at ~20-26 s, so later return-map
  work kept making the refused path dearer.
- **Fix (test).** The `3dcr` deck now stops at its first refused step. `_NPUSH["3dcr"] = 9` is
  only the ceiling, so the review's 2-3 step margin to the cliff (Zone-A glibc may move it)
  survives. Every gate still holds on one refused step: refusal, 1779 failures, budget at
  exactly 20 plus one suppression line, and `-verbose` printing all of them. Each child has a
  300 s timeout (was 900 s) that fails with the case name.
- **Rule.** Do not take a stalled `-q` run for a deadlock. Rerun the file with `-v --durations=0`
  and time each `analyze` before attaching a debugger. A deck that refuses on purpose should stop
  at the first refusal unless the steps after it are what it tests.
