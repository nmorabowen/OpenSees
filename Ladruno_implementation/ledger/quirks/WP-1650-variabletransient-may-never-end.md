---
wp: WP-1650
title: "VariableTransient can repeat a failed step without end"
date: 2026-12-28
pr: "#1658"
status: "fixed-by WP-1673"
---
### `VariableTransient` can repeat a failed step without end

- **Bites:** `analyze(n, dt, dtMin, dtMax, Jd)` never returns and prints without end. After a failed step the next dt is
  `dt * Jd / number of iterations`, at most dtMax. When Jd is not below that number the step does not get shorter, so
  dtMin, the only way out, is never reached.
- **When:** Jd at or above the iteration limit of the `test` and a step that does not converge; or a step that fails in
  the integrator's `newStep` or in the commit, for example because an element cannot find its state. After a failure in
  `newStep` the number of iterations is that of the last solved step, often 1 or 2.
- **#1650** repaired one cause, a load that cannot be applied, which now ends the analysis.

#### Follow-up (WP-1673): repaired

- **The step after a failed one is always shorter:** `Jd / iterations` where that shortens it, as before, else one half.
  dt 1e-3 and dtMin 1e-4 give five attempts, then the error of the last one.
- **Why one half:** on five Bouc-Wen oscillators whose material, or iteration limit, fails at a long step, 0.5 needed 18
  to 96 attempts for one second of motion; 0.75 needed 7 to 43 % more, 0.25 and 0.1 from 2 % fewer to 44 % more.
- **dtMin 0, negative or below round-off** used to loop too: a step so short that the state does not change "converges",
  the step grows, and fails again. A failure now ends the analysis once dt adds nothing to the time asked for, after
  about 50 halvings.
- **With `sensitivityAlgorithm -computeAtEachStep`** a failed step was committed and `analyze` returned 0, because the
  result of the sensitivities replaced the error. Runs of `VariableTransient` with sensitivities made before this
  repair are suspect if a step failed.
- **`analysis PFEM`** had the same loop with a ratio of 1 or more, and with dtmin 0. It now returns -1.
- **Testing a loop like this:** run the analysis in a child with a time limit and an output limit. It prints tens of MB
  per second, so `subprocess.run(capture_output=True, timeout=...)` alone can fill the memory first.
- `SRC/runtime/runtime/BasicAnalysisBuilder.cpp` has a copy of the old loop. No target of this fork compiles it.
