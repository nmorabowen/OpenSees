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
  the step grows, and fails again. Now a failure ends the analysis when the next dt is below the round-off of the
  domain time or of the time asked for, about 40 to 55 halvings of 1e-3.
- **Round-off of the time is not enough:** at u = 10 and v = 1 near time 0, a step of 5e-16 advances the time and leaves
  u as it is, so the loop went on. The analysis also ends when 1000 failures together gained less than a millionth of a
  step (the smaller of dt and dtMax).
- **Still slow by request:** a very small dtMin allows very many steps. With dtMin 0 and failures that gain a little more
  than that limit, a run can take hours; give a dtMin that is the shortest step you accept.
- **A dtMin up to 2.2e-16 after steps that work:** when Jd shortens the step down to dtMin, the next one is
  `dtMin - DBL_EPSILON`, zero or negative, and `analyze` returns -2, as before. Using dtMin itself there makes a model
  without any failure crawl at 1e-17 per step without a message.
- **With `sensitivityAlgorithm -computeAtEachStep`** a failed step was committed and `analyze` returned 0, because the
  result of the sensitivities replaced the error. Runs of `VariableTransient` with sensitivities made before this
  repair are suspect if a step failed.
- **`analysis PFEM`** had the same loop with a ratio of 1 or more, and with dtmin 0. It now returns -1.
- **Testing a loop like this:** run the analysis in a child with a time limit and an output limit. It prints tens of MB
  per second, so `subprocess.run(capture_output=True, timeout=...)` alone can fill the memory first.
- `SRC/runtime/runtime/BasicAnalysisBuilder.cpp` has a copy of the old loop. No target of this fork compiles it.
