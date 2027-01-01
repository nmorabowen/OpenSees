---
wp: WP-1650
title: "VariableTransient can repeat a failed step without end"
date: 2026-12-28
pr: "#1658"
status: "open"
---
### `VariableTransient` can repeat a failed step without end

- **Bites:** `analyze(n, dt, dtMin, dtMax, Jd)` never returns and prints without end. After a failed step the next dt is
  `dt * Jd / number of iterations`, at most dtMax. When Jd is not below that number the step does not get shorter, so
  dtMin, the only way out, is never reached.
- **When:** Jd at or above the iteration limit of the `test` and a step that does not converge; or a step that fails in
  the integrator's `newStep` or in the commit, for example because an element cannot find its state. After a failure in
  `newStep` the number of iterations is that of the last solved step, often 1 or 2.
- **Until it is repaired:** a Jd below the iteration limit avoids the first case only.
- **#1650** repaired one cause, a load that cannot be applied, which now ends the analysis.
