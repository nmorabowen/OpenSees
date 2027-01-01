---
wp: WP-326
title: "A cyclic concrete wall run that stops early can be an accident of the step size: repeat it with another step before reading a strength or a failure from it"
pr: "#1588"
date: 2026-12-28
status: "open: rule for reading runs, no code change"
---
### A cyclic concrete wall run that stops early can be an accident of the step size: repeat it before reading a strength or a failure from it

- **Bites:** cyclic runs of walls with `LadrunoRCConcrete` and `-beta` under imposed displacement, with cuts of a refused
  step. The run ends with `analyze` failed at the smallest step, and the largest load so far looks like a strength.
- **Seen:** 12 published walls on two meshes, largest step times 0.5, 0.7, 1.0 and 1.2, 168 runs. 38 stop before the
  displacement of the test's largest load, and 14 of 48 combinations of option, wall and mesh stop at some step sizes and
  not at others, in no order (SW9 on 150 mm stops only at 0.5, SW04 on 150 mm only at 0.7). Runs that get past that displacement agree
  within about 1 % in the largest load. PW4 on 150 mm stopped at the base step while its load was still rising, at 0.79 / 0.68
  of the test; at 0.7 and 1.2 it passes the displacement with 0.94 / 0.76 of its largest load. We had counted that stop as a loss of load, and an option as its cure.
- **Tell them apart:** a stop with the load well below its peak and falling can be a real loss (SW02, T6: 0.56 to 0.83 at
  the stop, and the completed runs fall to 0.07 to 0.10). A stop while the load still rises shows no loss at all.
- **Rule:** repeat a run that stops with the largest step times 0.7 and 1.2 before using it. A strength counts if the run
  passes its peak, a loss of load counts if completed runs show it at several steps. Do not count a stop as a failed wall,
  and do not count an option as a cure because a stop went away.
