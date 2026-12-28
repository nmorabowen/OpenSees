---
wp: WP-1500
title: "Near collapse one lost step decides the timing of a matrix-free MPM run"
pr: "#1502"
date: 2026-12-28
status: "open (a rule for measuring)"
---
### Two settings of the matrix-free MPM solver differ by a factor of two on one slope, and the next slope says the opposite

- **Bites:** anyone who times solver options on a model near failure, above all with friction and no dilation.
- **How it looks:** over 11 strengths WP-1500 took 1,435 s against 1,093 s before it. One step at 10 kPa made the
  difference (672.8 against 245.0 s); the other ten took 762 against 848 s. Over 111 strengths the median ratio is 0.99.
- **Why:** a small change of the linear solve sends Newton on another path through a hard step. If it does not converge,
  the whole attempt is lost and the step is cut. Which strength loses a step is close to chance.
- **Workaround/status:** compare many strengths, count the lost steps (`mpm info retries`), and give the time with and
  without the runs that lost one. Do not choose a default from one slope.
