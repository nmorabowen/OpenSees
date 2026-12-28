---
title: "WP-260i: one pass per step under IMPL-EX, the measurement"
project: Ladruno
type: measurement note (no code; nothing under SRC/ is changed)
status: "draft, measuring"
program_issue: "#1156"
updated: 2026-12-27
related:
  - "[[_wp260_shell_performance_scoping]] (section 5 item 4, section 7 step 4)"
  - "[[260s_asd_plane_stress_kernel]]"
  - "[[260r_asd_implex_clock]]"
---

# One pass per step under IMPL-EX: is it worth building?

Under `-implex` the stress of a concrete point is affine in the strain within a step, so one tangent, one factorization, one
solve and one residual check could be enough. Before any code is written, this note answers three questions, in order:

1. Is new code needed at all, or does another convergence test already give it?
2. What makes the wall building iterate?
3. What would one pass save, as a share of the step and of the whole run?

**Rule of the program:** go on only if the share is at least 10 % and the projected gain of the whole run is at least 1.10x.
The owner decides go or stop at the end.

Every figure is marked **[M]** measured, **[E]** estimated from measurements, or **[C]** read from the code.

## 1. Convergence tests at equal error

Not measured yet.

## 2. What makes the wall building iterate

Not measured yet.

## 3. What one pass would save

Not measured yet.

## 4. What one pass would need from the element (#1573)

Not written yet.
