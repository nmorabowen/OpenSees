---
wp: WP-1614
title: "MPM mode A: a traction no longer switches antiLocking fbar off"
pr: "TBD"
date: 2026-12-28
status: "shipped"
section: "table"
---
| **`mpm traction` with `mpm antiLocking fbar` in assembled mode A (WP-1614, #1614)**. One traction, also of 0 Pa, sent the whole model through the general step path, which has no F-bar: the run had the digits of `antiLocking off` (nu 0.49, own weight: -36591 Pa in place of -12015), with return code 0. The nodal forces of a traction are now built by `assembleTractions`, called from `prepareStep` and `prepareStepUP`, and only a two-phase body or a plate takes the general path. **Answers that change:** F-bar and a traction together in mode A: by a lot, run them again. 3D GIMP with a traction and without F-bar: the last digits (1.2e-12 of the largest stress), because two products are taken in another order. Every other run keeps its bits. A database written by a run with the fault warns once after `restore` (pack 6 or more; not when the traction came in mid run); the pack stays version 11. A nodal force of a traction that does not fit its grid node is an ERROR and the step fails, where it was left out without a word (no right run comes there). Still refused: the F-bar with a two-phase body or a plate, and a traction with a tie row or a free FE DOF | driver repair | — | `SRC/domain/pattern/ladrunoMPM/LadrunoMPM{Implicit,TwoPhase,Pattern,Admission,Seam}.cpp`, `LadrunoMPMPattern.h`, `tests/test_ladruno_mpm_traction_fbar.py`, `tests/mpm_traction_reference.py` | shipped | TBD |
