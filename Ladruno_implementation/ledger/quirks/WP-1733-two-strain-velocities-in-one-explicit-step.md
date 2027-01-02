---
wp: WP-1733
title: "two strain velocities in one explicit MPM step feed energy in, at every step size"
pr: "#1792"
date: 2027-01-01
status: "fixed"
---
### A dry body on a saturated one grows at every step size (explicit MPM, route S)

- **Symptom.** An explicit `mpm` run with a two-phase body and a dry one: the velocity grows slowly and steadily, or the surface heaves, with return code 0, until a particle leaves the
  grid. A tenth of the step only makes it slower. Each body alone is quiet.
- **Who has to run again.** Every explicit run (`mpm mode explicit`) made before 2027-01-01 that has bodies with and without `mpm twoPhase` in one model: slopes, embankments, footings and columns with a
  water table between two bodies. It was worst with the dry body on top; wet on dry grew in some columns, and bodies side by side in some models. A run that looks quiet is wrong too, by less: the swing of the dry part died out too slowly, also with `mpm damping local`.
  The settlement of a run that did come to rest is right (column of the issue with `mpm flip 0.99` and a sixteenth of the step: 4.00 mm before and now).
  **Not** touched: runs in which all bodies are two-phase, runs in which none is, and mode A.
- **Why.** The dry particles took their strain from v**, the projection of the new particle velocities (MUSL), and the two-phase ones from v1, the grid velocity after the pressure (USL). Each rule alone is
  sound. v1 = v** - dt R F with R >= 0, so v1 for all takes the energy dt^2 F'RF out. With v1 for a part of the particles a cross term dt^2 Fw'R Fd remains that can put energy in. It is of the same order in dt as the first
  term, so no step is small enough. It needs no water: two dry blocks with the two rules grow as well.
- **Rule for the code.** One velocity for the strain of every particle that shares a grid, in every branch of the driver. A local switch ("v1 only near the water") moves the mismatch to the next particles and still grows.
- **For a test.** Neither "small step = right" nor a run of a few hundred steps finds this: 1.0001 per step is invisible in 200 steps. Take the largest eigenvalue of the step as a matrix
  (`tests/mpm_mixed_step_reference.py`), or a random start velocity and the last quarter of the run against the second. Put different kinds of particles into one grid: every gate of route S until now had one kind.
