---
title: "WP-260s: plane-stress kernel for ASDConcrete3D -implex"
project: Ladruno
type: design and measurement note
status: "draft: kernel under test, nothing wired in"
program_issue: "#1156"
updated: 2026-12-25
related:
  - "[[_wp260_shell_performance_scoping]] (section 7, step 3)"
  - "[[260r_asd_implex_clock]]"
  - "[[308_ladruno_asdshellq4_layered_perf]] (section 7, the stored-response contract)"
---

# A native plane-stress path for `ASDConcrete3D -implex`

`ASDConcrete3D` has no plane-stress version. `getCopy("PlaneStress")` returns the generic
`PlaneStressMaterial` wrapper, which iterates on the 3D law until the three out-of-plane stresses vanish.
On the scoping wall the concrete law is 49 % of the step at 1 thread, and most of that work is avoidable:
under `-implex` the law is affine inside a step, so the condensation has a closed form, and in plane stress
only a few of the 57 crack planes can be reached.

This package adds an opt-in native version. Without the option, and for the implicit law, results stay
byte-identical.

## Order of work

1. The kernel as a stand-alone header, compared with the wrapper over random, cyclic and uniaxial
   histories, and timed. **It stops here if it is wrong or does not pay.**
2. The two owner decisions of the handoff (#1156): the acceptance limits, and the rule for a principal
   stress that is zero to round-off.
3. The material, its registrations, tests, ledger.
4. The wall (`d6a`, `d6b`) and the building.
