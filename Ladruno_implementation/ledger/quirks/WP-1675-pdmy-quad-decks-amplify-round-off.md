---
wp: WP-1675
title: "The one-quad PDMY decks turn the last bit of the input into another last step: a recording holds on one MKL path only"
date: 2026-12-31
pr: "#1689"
---
### A recorded PDMY run repeats on one MKL code path only

- **Bites:** `test_wp133` and `test_wp135` failed in 7 of 24 cases on a PC with AVX2, with every engine from
  2026-11-01 to 2026-12-31, while nothing in the material had changed. The default deck stopped at step 33 and not at
  100; stresses differed by 2e-5 (PDMY03) and 8e-4 (PDMY01) of their maximum. No CI job ran these files (#1675).
- **Why:** the recordings of 2026-09-26 were made on MKL's SSE path. With `MKL_CBWR=COMPATIBLE` (or `SSE4_2`) today's
  engines repeat all of them bit for bit; AVX2 and AVX-512 solve the 8x8 system with another last bit. The deck
  amplifies it: KrylovNewton on a tangent that switches with the yield surface takes other iterates, and the run ends at
  another step. Changing G and B by 1e-13 does the same as changing the MKL path (last step 30, 61 or 100).
- **What does not depend on it:** with plain Newton the reference run completes its 100 steps and the dilation brake
  fires at step 20 on both MKL paths and for nine changes of G and B up to 1e-6. Whether the crossing step itself
  converges, and how deep the volumetric rate dips there (0 to 4 %), does depend on it.
- **What does:** in 112 runs each (inputs changed by 1e-16 to 1e-11, two MKL paths, four solvers) the PDMY01 deck of
  `test_wp135` ended between step 15 and 100, in 7 runs without a refusal, and step halving failed to take the pair past
  step 20 in 4. With Newton it failed in 9 of 24.
- **Workaround/status:** compare a recording in a child process with `MKL_CBWR=COMPATIBLE` (the variable is read at the
  first MKL call, so it is too late inside a running test session), and only on the compiler and the LAPACK that made
  it. For a claim about the material use Newton, a threshold above the solver's tolerance, and two runs of the same
  build. `test_ladruno_up_hypo_pdmy` had the same fault at its last push step; its fallback now halves the substep.
