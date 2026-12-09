---
wp: WP-260c
title: "A lazy material tangent must survive commitState, and cannot serve a view that reads its own tangent"
date: 2026-12-08
---
### A lazy (on-demand) material tangent: DisplacementControl asks for it AFTER commitState, condensed views read it INSIDE the trial

Found making `LadrunoConcrete3D`'s tangent lazy (WP-260c2). Four traps for any material that defers its tangent
to `getTangent()` (Contract #1a):

#### The cache must outlive commitState

`DisplacementControl::newStep` (and every integrator that forms the tangent at the step start) calls `formTangent`
right after `Domain::commit()`, BEFORE any new trial. A tangent cache that reads the committed state (or is dropped at
commit) then returns the next step's tangent from the wrong data. Keep the cache self-contained by value (a copy of
everything the tangent reads, including the pre-commit "committed" state the trial integrated from) and reset it only
on a new trial or a revert. `revertToLastCommit`/`revertToStart` set the elastic tangent eagerly, so they validate it.

#### A view that reads its own tangent in the trial stays eager

The plane-stress / plate-fibre σ22 = 0 Newton (`setTrialStrain`) reads `Dtan6[2][2]` between kernel calls, and the
confined beam fibre's lateral Newton reads the condensed tangent: deferring it there buys nothing and changes the
iteration. Lazy only where the trial never reads the tangent.

#### A trial-time refusal on the tangent forbids a lazy tangent

`LadrunoHS::integrate3D` refuses the trial when any tangent entry is non-finite. `NDMaterial::getTangent()` has no
refusal channel (it returns a `Matrix&`), so a lazy HS tangent would move that refusal nowhere — not G-BYTE without an
`NDMaterial.h` change. Check a material for `isfinite(Dtan...)` before making its tangent lazy.

#### Classic `OpenSees.exe` writes Tcl `puts` to stderr

A harness that parses `ndTest` output from `OpenSees.exe` must read `stdout + stderr`; stdout is empty.

#### Under IMPL-EX the implicit companion return refuses at commit, not at the iterate (#1231)

The IMPL-EX stress a trial reports is extrapolated from the committed damage; the implicit return the same trial runs
only feeds the next step's history. Refusing the trial when that companion return fails cuts steps on Newton iterates
whose answer never used it (jaabell's RW2 wall: 341 rescues). Leave the failure in `lastStatus` and let the WP-99 commit
latch refuse it if it still fails at the converged strain. A failure of the reported stress itself (a σ22 condensation
miss, a non-finite trial strain or stress) still refuses the trial. The explicit stress has no status of its own, so check its
finiteness explicitly: the σ22 test does not catch inf, because its tolerance scales with |σ|.
