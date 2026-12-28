---
wp: WP-1509
pr: "#1579"
title: "A restore into a live finite element model: an analysis that was not rebuilt keeps its old vectors"
date: 2026-12-25
status: "fixed-by WP-1505"
---
### `restore` without `wipe` and with the same transient analysis: a wrong answer, or a crash

- **Bites:** a finite element model (no MPM needed) that runs `database`, `save`, some steps, `restore`, and steps again
  without `wipeAnalysis` and a new analysis.
- **Why:** an analysis builds its links and its vectors again only when the Domain's change stamp (`currentGeoTag`) differs
  from the one it stored.
  - **Stamp unchanged since the save:** `Domain::recvSelf` writes into the live nodes and elements, and the stamp stays. The
    integrator does not notice, and `Newmark` goes on from its own displacement, velocity and acceleration of before the
    restore. Measured on one truss with a mass: 1.813e-4 instead of 9.946e-5 after one step. Nothing is printed. A static
    `LoadControl` run was right.
  - **Stamp changed, or a second `database` command:** `recvSelf` deletes every object, makes new ones and sets the stamp
    **back** to the saved number. If as many changes follow as came between the save and the analysis' last look, the stamp
    equals the stored one again, and the analysis writes to deleted nodes: a segmentation fault. MPM mode A changes the
    Domain at every step, so exactly one step after the save was enough (#1512).
  - **A new `integrator` alone, after the nodes were deleted:** `DirectIntegrationAnalysis::setIntegrator` calls
    `domainChanged()` on the old DOF_Groups at once: a segmentation fault inside the command. Measured on the truss (with a
    second `database`) and on MPM mode A, there after `mpm reset` too. A new `system`,
    `algorithm`, `test`, `numberer` or `constraints` did not end it in mode A.
- **Rule:** after a `restore` build the analysis again. `mpm analyze` no longer needs it: it compares the two stamps before
  each step (`LadrunoMPMPattern::freshDomainStamp`). Plain `analyze` needs it only in builds before WP-1505 (#1540, below).
- **For code that restores a Domain:** a stamp that goes backwards does not mean "changed". Compare it with what the
  analysis holds (`ladrunoDomainStamp()`), or raise it past that.

#### Follow-up (WP-1505): repaired for plain `analyze` too (#1540)

`restore` now tells the live analysis what it did (`Domain::ladrunoTakeRestored`, `LadrunoRestored.h`):

- **Same objects, another state:** a transient analysis sets itself up again at the next step. A static one needs nothing.
- **Objects made anew:** both drop their pointers at once, so `integrator`, `algorithm`, `eigen` and `analyze` are safe.
  `printA`, `printB` and `ladrunoTrialResidualNorm` read the set-up without a step, so they refuse until the next `analyze`.
- **No step since the save:** nothing is set up again, because that alone would change the next step of CentralDifference.
  The Domain keeps the numbers of all saves that hold the present state, so `save 1; save 2; restore 1` changes nothing either.
  `setNodeDisp`, `setNodeVel` and `setNodeAccel` with `-commit`, and `setNodePressure`, count as a step here: they change the
  committed state without `Domain::commit()`. A new command that does the same has to call `Domain::ladrunoStateChanged()`, or
  a kept analysis goes on from the values it has set (0.159 for 0.0017 in one mass on a spring).

A kept analysis gives the same bits as one that is built again, and the run without a restore for every integrator that needs no
more than the state at t. The exception is `ExplicitDifferenceStatic`: its `domainChanged()` keeps the signs of the velocities and
the last unbalance (`velSignMem`, `prevUnbal`) when the number of equations is the same, and 4 of 30 random orders of save, step
and restore differed from a new analysis by 0.04 to 0.3. **What no database holds:** the last steps of a multistep integrator, the
direction of a path-following one and the half-step velocity of `CentralDifferenceNoDamping` (a WARNING), and the step size that
`LoadControl` had adapted (3 % off in one deck, no message, open).

**These integrators start again** after a restore when a step was made since the save, and also when only `setNodeDisp`,
`setNodeVel` or `setNodeAccel -commit` or a new `integrator` came in between. `setTime`, `loadConst` and `updateParameter` do not
do it.

| Integrator | Displacement off, share of the largest | It prints |
|---|---|---|
| `CentralDifference` | 41 % | `assuming Ut-1 = Ut` |
| `CentralDifferenceNoDamping` | 41 % | a WARNING |
| `ExplicitDifference` | 2.9 % | `assuming Ut-1 = Ut` |
| `ExplicitDifferenceStatic` | 1.2 % | nothing |
| `Houbolt` | 0.12 % | nothing |
| `BackwardEuler`, `TRBDF3` | 0.05 % | nothing |
| `TRBDF2` | 0 here, 0.2 % in one mass on a spring | nothing |
| `CentralDifferenceLadruno`, `CentralDifferenceSMS`, `CentralDifferenceSMSConsistent`, only with Rayleigh damping | 7e-6 | nothing |

The deck is a bar of six elements that yields, 5 steps between the save and the restore, 6 steps after it. The numbers depend on the
deck: in one mass on a spring, five steps after the restore, it was 44 % with `CentralDifference`, 7 % `ExplicitDifference`, 3 %
`Houbolt` and 0.9 % `BackwardEuler`.

**For a new integrator or algorithm:** if it keeps something through `domainChanged()` (a last step, a matrix that is
factored once), override `ladrunoDomainRestored()` and drop it there. Eight `_TP` integrators did. The same eight still go on
from a wrong state when the analysis is built again in mid run, with a restore or without one; that is open.

**With OpenSeesMP** the analysis of every rank sets itself up again after a `restore`, whatever the restore did there. The set-up
has collective calls, so a rank that restored in place and one that made its model anew have to enter it together.

- **Every rank has to call `restore`, also one that needs nothing.** A `restore` on one rank only, also one that is refused and
  caught, makes the ranks wait for each other in the next step, for ever. Else call `domainChange` on the other ranks. It was not
  so before WP-1505: such a `restore` right after the `save` did no harm.
- **Some integrators start again there even when nothing was changed since the save** (`save 1; restore 1`), because the new set-up
  comes after every restore:
  - `CentralDifference` and `ExplicitDifference`: 0.000149 and 0.000193 for 0.000180 in one bar. They print `assuming Ut-1 = Ut`.
  - `CentralDifferenceNoDamping`: 0.00129 for 0.00219 in another bar. Its WARNING comes once in a restore on every rank.
  - `ExplicitDifferenceStatic`: 0.00222 for 0.00219 there, without a message.
  - `CentralDifferenceLadruno`, `CentralDifferenceSMS`, `CentralDifferenceSMSConsistent` with Rayleigh damping: the displacement is
    off by 4e-6 there, no value by more than 4.2e-5, without a message. Without damping they keep their digits.
- **These were run in the same way, on two ranks with and without Rayleigh damping, and keep their digits:** `Newmark`, `Newmark1`,
  `HHT`, `HHT_TP`, `HHTGeneralized`, `HHTGeneralized_TP`, `GeneralizedAlpha`, `LadrunoHHT`, `LadrunoGeneralizedAlpha`, `WilsonTheta`,
  `Collocation`, `TRBDF2`, `TRBDF3`, `Houbolt`, `BackwardEuler`, `NewmarkHSIncrReduct`, `NewmarkHSIncrLimit`, `HHTHSIncrReduct`,
  `HHTHSIncrLimit`, `CentralDifferenceAlternative`, `ExplicitBathe`, `ExplicitBatheLNVD`, `ExplicitBatheSMS`, `NewmarkExplicit`,
  `HHTExplicit`, `HHTExplicit_TP`, `HHTGeneralizedExplicit`, `HHTGeneralizedExplicit_TP`, `KRAlphaExplicit`, `KRAlphaExplicit_TP`;
  to 2e-11 `NewmarkHSFixedNumIter`, `HHTHSFixedNumIter`, `CollocationHSIncrReduct`; to 5e-10 `LadrunoDynamicRelaxation`. Static,
  to 2e-15, with a load on every rank: `LoadControl`, `LadrunoLoadControl`, `DisplacementControl`, `ParallelDisplacementControl`, `ArcLength`, `ArcLength1`,
  `LadrunoArcLength`, `MinUnbalDispNorm`, `EQPath`. Not known: `StagedNewmark`, the four `AlphaOS` kinds, `GimmeMCK` and
  `HSConstraint`, which do not run in these decks.
- **`system MPIDiagonal` can be set up only once (#950, #1161).** When something was changed since the save, a kept analysis gives
  a wrong answer (7.9e-5 for 6.0e-4) or the process ends, and `restore` says so in a WARNING on the ranks where it changed
  something. Do `wipeAnalysis` and build the analysis again on **all** ranks. When nothing was changed the restore leaves the
  analysis as it is, and the answer is right.
- Not of a restore, and older: when only one rank changes its model, the run hangs at the next step. Call `domainChange` on every rank.
