---
title: "WP-302 — ladrunoSnapshot: port of J.A. Abell's in-memory snapshot, with a loud refusal"
project: Ladruno
status: draft
date: 2026-12-14
tags:
  - analysis
  - restart
  - port
---

# WP-302 — `ladrunoSnapshot` (port, with a loud refusal)

**What it is.** `ladrunoSnapshot save|restore|clear ?name? ?-skipUnsupported?` keeps named
in-memory copies of the committed state, so a script returns to an earlier equilibrium and
the continued run repeats bit for bit: the last converged strength-reduction factor after a
runaway, the state after gravity, a branch point of a load path. It is J. A. Abell's, written
in his lineage (`jaabell/OpenSees`, branch `fix/ladruno-snapshot-exact`, merged into his
`ladruño` at `f8c52c4333`), which diverged from this fork at upstream on 2026-04-27. The owner
decided the port (AEM/FEM growth roadmap, 2026-12-15, owner decision 3): keep Abell's
authorship, and refuse loudly every class that has not opted in.

**Source commits.** c18a311e0 (command), 197874e71 + c3ef1dffc (ASDPlasticMaterial3D),
77625e62f (`LadrunoStateSlots.h`, LadrunoConcrete3D, LadrunoUniaxialJ2, LadrunoBrick, the
re-update on restore, the pytest), e1386636d (ASDConcrete3D), 3636b583c (loads re-applied at
the restored time; shear-retention normal). The first commit of this WP carries them, authored
by Abell; the second is the refusal.

**What a slot holds.** Node disp/vel/accel, the domain time (restore sets the current and
committed time and applies the loads there), and the full state of every object that answers
`ladrunoSaveState / ladrunoRestoreState / ladrunoClearState [slot]`:

| class | kind | what the copy holds beyond the committed variables |
|---|---|---|
| `LadrunoBrick` | element | hourglass shadow damage and dissipation, EAS `alphaCommit`, hypo feed; passes the names to its 8 points and shadow copies |
| `LadrunoConcrete3D` | nD | the last converged tangent and damage; fork additions: the WP-289 companion's `implexDt0 / implexErr / implexCommitted`, and the lazy (WP-260c2) tangent formed before the save |
| `ASDConcrete3D` | nD (vanilla) | trial and committed state, IMPL-EX history, `-shearRetention` normal |
| `ASDPlasticMaterial3D` | nD (vanilla) | stresses, strains, plastic strain, stiffness, internal variables |
| `LadrunoUniaxialJ2` | uniaxial | back-stresses, damage; fork addition: the WP-262 history sensitivities |

`Truss` and `CorotTruss` are admitted as forwarders: their committed state is their nodes and
their one material, so they pass when the material opts in (restore re-updates them).

**The behaviour change.** The source skipped silently any element or material without the
names, and warned only when no material point at all took part. Here `save` first sends
`ladrunoSnapshotProbe` to every element on a `LadrunoSnapshotProbe` (a `Parameter`) and refuses,
before writing anything, with one line per object: an element class that has not opted in; below
an opted-in element, each material point that has not, and Damping objects; a forwarder whose
material has not. Opted-in objects vouch, with their own address; the check counts vouchers,
not Parameter objects, because the fork's ASDPlasticMaterial3D claims every unknown name (quirk
"A Parameter-name probe passes on a material that never implemented the name"), and it asks
whether the object probed vouched for ITSELF, because a wrapper that forwards every name
(LogStrain, InitDefGrad, StagedStrain, LadrunoRebarBuckling, vanilla InitStrainMaterial) would
otherwise pass on the vouch of the material it wraps while its own state is left out. For that,
`Truss` and `CorotTruss` gain a public `getMaterial()`. `-skipUnsupported` is the explicit
opt-out: it lists what is left out and saves the rest, as the source did.

**Not ported, and why.** The continuation channels of 3636b583c (`OPS_ContinuationLambda`,
`ContinuationTimeSeries`, `DisplacementControl -dt`) do not exist in the fork, so a slot keeps
no continuation load factor; the source's continuation test is driven here by a Linear series
under DisplacementControl. ASDConcrete3D's `unl_*` fields belong to `getUnloadingTangent`, which
the fork lacks. `-implexReport` is likewise absent, so its reaction-balance test is not ported.
LadrunoBondSlip and LadrunoEmbeddedRebar also carry snapshot hooks in Abell's lineage, but both
classes diverged there (a55c3f729, 80aaa587c); they are refused until a follow-up ports them.

**Not covered, and no refusal can see it.** Rayleigh damping's committed stiffness (`betaKc`),
load-pattern and constraint state (incl. the LadrunoContactHandler's contact history and
multipliers, and the LadrunoMPM LoadPattern's particles), recorders. In a parallel run each process keeps its own
subdomain.

**One known non-bitwise case.** Restore ends with `domainChange()`, and the fork's
`DisplacementControl` (WP-220, `ladrunoRemoveUnbalance`) then recomputes its reference
unbalance `R(lambda+1) - R(lambda)` at the restored lambda instead of at lambda = 0. The first
step after a restore then differs by about 1 ulp. A plain `domainChange` reproduces it without
any snapshot. `LoadControl`, or re-issuing the integrator before the next step (as the
continuation test does), avoids it.

**Tests.** `tests/test_ladruno_snapshot.py` (Abell's: a 3-brick column with LadrunoUniaxialJ2
bars, LadrunoConcrete3D implicit and `-implex`, ASDConcrete3D `-implex`, default and named slots,
bitwise; the DisplacementControl/shear-retention case) and `tests/test_ladruno_snapshot_refusal.py`
(the three refusals, the opt-out, and ASDPlasticMaterial3D's bitwise continuation).
