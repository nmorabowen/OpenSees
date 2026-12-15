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

## WP-302b — every Ladruno class opts in (PR #1304)

After WP-302b, `save` refuses only vanilla classes and `LadrunoMPMPoint`. Each row says what
the copy holds beyond the material points. **Stateless** means the element keeps no committed
state of its own: it vouches, probes every point and passes the names on. Elements probe each
object they hold with `LadrunoSnapshotProbe::probe/probeAll`, which also pass up what a wrapper
refuses below it, so an error names the whole chain. An example:
`element 9 (CorotTruss): material: uniaxialMaterial 3 (LadrunoRebarBuckling) > wrapped bar: uniaxialMaterial 4 (Steel02) has not opted in`.

| class | kind | status | what the copy holds |
|---|---|---|---|
| `LadrunoBrick` | element | opted in (WP-302) | hourglass shadows, EAS, hypo feed |
| `LadrunoBrick20` | element | stateless | refuses Damping like LadrunoBrick |
| `BezierTet10`, `BezierTri6` | element | stateless | — |
| `LadrunoCST`, `LadrunoLST`, `LadrunoCSTPair` | element | stateless | — |
| `LadrunoQuad` | element | opted in | EAS `alphaCommit` and the trial `alpha` as it stood at the save, `hgOmegaShadow`; forwards to the hourglass shadow copies |
| `LadrunoSolidShell` | element | opted in | EAS `alphaCommit` and the trial `alpha` as it stood at the save |
| `LadrunoUP` | element | opted in | `uDn_`, `hypoFeedCommit_`, `KcSolid_`; clears the p-row latch |
| `LadrunoCPML` | element | opted in | the kernel's packed state (every GP cascade, committed and trial), `u0_`, `f0_`, stage, `lastDt_` |
| `LadrunoMembrane` | element | stateless | — |
| `LadrunoDispBeamColumn2d/3d` | element | opted in | `eps0Axial` commits, hinge jumps, condensation blocks (trial and commit), span bubble, restore-sync record; probes sections and hinge materials; refuses a CrdTransf with committed state (Corotational) |
| `LadrunoForceBeamColumn2d/3d` | element | opted in | `kv`, `Se`, per-section `vs/fs/Ssr` (trial and commit), the solved-load record with the (pattern tag, load tag) of each pointer, hinge blocks, IMPL-EX error; same CrdTransf rule |
| `LadrunoIMKBeam`, `LadrunoIMKBeam2d` | element | opted in | hinge (and shear-hinge) rotations, IMPL-EX clock, `vCommit`, the cached basic force and tangent |
| `LadrunoRigidBody` | element | opted in | `qCommit`, `Lcommit`, `lastTimeCommit` (and trial) |
| `LadrunoEmbeddedRebar` | element | opted in | AL `lambda`, `dirCur` (under `-enforce al` / `-corot`); probes the bond law |
| `LadrunoEmbeddedNode` | element | opted in | AL `lambda`, `lambda_r`, `lambda_p`; probes the interface materials |
| `LadrunoDistributingCoupling`, `LadrunoKinematicCoupling` | element | opted in | AL multipliers (and the KC `alSkipUpdate` latch) |
| `LadrunoMPMPoint` | element | **refused** | the particle's state lives in the LadrunoMPM LoadPattern's particles, outside the element; the save/restore names are declined too, so `-skipUnsupported` cannot restore its material without its kinematics |
| `LadrunoConcrete3D` | nD | opted in (WP-302) | — |
| `LadrunoJ2` | nD | opted in | committed block and the trial block (last consistent tangent), every dimension variant |
| `LadrunoJ2Finite` | nD | opted in | committed state and the trial outputs (its revert is a no-op) |
| `LogStrainNDMaterial`, `LogStrain2D` | nD wrapper | opted in | own `Fn/Be_n/epsFeed_n` (resp. `lam_n`) and trial outputs; forwards to the inner |
| `InitDefGradNDMaterial`, `StagedStrainNDMaterial` | nD wrapper | opted in | the latched `F0`/`eps0` and `captured`; forwards to the inner |
| `LadrunoRCConcrete`, `LadrunoRCFiniteStrain` | nD | opted in | `RCHist` (committed and trial), tie state, IMPL-EX clock, tangent |
| `LadrunoCohesiveHingeBiaxial` | nD | opted in | every C*/T* variable and its `LadrunoImplexClock` |
| `LadrunoMCFTStrip` | nD | opted in | `hC`, `epsC`; restore re-evaluates the trial |
| `LadrunoUniaxialFiber` | nD wrapper | opted in | dowel state `smaxC/scC/DC`, strains; forwards to the bar |
| `LadrunoHS` | nD | opted in | state, regime, IMPL-EX, stage and initial-stress record. The process-wide stage registry is user configuration and is not copied; restore re-syncs to it |
| `LadrunoSANISAND3D`, `LadrunoSANISANDPlaneStrain` | nD | opted in | a whole `getCopy()` per point (the class is memberwise-copyable), so restore also brings back runtime options set after the save. The `LadrunoImplexGlobals` ledger is diagnostic and is not copied. A bare `LadrunoSANISAND` is refused |
| `LadrunoUniaxialJ2` | uniaxial | opted in (WP-302) | — |
| `LadrunoBondSlip` | uniaxial | opted in | `Cslip`, `Cstress`, `CslipMaxAbs`, `Cwork`, tangent, SHV |
| `LadrunoCohesiveHinge` | uniaxial | opted in | committed and trial state, SHV; reopens the IMPL-EX clock |
| `LadrunoMCFTSteel` | uniaxial | opted in | `epC`, `epsC` and the trial outputs |
| `LadrunoRebarBuckling` | uniaxial wrapper | opted in | about 41 own committed and trial fields; forwards to the bar |
| `LadrunoShellModifierSection` | section wrapper | stateless | probes and forwards to the inner section |
| `LadrunoNDFiberSection3d` | section | opted in | the section's trial `e`, `s`, `ks` (bitwise under `-tangent numerical`); probes every fibre |

**Still not covered, and no refusal can see it:** Rayleigh `betaKc` (the base-class
`Element::Kc`), load-pattern and constraint state (the LadrunoContactHandler, the LadrunoMPM
LoadPattern's particles), recorders. ForceBeamColumn's solved-load identity has one limit: a load
removed and re-added with the same pattern tag, load tag and data counts as the same load. It is
physically the same input.

**Lessons of WP-302b.**

- **Save a trial guess as it stands at the save.** A trial "guess" that a query moves must be
  saved as it stands then, not reset to its committed value. LadrunoSolidShell's ANS/EAS inner
  Newton takes at least one step on every pass, so a `reactions()` or `eleResponse` after the
  commit moves its trial `alpha`, and the restored run then started from a different guess
  (A != B from the first step). LadrunoSolidShell, LadrunoQuad and LadrunoBrick now save the
  trial `alpha`; LadrunoBrick showed no difference on its EAS test, so for it the change is a
  guard.
- **DisplacementControl is not bitwise across a restore unless re-issued.** Restore marks the
  domain changed, and the fork's DisplacementControl (WP-220, `ladrunoRemoveUnbalance`) then
  recomputes its reference load `phat = R(lambda+1) - R(lambda)` at the restored lambda instead
  of at lambda = 0. The first step after the restore differs by about 1 ulp. A plain
  `domainChange()` without a snapshot does the same. LoadControl, or re-issuing the integrator
  every step (as the NE storey driver does), is bitwise. The tests re-issue it.
- **Tests.** One bitwise save -> run -> restore -> rerun case per family is in
  `tests/test_ladruno_snapshot.py`:
  - 2D: LadrunoQuad eas/ssp with LadrunoCST in LadrunoJ2 plane strain;
  - 3D: LadrunoSolidShell with LadrunoConcrete3D `-implex`, plus LadrunoBrick20 and BezierTet10
    counts;
  - shells: LadrunoMembrane in LadrunoConcrete3D plane stress;
  - beams: LadrunoIMKBeam2d with LadrunoUniaxialJ2 hinges, and LadrunoDispBeamColumn3d and
    LadrunoForceBeamColumn3d with a LadrunoNDFiberSection3d of LadrunoConcrete3D and
    LadrunoUniaxialFiber(LadrunoUniaxialJ2);
  - embedded: LadrunoEmbeddedRebar pull-out with LadrunoBondSlip, `-enforce al`;
  - nD A: LadrunoJ2 and LogStrain(LadrunoJ2);
  - nD B: LadrunoRCConcrete implicit and `-implex`, LadrunoHS, LadrunoSANISAND;
  - uniaxial: LadrunoRebarBuckling(LadrunoUniaxialJ2), LadrunoCohesiveHinge `-implex` and
    LadrunoMCFTSteel on CorotTrusses.

  Refusal cases cover a vanilla material under LadrunoQuad, Damping on LadrunoBrick20, a
  Corotational transform on LadrunoIMKBeam2d, a vanilla inner under LogStrain, and a vanilla bar
  under LadrunoRebarBuckling. No test covers the 2D Disp/Force beam-columns (no 2D section has
  opted in), the 3D LadrunoIMKBeam, LadrunoRigidBody, LadrunoUP or LadrunoCPML.
