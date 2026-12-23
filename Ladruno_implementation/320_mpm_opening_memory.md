---
title: "WP-320 — MPM: soil that opens remembers the gap"
program: "#1075 (MPM); #1339"
status: "brief and gates registered 2026-12-23; Amendment 1 of the same day; both before any code"
---

# WP-320 — memory of the opening

**Why.** When particles move apart, `DruckerPrager` returns to its tension cut-off and adds the opening to the plastic
strain (`DruckerPrager.cpp`, `mEpsilon_n1_p`, the `gamma(1)` part). On the way back the material builds pressure from the
opened volume instead of closing the gap first. The body gains volume: +9.4 % to +32.4 % in V1. In an undrained saturated
column the same term turns small volume noise into effective pressure, and the column holds itself up. `LadrunoHS` and the
default SANISAND scheme fail the same one-point cycle.

With the opening remembered inside a copy of the law, V1 gave +1.5, +3.7, +4.5, +7.0 and +10.3 % at a = 0.5, 1, 2, 3
and 6. With F-bar as well it gave +1.6, +1.7, +3.0 and +4.9 % up to a = 3, and +7.5 % at a = 6 in a run that left the
grid at 5.0 s. These are measurements made before this brief, on one grid.

## Amendment 1 (2026-12-23, before any code)

An outside review of the first text, a numpy point model and a scratch copy of the engine headers with that model inside
led to these changes. No C++ of this work package exists yet. No registered band was widened.

1. **The choice of §1 is made: the material holds the gap (form M).** The engine cannot do it: it does not see σ_zz in
   plane strain, and it does not know the material's cut-off.
2. **The scope is `DruckerPrager` only.** `LadrunoHS` and `LadrunoSANISAND` are refused by name under `closed`. §11 says
   what each will need.
3. **The law is written out** (§3): closed, entry, open and closing steps, with every formula, tie and tangent. The entry
   step is split where the apex is reached. A closing step keeps only the closed part of its shear.
4. **Parameter sets whose cut-off is not the apex of the cone are refused** (§4).
5. **The critical step of an open particle** uses its closed density, under `closed` only (§5).
6. **`mpm info volume`** reports the solid volume beside the total volume (§5).
7. **The restart pack** appends the gaps at its end, in the next free version at merge time (§7). The material's own
   database record does not change.
8. **The gate table is rewritten in place** (§9). O1 to O10 keep their bands. O1's rows for HS and SANISAND become
   refusals, which the first text allowed. O5 gains a solid-volume row, O6 two rows and O7 three conditions. O11 to O14
   are new, and there is a second mutant, `OPENDILATE`.

**Two registered rows are in doubt.** They stay as registered:

- **O6 will fail.** The scratch engine reproduces today's undrained column: a mean p′ of 26.76 kPa at 0.4 s on route S, the
  same as the binary. With the gap remembered it gives 24.28 kPa. That is a fall of 9 %, not 80 %. The water holds the
  total volume, but not the volume of each particle. Some particles open, and their neighbours are squeezed by the same
  amount. At 0.4 s, 127 of 288 particles are open and the solid volume is 0.24 % smaller, which is the 24 kPa. The column
  stops moving when the squeezed particles can carry it. So remembering the gap is right, and it is not enough. Averaging
  the volume strain over each cell did not cure it either (40.9 kPa with `off`, 37.9 with `closed`). The row stays, its
  test is a strict expected failure, and the owner decides (§13).
- **O5 at a = 3 sits on its limit.** The total volume at the end counts true gaps between loose particles at the toe, and it
  is chaotic. A change of 1e-8 in the cohesion moved a = 3 from +3.9 % to +5.3 %. The new solid-volume row has no such
  scatter.

| V1, F-bar, R₀/8, scratch engine with §3 | total volume over V₀ | solid volume over V₀ |
|---|---|---|
| a = 0.5, five runs, cohesion changed by 0 to 1e-5 | 1.022 to 1.035 | 0.99997 to 0.99999 |
| a = 1, two runs | 1.010, 1.013 | the same range |
| a = 2 | 1.032 | the same range |
| a = 3, two runs | 1.039, 1.053 | the same range |

## 1. The choice: the material holds the gap

- **E, engine:** one scalar per particle. While the gap is open the material is not fed volumetric strain. **Dropped.**
- **M, material behind an engine switch:** the material keeps the gap apart from its plastic strain. **Chosen.**

Reasons, each checked in the code:

- **The engine does not see σ_zz.** In plane strain it receives σ_xx, σ_yy and σ_xy. For V1's soil at rest with a mean stress
  of 19.1 kPa, the mean of the two in-plane stresses is 21.8 kPa. The engine would misjudge the cut-off by 14 %.
- **The cut-off belongs to the material.** For `DruckerPrager` it depends on σ_y, ρ, α₂ and the stage flag, and
  `setParameter` can move it during a run.
- **Dilation would be lost.** The engine cannot tell plastic dilation from opening. It cannot find the point of the step
  where the apex is reached either: that needs ρ̄ and the elastic strain.

**This departs from the recommendation the owner accepted.** That one put the memory in the engine for two reasons. The
first was that finite element users see no change. Form M keeps that, because only the MPM host turns the switch. The
second was that it covers every admitted soil. That is lost for now: each soil needs its own law, and this work package
writes one.

## 2. Command

```
mpm opening off | closed
mpm info opening                      -> 0 off, 1 closed                       (integer)
mpm info volume                       -> [V, Vs, nOpen, gMax]                  (doubles)
mpm particleData opening              -> the committed gap g of each particle, 0 where there is none
mpm particleResponse opening          -> [g, kind, fraction] of each particle  (DruckerPrager only)
```

- The default is `off`. `off` is bit-identical to today, for MPM and for finite elements.
- The switch is fixed at the first step of an epoch, like `mpm antiLocking`. Setting the value it already has is always
  accepted. A change is refused with
  ``opening -- the opening switch is fixed at the first step of an epoch; `mpm reset` first``.
- It may come before or after `mpm body` and `mpm stage`. The result is the same bit for bit.
- A missing or unknown word is refused with `opening off | closed`.
- `kind` is 0 elastic, 1 cone, 2 entry, 3 open, 4 closing elastic, 5 closing on the cone. `fraction` is α for an entry,
  θ for a closing step, 0 for open and 1 for closed. Both describe the last update. They are not saved in a restart. With
  `off` the response is [0, −1, 0].
- `mpm reset` keeps the switch and sets every gap to 0.

**Which materials `closed` admits:**

| Material | Under `closed` |
|---|---|
| `ElasticIsotropic`, `LadrunoJ2` | admitted and unchanged: they have no cut-off |
| `DruckerPrager` | admitted if §4 accepts its parameters |
| `LadrunoHS`, `LadrunoSANISAND` | refused by name |

The refusal is made at `mpm opening closed` for particles that exist, and at `mpm body` or `mpm particle` for later ones.
It is checked again at the start of each `mpm analyze`, because `setParameter` can change a material. A refused command
changes nothing. The messages, with the material's own tag:

- ``LadrunoHS 1: its tension cut-off does not remember the opening (WP-320 covers DruckerPrager only): refused with `mpm opening closed` ``,
  and the same for `LadrunoSANISAND`;
- ``DruckerPrager 1: `mpm opening closed` needs the tension cut-off at the apex of the cone; this material has <reason>``,
  where the reason is `H = <v>`, `delta2 = <v>`, `Kinf = <v> and Ko = <v> with delta1 = <v>` or `rhoBar = <v>`. If more than
  one holds, name the first in this order.

**The solver.** The closing tangent is not symmetric. In mode A, `closed` with a `DruckerPrager` particle refuses every
symmetric-storage system at `mpm analyze`, by the list that `mpm antiLocking fbar` already uses. The message contains
`` `mpm opening closed` ``.

## 3. The law

### 3.1 Symbols

Tension is positive. Strains are in the material's order 11, 22, 33, 12, 23, 31, with engineering shear. A plane-strain
point is the 3D point with ε₃₃ = ε₂₃ = ε₃₁ = 0. K and G are the current elastic moduli.

- **1** = (1, 1, 1, 0, 0, 0). tr(x) = x₁ + x₂ + x₃. dev(x) = x − tr(x)/3 · **1**.
- For strains, a·b = a₁b₁ + a₂b₂ + a₃b₃ + ½(a₄b₄ + a₅b₅ + a₆b₆) and ‖a‖ = √(a·a). So ‖s‖ = 2G ‖e‖.
- T₀ = √(2/3) σ_y / ρ, the first stress invariant at the apex (the member `mTo`). t₀ = T₀ / (3K), the elastic volume
  strain there. For ρ = 0 the code sets T₀ = 1e10, so such a point never opens.
- c = 3 ρ̄, the volume strain that the cone's flow gives per unit of deviatoric strain.
- **State added:** the gap g ≥ 0, a volume strain; and the committed total strain ε_n, which the entry step needs.
- ε is the trial total strain, ε^p_n the committed plastic strain, g_n the committed gap.

The strain is split as ε = ε^e + ε^p + (g/3) **1**. The gap never enters ε^p, α₁ or α₂.

### 3.2 Which case

Everything is computed from committed values and the trial ε. An implicit solver may call it any number of times.

ε* = ε − ε^p_n − (g_n/3) **1**,  τ = tr(ε*),  e = dev(ε*).

0. **Stage flag below 2** (elastic stages): today's elastic stress of ε*. The gap does not change. The kind is 0.
1. **g_n > 0** (open at the start of the step): v = τ − t₀ and g* = g_n + v.
   - g* ≥ 0: the point stays **open** (3.4) with g = g*.
   - g* < 0: a **closing** step (3.5).
2. **g_n = 0**: φ = τ − t₀ − c ‖e‖.
   - φ ≤ 0: **closed**. Run today's update on ε*, unchanged. g = 0. If round-off still sends it to the cut-off, keep its
     answer.
   - φ > 0: an **entry** (3.3).

φ > 0 is the exact test for a return to the apex: the return to the cone alone would end with I₁ > T₀. Ties: φ = 0 is
closed. g* = 0 is open with g = 0, and so the next step treats the point as closed.

### 3.3 Entry: the step in which the point reaches the apex

The step is split at the fraction α ∈ [0, 1] at which the apex is reached. Up to there the cone flows as today, and its
dilation is permanent. The rest of the step's volume strain is the gap.

With the committed elastic strain ε^e_n = ε_n − ε^p_n: u = tr(ε^e_n) − t₀, v = τ − tr(ε^e_n), e_n = dev(ε^e_n),
d = e − e_n. Then α solves u + α v = c ‖e_n + α d‖. The difference of the two sides is concave in α, is at most 0 at
α = 0 and is positive at α = 1, so α is the only crossing. Compute it in this form and no other:

- w = v e_n − u d
- r = c √max( w·w − c² [ (d·d)(e_n·e_n) − (e_n·d)² ], 0 )
- A = v² − c² d·d,  B = u v − c² e_n·d,  C = u² − c² e_n·e_n
- if B ≥ 0: α = −C / (B + r), or 0 if B + r = 0. If B < 0: α = (r − B) / A.
- Cut α to [0, 1].

The usual √(B² − A C) loses half of the digits when ρ̄ = 0: it gave an error of 1e-8 in α.

Then g = (1 − α) v and γ₀ = ‖e_n + α d‖. α₁ grows by √(2/3) γ₀ and α₂ by ρ̄ γ₀. The point is put at the apex (3.4).

*Why the split.* Without it the gap is wrong by at most 3 ρ̄ (1 − α) ‖Δe‖ per entry, and by nothing when ρ̄ = 0. On V1's soil
with ρ̄ = ρ/2 and shear and opening together, not splitting loses 26 to 28 % of the gap. With the split the error against
fine steps is 3.5 % for a step of 2e-4 and 0.02 % for a step of 1e-2.

### 3.4 Open

- **If g ≤ 1e-14, set g = 0 first.** A gap of round-off size would give a huge tangent on closing.
- σ = (T₀/3) **1**: no shear stress, and the mean stress stays at the cut-off.
- ε^p = ε − (g/3) **1** − (T₀ / 9K) **1**. The shear strain of the step is plastic. The gap is not.
- α₁ and α₂ do not change while open. There is no cone flow and no dilation.

### 3.5 Closing: the step in which the gap closes

First the gap closes, and the stress stays at the apex. Then the rest of the step loads the closed soil.

- **θ = g*/v**, the closed fraction of the step, in (0, 1]. Both are negative.
- Trial elastic strain: ε^c = (T₀/9K) **1** + (g*/3) **1** + θ e.
- Run today's elastic or cone update on ε^c. It returns σ, the elastic strain ε^e and its tangent C_m.
- g = 0 and ε^p = ε − ε^e. α₁ and α₂ grow as the cone update says.

Since tr(ε^c) = t₀ + g* < t₀, the test φ is negative for ε^c. The point cannot open again in the same step.

*Why the shear is reduced.* With ρ̄ > 0, keeping all of e makes the stress jump at contact: by 36 kPa on V1's soil with
ρ̄ = ρ/2 and 1e-3 of shear. With θ e the jump is 0. With ρ̄ = 0 there is no jump either way, because the cone caps the
shear at zero pressure. Away from contact the two still give different stresses, so θ is always used.

### 3.6 Tangent

- **Closed:** today's.
- **Open and entry:** the stress is constant, so the exact tangent is 0. The material returns the floor of today's apex,
  1e-3 C_e (C_e is the elastic matrix). This is a declared regularisation, not a derivative.
- **Closing:** C = C_m [ (1/3) **1** ⊗ **1** + θ P − (g_n / v²) e ⊗ **1** ], where P = I − (1/3) **1** ⊗ **1** acts on the strain
  vector and (a ⊗ b)_ij = a_i b_j. The last term is the change of θ with the volume strain. It makes C unsymmetric. In
  plane strain take the rows and columns 11, 22, 12 of the 3D matrix.

The oracle checks C against central differences on 24 000 random steps, elastic and on the cone. The largest difference is
9e-8 of the largest entry of C_e.

### 3.7 Commit and revert

- `commitState` stores g and ε beside what it stores today.
- `revertToLastCommit` is empty today. It resets the trial gap to g_n, **and nothing else**.
- `revertToStart` sets g = 0 and ε_n = 0 beside what it does today, and keeps the switch.
- `getCopy()` copies the whole object, so the switch and the state go with it. `getCopy(type)` builds a new object from the
  parameters, with the switch off.
- If `setParameter` changes σ_y, ρ or K while a point is open, t₀ moves and the gap is not corrected.

## 4. Cohesion and admitted parameters

**The opening is defined at the apex of the cone, I₁ = T₀.** With cohesion the soil carries a mean tension of T₀/3 before
it opens. At the apex the cone allows no shear stress, so "open" and "no shear" agree. While open the mean stress stays at
T₀/3. So O2's "no stress" means no shear stress and I₁ = T₀. Opening and closing against T₀/3 give no net work. Loss of
cohesion after separation is not in this work package.

That argument needs the cut-off to be at the apex, before and after yielding. So `closed` refuses:

| Refused | Why |
|---|---|
| H ≠ 0 | isotropic hardening moves the apex and not the cut-off: shear up to √(2/3) (K_iso − σ_y) survives at the cut-off, and dropping it would be a jump. The kinematic part moves the axis of the cone. |
| δ₂ ≠ 0 | the cut-off softens away from the apex: shear up to ρ (T₀ − T) survives |
| K_inf ≠ K_o with δ₁ ≠ 0 | as isotropic hardening |
| ρ̄ < 0 | the split of 3.3 needs c ≥ 0 |

**The kinematic hardening sign** is being corrected on another branch. It plays no part here, because H = 0 in everything
`closed` admits. Do not touch it.

**Initial stress.** `mpm stress` is already refused on a non-elastic material, so the cut-off always sees the full stress.

**What the point forgets.** The shear stress held before opening is lost. After closing the point has no memory of it.

## 5. Engine side

**The critical step.** `criticalTimeStep` uses the wave speed √(M V / m). For a particle that opened to J times its volume
the step falls by √J. Measured on today's binary with a block of `DruckerPrager` at rest: 0.70711, 0.57735 and 0.44721 of
the first value at J = 2, 3 and 5. That is 1/√J to five digits. The gap has no stiffness, and the volume is back when the
soil carries load again. So, under `closed` only, a particle with a committed g > 0 uses

V_c = min( V, max( V e^{−g}, V₀ ) )

in place of V. The bound by V₀ matters with F-bar, whose averaged gap can be larger than the particle's own volume
change. It keeps the wave speed at or above that of the initial density.

- `Engine::criticalTimeStep` and `criticalTimeStepThreaded` use V_c.
- `pencilTimeStep` builds its matrix from the **current** tangent, which is the floor for an open point. Its step is then too
  long: 4.4e-3 s for a block at the cut-off against 2.8e-3 s for the same block closed, on today's binary. Under `closed`
  it uses `getInitialTangent()` and V_c for the soil part of a particle with g > 0. The water part keeps V.
- The internal force, F-bar, contact and the two-phase terms keep V. They are not touched.

**The solid volume.** `mpm info volume` returns V = Σ V_p, Vs = Σ V_p e^{−g_p}, the number of particles with g > 0 and the
largest g. Sum in storage order. With `off`, Vs = V. Vs keeps plastic dilation and elastic strain. It leaves out the gaps.

**`mpm kinematics small`.** V does not follow the strain there, so V e^{−g} has no meaning. There V_c = V and Vs = V.

## 6. The contract between host and material

Four functions in `NDMaterial`, with defaults that change nothing. Only `DruckerPrager` overrides them.

```cpp
// Ladruno (WP-320): recoverable opening at a tension cut-off. Only the MPM host calls these.
virtual const char *ladrunoOpeningRefusal(void);   // 0: may be switched on; else the reason
virtual int setLadrunoOpening(int on);             // 0 done; default: 0 if on == 0, else -1
virtual int getLadrunoOpening(double out[3]);      // [g, kind, fraction]; default fills {0, -1, 0}, returns -1
virtual int restoreLadrunoOpening(double gap, const Vector &committedStrain);   // default: -1
```

- The default of the first function returns `it has no recoverable tension cut-off`.
- `getLadrunoOpening` gives the gap of the last update. After a commit or a revert that is the committed gap.
- `restoreLadrunoOpening` sets g_n = g and ε_n. The strain is in the material's own order: 6 components, or 11, 22, 12.
- The host never asks `ElasticIsotropic` or `LadrunoJ2`. It admits those by class tag, as `admitMaterial` does.
- A material whose switch is off runs exactly today's code. One `if` on the switch is allowed per call.
- In a new object the switch is off, and `recvSelf` does not change it. So the host sets it after every `getCopy(type)` and
  after every restore.
- `MaterialPoints` (engine side) gets `virtual double opening(int p) const { return 0.0; }`, and `Params` gets
  `int opening = 0`. With `opening == 0` the engine makes no new call.

## 7. Restart

- **The host's pack** appends at its end, after whatever is last when this merges: the switch (0 or 1) and, if it is 1, one g
  per particle in storage order. The version is **the next free version at merge time** (#1325 has reserved 8).
- **Older packs** restore with the switch off and no gap.
- **After a restore** the host sets the switch on each material and calls `restoreLadrunoOpening(g_p, ε_p)`. ε_p is the
  particle's accumulated strain, which the pack already has. Mode F and the matrix-free solver do it when their materials
  arrive. Assembled mode A does it in `relinkElements`.
- **`DruckerPrager::sendSelf` and `recvSelf` do not change.** The record keeps its 45 values. Finite element databases read
  and write as before, in both directions.
- `mpm debug packVersion` below the new version cannot carry the gaps. With the switch on, the save prints
  ``WARNING mpm restart pack -- version <v> was requested, but `mpm opening closed` needs version <n> (the gaps): writing version <n>``
  to stderr and writes the current layout.

## 8. Files and functions touched

| File | What |
|---|---|
| `SRC/material/nD/NDMaterial.h`, `.cpp` | the four functions of §6 |
| `SRC/material/nD/UWmaterials/DruckerPrager.h`, `.cpp` | members for the switch, g_n, g, ε_n, kind and fraction; §3, called from the top of `plastic_integrator()` when the switch is on; `commitState`, `revertToLastCommit`, `revertToStart`, `initialize`; `setResponse` and `getResponse` for `opening`, response number 97 |
| `SRC/domain/pattern/ladrunoMPM/LadrunoMPMCore.h` | `Params::opening`, `MaterialPoints::opening`, `criticalTimeStep`, the solid volume, the mutant codes |
| `LadrunoMPMThreads.h` (same folder, as the next four) | `criticalTimeStepThreaded` |
| `LadrunoMPMPattern.h`, `.cpp` | the switch, `admitMaterial` and the particle admission, the adapter, `reset`, the restore of mode F |
| `LadrunoMPMImplicit.cpp` | `setOpening` beside `setAntiLocking`; the symmetric-system refusal; `packState`, `unpackState`, `setPackVersion`; `relinkElements`; `debugTangentCheck` |
| `LadrunoMPMTwoPhase.cpp` | `pencilTimeStep` |
| `OPS_LadrunoMPM.cpp` | the command, the two `info` words, `particleData opening`, the double-query list, the usage texts |
| `SRC/element/ladrunoMPMPoint/LadrunoMPMPoint.h`, `.cpp` | `tangentCheck` |
| `SRC/Ladruno_mutation.h`, `CMakeLists.txt`, `Ladruno_scripts/mutation_gate.py`, `.github/workflows/ladruno_mutation.yml` | the two mutants (§10) |
| `Ladruno_implementation/232_ladruno_mpm_guide.md`, `Ladruno_scripts/banner_features.txt`, `ledger/vanilla/` | the user's text, the banner line, the rows for the upstream files |

The closed branch must call today's update, or give its bits. O3 and O4 compare with `off`.

**`mpm debug tangentCheck` cannot see a zero matrix today.** It divides by ‖K‖ and reports 0 when K = 0. Change, for both
settings of the switch: divide by max(‖K‖, ‖K_FD‖). Then append three values to its five. The five keep their meaning, and [4] still counts every element.

- [5] the number of elements whose trial point is an entry or open. Under `closed` these are left out of the first two values
  (largest and mean). Under `off` nothing is left out and this is 0.
- [6] the largest ‖K_FD‖ / ‖K_e‖ over those elements, 0 if there are none. K_e is the element's initial stiffness.
- [7] the smallest ‖K‖ / ‖K_e‖ over the other elements, 0 if there are none.

## 9. Gates

p₀ = 19 kPa. "The oracle" is `tests/mpm_opening_reference.py`. Its paths and answers are in `tests/mpm_opening_cases.txt`.
Rows marked **R** were registered in the first text, and their bands are unchanged.

| Row | Gate |
|---|---|
| **O1 one-point cycle (R)** | Prescribed volume cycle from p₀: open by 0.2, 1 and 5 %, then return to the same volume. Mean stress returns to p₀ within 1 % for `DruckerPrager` with ρ̄ = 0 and ρ̄ > 0, in 3D and plane strain. Fails today (9.5 MPa from 19 kPa at 5 %). `LadrunoHS` and `LadrunoSANISAND` are refused by name. **Added:** partial closes and re-openings before the return; a plane-strain start with σ_zz different from the in-plane mean; every step of every case equals the oracle in modes F and A: stress to 1e-8 of the larger of 19 kPa and the step's largest stress, gap to 1e-12, the same kind, fraction to 1e-6. *A cohesive, dilative cone in plane strain gains real plastic volume on this path and ends at 20.09 kPa, so there only the oracle row applies.* |
| **O2 shear while open (R)** | Shearing an open point gives no shear stress and I₁ = T₀. Closing it afterwards without shear gives p₀ within 1 %. **Added:** shear and opening in one step with dilation; closing with shear; after closing, shear reaches the cone again, ‖s‖ = ρ (T₀ − I₁). All against the oracle, as in O1. |
| **O3 legitimate dilation (R)** | A dilative Drucker–Prager point sheared under constant pressure keeps its plastic volume: equal to `off` within 1e-10 while the cut-off is not reached. |
| **O4 no effect in compression (R)** | A geostatic `DruckerPrager` column (modes F and A) and the V3 footing at 4 and 8 cells give the same answer with `closed` as with `off` to 1e-12 wherever the cut-off is never reached. The soil gates of HS and SANISAND run with `off` and must not change. With `closed` those bodies are refused. |
| **O5 V1 volume (R)** | a = 0.5, 1, 2 and 3 at R₀/8 with `closed` and F-bar: ΣV within ±5 % (#1339's guard). a = 6 on a grid long enough to finish: reported. a = 1 at R₀/16: within ±5 %. **Added:** the solid volume within ±0.2 % in every one of these runs. *a = 3 may miss the registered band by chance; see Amendment 1.* |
| **O6 undrained column (R)** | The two-phase column of the review (φ 30°, sudden gravity): mean cut-off pressure falls by at least 80 % against `off`. *Expected to fail: 9 %. Strict expected failure until the owner rules.* |
| **O6a (new)** | The same column, routes S and E, from 0.1 s to 0.2 s: at every particle p′ = K max(0, −ln(V/V₀)), within 5 % of the mean p′ (or of 1 kPa if that is larger). `GAPFORGET` misses it by 137 %. |
| **O6b (new)** | The same column held sideways, routes S and E, against the undrained answer: at 0.1 s the mean pore pressure is γ_sat z̄ = 14.7 kPa within 2 %, and the mean p′ is below 1 % of it. |
| **O7 mode A (R)** | `mpm debug tangentCheck` on closing and closed points: ≤ 1e-6 away from the switch point. **Added:** the stiffness by finite difference is 0 on open points; ‖K‖ is at least 1 % of the elastic one on the others; the material's closing tangent equals the oracle's to 1e-6 of the largest entry of C_e; the open tangent equals 1e-3 C_e. The element check runs with `mpm kinematics small`. *With finite kinematics today's element tangent leaves out a term of the size of p/K whatever the law does: 1.2e-4 at 19 kPa on V1's soil.* |
| **O8 restart (R)** | Save with open gaps, `wipe`, restore, continue: bit-identical to the uninterrupted run, modes F and A. **Added:** the matrix-free solver; a version-7 pack restores with the switch off and continues as `off`; version 7 is not written while the switch is on; 1, 2 and 4 threads give the same bits, with and without a contact row. |
| **O9 mutants (R, extended)** | `GAPFORGET` (the gap is reset each step) turns O1, O2 and O5 red. **Added:** it also turns O6a and O11 red. `OPENDILATE` (the cone dilates while open) turns O2 and the dilative row of O11 in mode F red. |
| **O10 cost (R)** | WP-253 regression rows with `off` unchanged; `closed` reported. |
| **O11 bounce (new)** | A boundary value problem that opens and closes again. A block 0.5 × 1 m, held sideways on a rough base, is thrown up at 1 m/s and falls back. K 1e4 and G 4600 kPa, σ_y 0.2 kPa, φ 30°, h 0.125, `bspline2`. In flight, at 0.125 s: V ≥ 1.015 V₀, at least 16 particles open, the largest gap ≥ 0.03, and the solid volume is V₀ within 0.1 %. At the end the solid volume is V₀ within 0.2 %. Mode F, flip 0.9, 2 s: V within 0.5 % of V₀, height within 5 mm. Also with ρ̄ = ρ/2, with F-bar, and as two bodies with a contact row. Mode A, assembled (also with F-bar) and matrix-free (also with ρ̄ = ρ/2), Newmark (0.6, 0.3025), dt 5 ms, 1 s: V between 0.995 and 1.02 V₀, height within 10 mm. Today the block ends 4.7 % (F) and 5.3 % (A) too large. |
| **O12 no net work (new)** | A pure open–close cycle with a point at each corner of the path: the net work is at most 1e-9 p₀ g. Today it is 10 to 250 times p₀ g. An oracle row; with the stress equality of O1 it holds for the C++. |
| **O13 critical step (new)** | A block at rest, opened to J = 2: `criticalTimeStep` over its first value is 1 under `closed` and 1/√2 under `off`, to 1e-5. |
| **O14 command (new)** | Every refusal and message of §2, both orders of body and switch, `mpm reset`, materials without a cut-off bit-identical, the symmetric-system refusal, classic Tcl equal to Python. |

What the scratch engine gave for O11, so that a miss is recognised: mode F 0.9996 V₀ (ρ̄ > 0: 1.0007; F-bar: 1.0012; contact:
1.0005); matrix-free mode A 1.0075 V₀ (ρ̄ > 0: 1.0093; F-bar: 1.0119). **Not measured before the C++:** assembled mode A and
route E under `closed`.

**Where the rows live.** `tests/test_mpm_opening_reference.py`: the oracle on itself (O1, O2, O3, O7, O12, the split, the mutants).
`tests/test_ladruno_mpm_opening_off.py`: today's law on the same cases and decks. It passes now and must stay green.
`tests/test_ladruno_mpm_opening_gates.py`: the fast rows. `tests/test_ladruno_mpm_opening_long.py`: V3, V1 and O6, with
`LADRUNO_MPM_GATES=1`. On a binary without the command the last two skip and say so. Once `OPS_LadrunoMPM.cpp` has the
command, a binary that does not know it **fails** them. O10 is run by the author of the C++.

**Run-out is not a gate here.** It still depends on numerical damping (a mild filter at a = 2 moves it from 4.3 to 2.8),
and V1's published reference includes side walls. V1's run-out needs a reference matched in friction angle, registered in
its own change. Until then V1 stays a recorded miss on run-out, whatever O5 gives.

## 10. Mutants

Family MPM, the next two free codes at merge time (13 and 14 today), defined in `SRC/Ladruno_mutation.h` and mirrored in
`LadrunoMPMCore.h`. Both live in the material and act only when the switch is on:

- **`GAPFORGET`**: at each commit, ε^p grows by (g/3) **1** and g becomes 0. This is today's defect.
- **`OPENDILATE`**: in case 1 of 3.2, v is replaced by τ − t₀ − c ‖e‖.

`Ladruno_scripts/mutation_gate.py`: run `test_ladruno_mpm_opening_gates.py` for both. `GAPFORGET` must kill
`test_one_point_cases`, `test_o1_pressure_comes_back`, `test_o6a_effective_pressure_is_the_squeezed_volume` and
`test_o11_bounce`. `OPENDILATE` must kill `test_one_point_cases` and `test_o11_bounce[F_rho_bar]`.

## 11. What HS and SANISAND will need

Both fail the cycle of O1 today, and neither can take the law of §3 as it is. These become follow-up issues.

**`LadrunoHS`** (`SRC/material/nD/LadrunoHSKernel.h`):
- The stiffness scale `s_n` is frozen at the **committed** stress of the step (line 2969). A closing step starts at almost
  no stress, so the whole contact would load with the stiffness of zero pressure. The closing step must restart the scale
  at contact. The hook `s_override` exists, but only the `-substep` driver uses it.
- The void ratio follows the full volume strain (line 2964), so it would count the gap.
- The tension corner keeps the shear that cohesion allows, so opening needs its own rule for that shear, as in §4.
- The gap needs its own state variable. `eps_p` is an output.

**`LadrunoSANISAND`** (`SRC/material/nD/LadrunoSANISANDSasME.cpp`, IntScheme 129):
- `-sasTensionCutoff` already remembers a separation, but it records `sepTr = tr6(NextStrain)` (line 1425). That is the
  strain at the **end** of the entry step, so the opening of that step is lost. It must record the strain at which the
  cut-off is reached.
- The void ratio comes from the total strain (line 1158), so the gap counts as void ratio and changes the density state.
- On contact the pressure is rebuilt with one constant bulk modulus, while the model's own modulus depends on pressure.
- IntScheme 1 and 2 have no memory of a separation at all.

## 12. Out of scope

- **Water cavitation.** The pore pressure may go far below zero and pull a gap shut. `closed` in an undrained column models
  soil that separates under water that never cavitates. It does not model a crack that fills with air.
- The false effective pressure that remains in the undrained column after this change (O6).
- Loss of cohesion on separation, hardening `DruckerPrager` sets, run-out, `.ladruno` output of the gap.

## 13. Decisions for the owner

1. **O6.** Keep it as a recorded failure and open an issue for the volume noise in the u–p routes, or withdraw the row.
2. **O5 at a = 3.** The registered band is on the total volume, which is chaotic near its limit. The solid volume is not.
3. **Form M** departs from the accepted recommendation (§1).

## 14. Sources

Read in the papers on 2026-12-23:

- **Dunatunga and Kamrin 2015** (J. Fluid Mech. 779, 483–513), eqs. 2.7 and 2.14 and §3.2: below a critical density the whole
  stress is zero, and pressure returns when the density is back above it. The density is the memory. Their plastic flow
  keeps the volume, so they need no split between dilation and gap.
- **Klar et al. 2016** ("Drucker-Prager elastoplasticity for sand animation", ACM TOG 35(4)), §7.2: expansion is projected
  to the tip of the cone, where particles "separate freely without stress". **It keeps no memory of the gap.** The first
  notes for this work credited it with a scalar that corrects the volume. That is wrong.
- **Tampubolon et al. 2017** ("Multi-species simulation of porous sand and water mixtures", ACM TOG 36(4)), §4.3.4, eqs. 26
  and 27: that scalar is here. Each particle tracks the logarithm of the volume gained in extension, and later
  compression uses it up. It is the closest published form of g.

The split of the entry step, the reduced shear on closing, the tangent and the treatment of cohesion were derived here.

## 15. Work split

This file, the numpy oracle and the gate decks come first and never read the new C++. The C++ is written from this file and
the cases by another agent, who does not read `tests/mpm_opening_reference.py`.
