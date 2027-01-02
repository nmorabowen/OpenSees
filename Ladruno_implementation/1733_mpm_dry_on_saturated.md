---
title: "WP-1733 — MPM route S: a dry body and a saturated body in one grid"
program: "#1075 (MPM)"
status: "repaired 2027-01-01; the numbers below were measured before the merge with WP-1615 (#1615)"
---

# WP-1733 — a dry body and a saturated body in one grid (explicit mode)

**The point.** In a step with a two-phase body every particle takes its strain from v₁, the grid velocity after the
pressure. Until now only the two-phase particles did, and the dry ones took theirs from v\*\*, the projection of the new
particle velocities. Where the two kinds share grid nodes, that pair of rules feeds energy in with every step, at any step
size. A dry elastic layer on a saturated one shook itself apart.

**The pencil in this note.** The runs below took their steps from the drained pencil of the particles' current tangents. Since WP-1615 it is made from
the elastic tangents of now. For elastic soil that is the same number. For soil that yields it is as a rule shorter, and the same share of it is then a shorter step.
Those runs were not repeated with it.

The rule is one line of `Engine::advanceUP` (`LadrunoMPMRouteS.h`, step 5). Interface: `tests/mpm_twophase_interface.md` §7c.
The step as a matrix: `tests/mpm_mixed_step_reference.py`. Tests: `tests/test_ladruno_mpm_dry_on_saturated.py`.

## 1. What was seen

3 m of dry soil on 3 m of saturated soil, elastic, one column, its weight applied at once, no damping, 0.45 of the drained
pencil. Largest velocity in the first and in the last of eight parts of the run, and the surface as the mean over the last of them:

| column | before | now |
|---|---|---|
| 2D gimp, dry 20 MPa on wet 40 MPa, 4 s | 0.31 → 11.6 m/s, surface 7.5 mm **up** | 0.249 → 0.187 m/s, 4.18 mm down |
| the same, 12 s | stopped at 4.60 s, v 21.6 | 0.249 → 0.130 m/s, 3.97 mm down |
| 2D gimp, 40 on 40 MPa, 4 s | stopped at 2.90 s, v 28 | 0.178 → 0.102 m/s, 1.98 mm down |
| 2D bspline2, 20 on 40 MPa, 4 s | 0.286 → 1.68 m/s | 0.237 → 0.074 m/s, 3.99 mm down |
| 2D gimp, 20 on 40 MPa, a quarter of the step, 4 s | 0.27 → 0.44 m/s | 0.25 → 0.22 m/s |
| 3D gimp, 20 on 40 MPa, 1 s | 0.253 → 0.412 m/s | 0.249 → 0.216 m/s |
| 2D bspline2, wet 20 MPa on dry 40 MPa, 4 s | 0.287 → 0.479 m/s | 0.278 → 0.170 m/s |

By hand the surface settles by 4.01 mm (20 on 40 MPa) and 2.02 mm (40 on 40 MPa), without drainage in this time. The column still
swings, so the surface at one moment is not its rest.

## 2. Why

**One step.** M is the lumped mass, M_c = Σ m_p Wᵀ W the consistent one, F = Σ V_p Bᵀσ′ − Q p the inner force at the nodes. F = F_w + F_d: F_w is
from the two-phase particles with their water, F_d from the dry ones. Without gravity and with FLIP:

- v₁ = v̂ − Δt M⁻¹ F
- the particles get W (v₁ − v̂), so the next grid velocity is v\*\* = v̂ − Δt C F, with C = M⁻¹ M_c M⁻¹
- R = M⁻¹ − C is positive semi-definite (M_c ≤ M, because M is its row sum). So **v₁ = v\*\* − Δt R F**: R F is the part of the grid's push
  that no particle velocity keeps.

**The energy.** If every strain came from v\*\* and there was no water, the step would be a leapfrog with the inverse mass C: it keeps an
energy. A particle that takes v₁ instead gets the extra grid displacement −Δt² R F, and its inner force does this work on it:

- all particles v₁: −Δt² Fᵀ R F. A square. It only takes energy out.
- only the two-phase particles v₁ (the rule until now): −Δt² F_wᵀ R F_w − Δt² F_wᵀ R F_d. The second term has no sign. At a node that both kinds
  share the two forces push against each other, and then it gives energy. Both terms are of the order Δt² per step, so a smaller step only makes
  the growth slower: **there is no stable step**.
- all particles v\*\*: then the strain of the saturated skeleton is not the one in the fluid balance, S Δp + Δt H p = −Δt Qᵀ v₁. The same kind of
  cross term comes between the water and its own skeleton. This is the instability of the Mandel column that made v₁ the rule for two-phase
  particles (§7c, 2026-11-19). So v\*\* for all is no way out.
- v₁ only for dry particles that share a node with a two-phase one: the cross term moves to the next dry particles, which take v\*\* and share
  nodes with them. Two dry blocks without any water, one with v₁ and one with v\*\*, grow in 125 of 300 random cases.

**No motion grows with v₁ for all.** Take elastic particles that stay in place, a symmetric stiffness, any basis, any mix of dry and wet, any K_f,
permeability and stabilisation, held faces and a plate, and a FLIP share φ from 0 to 1. Let one motion change by the factor λ in each step,
μ = λ − 1, and let a_i ∈ [0, 1] be the eigenvalues of M⁻¹M_c, b_i = (1 − φ)(1 − a_i). The product of the momentum balance with v₁ gives

Σ_i |q_i|² (1 + a_i/(μ + b_i)) + μ σ + λ̄ μ ζ + Δt |λ|² η = 0

with q_i the part of Δt M^(−1/2) F in the motion i, and σ, ζ, η ≥ 0: twice the strain energy, twice the energy stored in the water (stabilisation
included), and the rate of its loss by seepage. On the motions of 12 random blocks the sum is 0 to 1e-10 of its largest term.

- λ > 1: every term is positive. Impossible.
- λ not real: the imaginary part gives σ + ζ = Σ |q_i|² a_i/|μ + b_i|². With it the real part is a sum of positive terms if |λ| > 1. Impossible, **at any
  Δt**.
- λ < −1: needs Δt² ω² > 2, where ω is the largest frequency of the drained stiffness on the lumped mass, the one of the pencil 2/ω.

So no motion grows for **Δt ≤ √2/ω = 0.7071 × the drained pencil**. That is the bound that #1127 asks for. It is sharp for motions that the particles
do not see at all (a = 0); for a motion with one a it is the pencil over √(2 − a) with FLIP share 1, and the pencil times √((1 + a)/2) with share 0. The cap `mpm safety` 0.7 is below it, and the scan of T7
(gimp runs at 0.7 and fails at 0.8, bspline2 0.8 and 0.9) agrees with it.

**What the proof leaves out:** soil that yields (an unsymmetric tangent), particles that move through the grid, large stress against the stiffness, and a limit in use that is
longer than the one of now. After a rise of the stiffness WP-1615 lets go up to 5 % of the limit, so `mpm safety` 0.7 is then up to 0.73 of the pencil of now, above the bound. This is seen in the program too: in six small elastic blocks for which the matrix of the step predicts growth there, and made 9.9 % stiffer in the run, the stress grew in five, by up to 14 times over about 60 steps, with return code 0; without the change of stiffness it fell in all six.
Particles that move inside their cells can make it more (#1731). Section 4 has runs for the first. Local damping is not linear; it was run only.

## 3. Growth per step of the matrix

`python tests/mpm_mixed_step_reference.py`. Largest |λ|; dry on wet, 2 cells wide, sides on rollers, base fixed, 40 MPa, k 1e-4:

| block | Δt/pencil | v₁ for all | until now | v\*\* for all | v₁ near the water |
|---|---|---|---|---|---|
| 2D gimp, 2 wet + 2 dry cells high | 0.05 | 1.000000 | 1.000149 | 1.000171 | 1.000000 |
| | 0.1 | 1.000000 | 1.000652 | 1.000749 | 1.000000 |
| | 0.25 | 1.000000 | 1.003934 | 1.004641 | 1.000000 |
| | 0.499 | 1.000000 | 1.013556 | 1.015706 | 1.000000 |
| | 0.7 | 1.000000 | 1.023712 | 1.026104 | 1.000000 |
| 2D gimp, 2 wet + 12 dry | 0.499 | 1.000000 | 1.002841 | 1.002908 | 1.000487 |
| 3D gimp, 2 wet + 2 dry | 0.499 | 1.000000 | 1.013556 | 1.015706 | 1.000000 |

399 random blocks (three bases, free, any place in the grid, stiffness 4 to 400 MPa, K_f 3e3 to 3e6, k 1e-6 to 1e-2, FLIP share 0 to 1). Blocks with a
motion that grows:

| Δt/pencil | v₁ for all | until now | v\*\* for all | v₁ near the water |
|---|---|---|---|---|
| 0.2 | 0 | 56 | 127 | 6 |
| 0.499 | 0 | 70 | 163 | 8 |
| 0.707 | 0 | 74 | 173 | 10 |

One step of the program is this matrix: velocities equal to 1e-12, stresses to 1e-8 of the largest step (tests, gimp, linear, bspline2, 2D and 3D).

## 4. Runs of the program

**Elastic blocks**, random start velocity, no gravity, 3000 steps. gimp, linear, bspline2; 2D and 3D; dry on wet, wet on dry, side by side; stiffness of one 0.1 to
10 times the other's; k 1e-6, 1e-4, 1e-2; 0.2, 0.4 and 0.499 of the pencil: 810 cases. Growth means that the last quarter is more than 2 % above the second.

- now: 0 of 810. Before: 172, in this scan all of them dry on wet, up to a factor of 1.0158 per step.
- Other blocks grew side by side too. A second scan had 2 to 4 bodies, random stiffness, permeability and held faces, 0.499 of the pencil, 244 blocks that run. Before: layers 7 of 82, side by side
  11 of 88, in quarters 5 of 74; the fastest was in quarters, its energy grew by 1.0041 per step; the fastest side by side by 1.0023. Now: 0. (Runs whose
  energy is below 1e-11 of the start are not counted: there it is round-off.)
- The same kinds of blocks with soil laws, under their own weight and in most cases a push, plate, traction, base acceleration or other load. Counted are runs that grow only with the whole step, or reach 3 times
  the velocity of the run with a tenth of it. Before: layers 44 of 117, side by side 6 of 82, quarters 8 of 75. Now: 3, one in each layout, all on bspline2 with LadrunoHS or LadrunoSANISAND; they fall again in a longer run.
- now at 0.69 of the pencil with `mpm safety 0.7`: 0 of 90 (k 1e-4).

**Soil that yields.** Every pair of elastic, DruckerPrager (yields at 1 kPa) and LadrunoHS, in stage 1 after its own weight, pushed to the side and let go; the same axes, each also with a
quarter of the step: 384 cases, of which 12 are refused at the first step (3D bspline2, the wet body too thin for a pressure field).

- now: in 7 cases the last quarter is more than 1.1 times the second. All are side by side on bspline2, and the quarter of the step rises
  in the same way in all 7, and a sixteenth in the ones that were run with it (three pairs of laws). They fall again later: that is the motion of the soil. Before: 79 cases, up to 13 times.
- velocity above twice that of the quarter step: now 8 (all of them fall), before 70.

**Other loads**, 1.5 m dry on 1.5 m wet, gimp, 1 s, largest velocity in the first and last eighth:

| | before | now |
|---|---|---|
| rigid plate, 20 kN | 0.298 → 2.93 | 0.195 → 0.156 |
| the same on bspline2 | 0.288 → 0.94 | 0.185 → 0.091 |
| traction 20 kPa | 0.298 → 2.93 | 0.195 → 0.156 |
| base acceleration 2 m/s², 5 Hz | 0.106 → 1.24 | 0.103 → 0.076 |
| `mpm flip 0.99` | 0.105 → 0.72 | 0.102 → 0.071 |
| `mpm damping local 0.05` | 0.102 → 0.022 | 0.100 → 0.011 |
| dry block thrown up at 2 m/s, falls back | 4.3 → 41 | 2.8 → 2.1 |

## 5. Every particle of the step, not only those near the water

The limit of section 2 needs one velocity for all. The local rule grows, slower (section 3). It would also change the rule of a particle on the
day when its body touches the other. With the rule for the whole step nothing changes when two bodies meet or part, because two-phase bodies are
fixed for an epoch.

What it means:

- **A dry body far from the water** takes v₁ too. Its step is not shorter by this change (WP-1615 makes it shorter for soil that yields, in every body): route S already held all bodies to 0.5 (at most 0.7) of the drained pencil,
  while v\*\* alone would allow 1.0. What changes is the damping. A motion of frequency ω gets the damping ratio ½ ω Δt (1 − a), and 1 − a falls with
  the square of the number of cells per wave. The fixed base of a bar adds to it, with the old rule too. Measured on a dry bar that stands beside a saturated block, first mode, gimp, 0.499 of the pencil: 0.59 % with 4 cells in the height, 0.028 % with 10 and 0.003 %
  with 20 (before: 0.20, 0.006 and 0.0006 %). bspline2: 1.05, 0.052 and 0.005 %. The period changes by less than 0.2 % with gimp and 0.5 % with bspline2.
  Short waves get much more. A second measurement of the same bar, modes 1 to 3, damping in % of critical at 0.499 of the pencil (`linear` has the numbers of gimp):

  | cells per wavelength | gimp, now | gimp, before | bspline2, now | bspline2, before |
  |---|---|---|---|---|
  | 16 | 0.34 to 0.59 | 0.04 to 0.21 | 0.56 to 1.06 | 0.13 to 0.72 |
  | 12 | 0.83 to 1.49 | 0.13 to 0.62 | 1.31 to 2.36 | 0.26 to 1.12 |
  | 8 | 2.8 to 5.1 | 0.58 to 2.8 | 4.2 to 8.5 | 0.40 to 2.5 |
  | 5.3 | 10.4 | 3.1 | 16.2 | 1.9 |

  So the shortest wave that matters in the dry soil needs at least 16 cells, or a smaller step. With gimp a tenth of the step leaves 0.11 to 0.27 of these numbers, with bspline2 0.20 to 0.75 (the last is a layer 2 cells high: there it falls only from 8.5 to 6.4 % of critical).
- **Contact.** `mpm contact` and `mpm wall` are refused in route S, so bodies meet only through the grid that they share, without slip. That is the case repaired here.
- **Plates, tractions, gravity, base acceleration** are forces on the grid. They are in v₁ and in v\*\*; the rule does not touch them. Dry particles at a plate now see
  the plate's own v₁. Without a two-phase body, a plate, `pfix` or traction keeps v\*\*, and so its bits.
- **FLIP share and local damping:** the proof holds for every share. Local damping only takes energy from the grid forces.
- **LadrunoSANISAND** (bspline2 only) gets other strain increments and nothing else. Two layers of it, stage 1, a quarter of 0.499 of the pencil: 0.021 → 0.0036 m/s, before 0.022 → 0.0082.
- **`mpm stage`** changes the law, not the rule: a particle is two-phase because its body is.
- **The first step and a restart.** No new state, and the pack is unchanged. A restart in the middle has the same bits as the run without it (gimp, bspline2). A database of an older build goes
  on with the new rule from the next step on.

## 6. What keeps its bits

Models with two-phase bodies only (v₁ before and now) and models without any (v\*\* before and now, routes F and FC, and route S with a plate or traction on dry bodies). Mode A has no such
rule. Only explicit models with both kinds of body change.
