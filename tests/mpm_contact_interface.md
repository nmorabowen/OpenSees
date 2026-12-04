# MPM multi-body frictional contact, mode F — the interface (WP-232m, round 1)

**Status:** round 1, the freeze candidate (232m-C, 2026-12-04). Frozen when the orchestrator says so
on the PR (#1220). After the freeze a change is an amendment logged at the end of this file, never a
silent edit. Section 12 lists the points that need a ruling before the freeze.

**Authority:** `Ladruno_implementation/232_ladruno_mpm_general_driver_adr.md` §3 S7 and "Amendment
(232m kickoff, 2026-12-04)"; the brief `.claude/skills/ladruno-mpm/references/wp-briefs.md` "232m"
(K1–K10, C0–C11). Where this file is more precise it **decides**; where it seems to contradict the
ADR, the ADR wins and this file is wrong.

**Who reads it.** The oracle worker (232m-V) implements §3–§7 in numpy from this file and the
single-field interfaces it cites (`tests/mpm_interface.md`, `tests/mpm_bspline_interface.md`,
`tests/mpm_antilocking_interface.md`, `tests/mpm_soil_interface.md`), never from `SRC/`. The C++
worker (232m-C) codes against it. Source anchors `File:line` are on `origin/ladruno` @ `0e34e092a`
(the WP's base; `SRC/` and `tests/` are identical on `wp/232m-mpm-contact` @ `dec1f21b0`); they are
for the C++ worker and the critic, and the oracle needs none of them. `Core.h` is
`SRC/domain/pattern/ladrunoMPM/LadrunoMPMCore.h`, `Threads.h` is `LadrunoMPMThreads.h` there,
`Pattern.cpp`, `Implicit.cpp`, `TwoPhase.cpp` and `OPS.cpp` (`OPS_LadrunoMPM.cpp`) likewise.
Written without reading `tests/mpm_reference.py`.

---

## 1. Scope and conventions

- **Everything in `tests/mpm_interface.md` §1 holds** (units, tension positive, row-major, Voigt,
  0-based, `t_{n+1} = t_n + Δt` accumulated). Node ids are the public ids of its §2 (Amendment 5),
  which are the engine indices (`Core.h:220-223`).
- **Mode F only** (K1). 2D plane strain and 3D. Bases: `gimp`, `linear`, `bspline2` (the gated
  ones, K1) and `bspline3`, which the engine also ships (`Core.h:83`, `:99-106`) and which the ADR
  amendment's "every shape function the engine ships" admits (§12, Q1). Nothing in §4 depends on
  the basis beyond the support it produces.
- **Route S refuses contact** (as it refuses `mpm wall`, `TwoPhase.cpp:1146-1148`); **mode A
  refuses it** (as it refuses `mpm wall`, `Implicit.cpp:456-460`). §2.3.
- **Off is the existing path.** With no contact row the engine runs `Engine::advance` exactly as
  today (`Core.h:1170-1435`, threaded `Threads.h:399-829`): same storage, same loops (K2, K7).
  Everything below applies only when at least one row exists.
- **Bodies.** A particle's body id is `Particles::body` (`Core.h:811`), set once by `addParticle`
  (`Core.h:1012`). A body is **known** when at least one particle carries its id. (The host's name
  registry `bodyNames`, `Pattern.h:343`, is not the test: `mpm twoPhase` names a body before any
  particle exists, `TwoPhase.cpp:113-114`.)

## 2. Commands

### 2.1 `mpm contact`

```
mpm contact <bodyA> <bodyB> -mu <mu>     one row for the unordered pair {A, B}
mpm contact -clear                       remove every row
```

- A row is stored canonically as `(min(A,B), max(A,B), μ)`. A second row for the same unordered
  pair **replaces** the first one's μ, as `mpm wall` replaces a face's μ (`OPS.cpp:350`).
- Rows are configuration: they may be given or cleared at any time, including between `mpm
  analyze` calls; the next step uses the rows present when it starts. `mpm reset` keeps them (it
  keeps walls and fixes too); it zeroes the cumulative tallies of §7.
- Returns 0. Rows are read back with `mpm debug contact rows` (§7).

### 2.2 Refusals at the command (each `WARNING mpm …` through `fail()`, `OPS.cpp:119-123`; nothing stored)

| Case | Message |
|---|---|
| missing arguments, or no `-mu` | `contact <bodyA> <bodyB> -mu <mu> \| -clear` |
| an unknown option | `contact -- unknown option '<opt>'` |
| a body no particle carries (§1) | `contact -- body <b> is unknown: no particle carries it (seed, add or load the body first)` |
| A = B | `contact -- body <b> is paired with itself: a contact row joins two different bodies` |
| μ < 0, NaN or ±inf | `contact -- -mu must be a finite number >= 0` |

### 2.3 Refusals at `mpm analyze` (each `ERROR mpm analyze -- …`, nothing changed)

| Case | Where | Message |
|---|---|---|
| mode A (`implicit`, `quasiStatic`) with a row | `admitAnalysis`, beside the wall refusal (`Implicit.cpp:456-460`; printed at `:1330-1333`) | `` `mpm contact` is mode F only: implicit contact is decided with phase 8's seam (ADR 232 §9; 232m K1) `` |
| the wall refusal itself (K1: "now naming phase 8") | `Implicit.cpp:458` | `` `mpm wall` is mode F only: implicit contact is decided with phase 8's seam (ADR 232 §9) `` |
| route S (`routeSOn()`, `TwoPhase.cpp:1130-1135`) with a row | `routeSAdmission`, beside its wall refusal (`TwoPhase.cpp:1146-1148`) | `` `mpm contact` is refused with a two-phase body, a plate, pfix or a traction in route S (the u-p step carries one velocity field) `` |
| a row whose body has no particle at the step start | the mode-F prologue, before the step loop (`Pattern.cpp:952-1032`) | `contact row (<A>, <B>): body <b> has no particle` |

The step-time refusal of K6 is §6.

## 3. Fields and storage

### 3.1 Field assignment (K2)

At the start of every step: let `C` be the set of bodies named in at least one row, sorted
ascending, `C = {c_1 < c_2 < … < c_K}`. There are `NF = K + 1` fields:

- **field 0, the common field:** every particle whose body is not in `C`. It may be empty.
- **field k (1 ≤ k ≤ K):** the particles of body `c_k`.

`field(p)` is the particle's field. Two fields `f ≠ g` are **joined** iff both are ≥ 1 and a row
`{c_f, c_g}` exists; `μ_fg` is that row's μ. Field 0 is never joined.

### 3.2 Layout (K7)

`nN = grid.numNodes()` (`Core.h:191-196`), `nd = ndm`. Every nodal array is **field-major**:

| Array | Index of (field f, node i, component a) |
|---|---|
| scalar (mass `m`, flags) | `f·nN + i` |
| vector (`p`, `fint`, `fext`, `v1`, `a`, `v*`, mass gradient `G`) | `f·nd·nN + nd·i + a` |

Inside one field the layout is today's (`nd·i + a`, e.g. `Core.h:1228`), so field f's block is a
single-field grid. The per-field arrays are the existing seven (`gm, gp, gfi, gfe, gv1, ga, gvs`,
`Core.h:1545`) plus the mass gradient `G`, and the per-node flags (`gact`, `gslave`) per field.

**Shared by all fields, not per field:** the particle arrays; the supports at the step-start
positions (`supStart, supNode, supS, supdS`, `Core.h:1542-1543`), built once
(`buildSupports`, `Core.h:1609-1626`); the threaded node→entry transpose (`Threads.h:253-385`),
filtered per field (§8); the grid conditions (`fc`, `presc`); the reference mass `m_ref`; and the
classification of §4.5. Memory: about `NF` times today's grid arrays, plus `G`.

### 3.3 The mass cutoff (per field)

```
m_ref       = max_p m_p              over ALL particles of the engine, every field  (Core.h:1591-1596)
active(f,i) ⇔ m_{f,i} > 0  and  imageCutoffMass(i, m_{f,i}) > c_m · m_ref        (Core.h:1269, :492-503)
```

`m_ref` is today's (one number for the engine, not per field). `imageCutoffMass` is `m` on
GIMP and linear grids and `m·2^k` on a B-spline grid's face-layer node of `k` folding faces
(`tests/mpm_bspline_interface.md:186-187`). Each field tests its own mass. A node inactive in field
f has `v1_f = a_f = v*_f = 0` there (`tests/mpm_interface.md` §6.4), whatever the other fields do.

## 4. One explicit step with contact

Steps 1, 2, 6 and 7 of `tests/mpm_interface.md` §6 are unchanged: admissibility and Δt_c (§6.1;
contact does not change Δt_c), the load factor (§6.2), the commit and refusal (§6.7), the swap
(§6.8). Steps 3–5 become §4.1–§4.12 below, in this order. All shape functions and gradients are
at `x^n`. `S_ip`, `∇S_ip` are the engine's support entries: `∇S_ip` is the derivative **with
respect to the particle position**, `∂S_i(x)/∂x` at `x = x_p` (`tests/mpm_interface.md:113-115`;
`Core.h:112-113`, `:146`, `:300-306`).

### 4.1 Supports

Once, for all particles, exactly as today (`tests/mpm_interface.md` §4).

### 4.2 Per-field P2G (each term)

For every field f, over the particles p with `field(p) = f`, in ascending storage index p
(the order is fixed by §5):

```
m_{f,i}     += S_ip m_p
p_{f,i}     += S_ip m_p v_p^n
fext_{f,i}  += S_ip m_p (λ_{n+1} g + b_p)          b_p the particle body force, 0 if none   (Core.h:1229)
fint_{f,i}  −= V_p ( σ_p ∇S_ip − [avg_p] p̄_p ∇S_ip )                                          (Core.h:1230-1235)
G_{f,i}     += m_p ∇S_ip                                                     (new: the mass gradient)
```

and, for an averaged particle (anti-locking `fbar` on, `avg_p`), right after p's support entries,
its corner term into **its own field**:

```
fint_{f,c} −= V_p p̄_p ĝ_c        for each corner c of p's cell, ĝ_c = ±1/(2h) (2D), ±1/(4h) (3D) per axis   (Core.h:1238-1244)
p̄_p = (1/d) Σ_{a<d} σ_p,aa
```

`σ_p ∇S_ip` is `(σ·∇S)_a = Σ_c σ_ac ∂S/∂x_c` (`tests/mpm_interface.md` §6.3). The anti-locking
force is `tests/mpm_antilocking_interface.md` C1 (`:217-229`) with `ĝ = ∇N(x_c)` at the step
start (`Core.h:1214-1216`).

**Anti-locking path per field.** `avg_p` is decided once per step from **the particle's own field**:
`avg_p` iff anti-locking is on and every corner `c` of p's cell is `active(field(p), c)` (§3.3, on
the P2G mass before folds), else the fallback (path 2). This is today's rule (`Core.h:1193-1206`)
with `m_{field(p)}` in place of the summed mass.

**The mass gradient `G`.** `G_{f,i} = Σ_{p∈f} m_p ∇S_ip`, with the same `∇S_ip` the internal force
uses. **Sign, load-bearing:** because `∇S_ip` is taken with respect to the particle, `G_{f,i}` at a
boundary node of body f points **out of** body f. Check (1D, linear hat, node i at x = 0, body f's
mass at x_p = −h/2): `S_i(x) = 1 − |x|/h`, `∂S_i/∂x` at `−h/2` is `+1/h`, so `G > 0`, pointing
from the mass toward +x, i.e. out of the body. It is the negative of the gradient of the nodal
mass with respect to the node position. The contact normal of §4.6 relies on this sign.

### 4.3 Image folds, per field (B-spline grids with a `fix` face only)

Each field folds as today's single field (`tests/mpm_bspline_interface.md` B6, `:80-85`;
`Core.h:1247-1262`, `:1657-1704`), on its own touched nodes:

- The slaved ghosts of field f are the touched ghosts of field f with an image (`imageOfNode`,
  `Core.h:466-486`). They fold **in field f's first-touch order**: ascending by the lowest support
  entry `k` (over field f's particles, in the flattened entry order of §4.1) that reaches them.
  An image not touched by field f joins field f's touched set.
- `m_{f,ι} += m_{f,g}`; `p, fint, fext` of field f: `x_{f,ι} += R_g x_{f,g}` with
  `R_g = Π diag(s_a)`, `s_a = −1` for a component the crossed face fixes (`Core.h:1674-1679`).
- **`G` folds with the geometric reflection, not with `R_g`:** `G_{f,ι} += P_g G_{f,g}`, with
  `P_g = diag(q_a)`, `q_a = −1` on every axis a along which the ghost was mirrored and `+1`
  otherwise. Mass is even about the face, so its gradient's normal component is odd, whatever the
  face fixes.
- Then today's face-layer zeroing of `p, fint, fext` per field (`zeroFaceOdd`, `Core.h:1682-1697`),
  and for `G`: on the face layer of every face that folds (a `fix` face), the component along the
  face's axis is set to 0 (the body plus its reflection has a zero normal mass gradient on the
  symmetry plane, as `zeroFaceOdd` zeroes the odd velocity components there).

GIMP and linear grids have no images: nothing of this runs (`Core.h:1660`, `:1684`).

### 4.4 Per-field grid update and conditions

For every field f and every non-slaved node i touched by f, today's step 4 (`Core.h:1264-1288`;
`tests/mpm_interface.md` §6.5) on field f's values:

```
inactive(f,i)  →  v1_{f,i} = a_{f,i} = 0, done
vn_{f,i}       = p_{f,i} / m_{f,i}
f_a            = fint_{f,i,a} + fext_{f,i,a};   f_a ← f_a − α_D |f_a| sign(vn_{f,i,a})
v1_{f,i,a}     = vn_{f,i,a} + Δt f_a / m_{f,i}
apply the full condition operator to v1_{f,i}             (tests/mpm_interface.md §7; Core.h:1715-1759)
```

The condition operator is node-based and the same for every field (K8): every `wall` (with
friction), then every `fix`, then the mode-F `gridvel` prescription (`Core.h:1725-1758`;
`tests/mpm_soil_interface.md` D18, `:166-172`). **The FLIP increment `a_f` is not formed yet** (§4.9).

### 4.5 Node classification and K6

Over every node i that is not slaved (a node is slaved iff it is slaved in some field; the slave
set is geometric, the same for every field that touches the node), let
`A(i) = { f : active(f, i) }`, in ascending field order.

| `|A(i)|` | Class | Action |
|---|---|---|
| 0 or 1 | free | nothing |
| 2, `{f, g}` joined | **pair** | §4.6–§4.8 with `μ = μ_fg` |
| 2, not joined | refused (proposed K6a, §12 Q2) | the step is refused (§6) |
| ≥ 3 | refused (K6) | the step is refused (§6) |

The classification is made once, after §4.4, from the activity of §3.3, and is reused unchanged by
the second projection (§4.11): the masses do not change between them. **All nodes are classified
before any correction is applied**; if any node is refused, no correction is applied and the step
is refused (§6).

### 4.6 The normal (K4)

At a pair node with fields `A < B` (field order):

```
g_a   = G_{A,i,a} − G_{B,i,a}                  a = 0 … nd−1
|g|   = sqrt( Σ_a g_a² )                       (§5 order)
if not (|g| > 0):   zero normal: no correction at this node in either projection; counted (§7)
n_a   = g_a / |g|                              (a division per component, not a reciprocal product)
n_B   = −n_A = −n
```

`n` is the unit normal **out of A, into B** (by §4.2's sign: `G_A` points out of A, `G_B` out of B,
so their difference points from A toward B). This is K4's `n_A = (∇m_A − ∇m_B)/|·|` with
`∇m_f ≡ G_f`. Swapping the two bodies' labels negates `g` exactly, so `n_B = −n_A` holds bit for
bit. `!(|g| > 0)` also catches an underflowed norm.

### 4.7 The contact correction on the grid update (K3)

At a pair node with a non-zero normal, with `v_A = v1_{A,i}`, `v_B = v1_{B,i}` after §4.4 and
`m_A = m_{A,i}`, `m_B = m_{B,i}`:

```
v_r,a  = v_A,a − v_B,a                                    relative velocity
v_rn   = Σ_a v_r,a n_a                                    (§5 order)
if not (v_rn > 0):   not approaching: no correction (counted, §7)
w_a    = v_r,a − v_rn n_a                                 tangential relative velocity
t      = sqrt( Σ_a w_a² )
red    = (t > 0) ? min(μ·v_rn, t) : 0
c      = (t > 0) ? red / t : 0
m_r    = (m_A · m_B) / (m_A + m_B)                        reduced mass
J_a    = −m_r · ( v_rn·n_a + c·w_a )                      impulse on A (momentum units)
v_A,a ← v_A,a + J_a / m_A
v_B,a ← v_B,a − J_a / m_B
```

**This is K3, written in impulse form.** With `m = m_A + m_B` and
`v_cm = (m_A v_A + m_B v_B)/m` (K3's `Σp_b / Σm_b`, the momenta after the grid update and the
conditions), `v_A − v_cm = (m_B/m) v_r` and `v_B − v_cm = −(m_A/m) v_r`. So:

- the approach test `(v_A − v_cm)·n_A > 0` is `v_rn > 0`, and `(v_B − v_cm)·n_B > 0` is the same
  test (K3);
- the normal velocity relative to `v_cm` is removed: after the correction `(v_A − v_B)·n = 0`;
- the tangential velocity relative to `v_cm`, `Δv_t = (m_B/m) w` for A, is reduced by
  `min(μ|Δv_n|, |Δv_t|) = (m_B/m)·red` — the wall's impulse form, `tests/mpm_interface.md:292-305`
  (Bardenhagen, Brackbill & Sulsky 2000), with the wall's `v_n`, `v_t` replaced by the velocities
  relative to `v_cm`. `μ·m_r·v_rn/Δt` is the friction force bound at the node;
- the momentum changes are `+J` on A and `−J` on B: equal and opposite, so the pair's momentum is
  conserved (exactly in exact arithmetic; in floating point to the rounding of `J/m_A·m_A`).
- Stick: `μ·v_rn ≥ t` gives `red = t`, `c = 1`, and both fields leave with `v_cm`.

Swapping labels negates `v_r`, `n`, `w`, `J` exactly and leaves `v_rn`, `t`, `red`, `c`, `m_r`
unchanged (IEEE `a·b = b·a`, `a+b = b+a`), so the corrected velocities are bit-identical under a
swap. The C++ uses exactly this sequence of operations.

### 4.8 Conditions again, at corrected nodes (proposed K3a, §12 Q3)

At every node where §4.7 changed a velocity, the full condition operator of §4.4 is applied again to
**both** fields' `v1`. The correction can put a velocity back into a `fix`ed component, a `wall`, or
a `gridvel` prescription; §7's rule "a fixed component wins" (`tests/mpm_interface.md:307-310`) is
kept. The operator is idempotent (a wall leaves `v_n ≥ 0`, a fix or prescription sets values), so
applying it at the other nodes too would change nothing. Where it changes a velocity, momentum is
exchanged with the support, not between the bodies, as at any constrained node.

### 4.9 FLIP increments, then slaves

For every field f and every non-slaved node i touched by f:

```
a_{f,i} = ( v1_{f,i} − p_{f,i} / m_{f,i} ) / Δt          active;  0 inactive
```

after §4.7–§4.8, so the contact impulse enters the FLIP increment (as the conditions do,
`tests/mpm_interface.md:233-234`). `p/m` is the same expression as §4.4's `vn` and gives the same
number. Then every field's slaves: `active(f,g) = active(f,ι)`, `v1_{f,g} = R_g v1_{f,ι}`,
`a_{f,g} = R_g a_{f,ι}` (`Core.h:1289-1293`).

### 4.10 G2P from the particle's own field, and step-end admissibility

Today's step 5 (`tests/mpm_interface.md` §6.6; `Core.h:1295-1315`) with every grid value read from
**field(p)**:

```
v_p^{n+1} = α_F ( v_p^n + Δt Σ_i S_ip a_{field(p),i} ) + (1 − α_F) Σ_i S_ip v1_{field(p),i}
x_p^{n+1} = x_p^n + Δt Σ_i S_ip v1_{field(p),i}
```

Then Amendment 7's check on every trial centre, unchanged (`Core.h:1316-1334`).

### 4.11 The second projection, per field, with no-penetration contact

```
p*_{f,i}   = Σ_{p∈f} S_ip m_p v_p^{n+1}              ascending p, per field
fold the slaves of field f (R_g, §4.3 order)
v*_{f,i}   = p*_{f,i} / m_{f,i}  if active(f,i), else 0
apply the second-projection condition operator to v*_{f,i}     (walls' no-penetration part, fix, gridvel; Core.h:1734-1736)
```

Then at every **pair** node with a non-zero normal (the classification and `n` of §4.5–§4.6,
unchanged): §4.7 with **no friction** — `v_r`, `v_rn` from `v*_A`, `v*_B`; if `v_rn > 0`,
`J_a = −m_r·v_rn·n_a`, `v*_A ← v*_A + J/m_A`, `v*_B ← v*_B − J/m_B`. This is the wall's
second-projection rule (`tests/mpm_interface.md:307-310`): friction acts once per step. Then the
second-projection operator again at the nodes it changed (§4.8's reason), then every field's
slaves `v*_{f,g} = R_g v*_{f,ι}` (`Core.h:1355`). Nothing of this changes momentum: the second
projection only shapes `L` (`tests/mpm_interface.md` Amendment 5, F2).

### 4.12 Kinematics and the material, from the particle's own field

Today's step 5 tail (`Core.h:1356-1414`) with `v* = v*_{field(p)}`:
`L_p = Σ_i v*_{field(p),i} ⊗ ∇S_ip`; for an averaged particle the corner increment
`ΔF_c` uses `v*_{field(p)}` at its corners (`stepIncrement`, `Core.h:1499-1525`); the kernel, the
material, the push, the refusals — unchanged. Then steps 6 and 7 unchanged (`Core.h:1418-1434`).

## 5. Floating-point order (C0 asks rel 1e-12)

| Quantity | Order |
|---|---|
| `m_f, p_f, fext_f, fint_f, G_f` at a node | the particles of field f in ascending storage index p; within p, its support entry, then (averaged) its corner term (`Core.h:1223-1244`) |
| folds | per field, slaves in field f's first-touch order (§4.3); `image += sign·slave` |
| `σ·∇S`, `v_r·n`, `|g|²`, `t²`, `L` | sum over the component index ascending, from 0.0 |
| `m_r` | `(m_A * m_B) / (m_A + m_B)` |
| `J_a` | `−m_r * (v_rn * n_a + c * w_a)` |
| `p*_f` | as `p_f` |
| §7 tallies | per-node values summed in ascending public node id, from 0.0 |

The oracle may vectorize, provided each sum keeps this order where a cancellation is possible (the
contact node sums, `v_rn` near 0). The C++ keeps it everywhere (§8).

## 6. K6: the refusal and the rollback

- **When.** At §4.5, before any correction, any particle update or any material call.
- **Engine message** (`err`), naming the **lowest** refused node id:
  - three or more fields: `contact: grid node <id> carries the mass of <k> fields (<labels>); v1
    admits at most two contacting fields per node (232m K6); step refused, nothing changed`
  - two fields not joined (K6a, pending): `contact: grid node <id> carries the mass of two fields
    with no \`mpm contact\` row between them (<labels>); add a row; step refused, nothing changed`
  - `<labels>`: the active fields in field order, a contact field as `body <c_f>`, the common field
    as `common (bodies <b…>)` with the distinct body ids, ascending, of its particles that have a
    support entry at the node or at a ghost slaved to it.
- **Host line** (`Pattern.cpp:1214-1223`): `ERROR mpm analyze -- step failed at t = <t_{n+1}>:
  <err> (step <k> of this mpm analyze); particles keep their committed state`, with `k` the 1-based
  index of the step in the current `mpm analyze` call. The step suffix is added for a K6 refusal
  only; the other failure lines keep their text.
- **Rollback.** The engine resets the grid and returns −1 with every particle array untouched and
  no material called, as Amendment 7's refusal does (`Core.h:1328-1333`). The host takes today's
  failed-step path: `Domain::revertToLastCommit()`, the message, the loop ends (`Pattern.cpp:1214-1223`).
  Mode F has no retry: the `mpm analyze` call returns −1 with the state of the last accepted step.
- **Tallies** of a refused step (§7): `accepted = 0`, `nRefused` = the number of refused nodes,
  every other per-step count and sum 0, no node records; the cumulative sums unchanged.

## 7. `mpm debug contact` (K9)

```
mpm debug contact            -> 15 doubles (below)
mpm debug contact nodes      -> one record per pair node of the last attempt, ascending id
mpm debug contact rows       -> [A B μ]* in ascending (A, B)
```

**The 15 values** (the last mode-F step attempt of the current epoch, then cumulative):

| # | Name | Definition |
|---|---|---|
| 0 | `nRows` | rows now |
| 1 | `accepted` | 1 the last attempt was accepted; 0 it failed (K6, A7, a kernel or material refusal); −1 no contact step attempted in this epoch |
| 2 | `nPair` | pair nodes (§4.5) |
| 3 | `nApproach` | pair nodes corrected in §4.7 (`|g| > 0`, `v_rn > 0`) |
| 4 | `nStick` | of those, `μ·v_rn ≥ t` (includes `t = 0`) |
| 5 | `nZeroNormal` | pair nodes with `!(|g| > 0)` (K4) |
| 6 | `nRefused` | nodes refused at §4.5 (K6 and K6a) |
| 7 | `Jn` | `Σ m_r·v_rn` over the §4.7 corrections (N·s) |
| 8 | `Jt` | `Σ m_r·red` over the §4.7 corrections (N·s) |
| 9 | `W` | `Σ ½ m_r ( v_rn² + red·(2t − red) )` over the §4.7 corrections (J) |
| 10 | `nSteps` | accepted contact steps in this epoch |
| 11–13 | `JnCum`, `JtCum`, `WCum` | 7–9 summed over the accepted contact steps of this epoch, in step order |
| 14 | `nApproach2` | pair nodes corrected in the second projection (§4.11) |

- `W` is the kinetic energy the §4.7 correction removes from the grid: with `v_cm` unchanged,
  `KE = ½ m |v_cm|² + ½ m_r |v_r|²`, and after the correction `|v_r'|² = (t − red)²`, so
  `ΔKE = ½ m_r (|v_r|² − |v_r'|²) = ½ m_r (v_rn² + red (2t − red))`, written without the
  cancellation. Normal (inelastic) part `½ m_r v_rn²`; friction part `½ m_r red (2t − red)`. The
  second projection does not change momentum and is not counted. (K9 writes `Σ ½ Δm |Δv|²`; §12 Q4.)
- `accepted`, the counts and the sums are of the **attempt**, accepted or not; only an accepted step
  adds to 10–13. `mpm reset` zeroes 1–14 (`accepted = −1`); `mpm contact -clear` does not.
- With no row, the off path computes nothing: `[0, −1, 0, …, 0]` unless an earlier contact step of
  the epoch left values.
- **`nodes` record:** `id, bodyA, bodyB, flag, n[nd], v_rn, t, red, J[nd], dW` — `bodyA`/`bodyB` the
  fields' body ids; `flag` 0 zero normal, 1 not approaching, 2 sliding (`red < t`), 3 stick; for flags
  0 and 1 the values not computed are 0 (`n = v_rn = 0` for flag 0; `t = red = J = dW = 0` for flags
  0 and 1; flag 1 carries `n` and `v_rn`); `dW` the node's term of `W`. Grid update only.
  Length `9 + 2·nd` per record.
- Unknown sub-queries keep today's `debug -- unknown query` message (`OPS.cpp:745`).
- `mpm debug activeNodes` and `mpm debug affineCheck` are unchanged (single-field hooks).

## 8. Threads (K7)

- `Engine::advance` dispatches to the contact step when a row exists, before today's thread
  dispatch (`Core.h:1170-1172`): serial or threaded contact step; the off path is untouched.
- **Gather.** The threaded contact step reuses `buildSupportsThreaded` and `transposeThreaded`
  (`Threads.h:204-385`). Field f's sum at node i walks the node's entry list `tEntry[tPtr[t] ..)` in
  ascending entry order (`Threads.h:431-471`) and **skips entries whose particle is not in f**. Each
  field's sum is therefore the serial per-field scatter's sum, in the same order (§5).
- **Fold order.** Field f's slaves, ordered by their first entry of field f (`Threads.h:527-549`
  does it with the first entry of all particles; per field it is the first entry of a field-f particle).
- **Per-node loops** (§4.4–§4.9, §4.11's divisions, conditions and corrections) are independent per
  node: no node reads another node's values in the same loop.
- **Reductions.** `nRefused` and the counts are integers; the lowest refused node id is a min; the
  `Jn`, `Jt`, `W` sums are formed serially over the pair nodes sorted by id (the pair set is the
  contact interface, small). So 1/2/4/8 threads are bit-identical to 1 thread, tallies included.
- The materials, the commit and the rest of the step are today's threaded path (`Threads.h:684-829`).
- The serial fallback (`Threads.h:387-397`) calls `advance` with one thread: it reaches the serial
  contact step.

## 9. The restart pack (K10)

- `MPM_PACK_VERSION` 5 → 6 (`Implicit.cpp:1550-1556`). Version 6 appends, after version 5's block
  (`Implicit.cpp:1649-1673`): `nRows`; per row, ascending `(A, B)`: `A, B, μ`; then
  `nSteps, JnCum, JtCum, WCum` (§7).
- `unpackState` (`Implicit.cpp:1679-1837`) accepts 1–6; a pack below 6 restores **no rows** and
  zero cumulative tallies.
- `mpm debug packVersion` accepts 1–6 (`OPS.cpp:690`, `setPackVersion`, `Implicit.cpp:1558-1576`).
  Asking for a version below 6 with a row present is refused: `debug packVersion <v> -- refused with
  contact rows: the restart pack needs version 6`; `packState` writes 6 if rows appeared since
  (as it does for two-phase bodies, `Implicit.cpp:1592`).
- **No Contract 2 change** (K10): body ids already reach the file; contact output is `mpm debug
  contact` only.
- **Reachability.** A database save is refused in mode F (`Pattern.cpp:380-391`: "the explicit
  engine has no restart path"), and contact is mode F only. See §12 Q5 for C9.

## 10. Case-file keys and observables (for `tests/mpm_contact_cases.txt`, 232m-V)

The `tests/mpm_cases.txt` format (its header, `:1-56`), plus:

| Key / observable | Meaning |
|---|---|
| `contact <A> <B> <μ>` | a row (§2.1) |
| `expect contact_last eq <15 values>` | `mpm debug contact` after the last step |
| `expect contact_nodes eq nodes tol …`, then `cnode <record>` lines | `mpm debug contact nodes` after the last step (C0 (i)) |
| `expect contact_refused_node eq <id>` with `refused_step` | the K6 refusal (§6) |
| `momentum <body>`, `KE` per body | as `tests/mpm_interface.md` §10, restricted to a body |

## 11. Sources

- Bardenhagen, S.G., Brackbill, J.U., Sulsky, D. (2000). The material-point method for granular
  materials. *CMAME* 187, 529–541. — multi-velocity contact, Coulomb friction in impulse form (§4.7),
  as already cited for the wall (`tests/mpm_interface.md:292-305`, `:444-445`).
- Huang et al. (2011), multi-velocity contact for MPM, as cited by the 232m brief (K3). The
  bibliographic record is to be verified by 232m-V from the paper before the guide cites it; this
  file uses nothing from it beyond K3's statement.
- The normal's sign (§4.2, §4.6) is derived here from the engine's gradient convention, not taken
  from a paper.

## 12. Open points for the orchestrator (proposed amendments; none applied)

- **Q1 — `bspline3`.** K1 lists `linear`, `gimp`, `bspline2`; the ADR amendment says "every shape
  function the engine ships", which includes `bspline3`. This file admits all four (the ADR wins);
  the gates run on the three K1 names. Alternative: refuse `bspline3` with a contact row.
- **Q2 — K6a, two fields not joined.** K2 gives a body named in any row its own field, so a contact
  body and a common-field body (or two contact bodies with no row between them) that meet sit in
  different fields with nothing coupling them: they would pass through each other silently. K6's
  sentence "a pair with no row … shares the common field, as today" holds only when both bodies are
  common-field bodies. **Proposed:** refuse that node loudly (§4.5, §6), like K6's third field.
  Alternative B: couple the two fields with no slip (both take `v_cm`, no approach test, both
  projections), which is the single-field answer per node; more model, and no gate tests it. No
  pre-registered gate meets either case (C2–C6 have two bodies, both in a row).
- **Q3 — K3a, conditions after the correction.** K3 runs the correction after the conditions and
  says nothing after it. A correction at a node on a `fix` face, a `wall` or a `gridvel` node can
  then leave a fixed component non-zero, and particles drift through a fixed face. **Proposed:**
  §4.8, the condition operator again at corrected nodes (idempotent elsewhere).
- **Q4 — K9's dissipation formula.** Read as `Σ ½ m_r |Δv_r|²`, K9 equals the kinetic energy
  removed only at stick or with μ = 0; while sliding it undercounts by `m_r·red·(t − red)`.
  **Proposed:** §7's `W = Σ ½ m_r (v_rn² + red (2t − red))`, the exact grid kinetic-energy loss,
  for the energy gate.
- **Q5 — C9 is unreachable as written.** C9 asks for a database round trip mid-slide in mode F, but
  mode F refuses a database save (`Pattern.cpp:380-391`); its host-owned particle materials have no
  save path, which is a feature of its own, not contact's. **Proposed C9':** (i) the version-6 pack
  carries the rows and cumulative tallies: a mode-A model given rows after its first step (rows are
  configuration; mode A refuses them only at `mpm analyze`) round-trips through `database File`,
  and `mpm debug contact rows` reads the same rows back; (ii) a version-5 pack loads with no rows;
  (iii) mode-F restart, with C9's mid-slide continuation as its acceptance test, becomes a
  follow-up issue. Alternative: put mode-F restart in 232m's scope.
- **Q6 — the sign of "∇m".** K4's `n_A = (∇m_A − ∇m_B)/|·|` and K3's test `(v_b − v_cm)·n_b > 0`
  agree only when `∇m_f` is `Σ_p m_p ∇S_ip` with `∇S` taken with respect to the particle (§4.2),
  which points out of the body. With the gradient of the nodal mass field (into the body) the test
  would correct separating pairs. No change to K3/K4 is needed; this file fixes the convention, and
  C10's "normal sign flipped" mutant tests it.

## Amendments

None yet. The file is frozen when the orchestrator declares it on #1220.
