# MPM multi-body frictional contact, mode F — the interface (WP-232m)

**Status:** round 1, revision 2 — the freeze candidate, carrying the orchestrator's Round-1 rulings
(`wp-briefs.md` "232m", block "Round-1 rulings", `a5eaf5834`). Frozen when the orchestrator says so
on the PR (#1220). After the freeze a change is an amendment logged at the end of this file, never a
silent edit.

**Authority:** `Ladruno_implementation/232_ladruno_mpm_general_driver_adr.md` §3 S7 and "Amendment
(232m kickoff, 2026-12-04)" as revised by the rulings; the brief `.claude/skills/ladruno-mpm/
references/wp-briefs.md` "232m" (K1–K10 as amended: K3′, K3a, K4′, K6a; gates C0–C11 with C9′).
Where this file is more precise it **decides**; where it seems to contradict the ADR, the ADR wins
and this file is wrong.

**Who reads it.** The oracle worker (232m-V) implements §3–§7 in numpy from this file and the
single-field interfaces it cites (`tests/mpm_interface.md`, `tests/mpm_bspline_interface.md`,
`tests/mpm_antilocking_interface.md`, `tests/mpm_soil_interface.md`), never from `SRC/`. The C++
worker (232m-C) codes against it. Source anchors `File:line` are on `origin/ladruno` @ `0e34e092a`
(the WP's base; `SRC/` and `tests/` are unchanged on `wp/232m-mpm-contact`); they are for the C++
worker and the critic, and the oracle needs none of them. `Core.h` is
`SRC/domain/pattern/ladrunoMPM/LadrunoMPMCore.h`; `Threads.h`, `Pattern.cpp`, `Implicit.cpp`,
`TwoPhase.cpp` and `OPS.cpp` (`OPS_LadrunoMPM.cpp`) are the files of that directory.
Written without reading `tests/mpm_reference.py`.

**Oracle scope (ruling on C0).** C0 covers `gimp` and `linear`, away from faces, with no
anti-locking, as the 232b oracle does. `bspline2`/`bspline3`, anti-locking and image folds are
specified here for the engine (§4.2, §4.3) and are checked by C1/C2/C7 against the engine's own
serial path, not by the oracle.

---

## 1. Scope and conventions

- **Everything in `tests/mpm_interface.md` §1 holds** (units, tension positive, row-major, Voigt,
  0-based, `t_{n+1} = t_n + Δt` accumulated). Node ids are the public ids of its §2 (Amendment 5),
  which are the engine indices (`Core.h:220-223`).
- **Mode F only** (K1). 2D plane strain and 3D. Bases: `gimp`, `linear`, `bspline2`, `bspline3`
  (K1 as amended by Q1; `Core.h:83`, `:99-106`).
- **Route S refuses contact** (as it refuses `mpm wall`, `TwoPhase.cpp:1146-1148`); **mode A
  refuses it** at its first `mpm analyze` (as it refuses `mpm wall`, `Implicit.cpp:456-460`). §2.3.
- **Off is the existing path.** With no contact row the engine runs `Engine::advance` exactly as
  today (`Core.h:1170-1435`, threaded `Threads.h:399-829`): same storage, same loops (K2, K7).
  Everything below applies only when at least one row exists.
- **Bodies.** A particle's body id is `Particles::body` (`Core.h:811`), set once by `addParticle`
  (`Core.h:1012`). A body is **known** when at least one particle carries its id. (The host's name
  registry `bodyNames`, `Pattern.h:343`, is not the test: `mpm twoPhase` names a body before any
  particle exists, `TwoPhase.cpp:113-114`.)
- **No restart with contact in v1** (K10 as ruled on Q5): §9.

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
| mode A (`implicit`, `quasiStatic`) with a row (C9′) | `admitAnalysis`, beside the wall refusal (`Implicit.cpp:456-460`; printed at `:1330-1333`) | `` `mpm contact` is mode F only: implicit contact is decided with phase 8's seam (ADR 232 §9; 232m K1) `` |
| the wall refusal itself (K1: "now naming phase 8") | `Implicit.cpp:458` | `` `mpm wall` is mode F only: implicit contact is decided with phase 8's seam (ADR 232 §9) `` |
| route S (`routeSOn()`, `TwoPhase.cpp:1129-1135`) with a row | `routeSAdmission`, beside its wall refusal (`TwoPhase.cpp:1146-1148`) | `` `mpm contact` is refused with a two-phase body, a plate, pfix or a traction in route S (the u-p step carries one velocity field) `` |
| a row whose body has no particle at the step start | the mode-F prologue, before the step loop (`Pattern.cpp:952-1032`) | `contact row (<A>, <B>): body <b> has no particle` |

> **Amended (Amendment 6):** phase 8 is built, and its seam ties FE nodes to the particles; it does not
> slide or open. The first two messages are now `` `mpm contact` is mode F only: there is no implicit contact
> (ADR 232 §9). In mode A `mpm seam` ties FE nodes to the particles; it does not slide or open ``, and the same
> with `` `mpm wall` ``. What is refused has not changed.

The step-time refusals of K6 and K6a are §6.

## 3. Fields and storage

### 3.1 Field assignment (K2)

At the start of every step: let `C` be the set of bodies named in at least one row, sorted
ascending, `C = {c_1 < c_2 < … < c_K}`. There are `NF = K + 1` fields:

- **field 0, the common field:** every particle whose body is not in `C`. It may be empty.
- **field k (1 ≤ k ≤ K):** the particles of body `c_k`. Fields 1…K are the **contact fields**.

`field(p)` is the particle's field. Two fields `f ≠ g` are **joined** iff both are contact fields
and a row `{c_f, c_g}` exists; `μ_fg` is that row's μ. Field 0 is never joined.

### 3.2 Layout (K7)

`nN = grid.numNodes()` (`Core.h:191-196`), `nd = ndm`. Every nodal array is **field-major**:

| Array | Index of (field f, node i, component a) |
|---|---|
| scalar (mass `m`, flags) | `f·nN + i` |
| vector (`p`, `fint`, `fext`, `v1`, `a`, `v*`, mass gradient `G`) | `f·nd·nN + nd·i + a` |

Inside one field the layout is today's (`nd·i + a`, e.g. `Core.h:1228`), so field f's block is a
single-field grid. The per-field arrays are the existing seven (`gm, gp, gfi, gfe, gv1, ga, gvs`,
`Core.h:1545`) plus `G`, and the per-node flags (`gact`, `gslave`) per field.

**Shared by all fields, not per field:** the particle arrays; the supports at the step-start
positions (`supStart, supNode, supS, supdS`, `Core.h:1542-1543`), built once
(`buildSupports`, `Core.h:1609-1626`); the threaded node→entry transpose (`Threads.h:253-385`),
filtered per field (§8); the grid conditions (`fc`, `presc`); the reference mass `m_ref`; the
classification and the normal of §4.5–§4.6. Memory: about `NF` times today's grid arrays, plus `G`.

### 3.3 The mass cutoff (per field; `m_ref` global)

```
m_ref       = max_p m_p              over ALL particles of the engine, every field  (Core.h:1591-1596)
active(f,i) ⇔ m_{f,i} > 0  and  imageCutoffMass(i, m_{f,i}) > c_m · m_ref        (Core.h:1269, :492-503)
```

`m_ref` is one number for the engine, never per field. `imageCutoffMass` is `m` on GIMP and linear
grids and `m·2^k` on a B-spline grid's face-layer node of `k` folding faces
(`tests/mpm_bspline_interface.md:186-187`). Each field tests its own mass. A node inactive in field
f has `v1_f = a_f = v*_f = 0` there (`tests/mpm_interface.md` §6.4), whatever the other fields do.

## 4. One explicit step with contact

Steps 1, 2, 6 and 7 of `tests/mpm_interface.md` §6 are unchanged: admissibility and Δt_c (§6.1;
contact does not change Δt_c), the load factor (§6.2), the commit and refusal (§6.7), the swap
(§6.8). Steps 3–5 become §4.1–§4.12 below, **in this order**. All shape functions and gradients are
evaluated at the step-start positions `x^n` (time `t_n`). `S_ip`, `∇S_ip` are the engine's support
entries; `∇S_ip` is the derivative **with respect to the particle position**, `∂S_i(x)/∂x` at
`x = x_p^n` (`tests/mpm_interface.md:113-115`; `Core.h:112-113`, `:146`, `:300-306`).

### 4.1 Supports

Once, for all particles, at `x^n`, exactly as today (`tests/mpm_interface.md` §4).

### 4.2 Per-field P2G (each term)

For every field f, over the particles p with `field(p) = f`, in ascending storage index p (§5):

```
m_{f,i}     += S_ip m_p
p_{f,i}     += S_ip m_p v_p^n
fext_{f,i}  += S_ip m_p (λ_{n+1} g + b_p)          b_p the particle body force, 0 if none   (Core.h:1229)
fint_{f,i}  −= V_p^n ( σ_p^n ∇S_ip − [avg_p] p̄_p ∇S_ip )                                    (Core.h:1230-1235)
G_{f,i}     += m_p ∇S_ip                                                     (the mass gradient, Q6)
```

and, for an averaged particle (anti-locking `fbar` on, `avg_p`), right after p's support entries,
its corner term into **its own field**:

```
fint_{f,c} −= V_p^n p̄_p ĝ_c       for each corner c of p's cell, ĝ_c = ±1/(2h) (2D), ±1/(4h) (3D) per axis   (Core.h:1238-1244)
p̄_p = (1/d) Σ_{a<d} σ_p,aa
```

`σ ∇S` is `(σ·∇S)_a = Σ_c σ_ac ∂S/∂x_c` (`tests/mpm_interface.md` §6.3). The anti-locking force is
`tests/mpm_antilocking_interface.md` C1 (`:217-229`) with `ĝ = ∇N(x_c)` at the step start
(`Core.h:1214-1216`).

**Anti-locking path per field.** `avg_p` is decided once per step from **the particle's own field**:
`avg_p` iff anti-locking is on and every corner `c` of p's cell is `active(field(p), c)` (§3.3, on
the P2G mass before folds), else the fallback (path 2). This is today's rule (`Core.h:1193-1206`)
with `m_{field(p)}` in place of the summed mass.

**The mass gradient `G` (Q6, a fixed convention).** `G_{f,i} = Σ_{p∈f} m_p ∇S_ip(x_p^n)`, at `t_n`,
with the same `∇S_ip` the internal force uses; it is formed once per step and never recomputed.
Because `∇S_ip` is taken with respect to the particle, `G_{f,i}` at a boundary node of body f points
**out of** body f, from its particles toward the node. Check (1D, linear hat, node i at x = 0,
body f's mass at x_p = −h/2): `∂S_i/∂x` at `−h/2` is `+1/h`, so `G > 0`, pointing from the mass
toward +x, out of the body.

### 4.3 Image folds, per field (B-spline grids with a `fix` face only; not in the oracle)

Each field folds as today's single field (`tests/mpm_bspline_interface.md` B6, `:80-85`;
`Core.h:1247-1262`, `:1657-1704`), on its own touched nodes:

- The slaved ghosts of field f are the touched ghosts of field f with an image (`imageOfNode`,
  `Core.h:466-486`). They fold **in field f's first-touch order**: ascending by the lowest support
  entry (over field f's particles, in §4.1's flattened entry order) that reaches them. An image
  not touched by field f joins field f's touched set.
- `m_{f,ι} += m_{f,g}`; `p, fint, fext` of field f: `x_{f,ι} += R_g x_{f,g}` with
  `R_g = Π diag(s_a)`, `s_a = −1` for a component the crossed face fixes (`Core.h:1674-1679`).
- **`G` folds with the geometric reflection:** `G_{f,ι} += P_g G_{f,g}`, `P_g = diag(q_a)`,
  `q_a = −1` on every axis along which the ghost was mirrored, `+1` otherwise (mass is even about
  the face, so its gradient's normal component is odd, whatever the face fixes).
- Then today's face-layer zeroing of `p, fint, fext` per field (`zeroFaceOdd`, `Core.h:1682-1697`),
  and for `G`: on the face layer of every `fix` face, the component along the face's axis is set
  to 0 (the body plus its reflection has a zero normal mass gradient on the symmetry plane).

GIMP and linear grids have no images: nothing of this runs (`Core.h:1660`, `:1684`).

### 4.4 Per-field trial update and conditions (K3′: no damping here)

For every field f and every non-slaved node i touched by f (`Core.h:1264-1288` without its damping
line):

```
inactive(f,i)  →  v1_{f,i} = a_{f,i} = 0, done (the node takes no further part in §4.5–§4.9)
vn_{f,i}       = p_{f,i} / m_{f,i}
v1_{f,i,a}     = vn_{f,i,a} + Δt (fint_{f,i,a} + fext_{f,i,a}) / m_{f,i}       undamped
apply the full condition operator to v1_{f,i}             (tests/mpm_interface.md §7; Core.h:1715-1759)
```

The condition operator is node-based and the same for every field (K8): every `wall` (with
friction), then every `fix`, then the mode-F `gridvel` prescription (`Core.h:1725-1758`;
`tests/mpm_soil_interface.md` D18, `:166-172`).

### 4.5 Node classification: K6 and K6a

Over every node i that is not slaved (the slave set is geometric: a ghost with an image is slaved in
every field that touches it), let `A(i) = { f : active(f, i) }`, ascending.

| `A(i)` | Class | Action |
|---|---|---|
| empty, or one field | free | nothing |
| `{f, g}`, f < g, joined | **pair**, A = f, B = g | §4.6–§4.8 with `μ = μ_fg` |
| `{f, g}` not joined (one of them is a contact field: `{0, k}`, or two contact fields with no row) | refused, **K6a** | the step is refused (§6) |
| three or more fields | refused, **K6** | the step is refused (§6) |

The classification is made once per step after §4.4, from §3.3's activity, and reused unchanged by
§4.11 (the masses do not change between them). **Every node is classified before any correction is
applied**; if any node is refused, no correction is applied and the step is refused (§6).

**Pair ordering:** A is always the **lower field index**, B the higher. The impulse `Δp` is
computed for A; B receives `−Δp`.

### 4.6 The normal (K4′)

> **Replaced (Amendment 3, WP-319):** the normal is the line between the closest points of the two
> fields' particle centres (A3.2 to A3.5), not the larger gradient. The text below is the older rule;
> it survives only as the mutant `OLDNORMAL`.

> **Amended (Amendment 2, K4″):** at a pair node, the components of `G_A` and `G_B` that a
> `fix` holds at the node are zeroed before the normal below is formed (A2.1).

At a pair node, from §4.2's `G` (at `t_n`, after §4.3's folds):

```
NA = sqrt( Σ_a G_{A,i,a}² ),   NB = sqrt( Σ_a G_{B,i,a}² )            (§5 order; compared as these doubles)
if NA > NB:   n_a = G_{A,i,a} / NA
elif NB > NA: n_a = −G_{B,i,a} / NB
else (NA == NB, an exact tie):
              d_a = G_{A,i,a} − G_{B,i,a};  ND = sqrt( Σ_a d_a² )
              if ND > 0: n_a = d_a / ND
              else:      zero normal
n_A = n,  n_B = −n
```

- **Zero normal:** only the tie branch can produce one (`NA > NB` implies `NA > 0`). A zero-normal
  pair node takes **no correction in either projection** and is counted (§7). `!(ND > 0)` also
  catches an underflowed norm.
- Each component is a division by the norm, not a product with its reciprocal.
- `n` is the unit normal **out of A, into B** (Q6: `G_A` points out of A; `−G_B` points into B).
- **Swap.** Swapping the bodies' labels swaps the roles of `G_A` and `G_B` and gives `−n` bit for
  bit (the comparison, the negation and the difference are exact), so the corrected velocities of
  §4.7 are unchanged under a swap (C2).

### 4.7 The contact correction on the grid update (K3, in impulse form)

> **Amended (Amendment 1, K5′):** the gap `d` of A1.1 is computed after §4.6, and a node that
> approaches is corrected only if `d ≤ 0` (A1.2); otherwise it is flag 4, gap open. Amendment 3
> redefines `d` (A3.6) and closes the gap at `d ≤ 1e-12·h`.

At a pair node with a non-zero normal, with `v_A = v1_{A,i}`, `v_B = v1_{B,i}` after §4.4 (undamped,
conditioned) and `m_A = m_{A,i}`, `m_B = m_{B,i}`:

```
v_r,a  = v_A,a − v_B,a                                    relative velocity
v_rn   = Σ_a v_r,a n_a                                    (§5 order)
if not (v_rn > 0):   not approaching (strict): no correction
w_a    = v_r,a − v_rn n_a                                 tangential relative velocity
t      = sqrt( Σ_a w_a² )                                 |v_rt|
red    = (t > 0) ? min(μ·v_rn, t) : 0
c      = (t > 0) ? red / t : 0                            friction rule at |v_t| = 0: no tangential term
m_r    = (m_A · m_B) / (m_A + m_B)                        reduced mass
Δp_a   = −m_r · ( v_rn·n_a + c·w_a )                      impulse on A; B receives −Δp
v_A,a ← v_A,a + Δp_a / m_A
v_B,a ← v_B,a − Δp_a / m_B
```

**The v_cm form, and why this is it.** K3 writes the step with
`v_cm,a = (m_A v_A,a + m_B v_B,a) / (m_A + m_B)` (`Σp_b/Σm_b`, the momenta after the trial update
and the conditions). Since `v_A − v_cm = (m_B/m) v_r` and `v_B − v_cm = −(m_A/m) v_r`
(`m = m_A + m_B`):

- the approach test `(v_A − v_cm)·n_A > 0` (strict) is `v_rn > 0`; B's test `(v_B − v_cm)·n_B > 0`
  is the same;
- the normal velocity relative to `v_cm` is removed: afterwards `(v_A − v_B)·n = 0`;
- A's tangential velocity relative to `v_cm`, `Δv_t = (m_B/m) w`, is reduced by
  `min(μ|Δv_n|, |Δv_t|) = (m_B/m)·red` — the wall's impulse form (`tests/mpm_interface.md:292-305`;
  Bardenhagen, Brackbill & Sulsky 2000) with the wall's `v_n`, `v_t` taken relative to `v_cm`;
  `μ·m_r·v_rn/Δt` bounds the friction force at the node;
- `Δp_B = −Δp_A`: the pair's momentum is conserved (exactly in exact arithmetic);
- stick, `μ·v_rn ≥ t` (including `t = 0`), sends both fields to `v_cm`.

**The arithmetic above is normative** (the oracle follows it, not a `v_cm`-first form, which
cancels when `v_A ≈ v_cm`). `v_cm` itself is computed only for the dump of §7, by the expression
above.

### 4.8 Conditions again (K3a)

At every pair node where §4.7 corrected, the full condition operator of §4.4 is applied again to
**both** fields' `v1`. The conditions win: a correction cannot leave a fixed component, a wall's
penetration or a prescribed component behind (`tests/mpm_interface.md:307-310`, "a fixed component
wins"). The operator is idempotent, so applying it at other nodes would change nothing.

### 4.9 Damping on the net force (K3′), conditions, FLIP increments, slaves

For every field f and every active non-slaved node i touched by f, in this order:

```
if α_D > 0:                                                    (α_D = 0: this block is skipped)
    fnet_a = m_{f,i} ( v1_{f,i,a} − vn_{f,i,a} ) / Δt          the field's net post-contact force
    fnet_a ← fnet_a − α_D |fnet_a| sign(vn_{f,i,a})            sign(0) = 0
    v1_{f,i,a} = vn_{f,i,a} + Δt fnet_a / m_{f,i}
    apply the full condition operator to v1_{f,i}              (the conditions win over damping too)
a_{f,i,a} = ( v1_{f,i,a} − vn_{f,i,a} ) / Δt                   vn as in §4.4, the same number
```

- Damping acts on each field's net force **after** the contact correction and never on a field's
  force before it (K3′). It runs at every active node of every field, pair node or not, so the
  contact path has one rule. With `α_D = 0` (C0, C2, C3, C4, C6) nothing of it runs.
- Damping is not followed by a second contact pass: at a damped pair node the two fields may leave
  with a small `v_rn ≠ 0` (quasi-static use only, C5).
- **The corrected `v1` feeds both** the FLIP increment `a` here and, through G2P's particle
  velocities, the second projection (§4.10–§4.11).
- Then every field's slaves: `active(f,g) = active(f,ι)`, `v1_{f,g} = R_g v1_{f,ι}`,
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

> **Amended (Amendment 1, K5′):** only pair nodes whose first-pass gap verdict is closed
> (`d ≤ 0`, A1.3) are eligible below; `d` is not recomputed.

```
p*_{f,i}   = Σ_{p∈f} S_ip m_p v_p^{n+1}              ascending p, per field
fold the slaves of field f (R_g, §4.3 order)
v*_{f,i}   = p*_{f,i} / m_{f,i}  if active(f,i), else 0
apply the second-projection condition operator to v*_{f,i}     (walls' no-penetration part, fix, gridvel; Core.h:1734-1736)
```

Then at every pair node with a non-zero normal, **reusing §4.6's `n`** (from `G` at `t_n`) and the
classification of §4.5, with a **fresh** relative velocity (equivalently a fresh `v_cm`) from the
conditioned `v*_A`, `v*_B` and the same masses:

```
v_r,a = v*_A,a − v*_B,a;   v_rn = Σ_a v_r,a n_a
if v_rn > 0:   Δp_a = −m_r · v_rn · n_a;   v*_A,a ← v*_A,a + Δp_a/m_A;   v*_B,a ← v*_B,a − Δp_a/m_B
```

No friction (the wall's second-projection rule, `tests/mpm_interface.md:307-310`: friction acts once
per step), no damping. Then the second-projection operator again at the corrected nodes (K3a), then
every field's slaves `v*_{f,g} = R_g v*_{f,ι}` (`Core.h:1355`). Nothing of this changes momentum:
the second projection only shapes `L` (`tests/mpm_interface.md` Amendment 5, F2).

### 4.12 Kinematics and the material, from the particle's own field

Today's step 5 tail (`Core.h:1356-1414`) with `v* = v*_{field(p)}`:
`L_p = Σ_i v*_{field(p),i} ⊗ ∇S_ip`; for an averaged particle the corner increment `ΔF_c` uses
`v*_{field(p)}` at its corners (`stepIncrement`, `Core.h:1499-1525`); the kernel, the material,
the push and the refusals are unchanged. Then steps 6 and 7 unchanged (`Core.h:1418-1434`).

## 5. Floating-point order (C0 asks rel 1e-12)

| Quantity | Order |
|---|---|
| `m_f, p_f, fext_f, fint_f, G_f` at a node | the particles of field f in ascending storage index p; within p, its support entry, then (averaged) its corner term (`Core.h:1223-1244`) |
| folds | per field, slaves in field f's first-touch order (§4.3); `image += sign·slave` |
| `σ·∇S`, `v_r·n`, `NA²`, `NB²`, `ND²`, `t²`, `L` | sum over the component index ascending, from 0.0 |
| `v1` trial | `vn + Δt·(fint + fext)/m`, with `fint + fext` summed first |
| `m_r` | `(m_A * m_B) / (m_A + m_B)` |
| `Δp_a` | `−m_r * (v_rn * n_a + c * w_a)`; projection 2: `−m_r * v_rn * n_a` |
| `fnet_a` | `m * (v1_a − vn_a) / Δt` |
| `p*_f` | as `p_f` |
| §7 sums | per-node values summed in ascending public node id, from 0.0 |

The oracle may vectorize, provided each sum keeps this order where a cancellation is possible (the
contact node sums, `v_rn` near 0). The C++ keeps it everywhere (§8).

## 6. K6 and K6a: the refusal and the rollback

- **When.** At §4.5, before any correction, any particle update or any material call.
- **Engine message** (`err`), naming the **lowest** refused node id:
  - K6, three or more fields: `contact: grid node <id> carries the mass of <k> fields (<labels>);
    v1 admits at most two contacting fields per node (232m K6); step refused, nothing changed`
  - K6a, two fields not joined: `contact: grid node <id> carries the mass of two fields with no
    \`mpm contact\` row between them (<labels>): they would pass through each other (232m K6a); add
    a row; step refused, nothing changed`
  - `<labels>`: the active fields in field order, a contact field as `body <c_f>`, the common field
    as `common (bodies <b…>)` with the distinct body ids, ascending, of its particles that have a
    support entry at the node or at a ghost slaved to it.
- **Host line** (`Pattern.cpp:1214-1223`): `ERROR mpm analyze -- step failed at t = <t_{n+1}>:
  <err> (step <k> of this mpm analyze); particles keep their committed state`, `k` the 1-based index
  of the step in the current `mpm analyze` call. The step suffix is added for K6 and K6a refusals
  only; the other failure lines keep their text.
- **Rollback.** The engine resets the grid and returns −1 with every particle array untouched and
  no material called, as Amendment 7's refusal does (`Core.h:1328-1333`). The host takes today's
  failed-step path: `Domain::revertToLastCommit()`, the message, the loop ends
  (`Pattern.cpp:1214-1223`). Mode F has no retry: `mpm analyze` returns −1 with the state of the
  last accepted step.
- **Tallies** of a refused step (§7): `accepted = 0`, `nRefused` = the number of refused nodes,
  every other per-step count and sum 0, no dump records; the cumulative sums unchanged.
- C8 tests both cases.

## 7. `mpm debug contact` (K9) and the C0 dump

```
mpm debug contact                 -> 22 doubles (below; 15 by A1.6, 16 to 20 by A3.9, 21 by A4.5)
mpm debug contact rows            -> [A B μ]* in ascending (A, B)
mpm debug contact record on|off   -> 0; on: keep the dumps of every step attempt (default off)
mpm debug contact nodes           -> the pair-node dump of the last attempt (empty when off)
mpm debug contact grid            -> the field-node dump of the last attempt (empty when off)
```

**The 15 values** (22 with Amendments 1, 3 and 4: A1.6, A3.9, A4.5)
(the last mode-F step attempt of the epoch, then cumulative; Amendment 1 adds
index 15, `nGapOpen`, A1.6):

| # | Name | Definition |
|---|---|---|
| 0 | `nRows` | rows now |
| 1 | `accepted` | 1 the last attempt was accepted; 0 it failed (K6/K6a, A7, a kernel or material refusal); −1 no contact step attempted in this epoch |
| 2 | `nPair` | pair nodes (§4.5) |
| 3 | `nApproach` | pair nodes corrected in §4.7 (non-zero normal, `v_rn > 0`) |
| 4 | `nStick` | of those, `μ·v_rn ≥ t` (includes `t = 0`) |
| 5 | `nZeroNormal` | pair nodes with a zero normal (§4.6) |
| 6 | `nRefused` | nodes refused at §4.5 (K6 and K6a) |
| 7 | `Jn` | `Σ m_r·v_rn` over the §4.7 corrections (N·s) |
| 8 | `Jt` | `Σ m_r·red` over the §4.7 corrections (N·s) |
| 9 | `W` | `Σ ½ m_r ( v_rn² + red·(2t − red) )` over the §4.7 corrections (J) |
| 10 | `nSteps` | accepted contact steps in this epoch |
| 11–13 | `JnCum`, `JtCum`, `WCum` | 7–9 summed over the accepted contact steps of this epoch, in step order |
| 14 | `nApproach2` | pair nodes corrected in the second projection (§4.11) |

- **K9 formulas (Q4).** Per corrected node, the normal impulse is `m_r·v_rn`, the tangential
  impulse `m_r·red`, and `W_i = ½ m_r (v_rn² + red (2t − red))`, the kinetic energy the correction
  removes from the grid: `v_cm` is unchanged, `KE = ½ m |v_cm|² + ½ m_r |v_r|²`, and afterwards
  `|v_r'| = t − red`, so `ΔKE = ½ m_r (|v_r|² − (t − red)²)`, written without the cancellation.
  The second projection does not change momentum and is not counted; damping (§4.9) is not
  counted. `W` is reported (R row), not gated.
- `accepted`, the counts and the sums are of the **attempt**; only an accepted step adds to 10–13.
  `mpm reset` zeroes 1–14 (`accepted = −1`); `mpm contact -clear` does not.
- Unknown sub-queries keep today's `debug -- unknown query` message (`OPS.cpp:745`).
  `mpm debug activeNodes` and `mpm debug affineCheck` are unchanged (single-field hooks).

**The pair-node dump** (`nodes`; C0 (i) and C5's pressure), one record per pair node, ascending
public id, length `12 + 9·nd` (`13 + 9·nd` with Amendment 1's `d` appended, A1.7):

```
id, fA, fB, bodyA, bodyB, flag, mA, mB,
GA[nd], GB[nd], n[nd],                      §4.2–§4.6 (n = 0 for a zero normal)
vA0[nd], vB0[nd], vcm[nd],                  §4.4's conditioned v1, before §4.7; vcm by §4.7's expression
v_rn, t, red, dp[nd],                       §4.7 (0 where not computed, below)
vA1[nd], vB1[nd],                           after §4.7 and §4.8, before §4.9
dW                                          the node's term of W
```

`fA < fB` field indices, `bodyA`, `bodyB` their bodies. `flag`: 0 zero normal, 1 not approaching,
2 sliding (`red < t`), 3 stick; 4 gap open (A1.2), 5 held-flat (A4.3, written as 0). Not computed, hence 0: `v_rn, t, red, dp, dW` for flag 0;
`t, red, dp, dW` for flag 1 (which carries `n` and `v_rn`). For flags 0 and 1, `vA1 = vA0`,
`vB1 = vB0`.

**The field-node dump** (`grid`), one record per (field, node) with `active(f, i)`, field-major:
fields ascending, then public id ascending; slaved ghosts excluded; length `2 + 1 + 5·nd`:

```
f, id, m, G[nd], p[nd], v1[nd], a[nd], vs[nd]
```

`m, G, p` after §4.3's folds; `v1`, `a` the final values of §4.9; `vs` the final `v*` of §4.11.
With these two dumps the oracle can diff one grid update per node and per field.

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
- **Reductions.** The counts are integers; the lowest refused node id is a min; `Jn`, `Jt`, `W`
  are summed serially over the pair nodes sorted by id (the contact interface, small); the dumps are
  written in sorted order. So 1/2/4/8 threads are bit-identical to 1 thread, tallies and dumps included.
- The materials, the commit and the rest of the step are today's threaded path (`Threads.h:684-829`).
- The serial fallback (`Threads.h:387-397`) calls `advance` with one thread: it reaches the serial
  contact step.

## 9. Restart (K10 as ruled on Q5; C9′)

> **Superseded for mode F by WP-301 (2026-12-14).** Mode F saves and restores, and pack version 6
> carries the rows and the values of `mpm debug contact` (16; 22 since Amendment 4) (index 0 is the row count; the dumps
> are not packed): `tests/mpm_interface.md` §6.9. The first two bullets below are history; C9′
> (mode A refuses a row at its first `mpm analyze`) and K10 stand.

- **No restart with contact in v1.** Mode F refuses a database save (`Pattern.cpp:380-391`, "the
  explicit engine has no restart path"), and mode A refuses a contact row at its first `mpm analyze`
  (§2.3). Contact rows therefore never reach a restart pack.
- **No pack change:** `MPM_PACK_VERSION` stays 5 (`Implicit.cpp:1556`); `packState` / `unpackState`
  are untouched. Rows and tallies are not packed.
- **C9′:** the existing mode-A restart tests pass unchanged (part of C1), and an `mpm contact` row
  in a mode-A model is refused at its first `mpm analyze` with §2.3's message.
- **No Contract 2 change** (K10): body ids already reach the file; contact output is `mpm debug
  contact` only.
- Mode-F restart with contact is a follow-up issue.

## 10. Case-file keys and observables (for `tests/mpm_contact_cases.txt`, 232m-V)

The `tests/mpm_cases.txt` format (its header, `:1-56`), plus:

| Key / observable | Meaning |
|---|---|
| `contact <A> <B> <μ>` | a row (§2.1) |
| `expect contact_last eq <22 values>` (Amendments 1, 3 and 4) | `mpm debug contact` after the last step |
| `expect contact_nodes eq nodes tol …`, then `cnode <record>` lines | the pair-node dump of the last step (§7) |
| `expect contact_grid eq grid tol …`, then `cgrid <record>` lines | the field-node dump of the last step (§7) |
| `expect contact_refused_node eq <id>` with `refused_step` | the K6 / K6a refusal (§6) |
| `momentum <body>`, `KE <body>` | as `tests/mpm_interface.md` §10, restricted to a body |

## 11. Sources

- Bardenhagen, S.G., Brackbill, J.U., Sulsky, D. (2000). The material-point method for granular
  materials. *CMAME* 187, 529–541. — multi-velocity contact, Coulomb friction in impulse form (§4.7),
  as already cited for the wall (`tests/mpm_interface.md:292-305`, `:444-445`).
- Huang et al. (2011), multi-velocity contact for MPM, as cited by the 232m brief (K3). The
  bibliographic record is to be verified by 232m-V from the paper before the guide cites it; this
  file uses nothing from it beyond K3's statement.
- The normal's sign (§4.2, §4.6) follows from the engine's gradient convention (Q6); the
  larger-gradient choice is K4′, ruled from 232m-V's C4 prototype (`wp-briefs.md` "232m",
  Round-1 rulings).

## 12. Round-1 points and their rulings (`a5eaf5834`)

| Point | Ruling | Where here |
|---|---|---|
| Q1 `bspline3` | admitted | §1 |
| Q2 two fields not joined | accepted as K6a: refused | §4.5, §6 |
| Q3 conditions after the correction | accepted as K3a, both projections | §4.8, §4.9, §4.11 |
| Q4 dissipation formula | accepted | §7 |
| Q5 restart | no restart with contact, no pack change, C9′ | §9 |
| Q6 the sign of `G` | a fixed convention | §4.2 |
| 232m-V: the normal | K4′ replaces K4: the larger-gradient normal | §4.6 |
| 232m-V: damping | K3′: on the net post-contact force | §4.4, §4.9 |

## Amendments

### Amendment 1 — K5′, the extent gap test (owner ruling, 2026-12-04)

**Why.** With the velocity criterion alone (K5), pair nodes engage before the surfaces meet:
0.6–1.5 h in C5 (a/8: a/a_H 1.631, p0/p0_H 0.607) and 2.3–3.0 h along C3's 45° line (contact
restitution below single-field, `W_cum` growing with refinement). 232m-V's numpy prototype of the
extent test, rerun by the orchestrator at a/8: a/a_H 1.185, p0/p0_H 0.777, P/P_t 1.032; C4 holds
(slide ratio 1.0012, stick 3.57e-4 m). K5′ replaces K5: a pair node is corrected only when it
approaches **and** the two bodies' particle extents along `n` meet or overlap.

> **Amended (Amendment 3):** the entries, the half-extent and the direction of `d` below are replaced
> by A3.2 and A3.6. A1.2's flags, A1.3 and A1.4 stand.

**A1.1 The gap at a pair node** (new §4.6a, after §4.6's `n`, before §4.7's approach test). At every
pair node `i` with a non-zero normal:

```
l_p  = Σ_a |n_a| · lp_{p,a}                                   p's half-extent along n
s_A  = max over e ∈ E_A(i) of ( Σ_a x̂_{e,a} n_a + l_{p(e)} )   A's farthest extent toward B
s_B  = min over e ∈ E_B(i) of ( Σ_a x̂_{e,a} n_a − l_{p(e)} )   B's nearest extent toward A
d    = s_B − s_A                                               d ≤ 0: the extents meet or overlap
```

- `x_p`, `lp_p` (the particle half-lengths, `lp_{p,a}` per axis) are the particle state at `t_n`,
  the same instant as `G` and the supports (§4.1). **Non-predictive:** no `Δt·v_rn` term.
- `E_f(i)`, the **entries of field f at node i**: every support entry (§4.1) at node `i` of a
  particle of field f with `S_ip > 0`, with `x̂_e = x_p^n`; and, when `i` is the image of slaved
  ghosts (§4.3), every entry with `S > 0` of a field-f particle at each ghost `g` slaved to `i`,
  with `x_p^n` **reflected** about the face plane(s) the ghost crossed: `x̂_{e,a} = 2 c_a − x_{p,a}`
  on each axis `a` along which `g` was mirrored (`c_a` that face's coordinate: the grid's lower
  bound `x0_a` or upper bound `x0_a + n_a h`, the planes `imageOfNode` reflects node indices about,
  `Core.h:472-492`), `x_{p,a}` otherwise. `lp` is not reflected. GIMP and linear grids have no images: `E_f(i)` is the node's own
  entries (the oracle's scope).
- `E_A(i)` and `E_B(i)` are not empty: `active(f, i)` needs `m_{f,i} > 0`, hence an entry with
  `S > 0` at `i` or at a ghost slaved to it.
- **Folds.** `s_A` and `s_B` are a max and a min, not sums: the ghost entries above join the image's
  extremum directly; nothing is added or signed. Max and min do not depend on the order of the
  entries.

**A1.2 The decision** (§4.7's first line becomes):

```
if not (v_rn > 0):   flag 1, not approaching (strict, unchanged): no correction
elif d > 0:          flag 4, gap open: no correction
else:                the §4.7 correction (flag 2 sliding, flag 3 stick), then §4.8
```

`d` is computed at every pair node with a non-zero normal (flags 1–4); a zero normal (flag 0) takes
no gap test and no correction, as before. `d` is compared as the double `s_B − s_A`; `d == 0` is
closed. The classification (§4.5, K6 and K6a) is unchanged: it does not look at `d`.

**A1.3 The second projection** (§4.11) **reuses the gap verdict** of A1.2 per node and does not
recompute `d`: a pair node is eligible for the no-penetration correction iff its normal is non-zero
**and** its `d ≤ 0` from A1.1. The approach test there stays fresh, as frozen (`v_rn > 0` from the
conditioned `v*`). A flag-4 node therefore takes no correction in either projection; a flag-1 node
with `d ≤ 0` can still be corrected in the second projection, as before the amendment.

**A1.4 The order in the step** (§4): §4.1–§4.5 unchanged → §4.6 the normal → **A1.1 the gap** →
§4.7 with A1.2's decision → §4.8 → §4.9 → §4.10 → §4.11 with A1.3 → §4.12.

**A1.5 Floating-point order** (§5, new rows). `l_p`: `Σ_a |n_a| * lp_{p,a}`, axes ascending, from
0.0. `x̂·n`: axes ascending, from 0.0; then `(x̂·n) + l_p` for A, `(x̂·n) − l_p` for B. The
reflection: `2.0 * c_a − x_{p,a}`. The extrema are order-independent, so 1/2/4/8 threads stay
bit-identical (§8): each pair node reads its own and its slaved ghosts' entry lists from the
transpose, filtered by field, read-only.

**A1.6 Tallies** (§7): **16 values**. New index 15:

| # | Name | Definition |
|---|---|---|
| 15 | `nGapOpen` | pair nodes rejected by the gap test in §4.7: non-zero normal, `v_rn > 0`, `d > 0` (flag 4) |

`nApproach` (3) keeps counting the corrected nodes only (flags 2 and 3), so a flag-4 node is in
`nGapOpen`, not in `nApproach`. `Jn`, `Jt`, `W` are unchanged (corrected nodes only). `mpm reset`
zeroes 1–15 (`accepted = −1`). A refused step (§6) has `nGapOpen = 0`. §10's
`expect contact_last eq <15 values>` becomes `<16 values>`.

**A1.7 The pair-node dump** (§7, `nodes`): one column `d` **appended at the end** of each record,
after `dW`; length `13 + 9·nd` (the frozen record is `12 + 9·nd`: 8 scalars, `GA, GB, n, vA0, vB0,
vcm` (6 nd), `v_rn, t, red` (3), `dp` (nd), `vA1, vB1` (2 nd), `dW` (1)). `d` is 0 for flag 0.
Flag 4 is dumped as flag 1 is: `n`, `v_rn` and `d` computed; `t, red, dp, dW` 0; `vA1 = vA0`,
`vB1 = vB0`. The field-node dump (`grid`) is unchanged.

### Amendment 2 — K4″, fixed components leave the normal (owner ruling, 2026-12-04)

**Why** (232m-V's C5 diagnosis). At a pair node on a `fix xmin x` symmetry plane the mass gradient
has no mirror mass to cancel its x part, so K4′ gives an almost horizontal normal,
`n = (−0.999, −0.041)`. Both fields have `ux` fixed there, so `v_rn ≈ 0`: the node is never
corrected, and the bodies overlap at the plane by 0.14 h.

> **Amended (Amendment 3):** the test for a held component and `G'` stand. The normal formed from `G'`
> below is replaced: A3.5 drops the held components from the closest-point vector, and `G'` enters
> only the fallback (A3.4).

**A2.1 The rule** (new first step of §4.6, after §4.5 and §4.3's folds). At every pair node `i`, for
every component `a` that the `fix` conditions hold at `i`, set

```
G'_{A,i,a} = 0,   G'_{B,i,a} = 0;        every other component: G' = G
```

and form §4.6's normal (`NA`, `NB`, the tie, the zero test) from `G'_A`, `G'_B` in place of
`G_A`, `G_B`.

- **"Held by `fix` at `i`"** is exactly the `fix` part of §4.4's condition operator: component `a`
  is held when some face `F` has node `i` on its layer (`ijk_d ≤ 0` for the lower face of axis `d`,
  `ijk_d ≥ n_d` for the upper; `Core.h` `applyConditions`) and `F`'s `fix` mask contains `a`. The
  operator is node-based and the same for every field (K8), so a component held at `i` is held in
  both fields.
- `wall` and `gridvel` do not zero anything.
- **Zero result:** if `G'` gives a zero normal (both zeroed vectors equal, the tie branch with
  `ND = 0`), §4.6's zero-normal path applies unchanged: flag 0, no correction in either
  projection, counted in `nZeroNormal`.
- **Everything downstream uses this `n`:** the gap of A1.1 (`l_p`, `x̂·n`), §4.7, §4.8, the second
  projection (§4.11 reuses `n`), and the swap argument (zeroing the same components of both
  vectors keeps it bit-exact).
- **`G` itself is unchanged:** P2G, §4.3's folds (and their face-layer zeroing on B-spline grids)
  and the field-node dump keep the raw `G`.
- **Scope:** every basis, since `fix` acts on GIMP and linear grids too. A pair node away from
  every fixed face is unchanged, so C0's cases away from faces are unchanged.

**A2.2 The dump** (§7). The pair record's `GA`, `GB` stay the raw `G_{A,i}`, `G_{B,i}` (after §4.3);
`n` is the normal formed from `G'`. The record length is unchanged (`13 + 9·nd`).

**A2.3 Floating-point order.** The zeroing assigns `0.0`; nothing else changes in §5.

### Amendment 3 — the closest-point normal (WP-319, 2026-12-23, #1330)

**Why.** K4″ takes the normal from the body with the larger mass gradient. At the leading corner of a
sliding block that gradient points along the slide, so the node reads as an approaching wall and the
block stops: 0.007 of the free slide on a flat slab whose top lies half a cell above a grid line. The
new normal is the line between the closest points of the two bodies' particle centres at the node.
Measured numbers, and the choices they decided, are in `Ladruno_implementation/319_mpm_contact_normal.md`.

**A3.1 What it replaces.** Everything not listed here keeps its text.

| Kept | Replaced |
|---|---|
| §4.1 to §4.5, §4.7's arithmetic, §4.8 to §4.12 | §4.6 (K4′) and A2.1's normal → A3.2 to A3.5 |
| A1.2's flags, A1.3's reuse of the verdict, A1.4's order | A1.1's extents, entries and `d` → A3.2, A3.6 |
| Amendment 2's test for "held by `fix` at `i`" and `G'` | the comparison `d ≤ 0` → `d ≤ 1e-12 h` (A3.6), in both projections |

`h` is the cell size. `n` points out of A into B, as before.

**A3.2 The entries.** For field `f` at pair node `i`, `E_f(i)` is every support entry of a particle
of field `f` **at node `i` itself** with `S_ip > 0`. The entries of ghosts slaved to `i` are **not**
used, neither for the normal nor for the gap; this replaces the reflected entries of A1.1. `E_f(i)`
is not empty at a pair node: a particle that reaches a ghost with `S > 0` also reaches its image with
`S > 0`. There is no other weight threshold. The point of an entry is

```
z_{e,a} = x_{p,a}^n − X_{i,a},      X_{i,a} = x0_a + ijk_{i,a} · h
```

**A3.3 The closest points of the two hulls.** Let `D = conv(B) − conv(A)`, the differences of the
points of the two convex hulls. `y*` is the point of `D` nearest the origin: the shortest vector from
A's closest point to B's. The search is Gilbert, Johnson and Keerthi's (1988):

```
lexmin(P)       the smallest point of P comparing component 0, then 1, then 2
sup(P, y, s)    the point z of P with the largest s·(Σ_a y_a z_a); points with equal products
                (equal doubles) are tied, and lexmin of the tied points is taken, for A and for B

y ← lexmin(B) − lexmin(A);   W ← [ y ]
repeat at most 64 times:
    q ← y·y
    if not ( q > (1e-12 h)·(1e-12 h) ):  return OVERLAP
    w ← sup(B, y, −1) − sup(A, y, +1)
    if w equals a point of W in every component:  return y
    if q − y·w ≤ 1e-14 · q:              return y
    (y₁, W₁) ← nearest(W followed by w)
    if the origin is strictly inside W ∪ w:  return OVERLAP
    if not ( y₁·y₁ < q ):                return y          no progress left in double precision
    y ← y₁;   W ← W₁
return OVERLAP                                             the limit of 64 was reached
```

`OVERLAP` stands for "touching, overlapping or not decided" and sends the node to A3.4. Do not end
the loop on an absolute tolerance other than the ones above. The tests are written with `not (… > …)`
so that a NaN leaves the loop.

`nearest(P)`, `P` a list of `k ≤ nd + 1` points `P_0 … P_{k−1}` in the order they were added, gives
the point of `conv(P)` nearest the origin and the points that carry it. Try the candidates in this
order and keep the first one with the strictly smallest `|y|²`:

1. **Vertices** `P_i`, `i` ascending; carried by `[P_i]`.
2. **Edges** `i < j`, `i` outer, `j` inner: `e = P_j − P_i`, `ee = e·e`; skip unless `ee > 0`;
   `t = −(P_i·e)/ee`; only if `0 < t < 1`: `y = P_i + t e`, carried by `[P_i, P_j]`.
3. **Triangles**, 3D only, `i < j < l`: `e1 = P_j − P_i`, `e2 = P_l − P_i`, `m = e1 × e2`; skip unless
   `m·m > (1e-12·1e-12)·(e1·e1)·(e2·e2)`; `o = −P_i`; `λ1 = ((o × e2)·m)/(m·m)`,
   `λ2 = ((e1 × o)·m)/(m·m)`; only if `λ1 > 0`, `λ2 > 0` and `1 − λ1 − λ2 > 0`:
   `y = ((m·P_i)/(m·m)) m`, carried by `[P_i, P_j, P_l]`.

Then, only if `k = nd + 1`, test the full simplex: `E_j = P_j − P_0`, `o = −P_0`,
`size = sqrt(Π_j E_j·E_j)`.

- 2D, `det(a, b) = a_0 b_1 − a_1 b_0`, `Δ = det(E_1, E_2)`: if `|Δ| > 1e-12·size`,
  `λ1 = det(o, E_2)/Δ`, `λ2 = det(E_1, o)/Δ`.
- 3D, `Δ = E_1·(E_2 × E_3)`: if `|Δ| > 1e-12·size`, `λ1 = (o·(E_2 × E_3))/Δ`,
  `λ2 = (E_1·(o × E_3))/Δ`, `λ3 = (E_1·(E_2 × o))/Δ`.

If every `λ` and `1 − λ1 − λ2 (− λ3)` are `> 0` the origin is strictly inside and the answer is
`OVERLAP`, whatever the candidates gave. A flat simplex is not tested.

- **Swap and order.** The start and the ties use the points alone, so the answer does not depend on
  the order of the entries, and swapping A and B gives `−y*`. Both hold bit for bit.
- **No heap allocation** in the pair loop: `W` has at most 4 points, and `sup` reads the entries
  through the node-to-entry transpose the gather already built.

**A3.4 The fallback**, when A3.3 returns `OVERLAP` or A3.5 refuses its answer. In this order:

```
(i)   g_a = G'_{A,i,a}/m_{A,i} − G'_{B,i,a}/m_{B,i}          G': held components zero (A2.1)
      if h·|g| > 1e-2:       n_a = g_a / |g|                  counted in nFbGradient
(ii)  x̄_f = Σ_e S_e V_e z_e / Σ_e S_e V_e  over E_f(i)        V_e: p's volume at t_n (not V0)
      c_a = x̄_{B,a} − x̄_{A,a};  held components set to zero
      if |c| > 1e-2 · h:     n_a = c_a / |c|                  counted in nFbCentroid
(iii) otherwise no normal: flag 0, d = 0, no correction in either projection, counted in nZeroNormal
```

Divide each gradient by the field's **mass**, not by its own length. A body that covers the whole
support of the node has a gradient of round-off size; scaling that to length one makes it a random
direction with the same weight as the other body's real one. There is no penetration-depth search.

> **Replaced (Amendments 4 and 5)** at a node with a held component: the held-flat test (A5.2) comes before A3.3, and
> A4.3 gives such a node either no normal at all (flag 5) or the normal below.

**A3.5 Components held by `fix`** (replaces A2.1's use of `G'` for the normal). With `y*` from A3.3:

```
y′_a = 0 where component a is held at i (A2.1's test), y*_a elsewhere
accept y′ if   |y′| > 1e-6·|y*|   and   not ( some component is held at i  and  y′·g < 0 )
        n_a = y′_a / |y′|
otherwise the node goes to A3.4
```

`g` is A3.4 (i)'s vector. The second test is for a projection that points from B to A: the part that
survives the projection is then not the direction that parts the bodies. With nothing held, `y′ = y*`.

**A3.6 The gap** (replaces A1.1's `l_p`, `s_A`, `s_B`, `d`). It is measured along `u`, the
**unprojected** direction:

```
u_a = y*_a / |y*|   when A3.5 accepted;     u = n   in a fallback
r_e = lp_{p,0}                               if all half-lengths of p are equal and > 0
    = sqrt( Σ_a (u_a lp_{p,a})² )            if all are > 0 and they differ
    = 0.5·sqrt(V0_p) in 2D, 0.5·cbrt(V0_p) in 3D       if any lp_{p,a} ≤ 0
d   = min over E_B(i) of ( z_e·u − r_e )  −  max over E_A(i) of ( z_e·u + r_e )
closed  ⟺  d ≤ 1e-12·h
```

`r` is the half-extent of an ellipse or ellipsoid with semi-axes `lp`. A1.2's decision uses "closed"
in place of `d ≤ 0`, and the second projection reuses that verdict. `d` is not clipped in the dump.

**A3.7 The dissipated energy.** `W` (index 9) is computed from the trial velocity and stays as it is.
At a corrected node (flag 2 or 3)

```
v̄_a = ½ [ (vⁿ_{A,a} − vⁿ_{B,a}) + (v_{A,a} − v_{B,a}) ]
dE  = − Σ_a Δp_a v̄_a
```

`vⁿ_f = p_{f,i}/m_{f,i}` is the field velocity at the start of the step, before gravity, internal
force and conditions. `v_A, v_B` are the velocities right after §4.7, **before** §4.8's second
application of the conditions and before §4.9's damping. `Ed = Σ dE` over the corrected nodes. The
second projection adds nothing.

**A3.8 Floating-point order** (§5, new rows). Dot products and `|·|²` sum over the component ascending
from 0.0, and `|v| = sqrt(v·v)`. `y = P_i + t·e` per component. `g_a = (G'_A/m_A) − (G'_B/m_B)`. The
sums of A3.4 (ii) run over the entries in ascending particle index, then support order, `S·V` first,
and are divided last. `z·u + r` and `z·u − r` as written. In A3.7 each difference first, then their
sum, then `0.5·`. `Ed` is summed in ascending public node id from 0.0. Cross product
`(a × b)_0 = a_1 b_2 − a_2 b_1`, cyclic.

> **Amended (Amendment 4):** 22 values; what a refused step leaves, what `EdCum` and `nFallbackCum` mean, and the
> messages are in A4.5.

**A3.9 Tallies, series, restart.** `mpm debug contact` returns **21 values**; 0 to 15 keep their place
and meaning, and `nZeroNormal` (5) counts A3.4 (iii).

| # | Name | Definition |
|---|---|---|
| 16 | `Ed` | A3.7's sum of the last attempt (J) |
| 17 | `EdCum` | `Ed` summed over the accepted contact steps of this epoch, in step order |
| 18 | `nFbGradient` | pair nodes of the last attempt whose normal came from A3.4 (i) |
| 19 | `nFbCentroid` | the same from A3.4 (ii) |
| 20 | `nFallbackCum` | `nZeroNormal + nFbGradient + nFbCentroid` summed over the accepted contact steps of this epoch |

A refused step has 16, 18 and 19 at 0 and leaves 17 and 20 unchanged. `mpm reset` zeroes 16 to 20;
`mpm contact -clear` does not. §10's `expect contact_last eq` takes 21 values.

- **Dumps.** The pair record keeps its length `13 + 9·nd` and its columns. `n` is A3.5's or A3.4's
  normal, `d` A3.6's gap.
- **Global series** (`232a_mpm_contracts.md` §2.5a): `contactDissipation` (`Ed,EdCum`, `F*L`) and
  `contactFallback` (`nFbGradient,nFbCentroid,nFallbackCum`, no dimension), after `contactWork`.
- **Restart pack.** The five values are appended, in index order, at the **end** of the pack, under
  the next free version at merge time (11). An older pack restores them as zeros, without a message.
- **Commands and messages.** `mpm contact` keeps its syntax. There is no new message: K6's and K6a's
  texts are unchanged, and a fallback or the limit of 64 is counted, not printed.

> **Amended (Amendments 4 and 5):** A4.6 replaces "Concave grooves" and adds seven limits; A5.5 extends them and
> adds three.

**A3.10 Known limits.**

- **Concave grooves.** Hulls fill a notch. A body inside the notch of another one touches the hull, not
  the surface; those nodes take the fallback.
- **The node's window.** Only the particles in the node's support are seen. When the closest points lie
  outside it, the normal is that of the visible parts.
- **Constant `lp`.** The half-lengths do not follow the deformation. A row of particles compressed by
  4 % closes the gap for directions up to `acos(0.96)` = 16.3° off the normal.
- **Deep overlap.** The fallback is good to about two cells of overlap; beyond that both gradients and
  centroids lose the direction and the nodes become flag 0.
- **Nearly touching hulls.** For `|y*|` near `1e-12 h` the coordinates' round-off limits the direction
  to about 1e-4 rad. The decision there is still deterministic.

**A3.11 A worked node** (2D, `h = 0.1`, every `lp = 0.025`, nothing held). Node (1.6, 0.4). A has one
entry, `x = (1.476, 0.425)`. B has (1.525, 0.375), (1.575, 0.375), (1.625, 0.375), (1.525, 0.325).
Then `y* = (0.049, −0.050)`, `|y*| = 0.0700071`, `n = (0.699929, −0.714213)`, 44.42° off the slab's
normal, and `d = +0.0200071`: open. A1.1's extents gave `d = −0.0007` at this node: closed.

### Amendment 4 — a held component that is the contact normal (WP-319, 2026-12-23, #1330)

**Why.** Where the contact surface is parallel to a fixed face, the true normal is the held direction and its
free part is zero. A3.5 accepts any free part above `1e-6·|y*|` and scales it to length one. What is left there
is noise, from the ends of a hull or the edge of the node's window, so the bodies are locked along the free
direction even without friction: half a sheet on its symmetry plane falls at 0.013 to 0.097 of the free fall when
its half-thickness is 0.5 cell (1 cell with the B-splines). No limit on the angle separates that noise from a real
slope, because the noise reaches `|y′|/|y*|` = 0.44 and a face of 10 degrees gives 0.17. The new test asks
instead whether the two bodies are apart when seen along the held directions. If they are, no motion that `fix`
allows can bring them together. The study and the gate N17 are in
`Ladruno_implementation/319_mpm_contact_normal.md`, section 10.

**A4.1 What it replaces.** A3.5 is replaced by A4.2 and A4.3 at a node with at least one held component. At every
other node nothing changes, bit for bit. A3.2, A3.3, A3.4 and A3.6 to A3.8 keep their text. A3.9 and A3.10 change
as A4.5 and A4.6 say.

> **Replaced (Amendment 5):** the last three lines of the block below, `q` against the largest half-extents of all
> particles at the node, are A5.2: each particle counts with its own half-extent. `H`, `y^h`, `e` and the case of
> `OVERLAP` stand.

**A4.2 The held-flat test.** Let `H` be the set of components held at `i` (A2.1's test). It is done before A3.3.

```
H empty:             A3.5 unchanged
H = all components:  the node is held-flat

H = { a }, one held component:
    up = min over E_B(i) of z_{e,a}  −  max over E_A(i) of z_{e,a}
    dn = min over E_A(i) of z_{e,a}  −  max over E_B(i) of z_{e,a}
    if up > 0:        q = up,  e_a = +1,  the other e = 0
    elif dn > 0:      q = dn,  e_a = −1,  the other e = 0
    otherwise         the node is not held-flat

H of two components (3D):
    y^h = A3.3's search on the points of E_A(i) and E_B(i) with their free component set to 0.0
    if it returns OVERLAP: the node is not held-flat
    q = |y^h|,  e = y^h / q

R_f = max over E_f(i) of r_e      r_e: A3.6's half-extent, along u = e
held-flat  ⟺  q > 0.5·(R_A + R_B)
```

- `0.5` is half-way between two flat faces that touch (`q = R_A + R_B`) and two bodies of which one column of
  particles lies under the other (`q = 0`). Do not write the test as `q > 0`: on aligned lattices `q` is then a
  round-off.
- Two held components are tested **together**. Tested one at a time, the axis of a quarter pile stays locked.
- `up` and `dn` cannot both be positive.

**A4.3 What the node gets.**

```
held-flat:      no normal, flag 5
otherwise       A3.3, then
    OVERLAP:                                 A3.4, as before
    |y′| ≤ 1e-6·|y*|:                        no normal, flag 5         (was: A3.4)
    y′·g < 0:                                A3.4, as before
    else  n_a = y′_a / |y′|,                 A3.5 and A3.6 as before
```

A flag-5 node takes no correction, in neither projection. It does **not** go to A3.4: the gradients and the
centroids of a thin body have the same meaningless free part, and scaling it locks the bodies again. In the dump
`n`, `d`, `v_rn`, `t`, `red`, `dp` and `dW` are 0, `vA1 = vA0` and `vB1 = vB0`; `mA`, `mB`, `GA`, `GB`, `vA0`,
`vB0` and `vcm` are written, all as for flag 0. Flag 5 is not in `nZeroNormal`, `nApproach` or `nGapOpen`, and it is
not a fallback. §4.9 (damping, conditions, FLIP increments) treats the node like every other one.

> **Amended (Amendment 5):** the order of the held-flat test is A5.3's. There is no `q`, `R_A` or `R_B` in it any more.

**A4.4 Floating-point order** (§5, new rows). `z_{e,a} = x_{p,a} − X_{i,a}` as in A3.2; the minima and maxima
compare these doubles, then one subtraction. With one held component `e` is exactly ±1 and `q` is that difference,
with no square root. With two, `q = sqrt(y^h·y^h)`, component ascending from 0.0, and `e_a = y^h_a / q`.
`R_A + R_B` first, then `0.5·`. Swapping A and B changes the sign of `e` only, and the order of the entries does
not matter; both hold bit for bit.

**A4.5 Tallies, messages, restart** (replaces the matching sentences of A3.9). `mpm debug contact` returns
**22 values**; 0 to 20 keep their place.

| # | Name | Definition |
|---|---|---|
| 21 | `nHeldFlat` | pair nodes of the last attempt with flag 5 |

`mpm reset` zeroes 16 to 21; `mpm contact -clear` does not. The value is appended to pack version 11, after index
20. The two global series keep their components.

- **A refused step.** *"A refused step has 16, 18 and 19 at 0 and leaves 17 and 20 unchanged"* becomes:
  - After K6 or K6a, which stop the step before the pair nodes, 2 to 5, 7 to 9, 14 to 16, 18, 19 and 21 are 0 and
    `nRefused` is not.
  - After any other failure of the attempt (A7, a kinematic or a material refusal) these values are those of the
    attempt, with `accepted = 0`. `nApproach2` (14) is 0 if the attempt failed before the second projection, as A7
    does.
  - A cumulative value (10 to 13, 17, 20) never changes on a failed step.
  - A step refused before the attempt starts (the `dt` check) leaves all 22 values of the attempt before it.
- **What `EdCum` is.** The net work that the contact takes out of the two bodies, by friction and by impact: the sum
  of A3.7 over the accepted steps. `Ed` of one step, and even the sum over a short impact, can be slightly negative.
  The error of the time integration itself is not in it.
- **What `nFallbackCum` counts.** Node-steps, summed over the accepted contact steps, at which A3.3 to A3.5 gave no
  hull normal: flag 0, gradient and centroid together. It is **not** a count of overlaps. A pair node in a concave
  corner of a body adds one in every step without any overlap, so the value grows with the length of the run, and
  zero does not mean that the normals are right (A4.6, "Concave corners"). Read its growth per step beside `nPair`.
  Until Amendment 4 every pair node on a face with all components fixed added one per step too; those nodes are now
  flag 5.
- **The friction warning.** *(Amendment 5: which nodes count is A5.4's. `<n>` is the number of those nodes, the step is
  the first accepted one that has any, and the text of the line does not change.)* At a flag-5 node of a row with `μ > 0` no friction acts, and on a roller face the bodies
  then slide too far (A4.6). The engine says so once per epoch, at the first **accepted** step that has such a node.
  `<n>` is the number of flag-5 nodes of that step whose row has `μ > 0`; it can be smaller than `nHeldFlat`, which
  counts the nodes of every row. One line:

  ```
  WARNING mpm contact -- friction is not carried at <n> pair node(s) on a face held by `fix` (step to t = <t>):
  the `fix` takes the normal force there, and bodies slide too far along a roller face. It helps to have a body
  of at least 1 cell (gimp, linear), 1.5 cells (bspline2) or 2 cells (bspline3) between the contact surface and
  the fixed face. Said once until `mpm reset`; `mpm debug contact` counts these nodes (value 21)
  ```

  Nothing is printed for rows with `μ = 0` or for a refused step. The line is printed after the threaded loop over
  the pair nodes, never inside it, so it is one line at every thread count. `mpm reset` starts a new epoch. The mark
  "already said" is not packed, so a restored run says it once again. `mpm contact -clear` and a changed `μ` do not
  clear the mark.
- **Restart.** *"An older pack restores them as zeros, without a message"* becomes: An older pack restores 16 to 21
  as zeros. If it brings at least one contact row, one line is printed, because the run goes on under another contact
  law than the one that wrote it:

  ```
  WARNING mpm restart pack -- version <v> is older than 11 and carries <k> contact row(s): the run goes on
  with the closest-point contact normal (WP-319), not with the normal of the run that wrote the pack; the
  contact tallies 16 to 21 start at 0
  ```

  One line per restore, no refusal, nothing for a pack without contact rows. Versions 6 to 10 can bring rows.

> **Amended (Amendment 5):** A5.5 extends "Concave corners", "The free nodes beside a held-flat node" and "A round pile
> in its hole" (whose numbers hold for a quarter model and one place of the hole's rim in the grid only), restates "Flat
> faces pressed into each other", and adds three limits.

**A4.6 Known limits** (A3.10; the first entry replaces "Concave grooves", the others are new).

- **Concave corners.** The hull of a body fills each of its concave corners, not only a narrow groove: the corner of
  a wall and its floor acts as a sloped fill as long as the node's window. A body that slides into such a corner runs
  up the fill. A block sent at 1 m/s along the floor of an L-shaped body (g = 10) is lifted at its leading edge by
  0.060 to 0.105 m at `h` = 0.1 m and by 0.053 to 0.109 m at `h` = 0.05 m; its centre by 0.026 to 0.052 m. Without
  the wall it is 0.0001 m. The height is set by the speed, `v²/2g` = 0.05 m for the centre, not by the cell, so
  refinement does not remove it. The tallies do not show it either: in five of those eight runs `nFallbackCum` was 0.
  *(Amendment 5)* A body that slides **along** a matching corner is held back, in some cases nearly stopped, with `μ` 0
  (#1480, A5.5).
- **Friction through a support** (#1475). At a flag-5 node the normal force passes through the `fix`, so its friction
  is missing. The free nodes carry their own share. A block sliding on a slab over a roller base with `μ` 0.3 goes 1.59
  to 1.67 times the closed form on 0.5 cell, 1.15 (bspline2) and 1.18 (bspline3) on 1 cell, and 1.03 (bspline3) on
  1.5 cells. It is within 3 % once the held node no longer sees both bodies, or sees one of them with next to no
  mass: a slab of 1 cell (gimp, linear), 1.5 cells (bspline2) or 2 cells (bspline3).
- **Ringing on a half-cell slab.** With `μ` 0.3, FLIP 1 and no damping, a block on a slab of 0.5 cell over a roller
  starts to ring after 0.5 to 0.7 s: the normal impulse of the free nodes grows to several times the weight and the
  block stops. The growth goes with the number of steps, not with time: half the `dt` rings earlier. With `μ` 0 it is
  not there over 1 s, and slabs of 1 cell or more do not show it within 1.2 s (gimp, linear). Use at least one cell.
- **All components fixed.** `fix` acts on both bodies. A body within reach of a fully fixed face is held by that face,
  whatever the contact does: on a slab of 0.5 cell over `fix … xy` the block does not move. The slab must be thicker
  than the reach of the node: 1 cell (gimp, linear), 1.5 cells (bspline2), 2 cells (bspline3).
- **Gentle faces against a fixed face.** A face at 5 degrees to the fixed face, and with `linear` some at 10 degrees,
  is taken for flat at the held nodes. The contact still starts in the right step, at the free nodes, and the faces go
  up to 0.035 of a particle spacing into each other at the fixed face.
- **Flat faces pressed into each other** by more than half a spacing at a held node fail A4.2 and fall back to A3.5.
- **The free nodes beside a held-flat node** keep the corner directions of "Constant `lp`". A sheet pressed by 5 % of a
  spacing falls at 0.90 to 0.97 of the free fall, one with 4 particles per cell and direction at 0.97 to 0.98.
- **A round pile in its hole.** The hole is a concave corner too. The hull of the collar's particles cuts across it, so
  A3.6's gap starts at −0.05 `h` for a quarter pile of radius 0.5 cell and at −0.17 `h` for one of 1 cell, although no two
  particles touch. With bspline2 the pile then reaches 0.790 and 0.857 of the free fall in 0.2 s; the other three bases
  reach 1.002 to 1.003. The axis is not corrected. The loss is at the nodes above the collar's rim, more than half of
  it at those on the two symmetry planes, where the corner directions have a part along the pile. A pile made 0.049 `h`
  thinner (0.5 cell) falls freely in all four bases. *(Amendment 5)* All of this is a quarter model. The full model of that
  thinner pile sticks in all four bases (A5.5).

> **Amended (Amendment 5):** the same node under A5.2 is in A5.6. The verdict is the same.

**A4.7 A worked node** (2D, `h = 0.1`, every `lp = 0.025`, `x` held). Node (0, 1.5). A has (0.025, 1.46) and
(0.025, 1.51), B has (0.0748, 1.475) and (0.0747, 1.425): two faces along `y`, pressed by 0.0003, B's row turned by
0.1 degrees. Then `y* = (0.0497698, −0.0000995)`. A3.5 took its free part, `|y′|/|y*|` = 0.0020, for the normal
`n = (0, −1)`, and with `d = −0.00023` the node was closed: it stopped every motion of A along −`y`. A4.2 gives
`up = 0.0497`, `R_A + R_B = 0.05`, and 0.0497 > 0.025: held-flat, flag 5.

### Amendment 5 — unequal particles at a held node, and which nodes the friction warning counts (WP-319, 2026-12-24, #1330)

**Why.** An independent review found no regression in Amendment 4 and two faults in what it added. (1) A4.2 compares the
distance of the two bodies with the largest half-extents of *all* particles at the node. A coarse particle far behind
the face then decides about two fine ones that touch there, the test fails, and the bodies are locked again: half
sheets with finer particles at the contact face fall at −0.01 to 0.13 of the free fall. (2) The friction warning is said
once, and it is used up at step 1 by nodes where nothing can slide: a wall beside its backfill on `fix ymin xy`. The
measurements are in sections 10 to 12 of `Ladruno_implementation/319_mpm_contact_normal.md`.

**A5.1 What it replaces.**

| Kept | Replaced |
|---|---|
| A4.1, A4.3, the 22 values, the restart line and its text | the last three lines of A4.2's block → A5.2 |
| `H`, `y^h`, `e` and the case of `OVERLAP` in A4.2 | A4.4 → A5.3 |
| the text of the friction warning, once per epoch, on accepted steps | which nodes it counts (A4.5) → A5.4 |
| A4.6 | extended by A5.5 |

With particles of one size at the node A5.2 and A4.2 are the same condition up to round-off. At a node with nothing held
nothing changes, bit for bit.

**A5.2 The held-flat test.** `H` is A2.1's set of held components at `i`, `r_e` A3.6's half-extent of the particle of
entry `e` along `u = e`. Every particle is compared with its **own** half-extent.

```
H empty:             A3.5 unchanged
H = all components:  held-flat

H = { a }, one held component, r_e along the axis a:
    held-flat  ⟺   min over E_B(i) of ( z_{e,a} − 0.5·r_e )  >  max over E_A(i) of ( z_{e,a} + 0.5·r_e )
               or  min over E_A(i) of ( z_{e,a} − 0.5·r_e )  >  max over E_B(i) of ( z_{e,a} + 0.5·r_e )

H of two components (3D):
    y^h = A3.3's search on the points of E_A(i) and E_B(i) with their free component set to 0.0
    if it returns OVERLAP: the node is not held-flat
    e = y^h / |y^h|,   r_e along e
    held-flat  ⟺   min over E_B(i) of ( z_e·e − 0.5·r_e )  >  max over E_A(i) of ( z_e·e + 0.5·r_e )
```

- In words: move every particle centre towards the other body by half of the particle's own half-extent. If the bodies
  are still apart along the held directions, there is nothing to correct.
- The bodies count as flat as long as one reaches under the other by less than `(r_A + r_B)/2`, a quarter of the two
  particle widths together. For **equal** particles that is half a particle: half-way between two flat faces that touch
  and one column of particles under the other, as in A4.2. With sizes that differ by more than 3 to 1 a full column of
  the fine particles is shorter than that, and the test does not see it (A5.5, "A thin ledge").
- A particle behind the face cannot fail the test for the ones in front of it: its centre is behind the face by at least
  its own half-extent.
- The two lines of the one-axis case cannot both hold. With two held components one line is enough, because `e` points
  from A to B.
- A4.3 follows unchanged: held-flat is flag 5; otherwise A3.3, and `|y′| ≤ 1e-6·|y*|` is flag 5 too.

**A5.3 Floating-point order** (§5; replaces A4.4). `z_{e,a} = x_{p,a} − X_{i,a}` as in A3.2.

- One held component: `r_e` is A3.6's expression with `u` the unit vector of the axis, so it is `lp_{p,a}` itself. First
  `0.5·r_e`, then `z_{e,a} − (0.5·r_e)` or `z_{e,a} + (0.5·r_e)`, then the minimum and the maximum, then one comparison of
  two doubles with `>`. No subtraction of the extremes, no square root.
- Two: `e_a = y^h_a / sqrt(y^h·y^h)`, `y^h·y^h` over the component ascending from 0.0. `z_e·e` over the component ascending
  from 0.0; the free component of `e` is 0 and may be left out. Then `0.5·r_e`, the sum or the difference, the extremes,
  the comparison.

Swapping A and B negates `e`, or exchanges the two lines of the one-axis case, and the order of the entries does not
matter. Both hold bit for bit.

**A5.4 Which nodes the friction warning counts** (replaces "a flag-5 node of a row with `μ > 0`" in A4.5). A flag-5 node
`i` counts if

```
    the row has μ > 0
and at least one component is NOT held at i
and m_{A,i} > 1e-3 · max over E_A(i) of m_p
and m_{B,i} > 1e-3 · max over E_B(i) of m_p
```

`m_{f,i}` is the field's mass at the node after §4.3 (the dump's `mA`, `mB`), `m_p` the mass of the particle of an entry.
`1e-3 · max` is formed first.

- **All components held:** nothing can slide there, so nothing is lost. These nodes stay in `nHeldFlat`. In 2D this
  includes the corner of two roller faces.
- **Next to no mass:** a body that only touches the support of the node has no friction to lose there. In masses of a
  particle, the smaller field has at most 6e-6 on the gimp slab of exactly 1 cell, where the slide is right to 1.1 %, and
  0.0053 to 0.78 on the seven slabs where friction is missing.
- The scale is each body's **own** particle and not `m_ref`: a light body on a heavy one loses its friction like any
  other, and must not be silenced.
- **Near is enough.** The test asks for mass at the node, not for contact. Bodies that pass a held face without touching,
  but within its reach, count too: above a slab of 0.5 cell with a clearance of up to 0.4 cell (gimp), 0.2 (linear), 0.5
  (bspline2) or 0.9 (bspline3). The message is then spent, and a real loss later is silent until `mpm reset`.
- `<n>` is the number of the nodes that count, at the first accepted step of the epoch that has one. Value 21
  (`nHeldFlat`) keeps counting every flag-5 node. The line of A4.5, the rule "once until `mpm reset`" and the restart line
  do not change.

**A5.5 Known limits** (added to A4.6; `h` = 0.1 m, `mu` 0 unless given). A fall is given over the free fall, so 1 is right.
The numbers are the engine's; "model" marks those of the design study's own step, which agrees with the engine wherever
both ran. How they were measured, and what an earlier version of this list had wrong, is in section 14 of
`Ladruno_implementation/319_mpm_contact_normal.md`.

- **Concave corners: a body that slides along one** (#1480). A4.6 names a body that runs *into* a corner. One that slides
  **along** a matching corner is held back, in some cases nearly stopped, without any friction.
  - *A square pile in a square hole*, half-width 1 to 3 cells, touching or 0.05 `h` clear: 0.03 to 0.92 in gimp and
    bspline2 (of the 28 runs one fell freely, a quarter model of 1 cell in gimp with the clearance), 0.02 to 0.47 in
    bspline3. In linear it depends on the place of the collar's rim in the grid: 0.96 to 1.00 with the rim half a cell
    above a grid line, down to 0.02 at other places (model). The rule before Amendment 3 gave −0.05 to 0.19.
  - *A clearance of 0.3 `h` does not free it:* 0.70 to 1.00 in gimp, 0.24 to 0.99 in bspline2, 0.03 to 0.85 in bspline3. Only
    linear fell freely with it at every size, and that ran with the rim at one place only.
  - *A block that slides along a wall and a floor at once* makes 0.005 to 0.35 of the closed form (14 runs, four bases, `μ`
    0 to 0.2).
  - *A pile in a blind hole* does not reach the bottom. Its tip starts 0.5 `h` above it, and after 0.25 s the pile hangs
    between 0.01 `h` below and 0.09 `h` above its start (15 runs: gimp, linear, bspline2).
  - *Two causes.* The hull of the collar covers the edge of the pile, so the nodes get their normal from the gradients
    (A3.4). At the collar's rim that normal has a part along the pile, and at a node with held components whatever is
    left after they are dropped is scaled to a unit normal. The other cause is A3.3 itself: the hull of a body fills its
    concave corner, and the closest point can lie on a surface that is not there. In linear with the rim on a grid line
    that is 91 % of the braking (model). So a repair of the fallback alone does not close #1480, and `nFallbackCum` does
    not show the fault: it counts harmless nodes and misses the second cause.
- **A round pile in its hole** (#1480). **A pile that fills its hole can stick without friction, as a full and as a quarter
  model, and no clearance is known to be safe.**
  - *A quarter model can hide it.* N17 f's pile, 0.049 `h` thinner than its hole of 0.5 cell, falls at 1.002 to 1.003 in all four
    bases. With its mirror images in place of the two symmetry planes it falls at 0.013 to 0.025. A node on the axis then
    sees the collar all round, so the collar's hull contains the pile, and A3.4 gives that node the axis itself as the
    normal. In the quarter model the same node is held-flat.
  - *Full models*, 2 particles per cell and direction, fall in 0.1 s. The smaller of two runs, with the rim on a grid line
    and half a cell above it:

    | Pile radius | Clearance | gimp | linear | bspline2 | bspline3 |
    |---|---|---|---|---|---|
    | 0.5 cell | 0 | 0.01 | 0.01 | 0.01 | 0.01 |
    | | 0.3 `h` | 0.00 | 0.00 | 0.01 | 0.01 |
    | | 0.6 `h` | 0.74 | 1.00 | 0.06 | 0.04 |
    | | 1 `h` | 1.00 | 1.00 | 0.98 | 0.12 |
    | 1 cell | 0 | 0.04 | 0.74 | 0.04 | 0.02 |
    | | 0.3 `h` | 1.00 | 1.00 | 0.87 | 0.06 |
    | | 0.6 `h` | 1.00 | 1.00 | 0.99 | 0.33 |
    | | 1 `h` | 1.00 | 1.00 | 1.00 | 1.00 |
    | 2 cells | 0 | 1.00 | 0.89 | 0.77 | 0.07 |
    | | 0.3 `h` | 1.00 | 1.00 | 1.00 | 0.29 |
    | | 0.6 `h` | 1.00 | 1.00 | 1.00 | 1.00 |

    So a thin pile needs the most clearance. Finer particles need more: with 4 per cell and direction a pile of 1 cell
    falls at 0.07 (bspline2) and 0.06 (bspline3) with 0.3 `h`, and at 0.53 in bspline3 with 1 `h`; one of 0.5 cell at 0.10
    in bspline3 with 1 `h`.
  - *Quarter models with a clearance of 0.3 `h`* fall at 0.99 or better with 2 particles per cell and direction (radius 0.5, 1 and
    2 cells). With 4 they do not: 0.60 (gimp), −0.09 (linear) and 0.89 (bspline2) at 1 cell, 0.79 (bspline2) and 0.07
    (bspline3) at 2 cells. With 8, 0.64 (bspline2, 1 cell). In the B-splines the wider pile needs more here. A graded pile
    is braked too: 0.58 to 0.65 in bspline2 with 0.265 to 0.30 `h` (row j1 of N17).
  - *Quarter models that fill the hole*, 2 particles per cell and direction, radius 0.5 cell, fall in 0.2 s with the rim 0
    to 7/8 of a cell above a grid line:

    | | 0 | 1/8 | 1/4 | 3/8 | 1/2 | 5/8 | 3/4 | 7/8 |
    |---|---|---|---|---|---|---|---|---|
    | gimp | 1.002 | 0.719 | **0.020** | 0.573 | 1.002 | 1.002 | 1.002 | 1.002 |
    | linear | 1.003 | 1.002 | 1.010 | 0.091 | **−0.098** | 0.524 | 1.002 | 1.004 |
    | bspline2 | 0.790 | 0.906 | 1.002 | 1.002 | 1.002 | 1.002 | 1.002 | 0.949 |
    | bspline3 | 1.002 | 1.002 | 1.002 | 1.000 | 0.991 | 0.994 | 1.002 | 1.002 |

    The numbers of A4.6 are the first column. At a radius of 1 cell the smallest values are 0.405, −0.003, 0.851 and
    0.990. The rule before Amendment 3 gives 0.002 to 0.005 at every place on the pile of 0.5 cell. The reason: the
    collar's hull cuts across the hole and overlaps the pile's by 0.05 `h`, and a node one level above the rim sees one layer
    of the collar and only those particles of the pile that lie higher. The closest-point line then leans along the pile
    (36° at most in the worst gimp case), the gap is closed because of the overlap, and the pile is braked at that one
    level of nodes. The axis is not corrected.
  - *Fine particles that fill the hole* lock the axis itself. The more centres lie on the quarter of the hole, the deeper their
    hull cuts across it, up to 0.29 of the radius, until it meets the pile's. The bodies are then not apart for A5.2, nor
    for A4.2: with 4 per cell and direction on 1 cell 0.015 in bspline2 and 0.083 in bspline3, with 8 on 0.5 cell 0.005 in
    gimp.
- **A thin ledge at a held node** (#1486). A ledge shorter than a quarter of the two particle widths together is taken for
  a flat face (A5.2). With equal particles no ledge of a lattice is that short. With sizes that differ by more than 3 to 1
  it is a full column of the fine particles. Where every node is held, in a channel one cell wide between two rollers, a
  sheet of 0.5-cell particles falls straight through a ledge of one 1/8-cell column: 3.13 cells in 0.25 s, which is free
  fall, without a message (gimp, linear). Ratios 1 and 2 stop it, and so does 3 (gimp). In a wider grid the free nodes stop
  it, 0.10 to 0.15 `h` late.
- **Particles longer along the contact face than across it** (#1487). Above a ratio of about 1.4 a body that slides past
  the edge of its neighbour is braked without friction. For two flush rows of particles of length `l` along the face and
  width `w` across it, two centres offset by `s` along the face are closed for A3.6 if `(w² + s²)² ≤ w⁴ + l² s²`, that is
  `s² ≤ l² − 2w²`: once `l > √2·w`, for every small lean of the closest-point line. A half sheet of two 0.25-cell columns
  that starts at its neighbour's edge falls at 0.999 to 1.000 for `l/w` 0.5 and 1, at 0.91 to 0.92 for 1.5, and at 0.056
  (gimp) and 0.091 (bspline2) for 2; one column of 0.5 cell at 0.55 and 0.81 for 1.5. It does not need a fixed face: a
  sheet 4 cells thick falls at 0.05 for 2. A block on a long slab, as in N13, passes no edge and does not show it.
- **Sizes graded along the face, two held components.** `e` joins particle centres. It is exact when the particles of each
  face have one size, whatever lies behind them. Where big and small particles alternate *along* the faces, `e` leans
  from the true direction by up to `atan((ρ−1)/(ρ+1))`, 18° for a size ratio `ρ` of 2 and 31° for 4, and the test can
  miss a flat pair. On 12 000 random pairs of touching rows it misses none up to a ratio of 2 at the node, 2.7 % at 4 and
  4.4 % at 8. A missed node is treated by A3.5, as before Amendment 4. With one held component the direction is the axis,
  and none is missed at any ratio.
- **The free nodes beside a held-flat node, with fine particles.** A pair of rows pressed by `δ` closes for directions up
  to `acos(1 − δ/w)` off the normal, `w` the distance of the two rows of centres. The same `δ` therefore turns the normal
  farther when the particles at the face are finer. Example: a sheet that falls past a block hung on its far side.
  The block's edge leans 0.024 `h` into the sheet's path before the sheet arrives. With `w` = 0.5 `h` that is 18° and
  the fall is right; with `w` = 0.125 `h` it is 36°, and the sheet keeps 0.934 of the free fall. All of the loss is at the
  free nodes of the block's upper edge, while the sheet's lower end passes it; no node of the symmetry plane is corrected.
- **Flat faces pressed into each other** at a held node fail A5.2 when they are pressed by more than half the distance of
  their two rows of centres. With fine particles at the face that is a smaller distance than before.

**A5.6 Worked nodes** (2D, `h = 0.1`, `x` held; `z` relative to the node, square particles).

A4.7's node: B's smaller value is 0.0747 − 0.0125 = 0.0622, A's larger one 0.025 + 0.0125 = 0.0375: held-flat, as before.

A graded one. A has centres (0.0375, −0.04) and (0.0375, 0.01) with `lp` 0.0125. B has (0.0562, −0.0375) and
(0.0561, −0.0875) with `lp` 0.00625, and behind them (0.1249, −0.05) with `lp` 0.025. Then
`y* = (0.0186949, −0.0000374)`, `|y′|/|y*|` = 0.0020.

```
A4.2:   q = 0.0561 − 0.0375 = 0.0186,   0.5·(0.0125 + 0.025) = 0.01875:   not held-flat
        A3.5 then gives n = (0, −1), d = −0.000055: closed, and A is stopped along −y
A5.2:   B: min(0.0561 − 0.003125, 0.1249 − 0.0125) = 0.052975
        A: 0.0375 + 0.00625 = 0.04375                                     held-flat, flag 5
```

### Amendment 6 — the words of two refusals (2026-12-25, #1503)

**Why.** The mode-A refusals of `mpm contact` and `mpm wall` (§2.3) said that implicit contact "is decided with
phase 8's seam". Phase 8 is built, and its seam ties FE nodes to the particles: it does not slide or open. The note
under the table of §2.3 has the new words. No rule, no number and no refused deck changes.
