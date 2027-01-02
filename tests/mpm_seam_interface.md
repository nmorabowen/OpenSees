# The FE–MPM seam, mode A, tied coupling — the interface (WP-232n)

**Status: FROZEN 2026-12-16** (Round-1 rulings by the MPM orchestrator; §12 lists them). Written
by 232n-C on 2026-12-16. N8's points were re-registered by the owner the same day (§12 item 10). After the freeze a change is an amendment logged at
the end of this file, never a silent edit.

**Authority:** `Ladruno_implementation/232_ladruno_mpm_general_driver_adr.md` §5.3, its 232f
amendments and "Amendment (232n kickoff, 2026-12-16)"; the brief
`.claude/skills/ladruno-mpm/references/wp-briefs.md` "232n" (owner rulings Q1–Q6, decisions
N-K1…N-K10, gates N0–N13). Where this file is more precise it **decides**; where it seems to
contradict the ADR, the ADR wins and this file is wrong. §10 lists every place where this file
reads an N-K item more narrowly or adds to it, so none of it is silent.

**Who reads it.** The oracle worker (232n-V) implements §2 and §8 in numpy from this file and the
mode-A interface it builds on (`tests/mpm_implicit_interface.md`, with its 232f amendments), never
from `SRC/`. The C++ worker (232n-C) codes against it. Source anchors `File:line` are on
`origin/wp/232n-mpm-fe-seam` @ `76236b922` (whose `SRC/` is `ladruno` @ `4adddfa3d`); they are for
the C++ worker and the critic, and the oracle needs none of them. `Implicit.cpp`, `Pattern.cpp`,
`OPS.cpp` and `Core.h` are `LadrunoMPMImplicit.cpp`, `LadrunoMPMPattern.cpp`, `OPS_LadrunoMPM.cpp`
and `LadrunoMPMCore.h` in `SRC/domain/pattern/ladrunoMPM/`; `Kernel.cpp` is
`SRC/element/ladrunoEmbeddedRebar/LadrunoEmbeddedKernel.cpp`; `EmbNode.cpp` is
`SRC/element/ladrunoEmbeddedNode/LadrunoEmbeddedNode.cpp`; `Point.cpp` is
`SRC/element/ladrunoMPMPoint/LadrunoMPMPoint.cpp`.

**Oracle scope (N0).** §2's weights, gap, force, tangent and commit for `linear`, `gimp` (the FE
node as a point) and `bspline2`, with and without a dropped support node, on solid nodes and beam
nodes, away from any `fix` face. Folded supports (a B-spline grid with a `fix` face in reach, §2.3)
are specified for the engine and checked by N2 against the closed form, not by the oracle.

---

## 0. The decisions, at a glance

| # | Decision | Where |
|---|---|---|
| S1 | One element `LadrunoMPMSeamTie` per tied FE node, re-pointed in place every step, as `LadrunoMPMPoint` is. Not user-creatable | §2.1 |
| S2 | Its ID is **every** DOF of the FE node, then ndm DOFs per kept grid node. Rows and columns of FE DOFs ≥ ndm, and of untied translational components, are exactly 0.0 | §2.2 |
| S3 | Weights: the engine's basis at x_FE = X + u_FE,n (committed, step start); under `gimp` and `linear` the multilinear hat; zero weights dropped; mass cutoff and the 232f renormalisation applied | §2.3 |
| S4 | **The tie carries an accumulated slip `s` across steps, in both enforcements.** g0 is re-captured every step (N-K3), so `g` is the step's increment of slip; the force is `K (s + g) + λ`. Without `s` a penalty tie would lose its force at every step start (§2.4) | §2.4–§2.7 |
| S5 | AL: λ is **carried** over steps and **never reset** at a support change; zeroed only at birth, `mpm reset` and `-remove`. Per-step Uzawa λ ← λ + K s at commit, so λ after a commit equals the converged tie force | §2.8 |
| S6 | `-k auto`: K = α · max over the kept support nodes a and components d of Σ_p K0^p_(a,d),(a,d), the particle elements' initial-stiffness diagonal summed per grid node, read once at the row's birth step, after the particle elements are re-pointed, then frozen for the row's life | §2.9 |
| S7 | Seam support and N-K4 refusals are computed before any grid node is retired or created, so a refused step changes nothing | §3, §4.3 |
| S8 | Pack version 8 appends the seam block (rows, and per tie K, s, λ); a pack ≤ 7 restores with no rows | §5 |
| S9 | Threading: `ladrunoThreadSafeUpdate` and `ladrunoThreadSafeForm` true; `ladrunoThreadSafeCommit` false (N-K8) | §7 |
| S10 | Max stencil nr = 198 (3D beam node, `bspline3`), below the uint16 / 255 fallback | §7 |

---

## 1. The command

### 1.1 Grammar

```
mpm seam <name> -nodes <tag…> [-dofs <d…>] [-k auto [-alpha <a>] | -k <K>] [-enforce penalty|al]
mpm seam <name> -nodes <tag…> -free
mpm seam <name> -remove
```

- **`<name>`**: a row name, unique in the host. A row is either a **tie row** (the first form) or
  a **free row** (`-free`).
- **`-nodes <tag…>`**: one or more Domain node tags, read until the next token that starts with
  `-`. Each becomes one tie element (tie row) or one opted-out node (free row).
- **`-dofs <d…>`**: the tied translational components, 1-based as in `fix` and `equalDOF`, each in
  1…ndm. Default: all of 1…ndm. An untied component is free (a smooth bilateral seam on that
  axis); its rows and columns are zero as a rotation's are (§2.2).
- **`-k auto [-alpha <a>]`** (default, α = 1e3) or **`-k <K>`**, K > 0 finite, in force/length.
- **`-enforce penalty|al`**, default `penalty`.
- The defaults are N-K1's: `-k auto -alpha 1e3 -enforce penalty`, as `LadrunoEmbeddedNode`'s.
- **`-remove`** (added, §10 item 5): deletes the row between `mpm analyze` calls. Its tie elements
  leave the Domain and are deleted; their s and λ are discarded; their tags are never reused. This
  is the only way to turn a `-free` row into a tie row after a stage (N13's deck: K0 with the pile
  `-free`, then `-remove` it and add the tie row).
- The command returns the number of nodes in the row (0 for `-remove`).

### 1.2 When it is accepted (N-K9)

At any time outside `mpm analyze` once `mpm grid` exists: before the first step, or between
`mpm analyze` calls, in any mode (a row in a mode-F host is stored and refused at its
`mpm analyze`, §4.2). A tie row added after steps is **born** at the first mode-A step that begins
after the command: its elements are created then, with s = λ = 0 and g0 captured at that step's
start (§2.4), so it is force-free at its first step whatever the FE node's and the soil's
displacement history. `mpm reset` keeps every row's definition, deletes its tie elements and
un-births it (s, λ zeroed, an auto K unresolved): it is born again at the next step. `wipe` and
`remove loadPattern` delete the rows with the host.

### 1.3 Refusals at the command

Each prints `WARNING mpm seam -- …` through `fail()` (`OPS.cpp:123-127`) and stores nothing.

| Condition | Message (after `WARNING mpm `) |
|---|---|
| malformed | `seam <name> -nodes <tag..> [-dofs <d..>] [-k auto [-alpha <a>] \| -k <K>] [-enforce penalty\|al] \| seam <name> -nodes <tag..> -free \| seam <name> -remove` |
| no `mpm grid` yet | `seam -- needs \`mpm grid\` first (the row is checked against the grid's ndm)` |
| a row of that name exists (not `-remove`) | `seam -- a row named '<name>' exists; \`mpm seam <name> -remove\` it first` |
| `-remove` of an unknown name | `seam -- no row named '<name>'` |
| `-remove` or a new row inside `mpm analyze` | `seam -- refused inside \`mpm analyze\`` |
| tag not a Domain node | `seam <name> -- node <t> is not in the Domain` |
| tag is the host's own node (grid or plate, `isGridNode`) | `seam <name> -- node <t> is an MPM grid node; a seam ties FE nodes to the grid` |
| coordinate count ≠ ndm | `seam <name> -- node <t> has <c> coordinates; the MPM grid has ndm = <ndm>` |
| ndf < ndm (as `EmbNode.cpp:183-188`) | `seam <name> -- node <t> has <ndf> DOFs, fewer than ndm = <ndm>` |
| a tag twice in the row, or in another row | `seam <name> -- node <t> is already in row '<other>'` |
| `-rot`, `-kr`, `-krAuto`, or a `-dofs` value > ndm (Q5) | `seam <name> -- rotation ties are not offered: the seam ties translations only and leaves beam rotations free (232n Q5); '<token>' refused` |
| a `-dofs` value < 1, repeated, or not an integer | `seam <name> -- -dofs takes distinct translational components 1..<ndm>` |
| `-k` not `auto` and not a positive finite number | `seam <name> -- -k needs \`auto\` or a positive finite stiffness` |
| `-alpha` without `-k auto`, or not positive finite | `seam <name> -- -alpha needs -k auto and a positive finite value` |
| `-enforce` other than `penalty` / `al` | `seam <name> -- -enforce penalty\|al` |
| `-free` with `-dofs`, `-k`, `-alpha` or `-enforce` | `seam <name> -- -free takes no -dofs, -k, -alpha or -enforce` |
| any other option (`-pressure`, `-absolute`, `-matN`, `-bipenalty`, …) | `seam <name> -- unknown option '<token>'` |
| a value that belongs to no option (WP-1435) | `seam -- argument(s) not understood: \`<token> …\`. Read: \`mpm seam …\`. Refused, nothing changed. <the malformed message>` |
| an empty text, in any place (WP-1435) | `seam <slot> -- the text is empty. Refused, nothing changed` |
| OpenSeesSP / MP | the existing parallel-build refusal (`OPS.cpp`, ADR 232 §5.1) |

---

## 2. The element `LadrunoMPMSeamTie`

### 2.1 Identity

- Class `LadrunoMPMSeamTie`, `ELE_TAG_LadrunoMPMSeamTie` = **33029** (provisional: the last fork
  element tag in `SRC/classTags.h` is `ELE_TAG_LadrunoAEMInterface3D` 33028), derived from
  `LadrunoUndampedElement` (Rayleigh factors refused, `getDamp` zero), source in
  `SRC/element/ladrunoMPMPoint/` beside the particle element. Not user-creatable: no parser row.
- The host creates one per node of a tie row at the row's birth step and re-points it every step.
  It holds an index `q` into the host's seam arrays; the truth (s, λ, K, the last converged
  t and g) lives in the host, as particle state lives in `Particles` (interface D1.2), so
  `mpm debug seam` and the pack read one place.
- It reuses `LadrunoEmbedded::assembleResistingForce` and `assembleTangent`
  (`Kernel.cpp:85`, `:97`) per tied component with `ndm = 1`, or in one call with D = K·I when the
  weights are the same for every component; both give the same numbers (D's off-diagonal zeros add
  0.0). `LadrunoEmbeddedNode` itself is not changed (Q1: "no refactor of 33006").

### 2.2 Nodes, ID and size (N-K1b, NeDo)

- External nodes: `[c, a_1 … a_M]`, c the FE node, a_k the kept support grid nodes of this step
  (§2.3) in the order the support routine yields them (tensor-product order, x fastest, then y,
  then z; for an unfolded support this is ascending lattice id).
- Element DOFs, in order: c's DOFs 0 … ndf_c − 1, then ndm DOFs per a_k.
  **nr = getNumDOF() = ndf_c + ndm·M**. P is nr long, K is nr × nr: the matrix is square over
  exactly the ID the handler builds from `getExternalNodes()`.
- Tied components T ⊆ {0 … ndm−1} (`-dofs`, default all). Every row and column of c's DOFs d ∉ T
  (so every rotation of a beam node, and any DOF ≥ ndm) and of a grid node's component d ∉ T is
  exactly 0.0, in K and in P. Beam rotations stay free (Q5); moment reaches the soil as force
  couples through the translational ties along a pile (`LadrunoEmbeddedNode_guide.md` §10.5).
- ndf_c ≥ ndm is checked at the command and again at every step (a node replaced by the user).
  Solid node ndf = ndm, 2D beam node ndf = 3, 3D beam node ndf = 6, a u-p node ndf = ndm + 1:
  all accepted; only the first ndm DOFs are coupled.

### 2.3 Weights (N-K2)

All at the FE node's **step-start position** x = X_c + u_c,n, X_c the node's coordinates and
u_c,n the first ndm components of its **committed** displacement.

1. **Admissibility.** x inside the closed real grid box on every axis,
   x0_d ≤ x_d ≤ x0_d + n_d h (the centre rule, `Core.h` `admissibleAxis`). Outside: the step is
   refused (§4.3).
2. **Raw weights.** Per axis d, 1D factors at r = x_d − X_i,d (X_i,d = x0_d + i h):
   - `linear` and `gimp`: the hat, S(r) = max(0, 1 − |r|/h). **Under `gimp` the FE node is a
     point** (l_p = 0): `gimpFactor` with l_p = 0 is this hat (its first and third branches are
     empty). Up to 2 nodes per axis.
   - `bspline2`: S = ¾ − ξ² for |ξ| < ½; ½(1.5 − |ξ|)² for ½ ≤ |ξ| < 1.5; 0 beyond (ξ = r/h).
     Up to 3 nodes per axis.
   - `bspline3`: S = ⅔ − ξ² + ½|ξ|³ for |ξ| < 1; (2 − |ξ|)³/6 for 1 ≤ |ξ| < 2; 0 beyond. Up to 4.

   The engine evaluates these with the particle routines (`axisSupport`, `Core.h`; for B-splines
   r is measured from the nearer face, which changes nothing beyond round-off). The tensor product
   S_a = Π_d S_d. **Every entry with S_a = 0.0 is dropped** (the tie uses no gradient, so a
   zero-weight node carries nothing; under `linear` the particle routine keeps such entries, the
   seam does not).
3. **Folding** (engine only; B-spline grid with a `fix` face in reach). The support is folded as a
   particle's (`foldedSupport`, `Core.h:551`): a ghost behind a fixed face maps to its image, and
   the per-component weight is S'_{a,d} = S_a + s_d S_ghost with s_d = −1 for a component that
   face fixes and +1 otherwise. Unfolded, S'_{a,d} = S_a for every d. Below, N_{a,d} is the
   per-component weight and N_a is used when they coincide.
4. **Kept nodes.** A support node is kept iff it is active by the mode-A rule:
   `imageCutoffMass(m_a) > c_m · max_p m_p` (`Implicit.cpp:813-822`; c_m = the mode-A cutoff,
   5e-2 by default, `mpm massCutoff`). An active node is always a Domain node of this step (some
   particle keeps it), so the seam never creates a node.
5. **Renormalisation** (the 232f rule, always applied, as `Implicit.cpp:840-851` applies it to
   every particle): Σ = Σ_{kept} W_a in support order (W_a the unsigned weight, = S_a unfolded),
   then N_{a,d} = S'_{a,d} / Σ for every kept a and d. Dropped nodes take no tie force. A seam
   node whose kept set is empty refuses the step (N-K4, §4.3).
6. Only `mpm emptyNodes renormalize` (the mode-A default) is admitted with a tie row (§4.2,
   §10 item 4).

### 2.4 The gap, and the state the tie carries (N-K3)

**Why the tie needs a state.** A grid node's committed displacement is zero at every step start
(P2G, `Implicit.cpp:1031`), so the gap can only be measured over the step: g0 is re-captured each
step (N-K3). The tie force, however, must not vanish with it. Take an FE node pushed into the soil
by a constant H: if the force were K g with g reset to 0 at each step start, every step would begin
with no tie force against H, and Newton would let the node slip by H/K relative to the soil in
every step, without bound. The particle stress is the precedent: the grid is reset, σ is carried.
So the tie carries the **accumulated slip** s (and, under AL, the multiplier λ), both committed,
both ndm-vectors in global axes.

Per tie, with trial nodal displacements read at the current Newton iterate:

- **Step-start capture** (at re-point, §3 step 7, all trial = committed):
  g0_d = u_c,d (the FE node's committed displacement; the grid side contributes Σ N_{a,d}·0 = 0).
- **Incremental gap**, d ∈ T:
  g_d = u_c,d − Σ_k N_{a_k,d} u_{a_k,d} − g0_d
  = Δu_c,d − Σ_k N_{a_k,d} Δu_{a_k,d} (the grid node's trial displacement is its increment).
- **Total slip** σ_d = s_d + g_d; **traction** t_d = K σ_d + λ_d (λ ≡ 0 under penalty).
- For d ∉ T: g_d = σ_d = t_d = 0.

s is the relative displacement of the FE node against the continuum point it is tied to,
accumulated step by step: it is `LadrunoEmbeddedNode`'s relative gap g − g0 (`EmbNode.cpp:720-727`)
rebuilt incrementally, because no grid node remembers a displacement.

### 2.5 Resisting force (OpenSees sign: P enters the unbalance as −P)

- P(c, d) = t_d for d ∈ T; 0 for every other DOF of c.
- P(a_k, d) = −N_{a_k,d} t_d for d ∈ T; 0 for d ∉ T.
- This is the kernel's P = Bᵀt with B = [ I | −N_1 I … −N_M I ] (`Kernel.cpp:85-95`).
  Unfolded, Σ_k N_{a_k} = 1, so the grid side carries −t exactly up to round-off: Σ of P over the
  element = 0 per component (N6).
- No inertia, no damping: `getResistingForceIncInertia` returns P; `getMass` and `getDamp` return
  nr × nr zeros.

### 2.6 Tangent

Per tied component d, with c_0 = 1 and c_k = −N_{a_k,d}: K_elem(p_d, q_d) = K c_p c_q, where p_d
is the element DOF of node p's component d. Every cross-component entry, and every row and column
of an untied DOF, is 0.0. It is state-independent within a step, so
`getInitialStiff() = getTangentStiff()` (the kernel's `assembleTangent`, `Kernel.cpp:97-112`, with
D = K·I). Symmetric, positive semi-definite, rank |T|.

### 2.7 Commit (an accepted step only; never fails, W11)

With g from the converged trial state:

1. t_conv = K(s + g) + λ (kept for `mpm debug seam`, §6), g_conv = g.
2. s ← s + g.
3. AL only: λ ← λ + K s (the new s). Hence **λ after a commit equals t_conv**: under per-step
   Uzawa, λ is the converged tie force carried into the next step (N-K3's phrase).
4. `Element::commitState()`.

`revertToLastCommit` changes nothing (s and λ change only at commit), so a cut and retried step
re-arms from the same state. `revertToStart` zeroes s and λ.

Penalty: t = K s at the end of a step, the slip being the O(1/K) penalty error. AL: at the next
step start the force jumps to λ + K s (the Uzawa kick), and Newton slides the node back until the
total slip vanishes: under a held load s → 0 over steps and λ → the exact tie force, as
`LadrunoEmbeddedNode`'s AL does (`EmbNode.cpp:659-669`).

### 2.8 AL: carried, never reset at a support change (the Round-1 pick)

λ and s are carried over every step and **not reset when the support changes**. They are zeroed
only at birth (N-K9), `mpm reset` and `-remove`. Why:

- **The force belongs to the FE node's material point, not to grid nodes.** In mode A the
  support changes by tag at every node-set change and by weight at every step the node moves; the
  weights only say how the carried force is spread over this step's grid. §2.5 spreads it with
  the new weights, and equilibrium holds by the partition of unity.
- **A reset is a load drop.** Resetting λ (or s) at a cell crossing releases the transmitted
  force in one step: an impulse of size |t| on both bodies, whose timing is set by the cell layout,
  so the answer would depend on where the grid lines fall. N7's premise (stress and gap stay quiet
  while FE nodes change cells) would fail as soon as the seam carries load.
- **It is what the particle does.** σ, F and the strain feed cross cells unchanged; the grid is
  scratch. The tie's state is the seam analogue of the particle's stress.

Known limit, stated in the guide: s and λ are global vectors and are **not co-rotated** with the
continuum spin. Under a large rigid rotation of a loaded seam the carried force keeps its spatial
direction (error O(rotation · |t|)). `LadrunoEmbeddedNode`'s isotropic λ has the same property
("NO directional re-projection", `LadrunoEmbeddedNode.h`, ES-3).

### 2.9 `-k auto` on a grid whose nodes churn

`LadrunoEmbeddedNode` reads K_u = α · max_i |K_host(i,i)| from its host element's
`getInitialStiff()` once (`EmbNode.cpp:264-292`, "Lazy (first assembly)"). On the grid there is no
host element and the grid nodes are recreated; the seam therefore reads:

- **which diagonal:** for each kept support node a_k of the tie, and each tied component d,
  D_{a,d} = Σ_p |K0^p((a,d),(a,d))| over the particle elements p whose connectivity this step
  contains a, where K0^p is `LadrunoMPMPoint::getInitialStiff()` (`Point.cpp:1140`), which for a
  single-phase particle is V_p B_aᵀ c₀ B_a with the committed volume V_p, the step-start
  renormalised gradients and the material's initial tangent pushed by the committed rotation, and
  **no** geometric term (σ = 0 in its initial branch, `Point.cpp:831-838`). Plus the F-bar and
  per-component terms when those paths are on. The tie's scale is
  K = α · max_{k, d∈T} D_{a_k,d}: the **assembled** grid-node diagonal the tie acts against.
- **when:** once per tie, at the row's birth step, after every particle element has been
  re-pointed (§3 step 6), before the solve. Then **frozen** for the row's life (packed, §5). A K
  that changed with the support would change t = K s with no motion; a frozen K keeps the carried
  force exact.
- **scale against `LadrunoEmbeddedNode`:** the assembled nodal diagonal is about 2^ndm times one
  host element's diagonal at matched resolution, so the same α gives a tie that much stiffer than
  the pure-FE reference's (§10 item 7). α's default stays 1e3 (N-K1).
- D_max ≤ 0 (impossible with an admitted material) aborts the step (−2 path, §3) with
  `seam '<name>' node <t>: -k auto read a zero stiffness scale at step <k>`.

### 2.10 Element states and re-pointing

States as the particle element's (interface D1.2): **ARMED** (re-pointed this step), **COMMITTED**,
**RESTORED**, **ORPHAN** (host gone; every call returns −1 or zeros).

- `repoint(tags, N, g0)` from the host, serial, in §3 step 7: refetch each `Node*` with
  `theDomain->getNode(tag)` (null = host bug, loud), resize the element's own P, K, M, scratch to
  nr, store N and g0, set ARMED. All allocation happens here, never in a form call.
- `update()`: ARMED or RESTORED → 0; COMMITTED → −1 without printing (the particle elements print
  the existing "a step not prepared by `mpm analyze`" message, so a plain `analyze` fails loudly
  once). No output from `update()` (§7).
- `commitState()`: §2.7, then COMMITTED.
- Elements are added to the Domain at the row's birth step, in row order then node order. The
  Domain stores elements by tag (`MapOfTaggedObjects`, `Domain.cpp:146`), so the handler visits them,
  and the threaded scatter adds their entries, in **tag order**, not add order. In the birth epoch the
  seam tags lie above every particle tag. After a `teardownModeA` moves `eleBase` past them, the
  order is: old ties, then particles, then new ties. That order is deterministic, and N10's bit-for-bit claim
  rests on the restored tags (`seamEleNext` and `eleBase` are packed, §5). Tags come from a host counter that only increases, starting at
  max(eleBase + N, largest element tag + 1) at the first seam element; `teardownModeA` moves
  `eleBase` past it, so no tag is reused (W5).

### 2.11 Floating-point order (C0-style matching at rel 1e-12)

Raw weights as the engine's 1D factors and tensor product (x factor × y factor × z factor);
Σ accumulated in support order; N = S'/Σ. The gap per component: start from u_c,d, subtract
N_{a_k,d} u_{a_k,d} for k = 1…M in order, then subtract g0_d (the kernel's `computeGap` order,
`Kernel.cpp:73-83`, then `EmbNode.cpp:725-726`'s g0 subtraction). σ = s + g; t = K·σ + λ. Commit:
s = s + g, then λ = λ + K·s.

---

## 3. One mode-A step with seam rows

Inside `prepareStep` (`Implicit.cpp:772`) and the driver loop (`Implicit.cpp:1434-1540`). New
items are **bold**; the rest is the shipped order.

1. Particle supports at the committed x_p; nodal masses; cutoff; the `keep` / `want` sets
   (`Implicit.cpp:786-862`).
2. **Seam supports**: for every tie row in creation order and every node in row order, §2.3 at
   x_c = X_c + u_c,n.
3. **N-K4 checks** (§4.3), in this order: a seam node no longer in the Domain or with ndf < ndm;
   a seam node outside the grid; an empty kept support; an untied FE node inside the particles; a
   non-host element on a live grid node. Any failure returns −1: "step refused, nothing changed",
   because no node has been retired yet (the driver prints
   `ERROR mpm analyze -- <msg>; step refused, nothing changed`, `Implicit.cpp:1460`, and ends the
   call; particles and FE keep the last accepted step; the run is **not** aborted).
4. Grid-condition spec; node diff (retire, then create) (`Implicit.cpp:863-967`).
5. P2G onto grid nodes; their committed disp set to 0 (`Implicit.cpp:969-1035`). **FE nodes are
   not touched**: their committed disp, vel and accel persist, and the integrators re-read them in
   `domainChanged()` (ADR §5.3; W1).
6. Particle elements created or re-pointed and added (`Implicit.cpp:1037-1115`).
7. **Seam elements re-pointed** to this step's kept support with g0 = u_c,n; a row born this step
   gets its elements created (s = λ = 0), its auto K resolved (§2.9), and its elements added to the
   Domain. A seam connectivity change counts in `connChanged` (so `mpm debug reseed skip` never
   skips a step whose seam support moved).
8. Host SPs rebuilt (`Implicit.cpp:1117-1133`).
9. `Domain::domainChange()` from C++, unconditionally (`Implicit.cpp:1136-1140`).
10. The solve: `analyzeStep(h)` (transient) or `analyze(1, false)` (quasi-static). Its
    `domainChanged()` builds an `FE_Element` per seam element and renumbers persistent FE DOFs
    beside this step's grid DOFs; Newton calls §2.5 and §2.6.
11. `Domain::commit`: particle commits (G2P batched at the N-th, interface D1.9) and **seam commits
    (§2.7)**, in Domain element order, which is tag order (§2.10). The two are independent: G2P moves particles, not nodal
    trial displacements, and §2.7 reads g0 stored at re-point, never a committed nodal value, so
    the node-versus-element commit order inside `Domain::commit` does not matter.
12. **The seam record for `mpm debug seam`** (§6), after the step is accepted, beside
    `updateCondForces()` (`Implicit.cpp:1526`).

A failed attempt (before commit) reverts the Domain (`analyzeStep`'s own revert); s and λ are
untouched; the retry re-runs 1–12 from the unchanged state.

---

## 4. The refusal change (N-K4, N-K5) and what stays refused

### 4.1 Definitions

- **FE node**: a Domain node that is not the host's (`isGridNode` false: neither a live grid node
  nor a plate node).
- **Free FE node**: an FE node with at least one DOF carrying no SP_Constraint in the Domain or in
  any load pattern: `domainHasFreeDOF`'s definition (`Pattern.cpp:1116-1141`).
- **Inside the particles** (the literal reading of N-K4, §10 item 3): x = X + u_n (committed,
  first ndm components) lies in the real grid box, and the cell containing it (`Grid::cellOf` per
  axis, the engine's clamped floor) holds particle centres whose summed mass exceeds
  c_m · max_p m_p (c_m the mode-A cutoff, 5e-2 by default).

### 4.2 At `mpm analyze` (once per call, before any step; `ERROR mpm analyze -- …`, nothing changed)

| Mode / path | Condition | Message after `ERROR mpm analyze -- ` |
|---|---|---|
| mode F (`Pattern.cpp:1208-1213`) | a free FE DOF | **unchanged**: `the Domain has a free FE DOF (…). v1 has no FE-MPM seam: an explicit MPM run with free FE DOFs is refused (ADR 232 §5.2, D2). Fix every FE DOF or remove the FE model.` |
| mode F, after the check above | any seam row (tie or free) | `` `mpm seam` is mode A only: mode F has no FE-MPM seam (ADR 232 §9 phase 8, 232n wall 1); row '<name>' `` |
| matrix-free (`Pattern.cpp:1658-1663`) | a free FE DOF | **unchanged**: `matrixFree implicit mode has no FE-MPM seam (free FE DOF: …); use default direct mode A for coupled FE-MPM.` |
| matrix-free, after the check above | any seam row | `matrixFree implicit mode has no FE-MPM seam (seam row '<name>'); use default direct mode A for coupled FE-MPM.` |
| mode A | — | the free-FE-DOF refusal (`Implicit.cpp:537-541`) is **removed**; N-K4 runs per step instead (§4.3) |
| mode A | a tie row and a two-phase body (wall 4) | `a seam row ('<name>') with a two-phase body is refused: the seam has no pore-pressure tie (232n wall 4; ADR 23's UP is experimental)` |
| mode A | any seam row and `mpm tie` (#1669, §17) | `` `mpm tie` is refused with `mpm seam`: the seam does not look for particles across a tied side `` |
| mode A | a tie row and `mpm emptyNodes exclude\|ghost` | `a seam row ('<name>') needs \`mpm emptyNodes renormalize\` (the mode-A default): the tie's weights follow the 232f rule` |
| mode A quasi-static | DisplacementControl on a grid node | `DisplacementControl on grid node <t> is refused: never on a grid node (ADR 232 §5.3); drive an FE node` |
| mode A quasi-static | DisplacementControl and a gridvel that moves (a non-zero prescribed component, `start`, `track`, `translate`, `profile` or `affine`) | `DisplacementControl with gridvel '<name>' is refused: under DisplacementControl the Domain time is the solved load factor, so a velocity-prescribed grid condition has no Δt` |
| mode A | everything else in `admitAnalysis` | unchanged (ground motions, LadrunoHHT, LadrunoGeneralizedAlpha, arc-length, `mpm wall`, `mpm contact`, `mpm damping local`, `betaK0`/`betaKc`, …) |

**What is newly admitted in mode A (N-K5).** Free FE DOFs, subject to §4.3. User `Plain` patterns
on FE nodes: their series read the Domain time the driver advances (transient: time;
`LoadControl`: the pseudo-time, Δλ = Δt). `DisplacementControl` on an FE node DOF (quasi-static):
DisplacementControl reads its node only by a private member (`DisplacementControl.h:102`), so the
host needs an inline getter `ladrunoGetNode()` (a vanilla row, `// Ladruno` marker). Under it the
driver rule is (§10 item 2): it runs exactly `nSteps` steps of the user's own increment (dt must be
> 0 and is otherwise unused; no `setDeltaLambda`); the Domain time after each step is the solved
λ, OpenSees' convention, so the host pattern's series is read at λ, and a gravity stage before it
should end with `loadConst` (the host honours it, `Pattern.cpp:436`); a step that fails before
commit is **not** cut (DisplacementControl has no setter): the call ends with the particles at the
last accepted step, not aborted, and the user re-issues the integrator with a smaller increment.

### 4.3 At a step (N-K4; §3 step 3; `ERROR mpm analyze -- <msg>; step refused, nothing changed`)

`<k>` is the step's 1-based index in the epoch (`epochSteps + 1`); positions print with 17
significant digits.

| # | Condition | `<msg>` |
|---|---|---|
| a | a seam node left the Domain, or now has ndf < ndm | `seam '<name>' node <t> is no longer a node with at least ndm DOFs at step <k>` |
| b | a seam node outside the real grid box | `seam '<name>' node <t> lies outside the grid at step <k> (x = (…))` |
| c | a seam node's kept support is empty | `seam '<name>' node <t> has no grid node with mass above the cutoff in its support at step <k> (x = (…)): the tie cannot be formed (232n N-K4)` |
| d | a free FE node inside the particles (§4.1), in no tie row and no free row | `FE node <t> (dof <d> free) lies inside the particles at step <k> (x = (…)) and is in no seam row: an untied FE node would pass through the soil. Tie it with \`mpm seam <name> -nodes …\`, or opt it out with \`mpm seam <name> -nodes … -free\` (232n N-K4)` |
| e | an element the host did not create has a live grid node among its nodes | `element <e> (<class type>) is connected to MPM grid node <t> at step <k>: grid nodes belong to the MPM host and are re-created every step (232n N-K4)` |

Each refusal adds 1 to the epoch's refusal count (§6). With no seam row and no free FE DOF none of
a–d can fire and e is a read-only walk, so N1's runs are unchanged bit for bit. Fully fixed FE
nodes are exempt from d on purpose: phase 1 already admits them anywhere, and refusing them would
turn existing decks red (N1).

**Proposed addition (§10 item 6), not in N-K4:** extend e to any user SP_Constraint, MP_Constraint
or nodal load that names a live grid node (a user can read the tags from `mpm info gridNodeTags`;
the node is retired later and removal cleans nothing, W5).

### 4.4 What stays refused (the brief's walls; N9 checks each)

1. Mode F with a free FE DOF (message unchanged) or a seam row (§4.2).
2. The WP-298 matrix-free driver with a free FE DOF (message unchanged) or a seam row (§4.2),
   including after a restore that switched solver (§5.3).
3. Contact, separation or slip at the seam: a tie is bonded; `mpm wall` and `mpm contact` stay
   refused in mode A (`Implicit.cpp:474-484`).
4. A two-phase body with a tie row (§4.2).
5. Rotation ties: refused at the command (§1.3).
6. The FE → MPM handoff: no command exists.
7. Ground motions, arc-length, LadrunoHHT, LadrunoGeneralizedAlpha, OpenSeesSP / MP: unchanged.
8. No physical-pile claim: documentation only.
9. Tied sides, `mpm tie`, with any seam row (§17).

---

## 5. Restart: pack version 8 (N-K7)

### 5.1 The version

`MPM_PACK_VERSION` is 7 on the base (`Implicit.cpp:1619`); 232n writes **8**. If `ladruno` has
moved past 7 when the C++ starts, 232n writes that version + 1 and this section's "8" means it
(N-K7).

### 5.2 What version 8 appends (after the version-7 block, `Implicit.cpp:1770-1789`)

```
if (ver >= 8):
  put(nRows)
  for each row, in creation order:
    puts(name); put(kind)                         # 0 tie, 1 free
    put(nNodes); for each node: put(feTag)
    put(tiedMask)                                 # bit d set: component d tied
    put(kAuto); put(alpha); put(kUser); put(enforce)   # enforce 0 penalty, 1 al
    put(born)                                     # 0 / 1
    if kind == 0 and born:
      for each node: put(eleTag); put(K); put(kResolved)
                     put(s[0]); put(s[1]); put(s[2])
                     put(lam[0]); put(lam[1]); put(lam[2])
                     put(tConv[0..2]); put(gConv[0..2])
  put(seamEleNext); put(nSeamRefusals)
```

s is packed under **both** enforcements (S4: a penalty tie carries its force in s; §10 item 1).
The seam element's own `sendSelf` carries tag, host tag, its index q, ndm, ndf_c and its
connectivity, so `Domain::recvSelf`'s rebuild recreates it through the broker
(`FEM_ObjectBrokerAllClasses.cpp` `getNewElement` ← `ELE_TAG_LadrunoMPMSeamTie`, a vanilla row).
A restored element is RESTORED; the host re-links it at the next `mpm analyze` (tag, class and
host tag and q checked, as `relinkElements` does for particles, `Implicit.cpp:637-672`) and refuses
a missing or foreign one with `restore: seam element <e> is missing or not this host's`.

### 5.3 Older packs, version requests, the matrix-free pack

- **A pack ≤ 7 restores with no seam rows.** The rows are cleared on every restore before the
  version branch (as the contact rows are, `Implicit.cpp:1960-1964`), so a restore without `wipe`
  never keeps the live host's rows. No build before 232n could have put a seam element in a saved
  Domain.
- `mpm debug packVersion <v>` with v < 8 while any row exists: refused,
  `WARNING mpm debug packVersion <v> -- refused with seam rows: the restart pack needs version 8 (the seam rows)`;
  `packState` reached with a lower requested version and rows: writes 8 with
  `WARNING mpm restart pack -- version <v> was requested, but seam rows need version 8: writing version 8`
  (the shipped pattern, `Implicit.cpp:1648-1678`).
- **A matrix-free pack into a seam host** (NeDo; WP-303 lets a restore switch solver): the restore
  replaces the host's state with the pack's, so after a v7 matrix-free pack the host has no rows
  and `useMatrixFree` set. Whatever is added afterwards — a `mpm seam` row, or a free FE DOF in the
  restored Domain — is refused at the next `mpm analyze` by §4.2's matrix-free rows, before any
  step: never run. A v8 pack with both `useMatrixFree` and rows (possible by commands, never by a
  run) restores and is refused the same way.
- Mode F packs carry rows too (they are inert there and refused at `mpm analyze`).

---

## 6. `mpm debug seam` (N-K6)

### 6.1 The tally: `mpm debug seam`

19 doubles, describing the **last accepted step** (zeros before the first), full precision
through the double-query path (`OPS.cpp` `ladrunoMPMDoubleQuery`):

| idx | value |
|---|---|
| 0 | the epoch step it describes (`epochSteps` at the record) |
| 1 | tie rows |
| 2 | active ties (tied FE nodes) |
| 3 | FE nodes in free rows |
| 4 | of those, how many are inside the particles (§4.1) at that step (the opt-outs that mattered) |
| 5 | N-K4 refusals in this epoch (cumulative; §4.3) |
| 6–8 | Σ_ties t_conv, the force on the FE side (x, y, z; z = 0 in 2D) |
| 9–11 | Σ_ties Σ_k (−N_{a_k,d} t_conv,d), the force on the grid side |
| 12 | max_ties ‖g_conv‖₂, the step's slip increment |
| 13 | RMS_ties ‖g_conv‖₂ = sqrt(Σ ‖g‖² / n_ties) |
| 14 | max_ties ‖s‖₂, the accumulated slip after commit |
| 15 | RMS_ties ‖s‖₂ |
| 16 | tie energy Σ_ties ½ K ‖s‖² (the penalty spring's; under AL it tends to 0 as s does) |
| 17 | max_ties ‖λ‖₂ after commit (0 under penalty) |
| 18 | ties whose kept node set changed at that step (cell crossings) |

N6 reads 6–11 (their sum is zero to round-off when no support is folded; a folded support sends
part of a fixed component's force to the symmetry plane, so 9–11 then differ from −(6–8) by the
mirror's share, §10 Q4). N7 reads 12–15; N13 reads 6–8 at the row's first step.

### 6.2 Per tie: `mpm debug seam ties`

Per tie, in row then node order: `feTag, eleTag, ndf_c, M, K, s(3), λ(3), g_conv(3), t_conv(3)`,
then M records `gridTag, latticeId, N_{a,1} … N_{a,ndm}`. latticeId is the engine index
(ghost = 1): id = (i+1) + (n_x+3)((j+1) + (n_y+3)(k+1)), `Core.h:218-224`.

### 6.3 The N0 hook: `mpm debug seamCheck <scale>`

As `mpm debug tangentCheck` (`Implicit.cpp:1146-1185`): the step is armed with no analysis
(`prepareStep(0.0)`, which may birth a row: born at the committed state, it is the same row the next
step would birth), then for each tie in row and node order the FE node's trial displacement is set
to committed + δ and each kept grid node's to δ, δ_j = scale · sin(1.7 j + 0.3) over the element's
DOFs j = 0 … nr−1 (rotations included: the tie must ignore them), and the element's P and K are
read. Out, per tie: `feTag, ndf_c, M, latticeId × M, N (M × ndm, node-major), g0 (ndm), K, s (ndm),
λ (ndm), P (nr), Kmat (nr × nr, row-major)`. Every trial displacement is put back; nothing is
committed. The oracle recomputes P and Kmat from the same inputs (§2) to rel 1e-12.

---

## 7. NeDo's obligations

- **Maximum stencil.** nr = ndf_c + ndm·M with M ≤ (nodes per axis)^ndm and folding only merging
  nodes:

  | basis | M max 2D / 3D | nr max: solid node 2D / 3D | nr max: beam node 2D (ndf 3) / 3D (ndf 6) |
  |---|---|---|---|
  | `linear`, `gimp` (point) | 4 / 8 | 10 / 27 | 11 / 30 |
  | `bspline2` | 9 / 27 | 20 / 84 | 21 / 87 |
  | `bspline3` | 16 / 64 | 34 / 195 | 35 / **198** |

  **nr ≤ 198 < 255**: the WP-260f3 bucket plan's uint16 slot offsets always apply and the plain
  `addA` fallback is never taken. (A u-p FE node, ndf = ndm + 1 = 4 in 3D, gives at most 196.)
- **The ID.** Every DOF of the FE node, rotations included, then ndm per kept grid node
  (`getNumDOF() = ndf_c + ndm·M`); P is nr, K is nr × nr; rotational and untied rows and columns
  are exactly 0.0 (§2.2). The matrix is square over exactly the ID the element returns.
- **Threading.** The seam answers `ladrunoThreadSafeUpdate()` **true**, `ladrunoThreadSafeForm()`
  **true** and `ladrunoThreadSafeCommit()` **false** (N-K8; the base default would follow the form
  answer, `Element.h:160`, so it is overridden). `ladrunoThreadSafeReaction()` keeps its default
  (= the form answer): the seam does not override `addResistingForceToNodalReaction`. Against
  `Element.h`'s contract: (1) no shared scratch on `update`, `getTangentStiff`,
  `getInitialStiff`, `getMass`, `getDamp`, `getResistingForce(IncInertia)`: per-instance buffers
  sized in `repoint` (the base's `zeroDamp` is per-instance too); (2) it reads node trial
  displacements and writes no node; (3) it holds no material; (4) no `opserr` on those paths:
  `update()` returns −1 silently in COMMITTED (§2.10), K is resolved in the serial host phase;
  (5) nothing throws. So the seam neither serialises `Domain::update` (which "falls back to the
  serial loop … if ANY element in the domain answers false", `Element.h:113-115`) nor the tangent
  loop. A seam deck's threading is still bounded by the user's FE elements' own answers.
- **Base.** The branch's base `4adddfa3d` contains WP-305 (`eb972efdf` is an ancestor of
  `76236b922`, checked), so a tied FE node with nodal mass under `Penalty` / `Lagrange` transient
  has its graph slots. Every gate binary is built from this branch.
- **Structural zeros cost fill (NeDo).** The zero rotational and untied rows and columns still create
  graph slots. A 3D beam node under `bspline3` has about 3 × 192 × 2 ≈ 1,150 zero-valued off-diagonal
  slots per tie, coupling beam rotations to soil DOFs in the PARDISO / MUMPS pattern. This is
  correct, because OpenSees cannot omit a node's DOFs from an element ID. Extra nnz in N12's timing
  is expected and is not a bug. If a large pile deck ever shows ordering or factor growth, the fix
  is for the solver to drop all-zero element blocks, not a change to the ID.
- **The `-k auto` read has no side effect (NeDo).** §2.9's `getInitialStiff()` call on the birth
  step reads only the particle elements whose connectivity contains a kept support node of the new
  row, and it leaves no cached state that the solve's own `getInitialStiff` / `getTangentStiff`
  would then reuse stale (`Point.cpp:1140` against the initial branch at `:831-838`). 232n-C
  shows both in Round 2.
- The scatter plan and the PARDISO pattern are rebuilt every step in mode A; persistent FE DOFs
  are numbered beside fresh grid DOFs by the same `domainChanged()` (§3 step 10). Nothing new.

---

## 8. Worked examples (for the oracle)

Common to A–E: 2D, grid origin (0, 0), h = 1, n = (3, 3) cells (a 3 × 3-cell grid), lattice id
id = (i+1) + 6(j+1). FE node c = 100 at X = (1.25, 1.5), committed u_c = (0, 0) (first step, so
g0 = 0). Under `linear` or `gimp` (a point) the weights are equal; the FE node's support is 2 × 2,
not 3 × 3: a point has at most 2 nodes per axis under these bases (§10 Q2). K = 1000 (`-k 1000`).

Weights: S_x = (0.75, 0.25) at i = (1, 2); S_y = (0.5, 0.5) at j = (1, 2). Support order and
weights:

| k | node (i, j) | id | S |
|---|---|---|---|
| 1 | (1, 1) | 14 | 0.375 |
| 2 | (2, 1) | 15 | 0.125 |
| 3 | (1, 2) | 20 | 0.375 |
| 4 | (2, 2) | 21 | 0.125 |

Trial: u_c = (0.01, −0.02); u_14 = (0.004, 0), u_15 = (0.008, −0.004), u_20 = (0, −0.012),
u_21 = (0.004, −0.016).

### A. Linear, every node kept, penalty, s = λ = 0

Σ = 1, so N = S. Σ_k N u_k = (0.003, −0.007). g = (0.007, −0.013); t = K g = (7, −13).
nr = 2 + 4·2 = 10. Element DOFs: c (0, 1), 14 (2, 3), 15 (4, 5), 20 (6, 7), 21 (8, 9).

P = [7, −13, −2.625, 4.875, −0.875, 1.625, −2.625, 4.875, −0.875, 1.625]; Σ over the grid = (−7, 13).

K_elem(2p+d, 2q+d) = 1000 c_p c_q with c = (1, −0.375, −0.125, −0.375, −0.125), d = 0, 1; every
other entry 0. Per component, in node order [c, 14, 15, 20, 21]:

```
[ 1000     -375    -125     -375    -125   ]
[ -375   140.625  46.875  140.625  46.875  ]
[ -125    46.875  15.625   46.875  15.625  ]
[ -375   140.625  46.875  140.625  46.875  ]
[ -125    46.875  15.625   46.875  15.625  ]
```

Harness layout: one particle at each of the 9 cell centres (equal mass), so every node in reach is
active.

### B. The same node, with node 21 dropped

Harness layout: particles only at the centres of cells (0, 0), (1, 0) and (0, 1). Node 21 = (2, 2)
belongs to cells (1, 1), (2, 1), (1, 2), (2, 2), none holding a particle: mass 0, dropped. Nodes 14,
15, 20 each get mass ≥ 0.25 m_p > 5e-2 m_p: kept.

Σ = 0.375 + 0.125 + 0.375 = 0.875, so N = (3/7, 1/7, 3/7) for (14, 15, 20).
Σ_k N u_k = (0.02/7, −0.04/7). g = (0.05/7, −0.10/7) = (0.0071428571428571, −0.0142857142857143);
t = (50/7, −100/7) = (7.142857142857143, −14.285714285714286). nr = 2 + 3·2 = 8.

P = [50/7, −100/7, −150/49, 300/49, −50/49, 100/49, −150/49, 300/49]; the grid side sums to −t.
Per component, c = (1, −3/7, −1/7, −3/7): K(c, c) = 1000; K(c, 14) = −3000/7; K(c, 15) = −1000/7;
K(14, 14) = K(14, 20) = K(20, 20) = 9000/49 = 183.67346938775510; K(14, 15) = K(15, 20) =
3000/49 = 61.224489795918367; K(15, 15) = 1000/49 = 20.408163265306122.

### C. A 2D beam node (ndf 3), as A

u_c = (0.01, −0.02, 0.3) (0.3 rad of rotation, which the tie ignores). nr = 3 + 4·2 = 11.
Element DOFs: c (0, 1, 2), 14 (3, 4), 15 (5, 6), 20 (7, 8), 21 (9, 10).

P = [7, −13, **0**, −2.625, 4.875, −0.875, 1.625, −2.625, 4.875, −0.875, 1.625].
K is A's matrix with DOF 2 inserted: row 2 and column 2 are exactly 0.0; e.g. K(0, 0) = K(1, 1) =
1000, K(0, 3) = K(1, 4) = −375, K(3, 3) = 140.625, K(0, 1) = 0. A 3D beam node (ndf 6) is the same
with rows and columns 3, 4, 5 zero; `-dofs 2` in A would zero every x row and column as well.

### D. A, with a carried state, then the commit

Before the step: s = (0.001, 0), λ = (1, 2), same trial. σ = s + g = (0.008, −0.013).
- **AL:** t = 1000σ + λ = (9, −11); P = [9, −11, −3.375, 4.125, −1.125, 1.375, −3.375, 4.125,
  −1.125, 1.375]. K unchanged from A. Commit: s ← (0.008, −0.013); λ ← λ + K s = (9, −11) = t_conv.
- **Penalty** (λ ≡ 0, same s): t = (8, −13); commit s ← (0.008, −0.013).

### E. The next step after a cell crossing (carried force, new weights)

After D (AL), the FE node's committed displacement is u_c,n = (1.0, 0): x = (2.25, 1.5). New
support: S_x = (0.75, 0.25) at i = (2, 3), S_y as before: ids 15, 16, 21, 22 with
(0.375, 0.125, 0.375, 0.125); g0 = (1.0, 0). At zero increment (all grid trial 0, u_c = g0),
g = 0, so the step opens with t = λ + K s = (9, −11) + (8, −13) = (17, −24) under AL (the Uzawa
kick), or t = K s = (8, −13) under penalty, spread as −N t over the new nodes. Mutant `SEAMNOG0`
(g0 not re-captured) would instead read g = (1.0, 0) here and add 1000 to t_x.

### F. `-k auto` on A's harness

ElasticIsotropic plane strain, E = 1000, ν = 0.25 (λ_L = μ = 400; c₁₁ = 1200, c₃₃ = 400),
V_p = 1, R = I. A particle at a cell centre has |∂S/∂x| = |∂S/∂y| = 0.5 at each of its corners, so
its K0 diagonal at a corner is V(c₁₁·0.25 + c₃₃·0.25) = 400 in x and in y. With the 9 particles of
A: node 14 = (1, 1) is a corner of 4 occupied cells, D = 1600; so are 15, 20, 21. K = 1e3 · 1600 =
1.6e6. With B's 3 particles: D_14 = 1200 (cells (0,0), (1,0), (0,1)), D_15 = D_20 = 400, so
K = 1.2e6.

### G. `bspline2` weights (3 × 3 support; no `fix` face; for the oracle's weights)

n = (4, 4), x = (2.25, 2.0): S_x = (0.03125, 0.6875, 0.28125) at i = (1, 2, 3);
S_y = (0.125, 0.75, 0.125) at j = (1, 2, 3); the 9 products in x-fastest order:
0.00390625, 0.0859375, 0.03515625, 0.0234375, 0.515625, 0.2109375, 0.00390625, 0.0859375,
0.03515625 (Σ = 1). Dropping node (3, 3) gives Σ = 247/256 and N = 256 S / 247 for the other eight.

---

## 9. Gate rows → observables

| Row | Observable ← command |
|---|---|
| N0 (i), (i-b) | P, Kmat, weights ← `mpm debug seamCheck <scale>`; §8 A–C, G by hand |
| N0 (ii) | three Newton steps of the bar ← `mpm analyze 1 dt` × 3; FE node disp ← `nodeDisp`; tie force ← `mpm debug seam` 6–11, `ties` |
| N1 | the MPM suite and T10 unchanged (no row, no free FE DOF) |
| N2–N5c′, N8 | `nodeDisp`, `eleResponse` on the FE elements (stock; persistent, W4 does not apply), `mpm particleData sig`, `mpm condForce` |
| N6 | `mpm debug seam` 6–11 every step; reactions ← `reactions` + `nodeReaction` |
| N7 | `mpm debug seam` 12–15, 18; `mpm particleData sig` |
| N9 | each message of §1.3, §4.2, §4.3, §5.3; `-free` count ← `mpm debug seam` 3–4 |
| N10 | `database File`, `save`, `wipe`, rebuild, `restore`, continue; `mpm debug seam ties` and FE `nodeDisp` bit for bit |
| N11 | `SEAMNOG0` (g0 = 0 at re-point), `SEAMONESIDE` (grid-side P zeroed), `SEAMRAWS` (N = S', no renormalisation), `SEAMBORNREF` (s = u_c,n at birth instead of 0): new codes in the MPM family after `MUT_R_SILENT` 12 (`Core.h:98`) |
| N13 | `mpm debug seam` 6–8 at the row's first step against the soil weight |

---

## 10. Where this file reads an N-K item narrowly or adds to it, and the open questions

**Objections and readings (for the orchestrator's ruling; none applied silently):**

1. **N-K3 and N-K7: the tie must carry its slip in both enforcements.** With g0 re-captured every
   step, a force K·g alone resets to zero at each step start, so a penalty tie under a held load
   slips by t/K per step without bound (§2.4). This file carries s (the accumulated slip) under
   penalty and AL, and packs it in both (N-K7 names only λ). It does not change N-K3's gap; it adds
   the state the gap feeds. `SEAMNOG0` and `SEAMBORNREF` keep their meaning.
2. **N-K5, DisplacementControl.** The driver runs n steps of the user's increment, does not
   override it, does not cut a failed step, reads the host series at the solved λ, and refuses a
   moving gridvel with it (§4.2). Alternative: a vanilla `ladrunoSetIncrement` on
   DisplacementControl, so a failed step is cut as LoadControl's is. Recommendation: the no-cut
   rule for 232n (N8 can pick a small increment); rule on it.
3. **N-K4, "inside the particles"** is read literally: the FE node's cell holds particle mass above
   the cutoff (§4.1), not "its support reaches an active node" (which under `bspline3` would refuse
   a column node up to 2h above the soil). Fully fixed FE nodes are exempt, for N1.
4. **N-K2's renormalisation** is the only admitted empty-support treatment: a tie row with
   `mpm emptyNodes exclude|ghost` is refused (§4.2). Those modes are M0b diagnostics.
5. **N-K1, an addition:** `mpm seam <name> -remove`, which N13's deck needs to turn a `-free` row
   into a tie row after the K0 stage.
6. **N-K4, a proposed addition:** refuse user SPs, MPs and nodal loads on live grid nodes as well
   as elements (§4.3).
7. **N-K1's `-k auto` scale.** The summed nodal diagonal (§2.9) is about 2^ndm times
   `LadrunoEmbeddedNode`'s single-host-element scale at matched resolution; with α = 1e3 on both
   sides of N5b′ / N5c′ the MPM tie is that much stiffer. The penalty error is O(1e-3) either way,
   far inside the 10 % / 15 % bands; noted so a reviewer does not read it as a mismatch.

**Open questions:**

- Q1. `ELE_TAG_LadrunoMPMSeamTie` = 33029 and the source directory `SRC/element/ladrunoMPMPoint/`.
- Q2. N0's "3 × 3 support under `linear` and `gimp` (as a point)": a point's support is 2 × 2 (4
  nodes) under those bases; only `bspline2` gives 3 × 3. §8 uses a 3 × 3-cell grid with the 2 × 2
  support, plus G for `bspline2`. Confirm this is what N0 meant.
- Q3. s and λ are not co-rotated with the continuum spin (§2.8). Acceptable for 232n's gates
  (small rotation except N8's vertical footing)? A co-rotation would be a later WP.
- Q4. N6 under a folded support (a `bspline2` / `bspline3` grid with a `fix` face within reach of a
  seam node, e.g. N2's interface corners at the roller sides): the grid-side sum is not −FE-side,
  the symmetry plane takes the difference. Gate N6 on unfolded seam nodes, or add the face SP
  reactions to the grid side?
- Q5. `mpm debug seamCheck` may birth a row (§6.3). Acceptable, or should it leave the row unborn?

---

## 11. Files (expected; the C++ worker confirms in Round 2)

**New (fork):** `SRC/element/ladrunoMPMPoint/LadrunoMPMSeamTie.{h,cpp}`;
`tests/test_ladruno_mpm_seam_{tie,refusals,restart}.py`; ledger fragments
`Ladruno_implementation/ledger/{implementations,vanilla}/WP-232n-mpm-fe-seam.md` (and `quirks/` as
found). **Edited (fork):** `LadrunoMPMPattern.{h,cpp}` (rows, mode-F and matrix-free refusals,
`domainHasFreeDOF` unchanged), `LadrunoMPMImplicit.cpp` (§3, §4, pack 8), `OPS_LadrunoMPM.cpp`
(`mpm seam`, `mpm debug seam|seamCheck`), `LadrunoMPMCore.h` (mutant codes),
`SRC/element/ladrunoMPMPoint/CMakeLists.txt`, the guide `232_ladruno_mpm_guide.md`, the existing
mode-A refusal expectations that name "phase 1 has no FE-MPM seam" or "no FE node to drive".
**Upstream, each with a `// Ladruno` marker and a vanilla row:** `SRC/classTags.h`;
`FEM_ObjectBrokerAllClasses.cpp`; `SRC/analysis/integrator/DisplacementControl.h` (the inline
`ladrunoGetNode()`).

---

## 12. Freeze rulings (MPM orchestrator, 2026-12-16)

1. **The carried slip s (S4) is accepted.** It amends the brief's N-K3 and N-K7: s goes in the v8
   pack under penalty as well as AL. `SEAMNOG0` stays a mutant.
2. **AL λ is carried and never reset at a support change (S5).** Accepted.
3. **Class tag `ELE_TAG_LadrunoMPMSeamTie` = 33029** (ELE registry; ND and PATTERN reuse the number
   in their own registries). The files go beside `LadrunoMPMPoint`
   (`SRC/element/ladrunoMPMSeamTie/`), and the implementations fragment carries the tag.
4. **Additions accepted:**
   - `mpm seam <name> -remove`;
   - tie rows only under `emptyNodes renormalize`;
   - user SPs, MPs and loads on grid nodes are refused;
   - fully fixed FE nodes are exempt from N-K4, so N1 stays bit-identical;
   - DisplacementControl runs without step cutting.
5. **s and λ are not co-rotated with the soil's spin.** This is a known limit. It is stated here
   and in the guide's limits section.
6. **NeDo's read is folded in:** tag order (§2.10, §3 step 11), structural-zero fill (§7), and the
   `-k auto` read with no side effect (§7). N12 adds PARDISO iparm[13] and iparm[6], and MUMPS's
   counts, on one seam deck.
7. **N0** uses each basis's natural support (a point under `linear` or `gimp` has 2×2 in 2D and 2×2×2
   in 3D; `bspline2` has 3×3), each also with one node dropped.
8. **N6's per-step identity** is gated on unfolded seam nodes. Folded nodes are covered by the
   global-equilibrium clause at 1e-6. Each N6 deck records its count of folded seam nodes, so the
   exclusion is visible and never grows silently.
9. **N2** uses the nested reading (an FE mesh of spacing h/6 that contains the h/3 offsets) and runs
   AL. Penalty's ~5e-4 error is never graded at 1e-6.
10. **N8's points were re-registered by the owner (Q7 = 2, 2026-12-16)** at s = 0.05, 0.10 and 0.15 m
    (s/B = 0.025, 0.05, 0.075), with the bands unchanged; the brief gives the rationale.

---

## 13. Amendment, Round 3 (2026-12-23)

This section overrides §2.5, §2.7, §4.2, §4.3 and §6.1 where they differ. The owner's rulings and the
state the tie carries do not change; the pack stays version 8.

### 13.1 `-enforce al` is refused in `mpm mode implicit`

At `mpm analyze`, before any step: `seam row '<name>' with `-enforce al` is refused in `mpm mode
implicit`: …; declare the row with `-enforce penalty` (the default). `al` stays for quasiStatic`.
`mpm debug seamCheck` runs no analysis and still accepts it.

**Reason.** The update λ ← λ + K s once per step (§2.7) is an integral spring. For one mass m on one
tie with a damping c, under average acceleration (β = 1/4, γ = 1/2), it is stable only if c Δt > 2 m, so
an undamped mass grows at every step size: the spectral radius is 1.108 per step at ω Δt = 0.1, 1.395 at
1 and 1.067 at 10 (ω² = K/m). A dissipative Newmark (β = 0.3025, γ = 0.6) still grows at 0.1 and 1
(1.107, 1.352) and decays only at 10. Iterating the update within a step is another algorithm and is
not in this round.

### 13.2 A tie that keeps little of its weight

For each tie, Σ is the sum of §2.3 item 5 before the division (the *raw weight sum*), and `off` is the
max-norm distance from the FE node to the nearest particle box x_p ± l_p, in h, 0 when a box covers the
node. `off` is computed only for ties with Σ < 0.95.

| Condition | Effect |
|---|---|
| no kept node | refused, as in §4.3 |
| Σ < 0.5 and off > 0.25 | the step is refused (an N-K4 refusal, counted in entry 5); names seam, node, step, x, Σ, off |
| Σ < 0.5, or Σ < 0.95 and off > 0.05 | one warning per seam and epoch, on the node with the smallest Σ |

**Reason.** The renormalisation holds a node at full strength however little of its weight reaches a
massive node, so a node above the ground is glued to it. Σ alone cannot be the test, because it also
drops for a node exactly on a surface that falls between two grid rows. The smallest Σ of such a node
over all grid offsets, from this loop on the real `LadrunoMPMCore.h` (off = 0 in every case; particles
per cell and axis, ppc):

| basis | ppc | flat face | 2D corner | 3D corner |
|---|---|---|---|---|
| `gimp` | 1 / 2 / 3 / 4 | 0.690 / 0.850 / 0.900 / 0.930 | 0.423 / 0.656 / 0.757 / 0.810 | 0.252 / 0.614 / – / – |
| `linear` | 1 / 2 / 3 / 4 | 0.460 / 0.730 / 0.820 / 0.870 | 0.212 / 0.518 / 0.656 / 0.740 | 0.111 / 0.422 / – / – |
| `bspline2` | 1 / 2 / 3 / 4 | 0.672 / 0.890 / 0.942 / 0.961 | 0.416 / 0.751 / 0.854 / 0.895 | 0.253 / 0.706 / – / – |

With Σ alone, 0.5 would refuse a legitimate surface node (`linear` at ppc 1 on a face, at ppc 2 on a 3D
corner), and 0.95 would warn in N7 under every basis (Σ from 0.639 to 0.834 at its corner nodes) and in
N3 under `bspline2` (0.899). The distance separates the two cases, so the limits 0.5 and 0.95 stay. The
0.25 h and 0.05 h leave room for the gaps that strain opens between particle boxes. No registered deck
is refused or warned: the lowest Σ among them is 0.639, with off = 0.

**What it does not see.** Under a B-spline the support is wider than the hat. A node above a flat,
grid-aligned surface at ppc 2 keeps Σ = 1.00 up to 0.55 h under `bspline2`, warns from about 0.9 h and is
refused from about 1.5 h. Under `gimp` and `linear` it warns above 0.05 h and is refused above 0.5 h.

### 13.3 The force tally, and the force after a commit

`commitState` first forms P at the converged state and keeps it; `getResistingForce` then answers that
P until the next re-point. Entries 6–8 are Σ P(c, d) and entries 9–11 are Σ_k P(a_k, d), both read from
the element. `ties` still reports t_conv.

**Reason.** Entries 9–11 were computed from t_conv, so they were minus entries 6–8 by construction and
N6 could not fail. Reading the element also exposed an error of Round 2: `s` advances at the commit, so
the same call made after it gave K (s_new + g) + λ_new, which counts the step's slip twice. `reactions`,
`nodeReaction` and a reaction recorder read that value at a tied, fixed node. They now give the force of
the converged step. After a `restore`, P is zero until the next step.

### 13.4 `mpm debug seam`: entries 19 on

Entries 0–18 keep their meaning. Then one value per tie row, in creation order (19 … 18 + entry 1): the
smallest raw weight sum of the row's ties at the last accepted step, 0 for a row not born yet. The
length is 19 + the number of tie rows at that step, and 19 before the first step or with no tie row.

### 13.5 Mutant codes (N11)

Family MPM only, `LADRUNO_MUTATE_MODE` = name, codes in `SRC/Ladruno_mutation.h`:

| code | name | hook |
|---|---|---|
| 13 | `SEAMNOG0` | `seamRepoint`: g0 = 0 at every re-point |
| 14 | `SEAMONESIDE` | `LadrunoMPMSeamTie::getResistingForce`: the grid rows of P stay 0; K is unchanged |
| 15 | `SEAMRAWS` | `seamSupports`: N = S', not divided by Σ |
| 16 | `SEAMBORNREF` | `seamRepoint`, at a birth: s_d = u_c,d for the tied d |

### 13.6 `mpm reset` with a seam

With at least one seam row and an FE node left with a non-zero committed displacement, `mpm reset`
prints one warning: the FE nodes and elements are not reset; run `reset` after `mpm reset`.

**Reason.** The rows are born again at the next step with s = 0 at the FE node's present position, so
the tie takes the displaced state as force-free, and nothing said so.

---

## 14. Amendment, the merge with WP-318 (2026-12-23)

WP-318 (`Ladruno_implementation/318_mpm_modea_tangent.md`) changes the particle matrix, the mode-A
cut-off and the pack. The tie's force, its matrix and its state do not change.

1. **The cut-off (§2.3 item 4, §4.1).** A node is active when `2^k Σ_p S_Ip > c_m`, coded with the
   heaviest particle's mass for every particle. The tie takes the same sums as the particles, so it keeps
   exactly the nodes they keep. "Inside the particles" (§4.1) counts each particle in the cell the same
   way: a denser body elsewhere no longer hides a light body from check (d). With equal masses nothing
   changes, bit for bit. The messages keep their words.
2. **`-k auto` (§2.9)** reads the initial stiffness, which `mpm tangent` does not touch: K has the same
   bits under `full` and `reduced`.
3. **Symmetric storage.** The tie's matrix is symmetric, but `mpm tangent full` (the default) under the
   hypo kinematics is not, so a seam deck on such a system is refused at `mpm analyze`, after the
   tie-row refusals of §4.2. `mpm tangent reduced` lifts it.
4. **The pack (§5).** The engine writes version 10: version 7, then the seam block of §5.2, then the
   gaps of `mpm opening` (version 9, WP-320) and the tangent setting as the last number. A version-8 pack
   restores its rows and goes on with `mpm tangent reduced`, the matrix it ran with, with WP-318's WARNING.
   When a version below 8 was asked for and rows were added after it, the save writes version 10, not 8,
   so the setting is not lost.
5. **`mpm reset`** keeps the rows (born again at the next step) and the tangent setting.

---

## 15. Amendment, the pack that the engine writes (2026-12-25, #1503)

A correction of the text. The seam block, its version (8) and the messages' first halves do not change.

1. **The layout (§5, §14 item 4).** The engine writes version 11. In the order of the pack: version 7, the seam
   block of §5.2 (8), the switch and the gaps of `mpm opening` (9, WP-320), the setting of `mpm tangent` (10,
   WP-318) and the six contact tallies 16 to 21 (11, WP-319). The record of the two-level preconditioner
   (`-precond twoLevel`, WP-1483) has no version; when there is one it is the last. The tangent setting is
   therefore no longer the last number.
2. **A lower version asked for (§5.3, §14 item 4).** With rows, a save that was asked for a version below 8 writes
   version 11, and says
   `WARNING mpm restart pack -- version <v> was requested, but seam rows need version 8: writing version 11`.
   The number at the end is the engine's current version. §5.3 quotes 8 there and §14 says 10.
3. **Version 12** (2026-12-28, #1639) adds the rows of `mpm baseAcceleration` after the tallies, so the number at the end of
   that message is 12. A model with a seam row cannot be shaken by it, but its pack can hold the rows.
4. **Version 13** (2027-01-01, #1669) adds one number, the mask of `mpm tie`, after the velocity of the base, so the number at
   the end of that message is 13.

## 16. Amendment, a traction beside free FE DOFs (2026-12-28, #1614)

The refusals of `mpm traction` with a tie row, with a free FE DOF and in `mpm debug seamCheck` stay. Their reason changed:
a traction is on the single-phase step path now, and what is missing is a test of the seam with a traction. The first two
messages say `no test holds it with a traction`.

## 17. Amendment, tied sides (2027-01-01, #1669)

`mpm tie x` makes the two sides of the model one (`tests/mpm_interface.md` §6.11). It is refused together with a seam row, a tie
row or a `-free` one, at `mpm analyze`, before any step: `` `mpm tie` is refused with `mpm seam`: the seam does not look for
particles across a tied side ``.

**Reason.** The weights of a seam row (§2.3) and the cells of §4.1 would follow the rule by themselves. Two places would not:
the distance of a node to the nearest particle (§13.2) does not look across the side, so a good node there would be refused, and
§4.3 b wants the node in the real box, which a tied axis does not have. Nobody needs the pair: tied sides are for level sites,
and finite elements in the model would be repeated with the soil. `pattern H5DRM` acts through a tie row, so it is refused
with `mpm tie` too.

The command is another thing than the "tie" of this file, which is a row of `mpm seam` between a finite element node and the
grid.
