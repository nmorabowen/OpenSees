---
title: "ADR 214 — Native per-mode RSA output: responseSpectrumPerMode (WP-216, program link P1)"
project: Ladruno
type: ADR
status: "PR #1032 open (WP-216)"
priority: medium
owner: nmora
related:
  - "[[213_ladruno_modal_basis_completeness_adr]] (mode sets, LadrunoModeKinds, D3b Sa-period override)"
  - "WP-207 (`responseSpectrumAnalysis -increment`), WP-212 (mass guard)"
  - "WP-223: D10 `-linear` (one element pass per mode, self-check)"
  - "#1621: D11 (a mode's force is the odd part of the response; amends D2 and D10)"
  - "Program issue #1024 (dynamic analysis), chain M link P1"
  - "apeWorkbench opensees-dynamic-analysis, branch work/claude/rsa-gap-study: studies/rsa-gaps/apegmsh-adoption-guide.md §1.1, §5"
tags: [adr, response-spectrum, performance, reactions, wp-216, wp-223, wp-1621]
updated: 2026-12-27
---

# ADR 214 — Native per-mode RSA output

## 1. Context

- **Evidence from a real tower.** A shell-wall tower (ASDShellQ4 walls,
  ElasticTimoshenko frames, LadrunoMembrane floors, lateral lumped mass,
  rigid diaphragm, ~52k nodes) runs RSA as a Python loop over modes:
  `responseSpectrumAnalysis -mode k -increment`, `reactions` + `nodeReaction`,
  pier `eleForce`, CQC in Python. With 60 modes and 2 directions RSA took
  232 s of a 9-min run: 102 s in `responseSpectrumAnalysis` (0.84 s/call),
  81 s in `reactions` (0.67 s/mode), 29 s in pier `eleForce`. Per-mode
  readback, not mass completeness, is the main RSA cost.
- **Where the time goes (read from the source, then measured, §4).** One
  `-increment` call is two full domain sweeps: `revertDomainToLastCommit`
  reverts every node and element, re-applies the loads and runs
  `Domain::update()` (every element's state determination), then the mode
  is imposed on every node and `updateDomain()` runs `Domain::update()`
  again. `reactions` is a third sweep: `Domain::calculateNodalReactions`
  re-applies the loads and calls `getResistingForce()` on every element. The
  quantities wanted per mode need a few hundred elements of tens of
  thousands: those attached to a support, and the pier groups.

## 2. Decisions

### D1 — a separate Ladruno command, not an RSA option

```tcl
responseSpectrumPerMode (-ts $tag | -Tn $T.. -Sa $Sa.. | -fn $f.. -Sa $Sa..)
    -dir $d1 <$d2 ..> <-scale $s> <-modes $m1 $m2 ..>
    <-reactions <-about $x $y <$z>>>
    <-reactionSet $name $node.. <-about ..>> ...
    <-eleGroup $name -ele $ele.. <-cut $node..> <-about ..>> ...
    <-inertia $name $node.. <-about ..>> ...
    <-linear <-linearTol $tol> <-linearCheck ($m1 .. | all)>> <-oneSided>   ;# D10, D11
```

- `responseSpectrumAnalysis` has one positional direction and leaves state
  behind (a commit, or an `-increment` trial); the per-mode output wants
  several directions in one call and no state. A separate command keeps the
  stock RSA syntax untouched.
- The spectrum options mean what they mean in `responseSpectrumAnalysis`
  (`-ts` is its `$tsTag`; `-Tn`/`-fn`/`-Sa` lists and `-scale` are the same).
  The command builds a `ResponseSpectrumAnalysis` and calls its `check()`
  (modalProperties of this mode set, else refused), its WP-212 `checkMass()`
  once per requested direction (no free or no participating mass is refused,
  as `-mode k -increment` refuses it; the cumulative-mass report and the 90 %
  warning print the same) and `getSa()` (same interpolation, `-scale` applied
  once, WP-202). These three members are made public; that is the whole
  vanilla touch.
- Every number list (`-Tn`, `-fn`, `-Sa`, `-dir`, `-modes`, node and element
  lists) is read either expanded (`{*}$list`, Python `*list`) or, in classic
  Tcl, as one unexpanded list argument (`-Tn $Tn`), as
  `responseSpectrumAnalysis` reads `-Tn`/`-Sa` (review of #1032).
- `-modes` defaults to every mode of the current set; order is kept.
- `-about` applies to the group defined just before it and adds r × F about
  the point (undeformed coordinates) to the moment components. Without it the
  moments are the plain sum of nodal moments (what summing `nodeReaction` /
  `eleForce` gives).
- Wired once in `SRC/interpreter/LadrunoCommandTable.h` (Python, DL Tcl,
  classic Tcl bridge).

### D2 — the quantity is the increment over the committed state

> **Amended by D11 (#1621).** The default is the odd part of this increment.
> The text below is the quantity of `-oneSided`. The two agree for linear
> members. The domain is still left at its committed state.

Every output is the value at trial = committed + u_k,d minus the value at
the committed state. With an unloaded, undeformed committed state (the usual
RSA) it is exactly what the loop reads. After a gravity step + `loadConst`
it is the modal part alone (the loop then has to subtract the gravity
reactions itself; the gate does). The domain is left at its committed state
(one `revertDomainToLastCommit` at the start, the touched objects reverted at
the end), so a call never leaves an `-increment` trial behind.

### D3 — same amplitude as `-mode k -increment`, override per ADR 213 D3b

u_k,d = φ_k s_k Γ_k,d Sa(T*) / λ_k, written with the same expressions in the
same order as `ResponseSpectrumAnalysis::solveMode` (T = 1/(√λ/2π);
T* = the `LadrunoModeKinds` Sa-period override when set, else T). So the
trial displacements are bit-identical to the loop's. The command never
combines modes; it returns, per mode, what a combination needs:

| key | per | meaning |
|---|---|---|
| `period` | mode | 2π/√λ (Rayleigh period for residual / Ritz modes) |
| `saPeriod` | mode | the period Sa was read at (T*, D3b) |
| `omega` | mode | the CQC ω: 2π/T* for an overridden mode, √λ otherwise |
| `term` | mode | combination term, 1-based: overridden modes sharing one T* share one term (D3b: sum their responses algebraically into one rigid term before CQC/SRSS) |
| `kind` | mode | 0 eigen, 1 residual, 2 Ritz (`LadrunoModeKinds`) |
| `Sa`, `gamma` | dir × mode | Sa(T*) with -scale; Γ_k,d |

### D4 — update only what a quantity needs, in the `-increment` sequence

- Elements touched: those with a node carrying an SP (when reactions are
  requested; found by one pass over the connectivity, no state
  determination) and the `-eleGroup` elements. Nodes touched: their nodes.
- Per (direction, mode), on the touched objects only: nodes and elements
  `revertToLastCommit`, elements `update()` at the committed state, nodes
  `setTrialDisp(committed + u)` (solveMode), elements `update()` and
  `getResistingForce()`. That is the loop's sequence restricted to the
  touched objects. The first `update()` is not optional: ASDShellQ4 condenses
  its internal DOFs from the previous trial, so updating straight from a
  revert lands 1e-12 away from the loop on cancelling sums (measured on the
  gate model: 2.6e-12 on a core-wall reaction set).
- No load re-application: element loads (Q in `getResistingForce`) are the
  same at both states and cancel in the increment.
- Serial. The touched set is small; the threaded `Domain::update()` relies on
  a per-element-type audit that a hand-picked subset would have to repeat.

### D5 — reactions on SP-constrained DOFs only

A reaction is summed only on a DOF that carries an SP. At a free DOF of a
partially fixed node (a 2D floor node fixed in UY, a diaphragm master fixed
out of plane) `nodeReaction` returns the element force sum there, which for
a mode shape is not zero: it is the mode's out-of-balance (inertia) force,
λ M φ. Adding it to a base reaction double-counts inertia. At a fully fixed
node this is exactly `nodeReaction`. `-reactions` sums every SP node;
`-reactionSet` nodes must carry an SP.

### D6 — inertia resultants from the nodal mass

`-inertia` sums f = M_n φ_k s_k Γ_k,d Sa(T*) (= λ_k M_n u_k,d) over the
named nodes, M_n = `Node::getMass()`. No element work. Element mass matrices
(ρ on shells, consistent-mass frames) are not included: on such models use
reactions or element groups for storey forces. For an eigenmode the total
base reaction equals minus the total inertia (ιᵀKφ = 0 ⇒ R = −λ ιᵀMφ); the
gate checks it to 1e-6. For residual and Ritz vectors Kψ ≠ λMψ, so the
balance holds only after summation over the complete set, not per vector.

### D7 — output: a dict of flat lists, [dir][mode][component]

`OPS_SetDoubleDictListOutput`: a Python dict / a Tcl dict.

- `shape` = [ndir, nmode, ncomp], ncomp = 6 in 3D (Fx Fy Fz Mx My Mz),
  3 in 2D (Fx Fy Mz) — the ndf of `modalProperties`.
- `dirs`, `modes` (1-based, as given), the D3 table keys.
- `reactions`, `reaction:<name>`, `ele:<name>`, `inertia:<name>`: flat
  ndir·nmode·ncomp, row-major [dir][mode][component];
  `numpy.reshape(shape)` recovers the array.
- `numSupports`, `numUpdated` (how many elements a mode updates).
- Signs: reactions and element-group resultants follow `nodeReaction` and
  `eleForce` (the element's resisting force at its nodes).

### D8 — refusals

Refused before anything is touched: no AnalysisModel; OpenSeesSP; no
`modalProperties` or stale modal properties (`check()`); a direction with no
free or no participating mass (`checkMass()`, per direction); no spectrum, both
`-ts` and lists, unequal or non-increasing lists, negative Sa, unknown time
series; no `-dir`, a direction out of 1..ndf or repeated; nothing requested;
a mode out of range, repeated, or with λ ≤ 0 (the loop would divide by it);
an unknown node or element; a `-reactionSet` node without an SP; an empty
group; an element listed twice; a `-cut` node on no element of its group;
a group name used twice; `-about` with no group before it or with the wrong
number of coordinates; an unknown option.

### D9 — a TransformationFE overflow fixed here (#1028)

The gate model crashed (0xc0000374 at the second or third `wipe`) under
Transformation only. `TransformationFE::dofData` holds one DOF count per
node but was sized `MAX_NUM_DOF` = 64, so a LadrunoMembrane floor with ~100
nodes wrote past it on every assembly. It is fixed in this PR, because the
gate cannot run without it: the buffer and its WP-192 thread-scratch copy
are grown to the largest element node count. Any Transformation model with
a membrane of more than 64 nodes was exposed, including the tower that
motivated P1.

### D10 — `-linear`: one element pass per mode, behind a self-check (WP-223)

```tcl
responseSpectrumPerMode ... <-linear <-linearTol $tol> <-linearCheck ($m1 $m2 .. | all)>>
```

> **Amended by D11 (#1621).** The response that is scaled and checked is now the
> odd part, two element passes instead of one. A `geomTransf PDelta` frame
> passes. Corotational members are still refused, and so are members that yield
> under the mode or were committed past yield: a second check, on the even part,
> covers the latter. "One pass", the single check and the P-Delta refusal below
> hold with `-oneSided`.

Revisits the rejected "linearity shortcut" below. The readback had become
the second-largest cost of a project tower run (68 s for 60 modes × 2
directions on a 46-storey shell tower), and the guard missing in 2026-10 is
now in place: a model that is not linear is refused, never scaled. Gain and
agreement on the synthetic tower: §4.1.

- **What changes.** For a fixed mode the direction changes only the scalar
  amplitude c_k,d = s_k Γ_k,d Sa_k / λ_k. With `-linear` each mode is
  evaluated once, at the direction of largest |Γ_k,d| (the D4 revert /
  update / set / update pass, unchanged), and the element-based outputs
  (`reactions`, `reaction:`, `ele:`) of every other direction are
  (Γ_k,d / Γ_k,ref) × the reference ones. A direction with Γ_k,d = 0 gets
  exact zeros. That is 2 element updates per mode instead of 2 per
  (direction, mode). The reference direction is computed exactly as without
  the flag. `inertia:` is computed per direction either way (no element work).
- **Self-check.** For the `-linearCheck` modes (default: the first requested
  mode with a non-zero amplitude; `all`; or a list, which must be among the
  computed modes) the command makes one more pass at −½ the reference
  amplitude and compares −2 × that response with the reference response,
  output by output and component by component. The error is relative to the
  summed magnitude of the component's terms (element blocks at the supports
  or the cut, with their `-about` moments), floored at 10⁻⁶ of the terms of
  the total (committed + increment) forces. If any error exceeds
  `-linearTol` (default 10⁻⁶) the call is **refused** with the mode, the
  output key, the component and the error, and the domain is left at the
  committed state. The run is refused rather than silently falling back to
  the exact loop, as the fork does elsewhere (WP-212 mass guard, D8): the user
  asked for a scaled result and has to be told it is not valid. Dropping
  `-linear` is the fallback.
- **Why −½.** −1 catches only even-order terms (P-Δ, corotational): a
  symmetric material yielding from a zero-stress state gives an odd response
  that a ± check passes. +2 extrapolates past the amplitudes in use. −½
  catches both orders, stays inside the amplitude range, and also tests the
  sign the other directions may take.
- **Why the term scale.** A resultant that cancels by equilibrium (the net
  base shear of a torsional mode, the net force on an element group without
  `-cut`) is round-off of its terms. Relative to itself it reads as an
  O(1) error on a linear model; relative to its terms it reads 10⁻¹⁰. The
  10⁻⁶ total-force floor keeps the round-off of an increment taken over a
  heavy preload (Rt − R0) below the tolerance.
- **Output.** With `-linear` the dict also has `linearCheckModes`,
  `linearCheckError` (largest error found) and `linearTol`. Without it the
  dict and every number in it are byte-identical to the build before WP-223
  (the golden test in §3).
- **What is linear.** Elastic sections with Linear transformations, and
  `ASDShellQ4 -pDelta` after `loadConst` (it freezes the membrane forces,
  WP-209), pass at 10⁻¹⁰. **`geomTransf PDelta` does not**: it multiplies the
  trial axial force by the trial chord drift, so the increment carries
  dP·dΔ (ledger quirk WP-223). In a pure P-Δ frame the exact path itself
  differs from linear by 1.2 × 10⁻³ on an edge-row support set (independent of
  the gravity preload) and `-linear` is refused. In the shell tower, where
  the walls carry the overturning, it passes. Where the user accepts that
  second-order gap, `-linearTol` above it is an explicit opt-out; the error
  is reported.
- **No element knowledge.** The check is a property of the outputs, not of
  element types; nothing in the code branches on an element, a material or
  a project.

### D11 — a mode's force is the odd part of the response (#1621)

```tcl
responseSpectrumPerMode ... <-oneSided>
```

A reaction or element force of mode k in direction d is

    dF = ( F(c + u_k,d) − F(c − u_k,d) ) / 2        c = the committed state

and no longer F(c + u) − F(c), which `-oneSided` still returns.

- **Why.** A mode has no sign and no amplitude of its own, and CQC, SRSS and the
  rigid term take signed forces that are proportional to it. D2's increment
  holds even terms: `geomTransf PDelta` puts dP·dΔ/L in the column shear, the
  mode's axial force times its own lean. That part grows with the square of the
  spectrum and keeps its sign when the mode turns. On the portal of #1621
  (600 kN on each column, 1.2 % drift) the two equal columns read 592.43 and
  584.77 kN; statics gives 588.60 to both. On the test's 4-storey frame at 4.6 %
  storey drift the error reaches 3.7 % of the largest column force.
- **What stays.** Every even term cancels exactly. The P-Δ shear
  (P₀ + dP)(Δ₀ + dΔ)/L leaves P₀·dΔ + dP·Δ₀, its complete first-order part, so
  for elastic members with Linear or PDelta transformations the result is
  linear in the mode at any amplitude (2e-13 on that frame).
- **What the tangent has.** `PDeltaCrdTransf{2d,3d}` puts P₀·dΔ in the element
  tangent and leaves out dP·Δ₀. Without a committed lean, dF = K_t u, and the
  balance K_t u = λ M u holds at every joint. With one, dF has dP·Δ₀/L more than
  K_t u, and `eigen` did not see that term: at 0.12 % committed drift the joints
  of the test frame are out of balance by 0.12 % of the largest column shear.
- **What it does not remove.** Cubic and higher odd terms. A Corotational column
  has them (its axial force from the lean goes with u², times the lean u):
  0.7 % of the shear on the portal at 1.2 % drift, 4 % on the frame at 4.6 %, a
  quarter of that at half the amplitude. A member that yields under the mode has
  them at any order. `-linear` refuses both in the modes it checks. For smooth
  members the first-order force is a call with `-scale 1e-3`, times 1e3.
- **A kink at the committed state.** A member committed past yield loads at its
  hardening stiffness and unloads at its elastic one; a no-tension spring at zero
  force has a stiffness on one side only. The odd part is the mean of the two,
  whatever the amplitude: no response of the member, and not the tangent `eigen`
  used. A Steel01 spring (1000 elastic, 50 hardening) held past yield gives 525.
  The one-sided increment gave 50 or 1000 by the sign of the eigenvector. No
  per-mode force is right there. The default returns the mean without a word;
  `-linear` refuses.
- **The trial states.** Each of the two passes is D4's sequence, unchanged:
  revert, update, set, update. The first is the old trial, bit for bit. Loads on
  the elements cancel as before.
- **Cost.** Two element passes per (direction, mode) instead of one. `-linear`
  takes two per mode, so with two directions it costs what the old default did
  (§4.2), and P-Δ frames can use it now.
- **`-linear` keeps its promise**, that it returns the default's numbers or
  refuses. Two checks, in the modes `-linearCheck` names, by default the first:
  - the odd part, as in D10: −2 × the response at −½ against the reference. It
    sees every odd nonlinearity, but not a kink at c, whose odd part does scale;
  - the even part E(u) = (F(c + u) + F(c − u)) / 2 − F(c): 4 E(u/2) against E(u).
    The quadratic P-Δ term gives zero and passes; a kink, whose E goes with u,
    is off by all of E. The four passes are there already, so it costs one reading
    of F(c). It is summed over the elements in absolute value, so two members
    yielded in opposite senses do not cancel. The scale is that of D10, with the
    terms of E added (the shortening of a leaning Corotational column has no
    first-order part to be measured against) and a round-off floor of 1e-5 of the
    total force instead of 1e-6.
- **`-oneSided`** is byte-identical to the default before this decision, and
  `-linear -oneSided` to the old `-linear` (golden test, §3.2). It is the
  quantity that `responseSpectrumAnalysis -mode k -increment` leaves in the
  domain. That command is not changed: its trial state holds one sign, so what is
  recorded after it has the quadratic part. The loop gets the odd part from two
  calls, `-scale 1` and `-scale -1`.
- **Key order.** The output map orders its keys by address, and the group names
  were allocated one by one, so the Tcl dict could list them in another order at
  each call. They sit in one buffer now.

### Rejected

- **K_t u from `getTangentStiff`** (for D11): one tangent per element serves
  every mode, but it is the element's tangent, not its force. It leaves out
  dP·Δ₀ (above) and whatever else an element drops.
- **The odd part at a small fraction of the amplitude** (for D11): it removes the
  cubic terms too, but it needs a step size, it multiplies the round-off over a
  preload by the inverse of that step, and it hides from the caller that a
  member yields. `-scale` gives it to who wants it.
- **Linearity shortcut** (one update per mode, scale by Γ_d Sa_d for the
  other directions): halves the element work but is exact only for linear
  elements; a `-pDelta` preload or corotational element would make the
  output depend on the shortcut. Not worth a second code path at the
  measured cost (§4). *Revisited in D10 (WP-223): adopted as opt-in
  `-linear`, behind a self-check that refuses a model that is not linear.*
- **`calculateNodalReactions` per mode**: the whole-domain sweep is the cost
  being removed.
- **Combining inside the command**: CQC/SRSS per quantity is cheap in the
  caller once the per-mode arrays exist, and keeps signed / directional
  combinations (adoption guide A5) out of the fork.

## 3. Verification (`tests/test_wp216_rsa_per_mode.py`)

Oracle: the stock per-mode loop on the same model (`-mode k -increment`,
`reactions` + `nodeReaction` masked to the SP DOFs, `eleForce`,
λ_k M · IncrDisp), every quantity minus its committed value. Model: the
synthetic tower of `tests/_testbed/rsa_tower.py` at 3 storeys (1001 nodes,
membrane floors of ~100 nodes), 6 modes.

**Tolerance: 1e-12 of the term scale, per mode and component.** The error
of each (direction, mode) is the largest, over the components, of
|new − loop| divided by that component's Σ|term|: forces against forces,
moments against moments (review of #1032; it first divided by the largest
scale of any component, which let forces through ~10–20× looser). The terms
are the ones each sum is formed from: for reactions, the element force blocks
at the support nodes (what `calculateNodalReactions` adds; several shells meet
at a base node and largely cancel, so the nodal reactions themselves
understate the floor: a weak-direction base shear of 1.7 against nodal terms
of 160 missed 1e-12 by 1.8×); for element groups, the blocks at the cut; for
inertia, the nodal forces. A component whose terms are all exactly zero must
match exactly. Relative to the result itself a 1e-12 gate is below the loop's own
reproducibility: ASDShellQ4's AGQI update starts from the `KQU`/`Q_residual`
of the element's last `calculateAll` call, which `revertToLastCommit` does
not restore, so the stock loop read with and without its `eleForce` calls,
or in reverse mode order, differs at round-off (ledger quirk WP-216). On a
cancelling sum (the vertical reactions of the core under overturning) that
is ~1e-12 of the result. On the residual set, new − loop and
loop − loop(reversed) are of the same order on each mode's own term scale,
but they do not agree quantity by quantity: on Windows the pier at storey 2
in the 0.75 ms pseudo-mode (which follows modes of much larger amplitude)
gave 3.2e-12 against 3.4e-12, while on Linux Zone-A pier 1 in mode 9 gave
7.1e-12, about 7× the loop's own spread there. Round-off of this kind is
not reproduced sample by sample. The residual-set check
therefore measures each component against its largest term scale over the
direction's modes: that is the round-off a mode can inherit from the larger
modes updated before it. Measured: 6.6e-16 on that scale; 8.2e-12 on each
mode's own scale, against 5.0e-12 for the loop compared with itself in
reverse order. That scale is ~1e3–1e4 above a pseudo-mode's own, so the
check holds the error to 1e-14 of it, not 1e-12 (≈15× margin). (A bound of a
few times the loop's measured spread was tried first: one round-off sample is
too noisy an estimate of its size, and Linux Zone-A failed it.)

| Check | Result |
|---|---|
| (a) 6 modes × 2 dirs, Transformation / Penalty / Lagrange; total, core set, 3 pier groups, 2 inertia groups, `-about` | ≤ 1e-12 of term scale (per node ~3e-16) |
| (a) `-modes 5 2`, `-ts` Path series, `-scale 0.7` | ≤ 1e-12 |
| (a) gravity preload + `loadConst` (oracle subtracts the gravity state) | ≤ 1e-9 |
| eigenmodes: base reaction = − total inertia (force, moment about a point) | < 1e-6 |
| (b) `residualModes -dir 1 2 -period 0.05` set (10 modes) | ≤ 1e-14 of each component's largest term scale over the direction's modes (measured 6.6e-16); `kind`, `saPeriod` = 0.05, one shared `term`, `omega` = 2π/0.05 |
| (b) `ritzVectors 6 -dir 1 2` set | ≤ 1e-12; `kind` = 2 |
| (c) 23 bad calls refused; the next good call is bit-identical; stale modal properties refused; λ ≤ 0 refused | pass |
| the loop itself: with vs without `eleForce` reads | not bit-equal; < 1e-12 of term scale |
| a call after an `-increment` trial: domain left committed, two calls bit-identical | pass |
| TransformationFE, 104-node membrane (#1028) | Transformation = Plain (1e-10), 4 rounds, no crash |
| classic Tcl bridge = Python (2D), unexpanded `-Tn $Tn -Sa $Sa`, node list `$top` | 1e-12; the good call after the `-dir 2` mass refusal is bit-identical (Tcl and Python) |
| a direction without mass (`-dir 2`, alone or with `-dir 1`): refused in Python and Tcl, as stock `-mode k -increment` | pass |

### 3.1 `-linear` (WP-223, `tests/test_wp223_rsa_per_mode_linear.py`)

| check | result |
|---|---|
| flag off = the build before WP-223, byte for byte (`float.hex`), golden `tests/data/wp223_rsa_flagoff_golden.json` recorded on d56fbfc48: coarse towers (`-pDelta` shells + PDelta frames over a preload; a `-modes 4 1 3` one-direction subset) and a PDelta frame with `-scale`; each case gated on a fingerprint of the modal input | identical on this branch's build. A case whose eigen input differs on another platform is skipped, not compared (the ARPACK + UmfPack tower moved in the last bits between runs, so the golden towers use `-fullGenLapack`) |
| flag on vs off, ASDShellQ4 / Timoshenko tower over a gravity preload + `loadConst`: Linear frames, `-pDelta` shells, PDelta frames + `-pDelta` shells | ≤ 1e-9 of each key's largest component (measured ≤ 1e-15 Linear); inertia bit-identical |
| flag on vs off, Linear elastic 3D frame, `-linearCheck all` | ≤ 1e-12; check error < 1e-8 |
| non-reference directions = Γ_d / Γ_ref × reference, bit for bit; a mode with Γ_d = 0 gives exact zeros | pass |
| `-modes 5 2`, `-ts`, `-scale`, one direction; default check = first listed mode | pass |
| Corotational 2D frame under 0.27 P_Euler; Steel01 base spring past yield, no preload (odd response); pure PDelta-geomTransf frame (exact path itself off linear by 1.2e-3 on a support subset, for P = 1e5 and 4e5 alike) | refused at the default tolerance; domain left committed (next exact call bit-identical); the Corotational frame at 1e-7 of the amplitude passes |
| `-linearTol` / `-linearCheck` without `-linear`, tolerance ≤ 0 or missing, a check mode not computed, empty list | refused |
| inertia-only request | no element pass, no check, inertia bit-identical |
| classic Tcl = Python | 1e-12; `-linearTol` without `-linear` refused |

### 3.2 The odd part (#1621, `tests/test_wp1621_rsa_odd_part.py`)

The WP-216 gate above compares the new default with the one-sided loop, on
linear members, at the same tolerances.

| check | result |
|---|---|
| portal over gravity, spectrum × 1, 0.5, 0.01, 20; `elasticBeamColumn`, `dispBeamColumn`, `forceBeamColumn`, `ElasticTimoshenkoBeam` (`-geomNonlinear`); Linear and PDelta: each column carries M·Sa | 1e-9 (before: 592.43 against 588.60) |
| the same portal against a static solve under 1e-3 × the mode's inertia forces | 2e-5 (the size of the push's own second order) |
| 3 × 2 column, 4-storey frame, 6 modes × 2 directions, with and without a committed lean: every column end force against K du + P₀·dΔ/L + dP·Δ₀/L from beam theory | 1e-8 at every scale; one-sided off by 3.7e-2; without dP·Δ₀ the hand answer itself is off by > 1e-3 |
| the same frame: first-order free body of every column, balance of every joint with λ M u, column at the support = reaction | 1e-8, 1e-7, 1e-12 |
| `-oneSided` = the stock `-increment` state; its excess over the default = dP·dΔ/L by hand, × 4 at twice the amplitude | 1e-12; 1e-6 |
| `-oneSided` = the default of the build before, byte for byte: the golden of §3.1, recorded again on `ladruno` 99097b91f with #1658, #1687 and #1688 | identical. The tower rows recorded on 0997e3845 had moved by at most 5e-10 with the shear strains of #1620 (one mode changed sign) |
| Linear frames, towers with Linear frames and frozen `-pDelta` shells: default = `-oneSided` | 1e-12 (measured 4e-15) |
| `-linear` on PDelta frames, and on the portal with a committed lean for the four elements | accepted, 1e-12; with `-oneSided` refused |
| `-linear` on Steel01 springs held past yield (either sense, and an opposite pair whose sum is the same for both signs), on a no-tension spring at zero force | refused, `linearCheckError` = (difference of the stiffnesses)/2 over their mean; the default is the mean, by hand; held below yield: accepted |
| `-linear` on a steel fiber column held below / past yield | accepted / refused |
| `-linear` on the Corotational portal at 1e-2 of the amplitude | accepted (at the full one refused) |
| `-linearCheck all` on elastic shell towers of 2 to 20 storeys, spectrum × 1 and 0.01 | error ≤ 2e-7, as before the second check |
| Corotational portal: error against the small-amplitude limit × 4 at twice the amplitude | ± 10 % |
| an element that fails in the second pass (a brick turned inside out) | refused, domain committed, next call bit-identical |
| classic Tcl | the portal; key order the same in 14 calls |

## 4. Profile and gain

`tests/bench_wp216_rsa_per_mode.py` on the synthetic tower
(`tests/_testbed/rsa_tower.py`; no project data). The machine is the nmb
desktop: Windows, MSVC Release build, serial element loop, `system Pardiso`.
Both directions are run. The old loop is the one the tower project ran:
per (direction, mode) `-mode k -increment`, `reactions`, `nodeReaction` on
the supports, `eleForce` on the piers of storeys 1 and nst/2, and the
inertia of two storey groups in Python (one `nodeDisp` per node, as there;
the right read is IncrDisp, which costs more, so the old timing is a lower
bound). The new call requests the same quantities in one command.

| tower | nodes / elements / supports | modes × dirs | old, ms per (mode, dir): total (rsa / reactions / reads / inertia) | new, ms per (mode, dir) | elements updated per mode | gain |
|---|---|---|---|---|---|---|
| 10 storeys, h = 0.4 m | 18 529 / 17 830 / 239 | 25 × 2 | **334.5** (135.8 / 149.5 / 1.9 / 47.3) | **10.1** | 332 | 33× |
| 45 storeys, h = 0.5 m | 50 190 / 48 555 / 195 | 60 × 2 | **921.5** (385.0 / 409.9 / 1.6 / 124.9) | **18.3** | 268 | 50× |

- **Profile → target.** In the old loop, `responseSpectrumAnalysis` and
  `reactions` take 86 % of the time, and both grow with the element count:
  two whole-domain updates per RSA call, one whole-domain
  `getResistingForce` sweep per `reactions`. The readback calls themselves
  (`nodeReaction`, `eleForce`) cost under 1 %. So the target was to take every
  whole-domain sweep off the per-mode path, leaving a cost proportional to
  the touched elements and the group nodes. Making the sweeps faster
  (threads) would have kept them and attacked the wrong term.
- **New-call breakdown (10 storeys, per (mode, dir)).** Reactions only:
  4.6 ms. Reactions + piers: 6.2 ms. Inertia only (two groups, ~33k node
  visits, no element work): 3.8 ms. Each call also pays one
  `revertDomainToLastCommit` (a whole-domain update) and one connectivity
  pass, spread over its pairs. What is left grows with the group sizes, not
  with the model.
- **Tower scale.** The tower that motivated P1 spent 232 s on 120 pairs at
  ~52k nodes. At the 45-storey rate (18 ms per pair) the same readback is
  about 2 s.

### 4.1 `-linear` (WP-223)

Same machine and tower generator, `h = 0.5 m`, 60 modes × 2 directions,
`system Pardiso`, flag off and on in the same process on the same modes.
The two 45-storey variants ran at the same time (and next to a test sweep),
so absolute times carry some noise; the ratio is the number to read.

| tower (nodes / elements) | request | elements updated per pass | exact | `-linear` | gain | exact vs `-linear` (per key) | exact vs itself, `-dir 2 1` |
|---|---|---|---|---|---|---|---|
| 45 storeys, Linear (50 190 / 48 555) | reactions + piers at storeys 1 and 22 | 268 | 2.52 s | 1.68 s | 1.5× | 1.0e-15 | 1.2e-15 |
| same | reactions + piers at all 45 storeys (`-about`) | 3 708 | 27.60 s | 14.96 s | 1.85× | 4.9e-15 | 2.9e-15 |
| 45 storeys, preload + PDelta frames + `-pDelta` shells | reactions + piers at storeys 1 and 22 | 268 | 2.02 s | 1.31 s | 1.5× | 5.3e-10 | 1.9e-15 |
| same | reactions + piers at all 45 storeys | 3 708 | 23.14 s | 13.49 s | 1.72× | 5.3e-10 | 2.5e-15 |
| 10 storeys, Linear (11 305 / 10 790) | reactions + piers at all 10 storeys | 908 | 6.92 s | 3.56 s | 1.94× | 3.2e-16 | 5.4e-16 |

- The ceiling is 2× with two directions (one element pass per mode instead of
  two). The check costs one pass, and the per-call fixed cost (one
  `revertDomainToLastCommit`, the connectivity scan, the modal checks)
  is not halved.
- `-inertia` is not accelerated. In `tests/bench_wp216_rsa_per_mode.py` the
  two inertia groups are near-whole-model node sets (storey 1 holds 49 950
  nodes), so they take 6.0 of the 8.2 s of the default request, and `-linear`
  takes it only to 7.0 s. The gain is in the element work: many element
  groups, as in a pier-by-storey readback.
- The P-Δ variant passes the check (2.7e-7 on mode 1) and differs from the
  exact path by 5.3e-10: the dP·dΔ term of the PDelta frames, small here
  because the walls carry the overturning.

### 4.2 The odd part (#1621)

10 storeys, h = 0.5 m (11 305 nodes, 10 790 elements, 908 updated), 25 modes ×
2 directions, reactions + the piers of all storeys, Linear, `system Pardiso`;
the best of three runs of the best of three calls, on a PC that was also building:

| build | default | `-oneSided` | `-linear` | `-linear -oneSided` |
|---|---|---|---|---|
| before | 0.91 s | | 0.47 s | |
| D11 | 1.70 s | 0.87 s | 0.78 s | 0.43 s |

## 5. Consequences

- apeGmsh (A5) can read per-mode reactions, pier forces and storey inertia
  in one call per spectrum and combine in numpy.
- `nodeDisp` after `-increment` is the committed displacement (ledger quirk
  WP-216): per-mode Python loops that form inertia from `nodeDisp` read zero.
- Element mass is not in `-inertia` (D6).

## 6. Follow-ups

- Side items found on the same tower, filed separately: #1029 (UmfPack out
  of memory reported as a bare status −1), #1030 (`eigen -genBandArpack` with
  Pardiso factorizes twice), #1031 (keep FEAST off default paths).
- Re-run the tower project's RSA with the #1028 fix (it uses membrane floors
  under Transformation).
