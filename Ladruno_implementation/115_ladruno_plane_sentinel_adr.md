---
title: SENTINEL material-return-code handling for the ladrunoPlane family
project: Ladruno
status: proposed
priority: high
owner: nmora
tags:
  - implementation
  - element
---

# SENTINEL material-return-code handling for the `ladrunoPlane` family

## What

Give `LadrunoCST` and `LadrunoQuad` the same `LADRUNO_MATERIAL_REFUSED`
sentinel treatment `LadrunoBrick` already carries, so a plane element stops
cutting the analysis step on a material return code that was never a
failure.

Today every 2-D element reachable from `apeGmsh` is **FORWARD** —
`update()` does `ret += ...setTrialStrain(...); return ret`, so *any*
nonzero code cuts the step. `ASDConcrete3D` returns negative "best-state"
codes that are informational, and `LEDGER_quirks.md` (the authoritative
copy of the audit table) already states the rule: **such a code must not
fail the step.** `LadrunoBrick` is the only element in the fork that
honours it.

In scope: `SRC/element/ladrunoPlane/LadrunoCST.cpp` and `LadrunoQuad.cpp`,
small-strain `update()` path only.

Not in scope, deliberately:

- **Upstream elements stay FORWARD.** `Tri31`, `FourNodeQuad`,
  `SixNodeTri`, `EightNodeQuad`, `NineNodeQuad` keep upstream behaviour.
  Changing them is a vanilla-file behaviour change, which §6 of the
  contributing rules forbids without a separate decision.
- **`LadrunoLST` / `BezierTri6`** — same defect, but they cannot be
  exercised on the strut-and-tie lane yet (see *Risks*), so they are a
  follow-up rather than untested collateral in this PR.
- `updateHypo()` / `updateFinite()` keep their existing `< 0` tests, which
  is what `LadrunoBrick` does.
- No change to `ASDConcrete3D` itself.

## Why

**This is the 3-D bug again, in the plane family.** The in-source comment
at `LadrunoBrick.cpp:~1030` records the precedent verbatim:

> MEASURED: a blanket `< 0` here killed
> `test_ladrunoBrick_asdconcrete_bend.py`'s two mesh-objectivity gates at
> load factor 605, on a run green for months.

The fix landed for the brick and was never extended sideways. Every 2-D
concrete pushover has been paying for it since.

**Measured, 2026-09-19.** Cook–Mitchell corbel via
`apeGmsh.interop.strut_tie`, plane stress, `mesh_size 40` (698 elements /
395 nodes — byte-identical mesh across all four runs), `ASDConcrete3D`,
plates welded. Fork build `79e062367`, Debian 13 / Python 3.13. The only
thing varied is the continuum element and the step count:

| element | steps | peak kN | reached | stopped | fallback steps |
|---|---|---|---|---|---|
| `Tri31` | 20 | 906.9 | 4.41 mm | post_peak | 22 |
| `LadrunoCST` | 20 | 761.7 | 1.04 mm | post_peak | 5 |
| `Tri31` | 140 | 818.8 | 1.21 mm | **divergence** | 27 |
| `LadrunoCST` | 140 | 874.2 | 0.68 mm | post_peak | 12 |

Three things to read out of that:

1. **Nothing completes the push.** Every run stops between 0.68 mm and
   1.21 mm of a 6.77 mm target — 10–18 %. Every "peak" above is a
   *fragment* peak, and the lane has been reporting them as capacities.
2. **The fallback counts are the fingerprint.** 12–27 fallback steps on a
   monotonic pushover of a corbel is not a hard problem being solved
   carefully; it is steps being cut for a reason that is not a failure.
3. **The element gap is not stable, so it cannot be ranked.** `Tri31` vs
   `LadrunoCST` is −16 % at a 0.34 mm increment and **+6.8 %** at
   0.05 mm — it flips sign. While spurious step cuts dominate the path,
   no element comparison on this lane means anything.

**The runtime is the same defect, not an expensive model.** The natural
reading of a slow `LadrunoConcrete3D` run is that a plastic-damage model
with a non-symmetric tangent costs what it costs. It does not. Same
corbel, same mesh, `Tri31`, 20 steps requested, on a 2-core container:

| | |
|---|---|
| wall time | **43 min 36 s** (40 min user) |
| points produced | 11 |
| reached | 0.5617 mm of 6.7731 mm — **8.3 %** |
| stopped | **divergence** |
| fallback steps | 10 of 20 requested |

Forty minutes of CPU to cover 8 % of a push and then fail. Half the
requested increments needed a fallback. This is the worst fragment of
the set and it is the material the fork exists to offer, so the defect
is not confined to `ASDConcrete3D`: any material that returns a
non-failure code pays it on every plane element we ship.

> [!important]
> **That run used `Tri31`, which this ADR leaves FORWARD on purpose** — so
> landing the sentinel does **not**, by itself, fix the lane as it ships
> today. The consumer must also switch its default plane element from
> `Tri31` to `LadrunoCST`. apeGmsh's `strut_tie` gained an `--element`
> option for exactly that (branch `claude/stm-element-option`), so the two
> changes are a pair: neither one alone changes what an engineer gets.

The consumer is `apeGmsh.interop.strut_tie`, which feeds the office's
strut-and-tie web tool. Numbers from that tool are intended for signed
memorias, so "the solver quietly stopped at 15 % of the push and reported
the peak it happened to reach" is the defect that matters, more than any
of the individual figures.

## Where

- Modify: `SRC/element/ladrunoPlane/LadrunoCST.cpp` — `update()`
- Modify: `SRC/element/ladrunoPlane/LadrunoQuad.cpp` — `update()`
- Reference (the pattern to copy): `SRC/element/ladrunoBrick/LadrunoBrick.cpp`,
  `update()` ~`:985`, sentinel test ~`:1034`
- Sentinel definition: `SRC/material/LadrunoMaterialStatus.h`
- Audit table to update: `Ladruno_implementation/LEDGER_quirks.md` ~`:7090`
  (the `| element | verdict | evidence |` table, and its
  "**52 elements: 26 FORWARD, 1 SENTINEL-only, 25 DISCARD**" count)

No new CMake target, no new dependency, no class tag — this changes the
body of two existing `update()` methods.

## How

Replace the accumulate-and-forward in each `update()` with the brick's
sentinel test, keeping the per-Gauss-point loop:

```cpp
#include <LadrunoMaterialStatus.h>
// ... per GP:
if (materialPointers[i]->setTrialStrain(strain) == LADRUNO_MATERIAL_REFUSED) {
    // report as LadrunoBrick does, then cut the step
    return -1;
}
// any other nonzero code is informational and is NOT propagated
```

**Testing.** The merge gate for a continuum element is **T0 + T1 + ≥1 T2
rate test** plus the classtag / manifest / roundtrip gates. The behaviour
change needs its own regression on top:

- **T0 / T1** — unchanged for an elastic material; the sentinel path is
  only reachable with a material that returns best-state codes, so the
  existing plane patch/rank batteries should be untouched. That they *are*
  untouched is itself the check.
- **The regression that matters** — a 2-D mirror of
  `test_ladrunoBrick_asdconcrete_bend.py`: a plane-stress `ASDConcrete3D`
  bend on `LadrunoCST` and `LadrunoQuad`, asserting the analysis reaches
  the target displacement and that the fallback count stays at/near zero.
  This is `zone_a` (OpenSees/OpenSeesPy only, no gmsh).
- **`zone_b` end-to-end** — the corbel above, asserting `reached ≈ target`
  and `stopped != "divergence"`. Needs `apeGmsh`, so `zone_b`; artifacts and
  the harness are at `/study` on the build container, and the harness
  patches only `strut_tie._elements` so the mesh and ties stay the runner's.

**Ledgers, same PR:** a `LEDGER_quirks.md` edit correcting the verdict rows
and the 26/1/25 count, and a `LEDGER_implementations.md` note on the two
element rows. No `LEDGER_vanilla_files.md` row — both files are
fork-authored.

## Risks / open questions

> [!question]
> **The rationale citation in `LEDGER_quirks.md` looks stale.** It says
> "Deliberate, per ADR-33/34 (ASDConcrete3D's negative 'best-state' codes
> must not fail a step)", but `33_ladruno_dispbeamcolumn3d_hinge_adr.md` and
> `34_ladruno_cohesive_hinge_biaxial_adr.md` are hinge ADRs. The in-source
> comment in `LadrunoBrick.cpp` cites **ADR-86b** instead. Numbers get
> reused here, so one of the two pointers should be corrected while this
> table is being edited anyway.

> [!question]
> **Is the sentinel sufficient, or only necessary?** The evidence shows
> steps being cut spuriously; it does not prove that fixing it lets the
> corbel reach 6.77 mm. The crack-band characteristic length is a second,
> independent suspect: `LadrunoCST` overrides `getCharacteristicLength`
> with `√(2A)` and `LadrunoQuad` with the true `√A`, while `Tri31` uses
> upstream's — and both concrete models here are crack-band regularized.
> That difference is *not* addressed by this ADR and may be the larger
> effect. Re-measure both after the sentinel lands, before drawing any
> conclusion about element technology.

> [!important]
> **`LadrunoLST` / `BezierTri6` cannot currently be measured on this lane.**
> `set_order` is session-global in apeGmsh, so elevating the surface mesh to
> order 2 also turns the tie/bar/weld lines into 3-node elements and
> `CorotTruss` refuses them. Mixed order needs the compose route
> (`tie(method="mortar", enforce="equation")`). Until that exists, the
> 6-node plane elements are unreachable from `strut_tie`, which is why they
> are out of scope above rather than fixed blind.

> [!note]
> **`bbar` is not an option for this consumer.** Volumetric locking is a
> plane-strain / incompressible phenomenon, so the fork refuses
> `bbar` + `PlaneStress` at parse and apeSees raises before emit. A "quad
> bbar" run of a strut-and-tie model cannot exist; `std` and `ssp` are the
> plane-stress choices.

## Implementation log

*(empty — proposed, not started)*
