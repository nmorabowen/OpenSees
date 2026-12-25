---
title: LadrunoSANISAND — apeGmsh implementation spec (build order, acceptance, deck rules)
project: Ladruno
status: ready to implement — fork dependency MERGED (PR #767, #768, #771, #772)
priority: medium
adr: ADR 86
owner: nmora
tags:
  - apegmsh
  - emitter
  - implementation
  - material
  - sanisand
  - manzari-dafalias
  - soil
---

# LadrunoSANISAND — apeGmsh implementation spec

**Audience:** whoever implements the material in `apeGmsh`. This is the *build*
document — file by file, with acceptance criteria.

**Companions, and the reading order:**

| Doc | What it is | Read it when |
|---|---|---|
| [[86_ladruno_sanisand_adr]] | The spec and the source audit | You want to know *why* any of this exists |
| [[86_ladruno_sanisand_apegmsh_emitter_guide]] | The request and its rationale, in consumer language | First, if you have not read anything yet |
| **This file** | Build order, exact API, acceptance tests | You are writing the code |
| [[86_ladruno_sanisand_pr3_tripwire_memo]] | The two open formulation questions | Before you try to "improve" anything at low `p` |

---

## 0. Where apeGmsh actually is — read this before anything else

> **Correction, 2026-09-01.** An earlier revision of this file opened with two "scope
> findings" — that apeGmsh emitted no Manzari-family material, and that it had no
> `updateMaterialStage` verb — and built a two-phase work split on top of them. **Both
> were wrong, and the work split they justified is deleted.** They came from grepping the
> apeGmsh *working tree*, which sits on the unrelated branch
> `fix/gauss-multiplicity-continuum`; the relevant work lives on other branches. The
> lesson is worth keeping, because this fork's own ledgers make the same mistake:
> **a grep of one checkout is not a survey of a repository.**

### 0.1 Base branch

Work on **`claude/86-ladruno-sanisand-apegmsh-emitter-fba3b0`** — a branch already named
for this ADR, and already ahead of `main` (`git merge-base --is-ancestor main <branch>`
returns true). Do **not** branch from `main`: it has neither the soil materials nor the
stage verb, and you would rebuild both.

### 0.2 What already exists there

| Thing | Where | Consequence for this work |
|---|---|---|
| `class ManzariDafalias(NDMaterial)` | `material/nd.py:366` | **This is not a first-of-kind.** The 18 positionals and the 5-argument tail are already modelled, documented and validated. `LadrunoSANISAND` is a sibling, not a pioneer. |
| `class SAniSandMS(NDMaterial)` | `material/nd.py:519` | The family is established. Note ADR-86 §7.1: the *fork's* `OPS_SAniSandMSMaterial` silently drops `TolF`/`TolR` at 4–5 optionals — check whether this primitive can emit that shape. |
| `_validate_sanisand_bounds(...)` | `material/nd.py:334` | **Reuse it.** Do not write a parallel validation table. |
| `_MANZARI_TAIL_DEFAULTS` | `material/nd.py:323` | The all-or-nothing tail convention — adopt it, see §2.2. |
| `SanisandIntegrationWarning` | `material/nd.py:1069` | The scheme 3/5 warning is **already done**, with the 31–46 % anecdote already in the message. Do not re-add it; follow its precedent for the new warning in §2.1. |
| `updateMaterialStage` | `apesees.py` (7 hits), `emitter/{base,live,py,tcl}.py`, `_internal/compose.py` | **The stage verb exists and is fully wired through every emitter.** §4's rules are rules to follow, not a feature to build. |

### 0.3 What is missing

`LadrunoSANISAND` itself. That is the whole job — one dataclass beside an existing
sibling, reusing established helpers. It is a substantially smaller piece of work than
the earlier revision of this document claimed.

### 0.4 Two rows in the emitter guide are therefore **live**, not inert

The guide's §2 warning that apeGmsh *"has almost certainly been emitting decks that hit
at least the first rule"* stands — it emits Manzari decks, so it can. And §3.1's **RK45
golden-file row is live**: if any golden files were produced by `int_scheme=45` Manzari
decks, PR-2's void-ratio interpolant repair moves them by 6.33e-3 (~0.6 %) and they need
regenerating. **Check for those before doing anything else** — it is a correction, not a
regression, but it will look like one in CI.

---

## 1. Scope

**In:** one `NDMaterial` primitive, `LadrunoSANISAND`, emitted to both backends.

**Out**, and deliberately so:

- No `g.loads` / `g.constraints` / `g.masses` / FEMData work. It is a material; it lands
  in the material registry like any other.
- No new ndf handling. The 3D and PlaneStrain lanes (ND tags 33020 / 33021) are reached
  through the ordinary `getCopy("ThreeDimensional")` / `"PlaneStrain"` type strings.
  **apeGmsh never names the wrapper classes.**
- No parallel-specific wiring. The class is registered in the object broker, so MP and
  database restore work through the normal path.
- No new stage machinery — it exists (§0.2).

---

## 2. The primitive

Subclass or sibling of `ManzariDafalias`? **Sibling.** Python inheritance here would
couple the emitted command name to the class hierarchy for no gain, and the frozen
`slots=True` dataclass pattern in this module does not compose that way. Copy the field
block; share the *validation*, not the type.

**File:** `src/apeGmsh/opensees/material/nd.py`, immediately after `SAniSandMS`.

```python
@dataclass(frozen=True, kw_only=True, slots=True)
class LadrunoSANISAND(NDMaterial):
    r"""``nDMaterial LadrunoSANISAND`` — SANISAND with settable low-stress constants.

    OpenSees command (Ladruno fork, ``ND_TAG`` **33019** / 33020 3D / 33021 PS)::

        nDMaterial LadrunoSANISAND tag G0 nu e_init Mc c lambda_c e0 ksi \
            P_atm m h0 ch nb A0 nd z_max cz Rho \
            [IntScheme TanType JacoType TolF TolR] \
            [-Presidual pr] [-Pmin pmin] [-honorTolR 0|1]

    A thin subclass of :class:`ManzariDafalias` (Ghofrani & Arduino, U.
    Washington, after Dafalias & Manzari 2004). Its only difference from the
    base is that the two low-stress constants ``m_Presidual`` and ``m_Pmin``
    — hardcoded upstream, not settable, and (for the residual) not on the
    wire — become optional deck arguments, carried across the wire, and
    echoed at construction. Defaults ``0.0`` and ``1.0e-3 * P_atm``,
    following ``NTUASand02``: a cohesionless sand has no cohesion.

    The first 18 positionals and the 5-argument tail are **identical to**
    :class:`ManzariDafalias`, so a deck migrates by swapping the class.

    .. note::
       Fork-only. Emission produces a deck line on any build; the material is
       unavailable on stock ``openseespy`` and bites only at ``ops.run()``.

    .. warning::
       ``p_residual=0.0`` is the physically correct value and the **less
       numerically forgiving** one. A measured leg that converges at 400 steps
       with the vanilla residual needs 1200 with it at zero. Do not assume a
       step count carried over from a :class:`ManzariDafalias` deck still
       works. On a perfectly *proportional* strain path it is worse than a
       convergence failure — the material never yields at all and the analysis
       reports success (see the deck rules).
    """

    # 18 positionals — same names and order as ManzariDafalias
    G0: float
    nu: float
    e_init: float
    Mc: float
    c: float
    lambda_c: float
    e0: float
    ksi: float
    P_atm: float
    m: float
    h0: float
    Ch: float          # NOTE: capital-C `Ch`, matching ManzariDafalias
    nb: float
    A0: float
    nd: float
    z_max: float
    cz: float
    rho: float

    # the 5-argument tail — same defaults as ManzariDafalias
    int_scheme: int = 1
    tan_type: int = 0
    jaco_type: int = 1
    tol_f: float = 1e-7
    tol_r: float = 1e-7

    # the fork's two constants + the seam flag
    p_residual: float = 0.0
    p_min: float | None = None      # None -> resolved to 1.0e-3 * P_atm
    honor_tol_r: bool = False
```

Field-name note: use **`Ch`**, not `ch`, so the two primitives take interchangeable
kwargs. A user migrating a deck should be able to `**dataclasses.asdict(old)` into the
new class. That is also what makes acceptance test I3 (§5.3) a two-line test.

### 2.1 Validation — `__post_init__`

Reuse the existing helper, then add only what is new:

```python
    def __post_init__(self) -> None:
        _validate_sanisand_bounds(
            "LadrunoSANISAND",
            G0=self.G0, nu=self.nu, e_init=self.e_init, Mc=self.Mc,
            lambda_c=self.lambda_c, e0=self.e0, P_atm=self.P_atm,
            m=self.m, rho=self.rho,
        )
        if self.int_scheme not in (0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 45):
            raise ValueError(...)
        if self.int_scheme in (3, 5):
            warnings.warn(..., SanisandIntegrationWarning, stacklevel=2)

        # --- new to this class -------------------------------------------
        if self.p_residual < 0:
            raise ValueError(
                f"LadrunoSANISAND: p_residual must be >= 0, got "
                f"{self.p_residual!r}. It is an apparent cohesion "
                f"c = p_r*tan(phi); the fork parser also reserves negatives "
                f"for the -Pmin sentinel."
            )
        if self.p_min is not None and self.p_min <= 0:
            raise ValueError(
                f"LadrunoSANISAND: p_min must be > 0 if given, got "
                f"{self.p_min!r}. Pass None for the default 1.0e-3*P_atm."
            )
        if self.honor_tol_r and self.int_scheme not in _SCHEMES_REACHING_MODIFIED_EULER:
            warnings.warn(
                f"LadrunoSANISAND: honor_tol_r=True has NO EFFECT with "
                f"int_scheme={self.int_scheme}. The base seam it sets is read "
                f"at exactly one site, inside ManzariDafalias::ModifiedEuler(), "
                f"and this scheme does not route there. Use int_scheme=1.",
                SanisandIntegrationWarning, stacklevel=2,
            )
```

**Refuse, never clamp.** A silently corrected argument is the defect class ADR-86 exists
to eliminate — see §7.1 of the ADR, where `OPS_SAniSandMSMaterial` quietly drops `TolF`
and `TolR`.

The scheme set that actually reaches `ModifiedEuler`, from the fork's own dispatch trace
(`LadrunoSANISAND::schemeReachesModifiedEuler`) — **read the dispatch, not the names**:

```python
# 0 (MAXENE_MFE) and 1 (ModifiedEuler) route there; so does any value the
# base switch does not enumerate, via explicit_integrator's `default:`.
# 7 is named INT_MAXSTR_MFE and does NOT — its inner switch selects
# ForwardEuler in BOTH branches. 45 already honours mTolR unconditionally,
# which is WHY the seam was needed for ModifiedEuler and not for it.
_SCHEMES_REACHING_MODIFIED_EULER = frozenset({0, 1}) | frozenset(
    s for s in range(10, 100) if s != 45
)
```

### 2.2 `_emit` — tail all-or-nothing, then flags

```python
    def _emit(self, emitter: Emitter, tag: int) -> None:
        args: list[float | int | str] = [
            self.G0, self.nu, self.e_init, self.Mc, self.c, self.lambda_c,
            self.e0, self.ksi, self.P_atm, self.m, self.h0, self.Ch, self.nb,
            self.A0, self.nd, self.z_max, self.cz, self.rho,
        ]
        tail = (self.int_scheme, self.tan_type, self.jaco_type,
                self.tol_f, self.tol_r)
        if tail != _MANZARI_TAIL_DEFAULTS:
            args += tail
        # Flags LAST — a positional after a flag is a hard parse error.
        args += ["-Presidual", self.p_residual]
        args += ["-Pmin", self.p_min if self.p_min is not None
                 else 1.0e-3 * self.P_atm]
        args += ["-honorTolR", 1 if self.honor_tol_r else 0]
        emitter.nDMaterial("LadrunoSANISAND", tag, *args)

    def dependencies(self) -> tuple[Primitive, ...]:
        return ()
```

Four rules, each with a reason that has bitten someone:

1. **The tail is all-or-nothing**, reusing `_MANZARI_TAIL_DEFAULTS` — the established
   convention in this module, and correct: the parser reads the tail positionally, so a
   partial tail misaligns every argument after the gap.
2. **Flags come after the tail, never interleaved.** A positional optional following a
   `-flag` is a hard parse error in `OPS_LadrunoSANISAND`, by design. An omitted tail
   with flags present (`... $Rho -Presidual 0.0`) is legal and common.
3. **Always emit all three flags, even at their defaults.** The material echoes what it
   is running, so an explicit deck makes the log self-documenting — and more sharply,
   **`-Pmin` defaults to `1.0e-3 * P_atm`, ten times `ManzariDafalias`'s
   `1.0e-4 * P_atm`.** Any A/B between the two that does not pin `-Pmin` in *both* legs
   is moving two variables, not one.
4. **`p_min=None` resolves in the emitter, not via the fork's sentinel.** The fork's
   sentinel exists because `P_atm` is not known until its base constructor has run;
   apeGmsh knows `P_atm` at build time. Emitting the number keeps `-Pmin` out of the
   class of arguments whose value you must run the model to learn.

One interaction worth stating: **if you set `honor_tol_r=True` you almost certainly want
an explicit `tol_r`**, which forces the tail to be emitted anyway. The parser default is
`1e-7`, so `honor_tol_r=True` on an otherwise-default deck tightens the ModifiedEuler
substep tolerance by 1000× against vanilla's hardcoded `1e-4`.

---

## 3. Files to touch

| File | Change |
|---|---|
| `src/apeGmsh/opensees/material/nd.py` | The dataclass, after `SAniSandMS`. Add `"LadrunoSANISAND"` to `__all__`. |
| `tests/opensees/contract/test_nd_material_contract.py` | Append to `ALL_ND` **and** add a `_MINIMAL_KWARGS` entry — the parametrized suite then covers it automatically. Use Gorini's set (§6). |
| `tests/opensees/unit/primitives/test_materials_nd.py` | The §5.1 unit tests, beside the existing Manzari ones. |
| `tests/opensees/integration_ladruno/` | The §5.3 live test. Follow `test_pardiso_krylov_live.py` for the skip-if-no-fork idiom. |
| docs / mkdocs nav | Wherever `ManzariDafalias` is listed. |

No apeGmsh-side ADR is needed: this adds a primitive to an established family and
introduces no new architecture.

---

## 4. Deck rules — now rules, not a feature request

The stage verb exists (§0.2), so these are constraints on **generated decks**.

### 4.1 `updateMaterialStage` must be explicit, per tag, at every boundary

**`mElastFlag` is a `static` member of `ManzariDafalias`.** Constructing *any* material of
the family resets the stage flag for *every* instance in the process. So:

- Never rely on stage state surviving a later material construction.
- If materials are created lazily, or in a different order than the stage calls, the flag
  can be clobbered after it was set.
- Emit the call **per tag**, at each boundary — not once for the model.
- Upstream property of the whole UW family (`CycLiqCP`, `SAniSandMS`, `BoundingCamClay`,
  `DruckerPragerThermal`), not something the fork can fix in one material.

Under MP each rank is its own process, so the flag must be set on every rank — which the
ordinary emitted deck already achieves, since every rank runs the deck.

### 4.2 Do not shear during the elastic stage

If the stress ratio `η = q/p` is already above `M_c` when the deck flips to stage 1,
`Elastic2Plastic` **silently raises `M_c`** to accommodate it — measured on our own deck
at **1.3309 → 1.99878, a 50 % inflation, once per Gauss point**. From then on the material
runs against a bounding surface that is not the one that was calibrated. (The fork
restored a warning at that site in PR #714, so it is visible now — the numerics are
deliberately unchanged.)

Ordinary K₀ gravity is safe: at K₀ = 0.5, `η = 0.75` against `M_c = 1.331`. What is *not*
safe is a deviatoric strain ramp during stage 0 — exactly what a naive single-element
calibration deck does.

**The ordering any generated deck must produce:**

1. stage 0, isotropic or K₀ consolidation to the target confinement, run to equilibrium
2. `updateMaterialStage -material <tag> -stage 1`
3. the deviatoric / cyclic history

Our own test decks were rebuilt around this ordering: **zero** inflation events, where the
previous ordering produced 8 per leg.

### 4.3 A proportional strain ramp with `p_residual = 0` never yields

Every *elastic* step re-sets the back-stress ratio to `s/(p + p_r)`. On a perfectly
proportional strain path the stress path is exactly radial, so with `p_r = 0` that ratio
is constant along the ray — the yield surface is welded to the stress and the yield
function stays negative **forever**. Zero plastic strain, on every integration scheme,
**with the analysis converging and reporting success throughout.**

An emitter hits this on single-element calibration or verification decks: staged gravity,
then one proportional strain ramp — a very natural thing for a mesh tool to generate.

**Mitigation is the §4.2 ordering** — confining hydrostatically first leaves `α = 0` at
the flip, so the material yields normally.

This is a property of *proportional decks*, not of `p_r = 0`. `NTUASand02` ships
`p_r = 0` with identical code and is used for staged foundation work, where the stress
direction changes constantly and the freeze never occurs.

> **If apeGmsh ships single-element verification decks for this family, they must confine
> first.** That is the one place a mesh tool can get this wrong systematically.

---

## 5. Acceptance

### 5.1 Unit — emission shape (no fork build needed)

Use `RecordingEmitter`.

| # | Assertion | Fails before what |
|---|---|---|
| U1 | Default construction emits 18 positionals, **no tail**, then `-Presidual 0.0 -Pmin <1e-3·P_atm> -honorTolR 0` in that order | any flag/positional interleave, or a spurious tail |
| U2 | Changing any one tail field emits **all five** | a partial tail, which misaligns everything after it |
| U3 | Every `-flag` token appears at an index greater than every numeric positional | rule 2 of §2.2 |
| U4 | `p_min=None` emits the **resolved number**, not a sentinel and not `None` | rule 4 of §2.2 |
| U5 | `p_min=0.0` raises; `p_residual=-1.0` raises | refuse-don't-clamp |
| U6 | `honor_tol_r=True, int_scheme=45` warns; `int_scheme=1` does not | §2.1's cross-field check |
| U7 | The 18 positionals come out in **deck order** — assert against a literal list, not `dataclasses.fields` | a field reorder silently permuting the deck |
| U8 | `LadrunoSANISAND(**asdict(manzari_instance), …)` constructs | the field-name drift §2 warns about |

U7 earns its keep: a reordered field would still type-check, still round-trip, and would
quietly swap `nb` with `A0`.

### 5.2 Contract

Appending to `ALL_ND` plus `_MINIMAL_KWARGS` gets dataclass shape, the two abstract
methods, the repr type-token and family parentage for free.

### 5.3 Integration — against a real fork build

Skip if the fork binary is absent, as `tests/opensees/integration_ladruno/` already does.

| # | Assertion |
|---|---|
| **I1** | With `p_residual` and `p_min` pinned to vanilla's values (`1.0e-2·P_atm`, `1.0e-4·P_atm`) and `honor_tol_r=False`, a `LadrunoSANISAND` deck reproduces the equivalent `ManzariDafalias` deck **bit-identically**. This is the fork's own G1 gate — and because **both primitives live in the same module**, it is a genuinely cheap test here: build one parameter dict, emit it twice. If it fails, the emitter is not emitting what it thinks it is. |
| I2 | The fork's construction echo names `p_residual = 0` and the resolved `p_min` — i.e. **what apeGmsh emitted is what the material reports running**. Asserting on the echo is the point of the echo. |
| I3 | The §4.2 ordering produces **zero** `Elastic2Plastic` inflation warnings; the naive ordering produces some. |
| I4 | A proportional-ramp deck at `p_residual=0` either yields, or the test asserts the known freeze so the behaviour is documented rather than discovered. |

**I1 is load-bearing.** It is what licenses saying the two materials differ in exactly one
constant.

---

## 6. Reference deck

Gorini's calibrated set — used throughout the fork's own verification, so a deck built
from it is comparable against numbers in [[86_ladruno_sanisand_adr]] §5.

```
G0 264.32   nu 0.3129   e_init 0.6944   Mc 1.33090   c 0.71    lambda_c 0.027
e0 0.83     ksi 0.45    P_atm 101.0     m 0.005      h0 1.3    ch 0.968
nb 3.5      A0 0.05     nd 5.75         z_max 12.5   cz 1100.0 Rho 2.0
```

Units are **kPa** — and that matters more than it looks. The `D_factor` repair (ADR-86
D5b) is an exact no-op at `P_atm = 101` and only there; a deck declaring `P_atm = 101.3`
shifts about 1.3 % in `D_factor` at 1 kPa. Emit `101.0` unless you have a reason, and if
you have one, say so in the deck.

```python
sand = LadrunoSANISAND(
    G0=264.32, nu=0.3129, e_init=0.6944, Mc=1.33090, c=0.71, lambda_c=0.027,
    e0=0.83, ksi=0.45, P_atm=101.0, m=0.005, h0=1.3, Ch=0.968,
    nb=3.5, A0=0.05, nd=5.75, z_max=12.5, cz=1100.0, rho=2.0,
    int_scheme=1,       # ModifiedEuler; 45 (RK45 Sloan) also error-controlled
    p_residual=0.0,     # emitted always
    p_min=None,         # -> 0.101; emitted always
)
```

`int_scheme` 3 and 5 already raise `SanisandIntegrationWarning` on the existing
primitives — that machinery carries over unchanged.

---

## 7. What apeGmsh must NOT try to fix

Two questions are open on the fork side, measured and deliberately not taken. Both are
*formulation* changes. **Do not work around either in the emitter** — an emitter-side
compensation would be invisible to everyone reading the deck.

- **D5a — the `D_factor` sigmoid's shape.** With `p_residual = 0`, the sigmoid's
  suppression floor drops from 0.4278 to 4.830e-4 — a factor of **886** — because
  vanilla's residual pressure was bounding it from below. Measured on our own deck: min
  `D_factor` along the path 0.7227 vs 0.0016821. Whether the sigmoid should exist at all
  once the residual pressure is zero is a question for the model's authors.
- **§7.3 — the elastic `G` void ratio.** `GetElasticModuli` uses `m_e_init` where the
  paper says the current `e`. A seam is open in vanilla and deliberately unwired, because
  fixing it moves `G0 = 264.32`, which was fitted against the frozen form.

---

## Log

- 2026-09-01 — Written from [[86_ladruno_sanisand_apegmsh_emitter_guide]] plus a survey of
  the apeGmsh tree.
- 2026-09-01 — **§0 rewritten; both of the original "scope findings" were WRONG.** The
  first revision claimed apeGmsh emitted no Manzari-family material and had no
  `updateMaterialStage` verb, and split the work into a primitive (W1) and a stage verb
  (W2) on that basis. In fact branch
  `claude/86-ladruno-sanisand-apegmsh-emitter-fba3b0` — already named for this ADR and
  already ahead of `main` — carries `ManzariDafalias` and `SAniSandMS` primitives with
  `_validate_sanisand_bounds`, `_MANZARI_TAIL_DEFAULTS` and `SanisandIntegrationWarning`,
  **and** `updateMaterialStage` wired through `apesees.py`, all three emitters and
  `compose.py`. The error came from grepping the apeGmsh working tree, which sits on the
  unrelated branch `fix/gauss-multiplicity-continuum`. **W1/W2 deleted; the job is one
  dataclass beside an existing sibling.** Consequences that flipped with the correction:
  the tail convention is all-or-nothing (not always-emit-five), validation is shared not
  rewritten, the guide's rule-1 warning and its RK45 golden-file row are **live** rather
  than inert, and acceptance test I1 became cheap because both primitives sit in one
  module.
