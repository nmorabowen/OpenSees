---
title: Runtime tangent switch — exact first, robust fallback (WP-274)
project: Ladruno
tags:
  - guide
  - dual-numbers
---

# Runtime tangent switch (WP-274)

Change the tangent of a material, an element or a contact **while the analysis runs**, with no
model rebuild. The converged answer does not move: Newton drives the residual to zero, the
residual does not depend on the tangent, and every dual WP proved its value path equal to the
double path bit for bit. Only the iteration path changes.

## The switches

Value `1` is the exact tangent, `0` the robust one. Anything else is refused.

| Object | Token | `1` | `0` |
|---|---|---|---|
| LadrunoSANISAND | `dualTangent` | `-dualTangent on` | TanType 2 (`mCep_Consistent`) |
| LadrunoRCConcrete | `dualTangent` | tangentMode 3 | the constructor's mode (default, `-secant`, `-numericalTangent`) |
| LadrunoHS | `cornerSens` | `-cornerSens dual` | `fd` |
| LadrunoBrick, BezierTet10, LadrunoUP (`-geom corot`) | `corotTangent` | consistent | v2.0 |
| any of them | `exactTangent` | the object's own switch | the object's own switch |
| mortar or NTS-segment contact | `contactTangent $tag exact` | `-geomtan` | `gram` (mortar) / `frozen` (NTS) |

```tcl
setParameter -val 0 -eleRange 1 5000 exactTangent    ;# everything in scope -> robust
setParameter -val 1 -ele 12 13 corotTangent          ;# element-level
setParameter -val 1 dualTangent                      ;# no selector: every element (WP-274 tokens only)
contactTangent 1 robust                              ;# mortar: gram; NTS: frozen
contactTangent 1                                     ;# readback: 1 exact, 0 robust
eleResponse 7 material 1 tangentMode                 ;# material readback
eleResponse 7 tangentMode                            ;# element: 1, 0, or -1 (not corot)
```

openseespy: `ops.setParameter('-val', 0, '-ele', 12, 'corotTangent')`,
`ops.contactTangent(1, 'exact')` (pass the mode as a string).

**Refusals fail the command** (Tcl error, Python exception) and name the reason: a SANISAND
that cannot run `-dualTangent` (IntScheme not 1 or 2, TanType not 2, `-implex`), `corotTangent`
without `-geom corot`, a contact `-tie`, a 2D pair, an NTS `-smoothNormal` contact, a token no
element in the selection has. The refusing object keeps its mode; objects earlier in the
selection are already switched. The umbrella skips objects where it has nothing to switch.

This strictness is **WP-274 scope only**: it applies to the four switch tokens. Any other
`setParameter` name behaves exactly as in vanilla (a refused update still returns OK; without a
selector the DL engines drop the name and classic Tcl does nothing). The general fix is #1204's
follow-up.

**When it acts:** at the next tangent formation (elements, contacts) or the next material update
(materials: the tangent formed before the next update is the previous mode's tangent of the
current state). Safe after a failed `analyze` (OpenSees has reverted to the last commit) and
between steps.

**Persistence:** the runtime value survives `database` save/restore on every object.

## The recipe: exact first, robust fallback

```python
import sys; sys.path.insert(0, r"<fork>/Ladruno_scripts")
from tangent_fallback import analyze_with_tangent_fallback
targets = [("all", "exactTangent"), ("contact", 1)]
n_fb = analyze_with_tangent_fallback(200, None, targets)          # static: analyze 1
n_fb = analyze_with_tangent_fallback(500, 0.01, targets, maxRetry=2, cutback=2)   # transient
```

```tcl
source <fork>/Ladruno_scripts/tangent_fallback.tcl
set nfb [analyze_with_tangent_fallback 200 {} {{all exactTangent} {contact 1}}]
```

Per step: `analyze 1` on the exact tangent. On failure: switch the targets to robust, retry (up
to `maxRetry` times; retry r in `cutback**r` sub-steps when `cutback` is given), then switch back
to exact. Returns the number of fallbacks; a step that fails every retry raises
`TangentFallbackError` (Tcl: an error). Targets: `("ele", tags, token)`, `("range", lo, hi,
token)`, `("all", token)`, `("contact", tag)`. A static `cutback` needs `set_increment(scale)`
(the helper cannot read the integrator's load increment).

Robust first (`robust=1, exact=0`) is supported but not recommended: research 06 and 07 measured
the exact tangent cheaper overall in almost every deck.

## DDM sensitivities

A DDM solve uses the converged tangent. A step that commits on the robust tangent has wrong
sensitivities, and `analyze` commits inside, so the recipe cannot restore exact first. The engine
REFUSES every switch to robust while `sensitivityAlgorithm` is on (owner decision D-B,
2026-11-30: refuse, not warn); a switch to exact is allowed. Under DDM the recipe therefore
cannot fall back: a failed step raises `TangentFallbackError` with `refused=True` and no retry.
The gap: objects that are robust when `sensitivityAlgorithm` is called (built robust, which is
every default, or switched before) run DDM on that tangent, as they always could. Pass `log=[]`
to the Python helper outside DDM to learn which steps
fell back.

## Not here

An engine-level automatic mode (owner decision D-C: after the recipe has been used on real
models); `updateParameter` / `parameter` routes still ignore refusals (#1204).
