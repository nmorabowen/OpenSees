---
wp: WP-274
title: "A material or element cannot tell that DDM sensitivities are on: the SensitivityKey lives on the integrator"
pr: "#1207"
date: 2026-11-30
status: "open"
---
### A per-object "refuse a robust tangent under DDM" cannot be written inside the object

- **Bites:** anyone who wants an object to react to `sensitivityAlgorithm` (a refusal, a warning,
  a different tangent while sensitivities are computed).
- **Why:** `sensitivityAlgorithm` sets `Integrator::SensitivityKey` (`activateSensitivityKey()`);
  no `DomainComponent` holds a pointer to the integrator. `activateParameter(id)` reaches only the
  parameter's OWN target, but the DDM solve `K du/dθ = -∂R/∂θ` uses the converged tangent of EVERY
  object, so an object that is not a parameter target is still in the sensitivity — and never told.
  `Domain::getNumParameters() > 0` is no proxy: `parameter`/`updateParameter` users create
  parameters without any sensitivity.
- **What WP-274 does (D-B = REFUSE, owner 2026-11-30, revised from "warn" after review 08 §5):**
  the commands decide (`setParameter` DL and classic Tcl for the WP-274 tokens, `contactTangent`):
  `ladruno_tangent_switch::refuseRobustUnderDDM` reads `OPS_GetStaticIntegrator()` /
  `OPS_GetTransientIntegrator()` (`activateSensitivity()`) and refuses any switch to robust
  (value 0) with a named error BEFORE any object is touched; a switch to exact is allowed. The
  fallback recipe then cannot fall back: a failed step raises `TangentFallbackError(refused=True)`.
- **The gap, by design:** a model whose objects are robust when `sensitivityAlgorithm` is
  called (built robust — every default is the robust tangent — or switched before) runs DDM on
  the robust tangent, as it always could. `sensitivityAlgorithm` is not hooked: refusing it for
  any robust object would refuse every existing DDM deck built with defaults, and a switched
  object is indistinguishable from a default one. WP-274 refuses only the RUNTIME switch to
  robust while DDM is on.
- **Also not covered:** the `parameter` + `updateParameter` route (the parameter carries no
  token name to test).
