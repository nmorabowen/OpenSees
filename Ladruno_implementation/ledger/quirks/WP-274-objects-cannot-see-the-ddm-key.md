---
wp: WP-274
title: "A material or element cannot tell that DDM sensitivities are on: the SensitivityKey lives on the integrator"
pr: "#1207"
date: 2026-11-30
status: "open"
---
### A per-object "warn when a robust tangent is active under DDM" cannot be written inside the object

- **Bites:** anyone who wants an object to react to `sensitivityAlgorithm` (a warning, a refusal,
  a different tangent while sensitivities are computed).
- **Why:** `sensitivityAlgorithm` sets `Integrator::SensitivityKey` (`activateSensitivityKey()`);
  no `DomainComponent` holds a pointer to the integrator. `activateParameter(id)` reaches only the
  parameter's OWN target, but the DDM solve `K du/dθ = -∂R/∂θ` uses the converged tangent of EVERY
  object, so an object that is not a parameter target is still in the sensitivity — and never told.
  `Domain::getNumParameters() > 0` is no proxy: `parameter`/`updateParameter` users create
  parameters without any sensitivity.
- **What WP-274 does:** the D-B warning lives at the commands (`setParameter`, `contactTangent`):
  `ladruno_tangent_switch::sensitivityActive()` reads `OPS_GetStaticIntegrator()` /
  `OPS_GetTransientIntegrator()` (`activateSensitivity()`), and a switch to robust (value 0) that
  some object claimed warns once per process.
- **Not covered:** switching to robust BEFORE `sensitivityAlgorithm` is called (no warning), and
  the `parameter` + `updateParameter` route (the parameter carries no token name to test).
- **The recipe's limit:** `analyze` commits, and `-computeAtEachStep` computes the sensitivities
  inside it, so a step that falls back to the robust tangent commits wrong sensitivities; the
  recipe cannot restore exact "before the commit". Its `log=` argument names the steps.
