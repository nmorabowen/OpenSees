"""analyze_with_tangent_fallback -- exact tangent first, robust tangent on a failed step (WP-274).

The runtime tangent switch (WP-274, dual-number program #1174) lets a script change the tangent of
a material, an element or a contact between steps, with no model rebuild. Newton converges to the
zero of the residual and the residual does not depend on the tangent, so a switch changes the PATH
of a step, never its converged answer beyond the convergence tolerance. This recipe uses that:

    every step runs on the EXACT tangent; when ``analyze`` fails, the targets switch to the ROBUST
    tangent and the step is retried (optionally in sub-steps); after the retry the targets switch
    back to exact for the next step.

Owner decision D-C (2026-11-30): this is a script recipe, not an engine-level automatic mode.

Targets (a list; each entry one of)::

    ("ele", [tags], token)        setParameter -val v -ele <tags> token
    ("range", lo, hi, token)      setParameter -val v -eleRange lo hi token
    ("all", token)                setParameter -val v token        (every element)
    ("contact", tag)              contactTangent tag exact|robust  (mortar or NTS segment)

``token`` is ``exactTangent`` (the umbrella: every WP-274 object of those elements that can switch)
or a per-feature token: ``dualTangent`` (LadrunoSANISAND, LadrunoRCConcrete), ``cornerSens``
(LadrunoHS), ``corotTangent`` (LadrunoBrick / BezierTet10 / LadrunoUP under ``-geom corot``).
Value 1 is exact, 0 robust; ``exact``/``robust`` swap them for a robust-first run (supported, not
recommended: research 06/07 measured the exact tangent cheaper in almost every deck).

Recipe (OpenSeesPy)::

    import sys; sys.path.insert(0, r"<fork>/Ladruno_scripts")
    from tangent_fallback import analyze_with_tangent_fallback
    n_fb = analyze_with_tangent_fallback(100, None, [("all", "exactTangent"), ("contact", 1)])

Caveats:
  * a refused switch raises TangentFallbackError (``refused`` = True, ``reason`` = why), with no
    retry: ``setParameter`` / ``contactTangent`` fail by name since WP-274;
  * under DDM sensitivities (``sensitivityAlgorithm``) the engine REFUSES every switch to the
    robust tangent (owner decision D-B, 2026-11-30: the sensitivities of a step that commits on a
    non-consistent tangent are wrong, and ``analyze`` commits). So under DDM the recipe cannot
    fall back: a failed step raises TangentFallbackError at once (the exact tangent stays on);
  * a static ``cutback`` needs ``set_increment(scale)``: the helper cannot read the integrator's
    load increment, so it asks the script to scale it (``scale`` = 1/n before the sub-steps, 1.0
    after).
"""


class TangentFallbackError(RuntimeError):
    """A step failed on the robust tangent too, after every retry -- or the switch itself was
    refused (``refused`` True; under DDM sensitivities a switch to robust always is, D-B)."""

    def __init__(self, step, code, fallbacks, reason=None):
        msg = (f"analyze_with_tangent_fallback: step {step} failed (analyze -> {code}) "
               f"after {fallbacks} fallback(s)")
        if reason:
            msg += f"; {reason}"
        super().__init__(msg)
        self.step, self.code, self.fallbacks = step, code, fallbacks
        self.refused, self.reason = reason is not None, reason


_REFUSED = ("the switch of the targets to {v} was REFUSED by the engine ({exc}); read the WARNING "
            "on stderr. Under DDM sensitivities (sensitivityAlgorithm) every switch to the robust "
            "tangent is refused by design (WP-274, D-B), so no fallback was attempted")


def _resolve_ops(ops):
    if ops is not None:
        return ops
    try:
        import opensees as mod          # the fork's opensees.pyd
    except ImportError:                 # pragma: no cover - openseespy layout
        from openseespy import opensees as mod
    return mod


def switch_targets(targets, value, ops=None):
    """Switch every target to ``value`` (1 exact, 0 robust). Raises on a refusal."""
    ops = _resolve_ops(ops)
    for t in targets:
        kind = t[0]
        if kind == "ele":
            tags, token = list(t[1]), t[2]
            ops.setParameter("-val", value, "-ele", *tags, token)
        elif kind == "range":
            ops.setParameter("-val", value, "-eleRange", int(t[1]), int(t[2]), t[3])
        elif kind == "all":
            ops.setParameter("-val", value, t[1])
        elif kind == "contact":
            ops.contactTangent(int(t[1]), "exact" if value else "robust")
        else:
            raise ValueError(f"unknown tangent target kind {kind!r} (ele|range|all|contact)")


def _step(ops, dt, nsub, set_increment):
    if dt is None:
        if nsub == 1:
            return ops.analyze(1)
        set_increment(1.0 / nsub)
        try:
            return ops.analyze(nsub)
        finally:
            set_increment(1.0)
    return ops.analyze(nsub, dt / nsub)


def analyze_with_tangent_fallback(nsteps, dt, targets, robust=0, exact=1, maxRetry=1, cutback=None,
                                  ops=None, set_increment=None, log=None):
    """Run ``nsteps`` steps exact-first with a robust fallback; return the number of fallbacks.

    ``dt`` None = a static analysis (``analyze(1)``), else transient (``analyze(1, dt)``).
    On a failed step: up to ``maxRetry`` retries on the robust tangent; retry r runs the step in
    ``cutback**r`` sub-steps when ``cutback`` (an int >= 2) is given, in one step otherwise. Every
    retry counts as one fallback. The targets go back to exact after the retries, failed or not.
    Raises TangentFallbackError if a step fails on every retry.
    """
    ops = _resolve_ops(ops)
    if cutback is not None:
        cutback = int(cutback)
        if cutback < 2:
            raise ValueError("cutback must be an int >= 2 (or None)")
        if dt is None and set_increment is None:
            raise ValueError("a static cutback needs set_increment(scale) (the helper cannot read "
                             "the integrator's load increment)")
    try:
        switch_targets(targets, exact, ops)
    except TangentFallbackError:
        raise
    except Exception as exc:                       # refused before the first step
        raise TangentFallbackError(-1, 0, 0, _REFUSED.format(v=exact, exc=exc)) from exc
    fallbacks = 0
    for k in range(int(nsteps)):
        code = _step(ops, dt, 1, set_increment)
        if code == 0:
            continue
        try:
            switch_targets(targets, robust, ops)
        except Exception as exc:                   # e.g. DDM on (D-B): fail the step honestly
            switch_targets(targets, exact, ops)    # undo a partial switch; exact is always allowed
            raise TangentFallbackError(k, code, fallbacks, _REFUSED.format(v=robust, exc=exc)) from exc
        try:
            for r in range(1, int(maxRetry) + 1):
                fallbacks += 1
                if log is not None:
                    log.append(k)
                nsub = cutback ** r if cutback is not None else 1
                code = _step(ops, dt, nsub, set_increment)
                if code == 0:
                    break
        finally:
            switch_targets(targets, exact, ops)
        if code != 0:
            raise TangentFallbackError(k, code, fallbacks)
    return fallbacks
