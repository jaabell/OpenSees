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

LadrunoSANISAND's default mode (WP-278): a point built without ``-dualTangent`` runs mode 2, the
dual tangent with a safe first step after a stage flip (``tangentMode`` reads ``[1, 2]``). The
recipe reads those points before it switches anything, and every time it switches the targets to
exact (1) it puts them back to 2, so the deck keeps its default: ``setParameter -val 2 ...
dualTangent``. Under DDM sensitivities 2 is refused like 0 (its safe step commits on the robust
tangent), so there they stay on 1, the exact tangent.

Caveats:
  * a refused switch raises TangentFallbackError (``refused`` = True, ``reason`` = why), with no
    retry: ``setParameter`` / ``contactTangent`` fail by name since WP-274;
  * under DDM sensitivities (``sensitivityAlgorithm``) the engine REFUSES every switch to the
    robust tangent (owner decision D-B, 2026-11-30: the sensitivities of a step that commits on a
    non-consistent tangent are wrong, and ``analyze`` commits). So under DDM the recipe cannot
    fall back: a failed step raises TangentFallbackError at once (the exact tangent stays on);
  * OpenSeesMP (``openseesmp.pyd``; every rank runs the script on its own Domain): pass each rank
    its OWN targets (a rank whose elements have no such switch refuses an ``("all", token)``
    target: "no element claimed"). Every decision is reduced across the ranks (``getNP`` /
    ``send`` / ``recv`` / ``Bcast``): a failed step falls back on every rank or none, a switch
    refused on any rank stops every rank, and a step that fails on SOME ranks only raises
    everywhere (the committed states already differ). An element-local refusal INSIDE ``analyze``
    (a material returning LADRUNO_MATERIAL_REFUSED) can still desynchronize the ranks inside the
    solve, before the recipe sees a return code: that is outside its reach;
  * a static ``cutback`` needs ``set_increment(scale)``: the helper cannot read the integrator's
    load increment, so it asks the script to scale it (``scale`` = 1/n before the sub-steps, 1.0
    after).
"""



class TangentFallbackError(RuntimeError):
    """A step failed on the robust tangent too, after every retry -- or the switch itself was
    refused (``refused`` True; under DDM sensitivities a switch to robust always is, D-B).

    ``committed`` is the fraction of the failed step that IS committed: cut-back sub-steps that
    converged stay committed, so the model sits at t_n + committed * dt (static: the load factor
    advanced by committed increments). 0 when nothing of the step was committed."""

    def __init__(self, step, code, fallbacks, reason=None, committed=0.0):
        msg = (f"analyze_with_tangent_fallback: step {step} failed (analyze -> {code}) "
               f"after {fallbacks} fallback(s)")
        if committed:
            msg += (f"; {committed:g} of the step is COMMITTED (converged cut-back sub-steps): the "
                    f"model is at t_n + {committed:g} * dt, not at the last full step")
        if reason:
            msg += f"; {reason}"
        super().__init__(msg)
        self.step, self.code, self.fallbacks, self.committed = step, code, fallbacks, committed
        self.refused, self.reason = reason is not None, reason


_REFUSED = ("the switch of the targets to {v} was REFUSED by the engine ({exc}); read the WARNING "
            "on stderr. Under DDM sensitivities every switch to the robust tangent is refused by "
            "design (WP-274, D-B), so no fallback was attempted. Targets listed BEFORE the refusing "
            "one may have switched: the recipe switched them back to {back}")


def _resolve_ops(ops):
    if ops is not None:
        return ops
    try:
        import opensees as mod          # the fork's opensees.pyd
    except ImportError:                 # pragma: no cover - openseespy layout
        from openseespy import opensees as mod
    return mod


def _default_points(targets, ops):
    """WP-278: the (element, point) pairs in the targets whose LadrunoSANISAND runs mode 2 (the
    default: ``tangentMode`` reads [1, 2]). Only `dualTangent` / `exactTangent` targets; an engine
    or mock without ``getEleTags`` / ``eleResponse`` has none."""
    eles = set()
    for t in targets:
        if t[0] == "contact" or t[-1] not in ("dualTangent", "exactTangent"):
            continue
        try:
            if t[0] == "ele":
                eles.update(int(e) for e in t[1])
            else:
                tags = [int(e) for e in ops.getEleTags()]
                eles.update(e for e in tags if t[0] == "all" or int(t[1]) <= e <= int(t[2]))
        except Exception:                          # no getEleTags (a mock): nothing to read
            return []
    pts = []
    for e in sorted(eles):
        for gp in range(1, 65):
            try:
                m = ops.eleResponse(e, "material", str(gp), "tangentMode")
            except Exception:
                m = None
            m = list(m) if isinstance(m, (list, tuple)) else []
            if not m:
                break
            if len(m) == 2 and m[0] == 1.0 and m[1] == 2.0:
                pts.append((e, gp))
    return pts


def _restore_default(points, ops):
    """Put the mode-2 points back to 2 (a whole element in one command when all its points are)."""
    by_ele = {}
    for e, gp in points:
        by_ele.setdefault(e, []).append(gp)
    for e, gps in by_ele.items():
        n = 0
        while True:                                # how many points the element has
            try:
                m = ops.eleResponse(e, "material", str(n + 1), "tangentMode")
            except Exception:
                m = None
            if not (isinstance(m, (list, tuple)) and len(m)):
                break
            n += 1
        if len(gps) == n:
            ops.setParameter("-val", 2, "-ele", e, "dualTangent")
        else:
            for gp in gps:
                ops.setParameter("-val", 2, "-ele", e, "material", str(gp), "dualTangent")


def switch_targets(targets, value, ops=None, default_points=()):
    """Switch every target to ``value`` (1 exact, 0 robust). Raises on a refusal (targets before
    the refusing one stay switched: the caller restores them). WP-278: after a switch to 1, the
    ``default_points`` (LadrunoSANISAND points that ran mode 2) go back to 2."""
    ops = _resolve_ops(ops)
    for t in targets:
        kind = t[0]
        if kind == "ele":
            tags, token = list(t[1]), t[2]
            if not tags:
                raise ValueError(f"tangent target {t!r}: an empty element list (setParameter would "
                                 "switch EVERY element)")
            ops.setParameter("-val", value, "-ele", *tags, token)
        elif kind == "range":
            ops.setParameter("-val", value, "-eleRange", int(t[1]), int(t[2]), t[3])
        elif kind == "all":
            ops.setParameter("-val", value, t[1])
        elif kind == "contact":
            ops.contactTangent(int(t[1]), "exact" if value else "robust")
        else:
            raise ValueError(f"unknown tangent target kind {kind!r} (ele|range|all|contact)")
    if value == 1 and default_points:
        _restore_default(default_points, ops)


# ---- OpenSeesMP (openseesmp.pyd): every rank runs this on its own Domain. Each DECISION the
# recipe takes (did the step fail? was a switch refused?) is reduced across the ranks, so every
# rank takes the same branch; a rank-local decision would desynchronize the ranks and deadlock
# the next collective solve. Sequential engines (no getNP, or getNP() == 1) skip all of it.
def _nproc(ops):
    try:
        return int(ops.getNP())
    except Exception:                              # sequential pyd / mocks: no MP commands
        return 1


def _scalar(v):
    return float(v[0] if isinstance(v, (list, tuple)) else v)


def _mp_sum(ops, x):
    """Sum of x over the ranks, the same on every rank (rank 0 gathers, then broadcasts)."""
    np_, pid = _nproc(ops), int(ops.getPID())
    if pid == 0:
        tot = float(x)
        for p in range(1, np_):
            tot += _scalar(ops.recv("-pid", p))
        ops.Bcast(tot)
        return tot
    ops.send("-pid", 0, float(x))
    return _scalar(ops.Bcast())


def _agree(ops, code, k):
    """The analyze code every rank acts on. All ranks failed -> a failure everywhere; none -> 0;
    SOME -> the committed states already differ (the failed ranks reverted, the others committed):
    no consistent continuation exists, so every rank raises."""
    np_ = _nproc(ops)
    if np_ < 2:
        return code
    nfail = int(round(_mp_sum(ops, 1.0 if code != 0 else 0.0)))
    if nfail == 0:
        return 0
    if nfail == np_:
        return code if code != 0 else -3
    raise TangentFallbackError(k, code, 0, f"OpenSeesMP: analyze failed on {nfail} of {np_} "
                               "ranks only; the ranks' committed states differ and the recipe "
                               "cannot continue consistently")


def _substeps(ops, dt, nsub, set_increment, frac, k=0):
    """Run the fraction ``frac`` of the nominal step as ``nsub`` equal sub-steps, ONE analyze at a
    time (each converged sub-step commits). Returns (code, the fraction now committed)."""
    h = frac / nsub
    scaled = dt is None and h != 1.0
    if scaled:
        set_increment(h)
    try:
        for i in range(nsub):
            code = ops.analyze(1) if dt is None else ops.analyze(1, dt * h)
            code = _agree(ops, code, k)
            if code != 0:
                return code, i * h
        return 0, frac
    finally:
        if scaled:
            set_increment(1.0)


def _switch_or_raise(targets, value, back, ops, k, code, fallbacks, committed, dflt=()):
    err = None
    try:
        switch_targets(targets, value, ops, dflt)
    except ValueError:
        raise
    except Exception as exc:                       # refused (e.g. D-B under DDM)
        err = exc
    if _nproc(ops) > 1:                            # MP: a refusal on ANY rank stops every rank
        nref = int(round(_mp_sum(ops, 1.0 if err is not None else 0.0)))
        if nref > 0 and err is None:
            err = RuntimeError(f"refused on {nref} other rank(s)")
    if err is not None:
        if back is not None:
            switch_targets(targets, back, ops, dflt)   # undo a partial switch; exact is always allowed
        raise TangentFallbackError(k, code, fallbacks, _REFUSED.format(v=value, exc=err, back=back),
                                   committed) from err


def analyze_with_tangent_fallback(nsteps, dt, targets, robust=0, exact=1, maxRetry=1, cutback=None,
                                  ops=None, set_increment=None, log=None):
    """Run ``nsteps`` steps exact-first with a robust fallback; return the number of fallbacks.

    ``dt`` None = a static analysis (``analyze(1)``), else transient (``analyze(1, dt)``).
    On a failed step: up to ``maxRetry`` retries on the robust tangent. Retry r runs what is LEFT
    of the step in ``cutback**r`` equal sub-steps when ``cutback`` (an int >= 2) is given, in one
    step otherwise; sub-steps run one ``analyze`` at a time and the converged ones stay committed,
    so the next retry covers only the remainder and every step ends exactly on the step grid.
    Every retry counts as one fallback. The targets go back to exact after the retries, failed or
    not. Raises TangentFallbackError if a step fails on every retry (``committed`` says how much
    of it is committed) or if a switch is refused.
    """
    ops = _resolve_ops(ops)
    if cutback is not None:
        cutback = int(cutback)
        if cutback < 2:
            raise ValueError("cutback must be an int >= 2 (or None)")
        if dt is None and set_increment is None:
            raise ValueError("a static cutback needs set_increment(scale) (the helper cannot read "
                             "the integrator's load increment)")
    dflt = _default_points(targets, ops)              # WP-278: SANISAND points on mode 2
    try:
        _switch_or_raise(targets, exact, None, ops, -1, 0, 0, 0.0, dflt)
    except TangentFallbackError:
        if not dflt:
            raise
        dflt = []                                  # DDM refuses 2: those points stay on 1 (exact)
        _switch_or_raise(targets, exact, None, ops, -1, 0, 0, 0.0)
    fallbacks = 0
    for k in range(int(nsteps)):
        code, _ = _substeps(ops, dt, 1, set_increment, 1.0, k)
        if code == 0:
            continue
        _switch_or_raise(targets, robust, exact, ops, k, code, fallbacks, 0.0, dflt)
        done = 0.0
        try:
            for r in range(1, int(maxRetry) + 1):
                fallbacks += 1
                if log is not None:
                    log.append(k)
                nsub = cutback ** r if cutback is not None else 1
                code, now = _substeps(ops, dt, nsub, set_increment, 1.0 - done, k)
                done += now
                if code == 0:
                    break
        finally:
            switch_targets(targets, exact, ops, dflt)
        if code != 0:
            raise TangentFallbackError(k, code, fallbacks, committed=done)
    return fallbacks
