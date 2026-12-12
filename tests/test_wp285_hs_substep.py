# ------------------------------------------------------------------------------
# Ladruno OpenSees fork — file added by the Ladruno project
# Author:    Nicolas Mora Bowen — APE Ingenieria (ladruno.com)
# Provenance: Original fork-authored source; not present in upstream OpenSees.
# License:   See root LICENSE.md (upstream academic/non-commercial terms apply
#            to upstream-derived portions; fork additions are (c) the author).
# ------------------------------------------------------------------------------
"""WP-285 gap G14: optional substepping of the stiffness scale with local error control (-substep).

The default return map freezes the elastic moduli at the committed stress (Ge = Gur_ref s(sig_n)):
a forward-Euler predictor on the hypoelastic scale s, so its error is first order in the step
size. In the soft-clay oedometer below (m = 1, c = 4, phi = 23: s runs from 0.086 at zero stress to
about 2.3 at 400 kPa) the default is 4-9 % off at 16 load steps and still 0.25-0.63 % off its
step-converged limit at 256.

`-substep <tol>` (tol = 1e-k, k = 1..12; parse time only, exclusive with -implex) integrates each
material call in substeps, each a pair of default return maps: pass 1 with s(sig_start), pass 2
with s_m = (s(sig_start) + s(sig_pass1)) / 2 (modified Euler), error = max(|dsig|, |dp_p|,
3 Gur_ref s_m |dgamma_p|) / max(|sig|, p_min), accepted at err <= tol (Sloan-type step control).
The tangent is the exact derivative of pass 2 (with ds_m/deps) for one substep, else a forward FD
of the substepped map with the accepted schedule frozen. A committed stress outside the admissible
set (p < p_cut, a stress-free cohesionless start; or any stress in the strength-reduction mode) is
first returned with a zero strain increment. The default path is unchanged (option off).

Every deck names -cornerSens, so no result depends on the parser default (fd; a WP-285 flip to dual
was reverted in review; the prototype numbers were taken with fd). The oedometer gate runs both.

Measured on the build before the fix (ladrunoBuild 60e361f2c = WP-285 G08): every option-on test
fails at nDMaterial ("unknown option '-substep'"); the control and the refusals pass (the refusals
trivially, the option being unknown). Default, clay: N = 16 against N = 256 is +4.275 % (eps@400) /
-7.649 % (swing) from -sig0 10 and +8.666 / -7.839 % stress-free; N = 256 against the Richardson
value is +0.253 / -0.526 % and +0.474 / -0.535 %.

Measured after the fix (2026-12-10), -substep 1e-4, fd and dual alike: N = 16 against N = 256 at
most 0.0059 % (clay, swing from -sig0 10) and 0.0012 % (sand); N = 64 at most 0.0048 %; substep
N = 256 against the Richardson value of the default -0.0054 / -0.0123 / +0.0283 % (eps@400, eps@50,
swing; -sig0 10) and +0.0279 / +0.0296 / +0.0166 % (stress-free). Not gated: N = 1 converged for
every leg; N = 4 converges for sand, and for clay Newton fails (100 iterations) in the first unload
step from both starts (a 2-cycle in the prototype). The first N = 16 clay step takes 34 substeps
(3 rejected); stress-free sand 205 (projected).

Review round 1 (2026-12-10): a substep that still fails its error test at dT_min refuses the call
(it was force-accepted and counted). Measured after: from the stress-free start N = 1 and N = 4
refuse in the first load step, clay and sand (before, they converged with substeps forced at
dT_min); from -sig0 10 nothing moved (sand N = 1, 4 and clay N = 1 converge, clay N = 4 still
2-cycles in the first unload step); every N >= 16 deck is unchanged. A halving driver recovers the
stress-free decks from one step: clay 4 halvings, sand 3, the unload in one step; eps@400 / swing
within 1.3e-6 / 3.6e-5 (clay) and 6.3e-6 / 1.8e-5 (sand, not gated) of N = 256.
"""
import math

import numpy as np
import pytest

from _testbed import ops

pytestmark = [pytest.mark.zone_a]

# ---------------------------------------------------------------------------------------------
# Tolerances, fixed 2026-12-10 before the first fork run, each with its reason.
# ---------------------------------------------------------------------------------------------
# GAPS.md G14 probe plan: "Step-insensitive: differences below 1 % for N >= 4". N = 4 is not gated:
# with the option, plain Newton 2-cycles in the first clay unload step (an elastic and a
# plastic-reload iterate across the reversal kink; documented in 210 Known Differences, an owner
# decision). The prototype gives <= 0.01 % at N = 16.
TOL_STEP = 1.0e-2           # |x(N) - x(256)| / |x(256)| for N = 16, 64; x = eps@400, swing
# Independent verifier: the first-order Richardson value (4 d256 - d64) / 3 of the DEFAULT runs (the
# step-converged default). A fit E = a/N + b/N^2 puts its remainder at 0.01-0.03 %; the prototype
# substep N = 256 is within 0.03 %. The default N = 256 itself is 0.25-0.63 % off, so the bar also
# shows the option beats 256 default steps.
TOL_RICH = 1.0e-3           # |substep(256) - R| / |R| for eps@400, eps@50, swing
# Control (option off): the deck discriminates only if the default is step-sensitive on it. On the
# build before the fix default N = 16 vs N = 256 is 4.3 / 7.6 % (-sig0 10) and 8.7 / 7.8 % (free).
CONTROL_MIN = 3.0e-2        # default: max(|d eps@400|, |d swing|) relative > 3 %
# Review round 1 (WP-285): a substep that still fails its error test at dT_min REFUSES (the global
# step is cut); it is never force-accepted (the bounded-work rule of the material guide; SANISAND
# ModifiedEuler force-accepted there, WP-127 finding C, WP-129). Fixed 2026-12-10 before the run:
# the stress-free clay deck in ONE load step must refuse (on the build before the review its
# converged call force-accepted 3 substeps at dT_min, substepStats slot 2 = 3); a cut-back driver
# from that one step (halve a failed step, never grow) must complete the load and the unload within
# CUT_MAX halvings per phase and land within TOL_STEP of N = 256, the oedometer gate's bar. CUT_MAX:
# no call of the N >= 16 decks reaches dT_min (the G14 design harness counted 0 forced substeps over
# every call at N = 16, 64, 256), so 1/16 of the load needs 4 halvings; 8 leaves margin and bounds
# the run.
CUT_MAX = 8

TOL = 1.0e-4
SUBSTEP = ["-substep", TOL]
CUBE = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
CLAY = [3000.0, 2000.0, 12000.0, 1.0, 4.0, 23.0, 0.0, "-nu", 0.2, "-pref", 100.0, "-Rf", 0.9, "-K0nc", 0.61]
SAND = [30000.0, 30000.0, 90000.0, 0.5, 0.0, 35.0, 5.0]
MATS = {"clay": CLAY, "sand": SAND}
STARTS = {"sig0_10": 10.0, "free": None}

_CACHE: dict = {}


def _oedo_build(mat, start, corner, substep, N):
    """The oedometer deck of the G14 probe (probe_skeptic.py oedo_one): a stdBrick unit cube, nodes
    fixed in x and y, z fixed at z = 0; a constant pattern of -sig0 on the top nodes, then a linear
    ramp to 400 kPa in N steps."""
    sig0 = STARTS[start]
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for i, (x, y, z) in enumerate(CUBE, 1):
        ops.node(i, float(x), float(y), float(z))
        ops.fix(i, 1, 1, int(z == 0))
    args = ["LadrunoHS", 1, *MATS[mat], "-cornerSens", corner]
    if sig0 is not None:
        args += ["-sig0", sig0]
    if substep:
        args += SUBSTEP
    ops.nDMaterial(*args)
    ops.element("stdBrick", 1, *range(1, 9), 1)
    s0 = sig0 or 0.0
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    for n in (5, 6, 7, 8):
        ops.load(n, 0.0, 0.0, -0.25 * s0)
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    for n in (5, 6, 7, 8):
        ops.load(n, 0.0, 0.0, -0.25 * (400.0 - s0))
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-12, 100, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0 / N)
    ops.analysis("Static")


def _oedo_unload(N):
    """loadConst, then unload 350 kPa in N steps (down to 50 kPa)."""
    ops.loadConst("-time", 0.0)
    ops.timeSeries("Linear", 3)
    ops.pattern("Plain", 3, 3)
    for n in (5, 6, 7, 8):
        ops.load(n, 0.0, 0.0, 0.25 * 350.0)
    ops.integrator("LoadControl", 1.0 / N)
    return ops.analyze(N) == 0


def _oedo(mat, start, N, corner="fd", substep=True):
    key = (mat, start, N, corner, substep)
    if key not in _CACHE:
        _oedo_build(mat, start, corner, substep, N)
        ok_load = ops.analyze(N) == 0
        e400 = -ops.nodeDisp(5, 3)
        ok_unload = ok_load and _oedo_unload(N)
        e50 = -ops.nodeDisp(5, 3)
        ops.wipe()
        _CACHE[key] = dict(ok=ok_load and ok_unload, e400=e400, e50=e50, swing=e400 - e50)
    return _CACHE[key]


def _rel(a, b):
    return abs(a - b) / abs(b)


@pytest.mark.parametrize("corner", ["fd", "dual"])
@pytest.mark.parametrize("start", list(STARTS))
@pytest.mark.parametrize("mat", list(MATS))
def test_g14_oedometer_step_insensitive(mat, start, corner):
    """With -substep 1e-4, N = 16 and 64 load (and unload) steps land within 1 % of N = 256 in
    eps@400 and in the unload swing; every run converges. The sand legs guard the zero-strain
    projection of the stress-free cohesionless start (the default failed that deck at N = 1, 4, 16
    before WP-285 G07; since G07 it converges there, step-sensitive: eps@400 0.1418 / 0.0452 /
    0.0209, test_wp285_hs_tension_apex.py's guard)."""
    ref = _oedo(mat, start, 256, corner)
    assert ref["ok"], (mat, start, corner, 256, ref)
    for N in (16, 64):
        r = _oedo(mat, start, N, corner)
        assert r["ok"], (mat, start, corner, N, r)
        for x in ("e400", "swing"):
            assert _rel(r[x], ref[x]) <= TOL_STEP, (mat, start, corner, N, x, r[x], ref[x])


@pytest.mark.parametrize("start", list(STARTS))
def test_g14_substep_matches_step_converged_default(start):
    """Substep N = 256 against the step-converged DEFAULT (first-order Richardson of default N = 64
    and N = 256): within 0.1 % in eps@400, eps@50 and the swing."""
    d64 = _oedo("clay", start, 64, substep=False)
    d256 = _oedo("clay", start, 256, substep=False)
    s256 = _oedo("clay", start, 256)
    assert d64["ok"] and d256["ok"] and s256["ok"], (d64, d256, s256)
    for x in ("e400", "e50", "swing"):
        rich = (4.0 * d256[x] - d64[x]) / 3.0
        assert _rel(s256[x], rich) <= TOL_RICH, (start, x, s256[x], rich, d256[x])


@pytest.mark.parametrize("start", list(STARTS))
def test_g14_control_default_is_step_sensitive(start):
    """The control (option off): default N = 16 against default N = 256 is more than 3 % off in
    eps@400 or in the swing. It passes before and after the fix; it shows the deck can fail the
    gates above."""
    d16 = _oedo("clay", start, 16, substep=False)
    d256 = _oedo("clay", start, 256, substep=False)
    assert d16["ok"] and d256["ok"], (d16, d256)
    worst = max(_rel(d16["e400"], d256["e400"]), _rel(d16["swing"], d256["swing"]))
    assert worst > CONTROL_MIN, (start, worst, d16, d256)


def _stats():
    return [float(v) for v in ops.eleResponse(1, "material", 1, "substepStats")]


def test_g14_substep_stats_and_copy():
    """substepStats = [accepted, rejected, refused at dT_min, projected, tangent_fallback] of the
    point's last trial call. The first N = 16 load step of the clay deck takes more than one substep with the
    option, and the response is all zeros without it. A PlaneStrain quad (getCopy("PlaneStrain"))
    with the option takes at least one: the copy carries the option."""
    _oedo_build("clay", "sig0_10", "fd", True, 16)
    assert ops.analyze(1) == 0
    st = _stats()
    assert len(st) == 5 and st[0] > 1, st
    assert all(v == int(v) and v >= 0 for v in st), st
    _oedo_build("clay", "sig0_10", "fd", False, 16)
    assert ops.analyze(1) == 0
    assert _stats() == [0.0] * 5
    ops.wipe()

    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.nDMaterial("LadrunoHS", 1, *CLAY, "-cornerSens", "fd", "-sig0", 10.0, *SUBSTEP)
    for i, (x, y) in enumerate([(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)], 1):
        ops.node(i, x, y)
        ops.fix(i, 1, 1)
    ops.element("quad", 1, 1, 2, 3, 4, 1.0, "PlaneStrain", 1)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-12, 20, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    for i, (_, y) in enumerate([(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)], 1):
        ops.setNodeDisp(i, 2, -2.0e-3 * y, "-commit")      # eps_yy = -2e-3 (tension positive)
    assert ops.analyze(1) == 0
    st = _stats()
    ops.wipe()
    assert len(st) == 5 and st[0] >= 1, st


def _march(n0):
    """Pseudo-time 0 -> 1 of the current patterns in LoadControl steps of 1 / n0; a failed step is
    halved (the domain is reverted by the analysis), a step is never grown. Returns (ok, cuts)."""
    t, dt, cuts = 0.0, 1.0 / n0, 0
    while t < 1.0 - 1.0e-12:
        h = min(dt, 1.0 - t)
        ops.integrator("LoadControl", h)
        if ops.analyze(1) == 0:
            t += h
            continue
        cuts += 1
        if cuts > CUT_MAX:
            return False, cuts
        dt = 0.5 * h
    return True, cuts


def test_g14_dtmin_refuses_and_a_cut_step_recovers():
    """Review round 1: at dT_min a substep that fails its error test refuses, so one load step to
    400 kPa on the stress-free clay deck fails (on the build before the review it converged with 3
    substeps force-accepted at dT_min). Cutting the step recovers: from one step, a halving driver
    completes the load and the unload, and eps@400 and the swing land within 1 % of N = 256."""
    _oedo_build("clay", "free", "fd", True, 1)
    rc = ops.analyze(1)
    st = _stats()
    ops.wipe()
    assert rc != 0, ("one load step converged: a dT_min failure was accepted", st)

    _oedo_build("clay", "free", "fd", True, 1)
    ok_load, cuts_load = _march(1)
    e400 = -ops.nodeDisp(5, 3)
    ok_unload, cuts_unload = False, 0
    if ok_load:
        ops.loadConst("-time", 0.0)
        ops.timeSeries("Linear", 3)
        ops.pattern("Plain", 3, 3)
        for n in (5, 6, 7, 8):
            ops.load(n, 0.0, 0.0, 0.25 * 350.0)
        ok_unload, cuts_unload = _march(1)
    e50 = -ops.nodeDisp(5, 3)
    ops.wipe()
    assert ok_load and ok_unload and cuts_load >= 1, (ok_load, cuts_load, ok_unload, cuts_unload)
    ref = _oedo("clay", "free", 256, "fd")
    assert ref["ok"], ref
    for x, v in (("e400", e400), ("swing", e400 - e50)):
        assert _rel(v, ref[x]) <= TOL_STEP, (x, v, ref[x], cuts_load, cuts_unload)


def _builds(args) -> bool:
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    try:
        ops.nDMaterial(*args)
    except Exception:  # noqa: BLE001 - OpenSeesError on a refusal
        return False
    finally:
        ops.wipe()
    return True


HS_ARGS = ["LadrunoHS", 1, *CLAY, "-cornerSens", "fd"]
HSS_ARGS = ["LadrunoHSSmall", 1, *CLAY[:7], 30000.0, 2.0e-4, *CLAY[7:], "-cornerSens", "fd"]


@pytest.mark.parametrize("opts", [
    ["-substep", 2.0e-4], ["-substep", 1.0], ["-substep", 1.0e-13], ["-substep", 0.0],
    ["-substep", -1.0e-4], ["-substep", math.nan], ["-substep", math.inf], ["-substep"],
    ["-substep", 1.0e-4, "-implex"], ["-implex", "-substep", 1.0e-4],
], ids=["2e-4", "1", "1e-13", "0", "neg", "nan", "inf", "missing", "then_implex", "implex_first"])
def test_g14_option_guards_refuse(opts):
    """-substep wants a power of ten 1e-1 ... 1e-12 and excludes -implex (in either order)."""
    assert _builds(HS_ARGS) and _builds(HSS_ARGS)          # the base decks build
    assert not _builds(HS_ARGS + opts), opts
    assert not _builds(HSS_ARGS + opts), opts


@pytest.mark.parametrize("tol", [1.0e-4, 1.0e-12, 1.0e-1])
def test_g14_option_guards_accept(tol):
    """-substep 1e-4, 1e-12 and 1e-1 build on LadrunoHS and LadrunoHSSmall."""
    assert _builds(HS_ARGS + ["-substep", tol])
    assert _builds(HSS_ARGS + ["-substep", tol])


def test_g14_substep_off_leaves_default_bits():
    """The option off is the default map: the same deck with and without a run of the option in
    between (a fresh model each) gives the same bits, and the default N = 16 deck matches its cached
    value bit for bit (no tag-wide or static state leaks from an option-on run)."""
    first = _oedo("clay", "free", 16, substep=False)
    _CACHE.pop(("clay", "free", 16, "fd", False))
    _oedo("clay", "free", 16, substep=True)
    again = _oedo("clay", "free", 16, substep=False)
    assert np.array_equal([first["e400"], first["e50"]], [again["e400"], again["e50"]]), (first, again)
