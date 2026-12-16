"""WP-274 (#1174): the runtime tangent switch, binary-level gates (design §4).

The switches (one token per object, plus the umbrella ``exactTangent``; value 1 = the exact
tangent, 0 = the robust one):

  LadrunoSANISAND    setParameter ... dualTangent    (-dualTangent; 0 = TanType 2's mCep_Consistent)
  LadrunoRCConcrete  setParameter ... dualTangent    (tangentMode 3; 0 = the constructor's mode)
  LadrunoHS          setParameter ... cornerSens     (-cornerSens dual; 0 = fd)
  LadrunoBrick / BezierTet10 / LadrunoUP (-geom corot)
                     setParameter ... corotTangent   (METHOD_COROT_CONSISTENT; 0 = v2.0)
  mortar / NTS contact
                     contactTangent $tag exact|robust (gram for mortar, frozen for NTS)

Gates, per object (the CASES table):
  1. toggle no-op: robust -> exact -> robust (and exact -> robust -> exact) between two steps,
     with no step between, is BIT-identical to never toggling;
  2. start equivalence: built exact == built robust and switched to exact before step 1, bit
     for bit;
  3. mid-run switch: switching at step k converges to the pure run's curve within the solve
     tolerance (and the two pure runs differ, so the switch is live: the vacuity guard);
  5. persistence: the RUNTIME value survives a database round trip (vacuity: the exact and
     robust tangents differ at the saved state);
  6. refusals: named, the mode unchanged, and the command fails (setParameter surfaces them);
  7. DDM: a switch to robust with sensitivities on warns once per process (D-B);
  plus the readback (``tangentMode`` / the ``contactTangent $tag`` query) and the two vanilla
  setParameter fixes (a refused update fails the command; no selector = every element).
Gate 4 (the fallback recipe) is tests/test_wp274_tangent_fallback.py. Gate 8 (default paths
byte-identical) is the existing baselines, rerun by the orchestrator (the WP-274 handoff names
them).

Binary-level: the orchestrator runs it on the WP-274 build.
"""
import math
import os
import tempfile

import numpy as np
import pytest

from _testbed import ops
from _testbed import sanisand_newton_count as snc

pytestmark = [pytest.mark.zone_a]

_HERE = os.path.dirname(os.path.abspath(__file__))


def _hex(xs):
    return [float(x).hex() for x in xs]


# =============================================================================
#  the decks: build(exact, ready) builds the model AND the analysis; `ready()` is
#  called once the objects exist and before ANY analyze (the start-equivalence hook)
# =============================================================================

# ---- LadrunoSANISAND: the M1 harness cube (stdBrick, free lateral faces) -----
def _san_build(exact, ready=None):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for n, (x, y, z) in snc._CUBE.items():
        ops.node(n, float(x), float(y), float(z))
        ops.fix(n, 1 if x == 0 else 0, 1 if y == 0 else 0, 1 if z == 0 else 0)
    # WP-278: the parser default is now the dual tangent, so the ROBUST build names
    # `-dualTangent off` (TanType 2's mCep_Consistent, the pre-WP-278 default)
    ops.nDMaterial(*snc.material_args("dual" if exact else "off"))
    ops.element("stdBrick", 1, 1, 2, 3, 4, 5, 6, 7, 8, 1)
    if ready:
        ready()
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for n, (x, y, z) in snc._CUBE.items():
        ops.load(n, -25.0 if x == 1 else 0.0, -25.0 if y == 1 else 0.0, -25.0 if z == 1 else 0.0)
    snc._solver(ops, 1.0e-2, 100, "Newton")    # NormUnbalance 1e-4 x p0 (the harness default)
    ops.integrator("LoadControl", 0.1)
    ops.updateMaterialStage("-material", 1, "-stage", 0)
    for _ in range(10):
        assert ops.analyze(1) == 0, "confinement failed"
    ops.loadConst("-time", 0.0)
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    assert ops.analyze(1) == 0
    ops.loadConst("-time", 0.0)
    uz0 = ops.nodeDisp(5, 3)
    ops.timeSeries("Path", 2, "-time", 0.0, 1.0e3, "-values", uz0, uz0 - 1.0e3)
    ops.pattern("Plain", 2, 2)
    for n in (5, 6, 7, 8):
        ops.sp(n, 3, 1.0)
    # cube_mono's 2e-4 per step halved: monotonic, both tangents converge every step (measured on
    # 4ca9dccd9: TanType 2 11-24 iterations, dual 2-3). A reversal is NOT used: on this cube both
    # tangents stall 2-3 steps after one (15 / 14 steps at 1e-4, NormUnbalance 1e-2).
    ops.integrator("LoadControl", 1.0e-4)


def _san_step(k):
    return ops.analyze(1)


def _san_snap():
    return _hex(list(ops.nodeDisp(7)) + [ops.nodeDisp(2, 1), ops.testIter()])


# ---- LadrunoRCConcrete / LadrunoHS: a 2x2x2 LadrunoBrick patch ----------------
# Every boundary node follows an affine path by sp; the distorted centre node is FREE, so the
# solve of every step runs on the material tangent (a homogeneous field is the exact solution).
def _patch(mat, G, ready=None):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    nid, t = {}, 1
    for k in range(3):
        for j in range(3):
            for i in range(3):
                x, y, z = 0.5 * i, 0.5 * j, 0.5 * k
                if (i, j, k) == (1, 1, 1):
                    x, y, z = 0.53, 0.47, 0.51
                ops.node(t, x, y, z)
                nid[(i, j, k)] = t
                t += 1
    ops.nDMaterial(*mat)
    e = 1
    for k in range(2):
        for j in range(2):
            for i in range(2):
                c = [nid[(i, j, k)], nid[(i + 1, j, k)], nid[(i + 1, j + 1, k)], nid[(i, j + 1, k)],
                     nid[(i, j, k + 1)], nid[(i + 1, j, k + 1)], nid[(i + 1, j + 1, k + 1)],
                     nid[(i, j + 1, k + 1)]]
                ops.element("LadrunoBrick", e, *c, 1)
                e += 1
    if ready:
        ready()
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for (i, j, k), n in nid.items():
        if (i, j, k) == (1, 1, 1):
            continue
        X = np.array([0.5 * i, 0.5 * j, 0.5 * k])
        u = G @ X
        for d in range(3):
            ops.sp(n, d + 1, float(u[d]))
    return nid[(1, 1, 1)]


_RC_E, _RC_NU, _RC_KC = 30000.0, 0.2, 2.0 / 3.0
_RC_BACK = ["-Ce", 0.0, 0.0007, 0.0020, 0.0100, "-Cs", 0.0, 24.0, 30.0, 5.0,
            "-Cd", 0.0, 0.0, 0.25, 1.0 - 5.0 / 45.0,
            "-Te", 0.0, 0.0001, 0.0010, "-Ts", 0.0, 3.0, 0.5, "-Td", 0.0, 0.0, 1.0 - 0.5 / 5.0,
            "-Kc", _RC_KC]
_RC_G = np.array([[-1.0e-4, 0.0, 1.0e-4], [0.0, -1.0e-4, 0.0], [1.0e-4, 0.0, 6.0e-4]])
_RC_N = 16
_CENTER = [14]


def _rc_mat(exact, extra=()):
    return ("LadrunoRCConcrete", 1, _RC_E, _RC_NU, *_RC_BACK, *extra) + (("-dualTangent",) if exact else ())


def _patch_solver(tol, n):
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormUnbalance", tol, 200, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0 / n)
    ops.analysis("Static")


def _rc_build(exact, ready=None):
    _CENTER[0] = _patch(_rc_mat(exact), _RC_G, ready)
    # measured on 4ca9dccd9: the default RC tangent converges LINEARLY here (32-68 iterations per
    # step at 1e-7; it failed at 60 with 1e-10), the dual one in 3
    _patch_solver(1.0e-7, _RC_N)


# WP-282 (G03): -ocrPath radial keeps the pre-G03 initial state bit for bit; the deck is tuned for
# regimes 4 (OCR 2) / 1 (OCR 8) and a corner at step 21, which the K0nc default moves to cap-only.
_HS = ("LadrunoHS", 1, 37000.0, 29600.0, 90000.0, 0.5, 5.0, 38.0, 10.0,
       "-K0nc", 0.38, "-OCR", 2.0, "-sig03", 120.0, 60.0, 60.0, "-ocrPath", "radial")
_HS_G = np.array([[-0.0045, 0.0025, -0.0010], [0.0010, -0.0010, 0.0015], [-0.0005, 0.0010, -0.0015]])
_HS_N = 12


def _hs_build(exact, ready=None):
    _CENTER[0] = _patch(_HS + (("-cornerSens", "dual") if exact else ()), _HS_G, ready)
    _patch_solver(1.0e-8, _HS_N)


def _patch_snap():
    return _hex(list(ops.nodeDisp(_CENTER[0])) + [ops.testIter()])


# ---- corot: LadrunoBrick / BezierTet10 columns, LadrunoUP bending column -----
def _grid(nz):
    tags, t = {}, 1
    for k in range(nz + 1):
        for (x, y) in ((0, 0), (1, 0), (1, 1), (0, 1)):
            ops.node(t, float(x), float(y), float(k))
            tags[(k, (x, y))] = t
            t += 1
    return tags


def _cell(tags, k):
    return ([tags[(k, xy)] for xy in ((0, 0), (1, 0), (1, 1), (0, 1))]
            + [tags[(k + 1, xy)] for xy in ((0, 0), (1, 0), (1, 1), (0, 1))])


_COL = {}


def _corot_static(nz, tip, nsteps):
    for xy in ((0, 0), (1, 0), (1, 1), (0, 1)):
        ops.fix(_COL["tags"][(0, xy)], 1, 1, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for xy in ((0, 0), (1, 0), (1, 1), (0, 1)):
        ops.load(_COL["tags"][(nz, xy)], 0.25, 0.0, 0.0)
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormUnbalance", 1.0e-8, 50, 0)
    ops.algorithm("Newton")
    ops.integrator("DisplacementControl", _COL["tags"][(nz, (0, 0))], 1, tip / nsteps)
    ops.analysis("Static")
    _COL["tip"] = _COL["tags"][(nz, (0, 0))]


def _brick_build(exact, ready=None):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    _COL["tags"] = _grid(6)
    ops.nDMaterial("ElasticIsotropic", 1, 200.0, 0.3)
    extra = ["-corotTangent", "consistent"] if exact else []
    for k in range(6):
        ops.element("LadrunoBrick", k + 1, *_cell(_COL["tags"], k), 1, "-geom", "corot", *extra)
    if ready:
        ready()
    _corot_static(6, 3.0, 8)


def _tet_build(exact, ready=None):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    nz = 4
    tags = _grid(nz)
    _COL["tags"] = tags
    ops.nDMaterial("ElasticIsotropic", 1, 200.0, 0.3)
    xyz = {t: (float(x), float(y), float(k)) for (k, (x, y)), t in tags.items()}
    nxt, mids = [max(tags.values()) + 1], {}

    def mid(i, j):
        key = (min(i, j), max(i, j))
        if key not in mids:
            p = tuple(0.5 * (xyz[i][d] + xyz[j][d]) for d in range(3))
            ops.node(nxt[0], *p)
            xyz[nxt[0]] = p
            mids[key] = nxt[0]
            nxt[0] += 1
        return mids[key]

    def vol(v):
        a0, a1, a2, a3 = (np.array(xyz[t]) for t in v)
        return float(np.dot(a1 - a0, np.cross(a2 - a0, a3 - a0)))

    extra = ["-corotTangent", "consistent"] if exact else []
    e = 1
    for k in range(nz):
        c = _cell(tags, k)
        for (p, q, r) in ((1, 2, 6), (2, 3, 6), (3, 7, 6), (7, 4, 6), (4, 5, 6), (5, 1, 6)):
            v = [c[0], c[p], c[q], c[r]]
            if vol(v) < 0.0:
                v[2], v[3] = v[3], v[2]
            m = [mid(v[i], v[j]) for (i, j) in ((0, 1), (1, 2), (0, 2), (0, 3), (2, 3), (1, 3))]
            ops.element("BezierTet10", e, *v, *m, 1, "-geom", "corot", *extra)
            e += 1
    _COL["ne"] = e - 1
    if ready:
        ready()
    _corot_static(nz, 2.0, 8)


def _up_build(exact, ready=None, maxit=40):
    """The WP-269 bending column (test_corot_consistent_tangent::_up_bending_column)."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 4)
    tags = _grid(6)
    _COL["tags"] = tags
    ops.nDMaterial("ElasticIsotropic", 1, 1.0e4, 0.3, 2.0)
    extra = ["-corotTangent", "consistent"] if exact else []
    for k in range(6):
        ops.element("LadrunoUP", k + 1, *_cell(tags, k), 1, "-Kf", 2.2e6, "-poro", 0.4, "-rhoF", 1.0,
                    "-perm", 1e-4, 1e-4, 1e-4, "-stab", "off", "-geom", "corot", *extra)
    for (k, xy), tg in tags.items():
        b = 1 if k == 0 else 0
        ops.fix(tg, b, b, b, 1 if k == 6 else 0)
    if ready:
        ready()
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for xy in ((0, 0), (1, 0), (1, 1), (0, 1)):
        ops.load(tags[(6, xy)], 100.0, 0.0, 0.0, 0.0)
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormUnbalance", 1.0e-9, maxit, 0)
    ops.algorithm("Newton")
    ops.integrator("Newmark", 0.6, 0.6)
    ops.analysis("Transient")
    _COL["tip"] = tags[(6, (0, 0))]


def _up_k_after_consistent_then_robust(built_with):
    """WP-274 x WP-276: build the UP bending column with `-corotTangent <built_with>`
    (or the default when None), run 3 steps on the CONSISTENT tangent (a runtime
    switch to 1 where it was not built so), switch `corotTangent 0`, and return
    element 1's tangent. Every variant follows the same consistent path, so the
    state at the switch is bit-identical across variants and only the mode the
    switch returns to can differ."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 4)
    tags = _grid(6)
    ops.nDMaterial("ElasticIsotropic", 1, 1.0e4, 0.3, 2.0)
    extra = [] if built_with is None else ["-corotTangent", built_with]
    for k in range(6):
        ops.element("LadrunoUP", k + 1, *_cell(tags, k), 1, "-Kf", 2.2e6, "-poro", 0.4, "-rhoF", 1.0,
                    "-perm", 1e-4, 1e-4, 1e-4, "-stab", "off", "-geom", "corot", *extra)
    for (k, xy), tg in tags.items():
        b = 1 if k == 0 else 0
        ops.fix(tg, b, b, b, 1 if k == 6 else 0)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for xy in ((0, 0), (1, 0), (1, 1), (0, 1)):
        ops.load(tags[(6, xy)], 100.0, 0.0, 0.0, 0.0)
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormUnbalance", 1.0e-9, 40, 0)
    ops.algorithm("Newton")
    ops.integrator("Newmark", 0.6, 0.6)
    ops.analysis("Transient")
    if built_with != "consistent":
        ops.setParameter("-val", 1, "-ele", *range(1, 7), "corotTangent")
    for _ in range(3):
        assert ops.analyze(1, 0.05) == 0
    ops.setParameter("-val", 0, "-ele", *range(1, 7), "corotTangent")
    return np.array(ops.eleResponse(1, "stiff"), dtype=float)


def test_up_built_consistent_returns_to_its_default_lever():
    """WP-274 x WP-276 (option B): `corotTangent 0` returns an element to ITS OWN
    non-consistent default. For LadrunoUP that is the lever, also for a UP BUILT
    `-corotTangent consistent` (method id 4 carries no lever flag, so the element
    sets it: LadrunoUP::ladrunoSetCorotRobustDefault). A UP built `v2` returns to v2."""
    k_built_consistent = _up_k_after_consistent_then_robust("consistent")
    k_default = _up_k_after_consistent_then_robust(None)          # default = lever
    k_v2 = _up_k_after_consistent_then_robust("v2")
    assert np.array_equal(k_built_consistent, k_default), \
        "a UP built consistent must return to the UP default (lever), bit for bit"
    assert not np.array_equal(k_built_consistent, k_v2), \
        "vacuous: lever and v2 tangents must differ at this loaded state"


def _col_snap():
    n = _COL["tip"]
    return _hex(list(ops.nodeDisp(n)) + [ops.nodeDisp(_COL["tags"][(3, (1, 1))], 1), ops.testIter()])


# ---- contacts: the WP-270 mortar pair, the ADR-39 B3 NTS slide ----------------
def _mortar_build(exact, ready=None):
    import test_wp270_mortar_geomtan as m270
    m270._pair(flags=("-geomtan",) if exact else ())
    if ready:
        ready()
    ops.integrator("LoadControl", 0.125)


def _mortar_snap():
    return _hex([v for n in (5, 6, 7, 8) for v in ops.nodeDisp(n)] + [ops.testIter()])


def _nts_build(exact, ready=None, w=0.6, Q=4.0e3, P=2.0e3, ka=2.0e4):
    """test_adr39_contact_p2b2c_hertz::_slide_model in 5 load steps: a slave sliding across a
    warped (saddle) master, so the dn/du block matters."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    h = 2.0
    for i, (x, y, z) in enumerate([(-h, -h, w), (h, -h, -w), (h, h, w), (-h, h, -w)]):
        ops.node(101 + i, x, y, z)
        ops.fix(101 + i, 1, 1, 1)
    ops.node(1, 0.0, 0.0, -1.0e-3)
    ops.node(2, 0.0, 0.0, -1.0e-3)
    ops.fix(2, 1, 1, 1)
    ops.node(3, 0.0, 0.0, -1.0e-3)
    ops.fix(3, 1, 1, 1)
    ops.uniaxialMaterial("Elastic", 1, ka)
    ops.element("zeroLength", 91, 2, 1, "-mat", 1, "-dir", 1)
    ops.element("zeroLength", 92, 3, 1, "-mat", 1, "-dir", 2)
    ops.contactSurface(10, "-master", 4, 101, 102, 103, 104)
    ops.contactSurface(20, "-slave", 1)
    ops.contact(1, 10, 20, 2.0e6, 0.0, 0.0, "-outward", 0.0, 0.0, 1.0, *(["-geomtan"] if exact else []))
    if ready:
        ready()
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(1, Q, 0.7 * Q, -P)
    ops.constraints("LadrunoContact")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.integrator("LoadControl", 0.2)
    ops.test("NormDispIncr", 1.0e-11, 60, 0)
    ops.algorithm("Newton")
    ops.analysis("Static")


def _nts_snap():
    return _hex(list(ops.nodeDisp(1)) + [ops.testIter()])


def _sp(token, eles):
    return lambda v: ops.setParameter("-val", v, "-ele", *eles, token)


def _ct(tag, robust):
    return lambda v: ops.contactTangent(tag, "exact" if v else robust)


def _mat_mode(ele, gp=1):
    return lambda: list(ops.eleResponse(ele, "material", gp, "tangentMode"))[0]


CASES = {
    "sanisand": dict(build=_san_build, n=20, step=_san_step, snap=_san_snap,
                     switch=_sp("dualTangent", [1]), mode=_mat_mode(1), tol=3.0e-3),
    "rc": dict(build=_rc_build, n=_RC_N, step=lambda k: ops.analyze(1), snap=_patch_snap,
               switch=_sp("dualTangent", range(1, 9)), mode=_mat_mode(1), tol=1.0e-6),
    "hs": dict(build=_hs_build, n=_HS_N, step=lambda k: ops.analyze(1), snap=_patch_snap,
               switch=_sp("cornerSens", range(1, 9)), mode=_mat_mode(1), tol=1.0e-6),
    "brick_corot": dict(build=_brick_build, n=8, step=lambda k: ops.analyze(1), snap=_col_snap,
                        switch=_sp("corotTangent", range(1, 7)),
                        mode=lambda: list(ops.eleResponse(1, "tangentMode"))[0], tol=1.0e-6),
    "tet10_corot": dict(build=_tet_build, n=8, step=lambda k: ops.analyze(1), snap=_col_snap,
                        switch=lambda v: ops.setParameter("-val", v, "-eleRange", 1, _COL["ne"],
                                                          "corotTangent"),
                        mode=lambda: list(ops.eleResponse(1, "tangentMode"))[0], tol=1.0e-6),
    "up_corot": dict(build=_up_build, n=6, step=lambda k: ops.analyze(1, 0.05), snap=_col_snap,
                     switch=_sp("corotTangent", range(1, 7)),
                     mode=lambda: list(ops.eleResponse(1, "tangentMode"))[0], tol=1.0e-6),
    "mortar": dict(build=_mortar_build, n=8, step=lambda k: ops.analyze(1), snap=_mortar_snap,
                   switch=_ct(1, "gram"), mode=lambda: ops.contactTangent(1), tol=1.0e-8),
    "nts": dict(build=_nts_build, n=5, step=lambda k: ops.analyze(1), snap=_nts_snap,
                switch=_ct(1, "frozen"), mode=lambda: ops.contactTangent(1), tol=1.0e-8),
}
# the umbrella reaches the same objects (contacts are not elements: contactTangent only)
UMBRELLA = {"sanisand": [1], "rc": list(range(1, 9)), "hs": list(range(1, 9)),
            "brick_corot": list(range(1, 7)), "up_corot": list(range(1, 7))}


def _run(case, exact, hooks=None, ready=None):
    """Build, then run the case's steps; hooks[k]() runs before step k. Returns the snaps."""
    c = CASES[case]
    c["build"](exact, ready)
    out = []
    for k in range(c["n"]):
        if hooks and k in hooks:
            hooks[k]()
        rc = c["step"](k)
        assert rc == 0, f"{case}: step {k} failed (exact={exact})"
        out.append(c["snap"]())
    return out


def _toggle(case, a, b):
    sw = CASES[case]["switch"]
    return lambda: (sw(a), sw(b))


@pytest.fixture(scope="module")
def pure():
    """The two pure runs of every case, computed once."""
    return {}


def _pure(store, case, exact):
    key = (case, exact)
    if key not in store:
        store[key] = _run(case, exact)
    return store[key]


# =============================================================================
#  gate 1: a toggle with no step between is a bit-identical no-op
# =============================================================================
@pytest.mark.parametrize("case", sorted(CASES))
@pytest.mark.parametrize("exact", [False, True], ids=["robust", "exact"])
def test_toggle_is_a_bit_identical_no_op(case, exact, pure):
    n = CASES[case]["n"]
    a, b = (1, 0) if not exact else (0, 1)
    hooks = {k: _toggle(case, a, b) for k in (1, n // 2)}
    got = _run(case, exact, hooks)
    assert got == _pure(pure, case, exact), f"{case}: a toggle changed the run (built exact={exact})"
    assert CASES[case]["mode"]() == (1 if exact else 0)


# =============================================================================
#  gate 2: built exact == built robust and switched to exact before step 1
# =============================================================================
@pytest.mark.parametrize("case", sorted(CASES))
def test_start_equivalence(case, pure):
    got = _run(case, False, ready=lambda: CASES[case]["switch"](1))
    assert got == _pure(pure, case, True), f"{case}: switched-on-at-start != built exact"
    assert CASES[case]["mode"]() == 1


@pytest.mark.parametrize("case", sorted(UMBRELLA))
def test_umbrella_start_equivalence(case, pure):
    """`exactTangent` is the per-feature token on every object in scope."""
    eles = UMBRELLA[case]
    got = _run(case, False, ready=lambda: ops.setParameter("-val", 1, "-ele", *eles, "exactTangent"))
    assert got == _pure(pure, case, True), f"{case}: exactTangent 1 at start != built exact"


# =============================================================================
#  gate 3: a mid-run switch converges to the same curve (and the switch is live)
# =============================================================================
def _disp(snaps):
    return np.array([[float.fromhex(v) for v in s[:-1]] for s in snaps])


@pytest.mark.parametrize("case", sorted(CASES))
def test_mid_run_switch_reaches_the_same_curve(case, pure):
    c = CASES[case]
    ex, rb = _pure(pure, case, True), _pure(pure, case, False)
    assert ex != rb, f"{case}: VACUOUS -- the exact and robust runs are bit-identical"
    k1, k2 = c["n"] // 3, (2 * c["n"]) // 3
    mixed = _run(case, True, hooks={k1: lambda: c["switch"](0), k2: lambda: c["switch"](1)})
    D, E = _disp(mixed), _disp(ex)
    scale = max(np.abs(E).max(), 1e-30)
    err = np.abs(D - E).max() / scale
    print(f"\n{case}: mid-run switch vs pure exact, max |du| / max |u| = {err:.2e}; "
          f"iterations exact {sum(float.fromhex(s[-1]) for s in ex):.0f}, robust "
          f"{sum(float.fromhex(s[-1]) for s in rb):.0f}, mixed {sum(float.fromhex(s[-1]) for s in mixed):.0f}")
    assert err <= c["tol"], f"{case}: the switched run left the curve ({err:.2e} > {c['tol']:.0e})"


# =============================================================================
#  readback
# =============================================================================
@pytest.mark.parametrize("case", sorted(CASES))
def test_readback_follows_the_switch(case):
    c = CASES[case]
    c["build"](False)
    assert c["mode"]() == 0
    c["switch"](1)
    assert c["mode"]() == 1
    c["switch"](0)
    assert c["mode"]() == 0


def test_rc_readback_names_the_raw_mode():
    """tangentMode on LadrunoRCConcrete is (exact, raw tangentMode); dualTangent 0 returns to
    the constructor's mode (here -secant = 1), not to 0."""
    _patch(_rc_mat(False, ("-secant",)), _RC_G)
    assert list(ops.eleResponse(1, "material", 1, "tangentMode")) == [0.0, 1.0]
    ops.setParameter("-val", 1, "-ele", 1, "dualTangent")
    assert list(ops.eleResponse(1, "material", 1, "tangentMode")) == [1.0, 3.0]
    ops.setParameter("-val", 0, "-ele", 1, "dualTangent")
    assert list(ops.eleResponse(1, "material", 1, "tangentMode")) == [0.0, 1.0]


def test_non_corot_element_reads_minus_one():
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    _grid(1)
    ops.nDMaterial("ElasticIsotropic", 1, 200.0, 0.3)
    ops.element("LadrunoBrick", 1, *range(1, 9), 1)
    assert list(ops.eleResponse(1, "tangentMode")) == [-1.0]


# =============================================================================
#  gate 5: the runtime value survives a database round trip
# =============================================================================
def _db_try(path):
    try:
        ops.database("File", path)
    except Exception as exc:  # noqa: BLE001 - build without FE_Datastore
        pytest.skip(f"database() unsupported in this build: {exc}")


def test_db_sanisand_runtime_dual_tangent():
    """The WP-272 mono deck (wp127 _build_3d, _iso_dev(40, 5e-3, 0.5)): built with
    `-dualTangent off` (WP-278: no flag is now ON), switched on at runtime before plastic step
    6 -- the state where WP-272 measured the dual tangent valid and TanType 2 2.25 off the FD --
    saved there, restored onto an off skeleton: the 1 can only come from the wire."""
    import wp127_sanisand_byteid as b127
    incs = b127._iso_dev(40, 5.0e-3, 0.5)

    def build():
        b127._build_3d("LadrunoSANISAND", b127._PARAMS, (1, 2, 1, 1e-7, 1e-7, "-dualTangent", "off"),
                       10, 3.0e-6, incs)

    def stress():
        return list(ops.eleResponse(1, "material", 1, "stress"))

    with tempfile.TemporaryDirectory(prefix="wp274_san_", ignore_cleanup_errors=True) as td:
        db = os.path.join(td, "rt")
        build()
        ops.updateMaterialStage("-material", 1, "-stage", 0)
        for _ in range(10):
            assert ops.analyze(1) == 0
        ops.updateMaterialStage("-material", 1, "-stage", 1)
        for _ in range(5):
            assert ops.analyze(1) == 0
        assert list(ops.eleResponse(1, "material", 1, "tangentMode")) == [0.0, 0.0]   # built off
        ops.setParameter("-val", 1, "-ele", 1, "dualTangent")
        assert ops.analyze(1) == 0                      # plastic step 6, ON: a dual tangent exists
        # WP-279/280: slots 6/7 describe a COMPUTED dual and read 0 while one is owed (slot 16 = 1);
        # lazy is the default since WP-280, so a reader (`dualTangent`) computes it first.
        ops.eleResponse(1, "material", 1, "dualTangent")
        st = list(ops.eleResponse(1, "material", 1, "dualTangentStats"))
        assert st[0] == 1.0 and st[6] == 1.0, f"no valid dual tangent at the saved state: {st}"
        dual = list(ops.eleResponse(1, "material", 1, "dualTangent"))
        cons = list(ops.eleResponse(1, "material", 1, "consistentTangent"))
        assert dual != cons, "VACUOUS: the dual and TanType 2 tangents agree at the saved state"
        mid = stress()
        _db_try(db)
        ops.save(1)
        build()                                         # an OFF skeleton (-dualTangent off)
        ops.database("File", db)
        ops.restore(1)
        assert stress() == mid
        assert list(ops.eleResponse(1, "material", 1, "tangentMode")) == [1.0, 1.0], \
            "the restored material lost the RUNTIME dualTangent"
        ops.wipe()


_CUBE8 = {1: (0, 0, 0), 2: (1, 0, 0), 3: (1, 1, 0), 4: (0, 1, 0),
          5: (0, 0, 1), 6: (1, 0, 1), 7: (1, 1, 1), 8: (0, 1, 1)}


def _strain_cube(mat):
    """One stdBrick, every DOF fixed, driven by setNodeDisp -commit (the WP-268 rig)."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for n, xyz in _CUBE8.items():
        ops.node(n, *xyz)
        ops.fix(n, 1, 1, 1)
    ops.nDMaterial(*mat)
    ops.element("stdBrick", 1, *range(1, 9), 1)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-10, 20, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")


def _strain_step(k, scale):
    t = k / 40.0
    e = [scale * v for v in (-6.0e-3 * t, -1.0e-3 * t, -1.5e-3 * t,
                             2.0e-3 * math.sin(4 * t), 5.0e-4 * t, -8.0e-4 * t)]
    for n, (x, y, z) in _CUBE8.items():
        ops.setNodeDisp(n, 1, e[0] * x + 0.5 * e[3] * y + 0.5 * e[5] * z, "-commit")
        ops.setNodeDisp(n, 2, 0.5 * e[3] * x + e[1] * y + 0.5 * e[4] * z, "-commit")
        ops.setNodeDisp(n, 3, 0.5 * e[5] * x + 0.5 * e[4] * y + e[2] * z, "-commit")
    assert ops.analyze(1) == 0


_DB_MATS = {
    # (robust material, token, path scale: RC is pulled (cracks), HS compressed into the corner)
    "rc": (("LadrunoRCConcrete", 1, _RC_E, _RC_NU, *_RC_BACK), "dualTangent", -0.1),
    "hs": (_HS, "cornerSens", 1.0),
}


@pytest.mark.parametrize("which", sorted(_DB_MATS))
def test_db_material_runtime_switch(which):
    """Built robust, switched to exact at step 20, saved, restored onto a ROBUST skeleton:
    the next step's tangent is the continuous switched run's, bit for bit. Vacuity: the
    continuous robust run's tangent differs there."""
    mat, token, scale = _DB_MATS[which]

    def tangent():
        return list(ops.eleResponse(1, "material", 1, "tangent"))

    def continuous(switch):
        _strain_cube(mat)
        for k in range(1, 21):
            _strain_step(k, scale)
        if switch:
            ops.setParameter("-val", 1, "-ele", 1, token)
        _strain_step(21, scale)
        return tangent()

    t_on, t_off = continuous(True), continuous(False)
    assert t_on != t_off, f"VACUOUS: {which}: the exact and robust tangents agree at step 21"
    with tempfile.TemporaryDirectory(prefix="wp274_mat_", ignore_cleanup_errors=True) as td:
        db = os.path.join(td, which)
        _strain_cube(mat)
        for k in range(1, 21):
            _strain_step(k, scale)
        ops.setParameter("-val", 1, "-ele", 1, token)
        _db_try(db)
        ops.save(1)
        ops.wipe()
        _strain_cube(mat)                                # robust skeleton
        ops.database("File", db)
        ops.restore(1)
        assert list(ops.eleResponse(1, "material", 1, "tangentMode"))[0] == 1.0
        _strain_step(21, scale)
        got = tangent()
        ops.wipe()
    assert got == t_on, f"{which}: the restored run is not the continuous switched one"


def test_db_rc_keeps_its_robust_mode():
    """tanModeRobust is on the wire (schema v10): built -secant, switched to dual, restored
    onto a default (mode 0) skeleton, switched back: mode 1 (secant), not 0."""
    with tempfile.TemporaryDirectory(prefix="wp274_rc_", ignore_cleanup_errors=True) as td:
        db = os.path.join(td, "rc")
        _strain_cube(("LadrunoRCConcrete", 1, _RC_E, _RC_NU, *_RC_BACK, "-secant"))
        _strain_step(1, -0.1)
        ops.setParameter("-val", 1, "-ele", 1, "dualTangent")
        _db_try(db)
        ops.save(1)
        ops.wipe()
        _strain_cube(("LadrunoRCConcrete", 1, _RC_E, _RC_NU, *_RC_BACK))
        ops.database("File", db)
        ops.restore(1)
        assert list(ops.eleResponse(1, "material", 1, "tangentMode")) == [1.0, 3.0]
        ops.setParameter("-val", 0, "-ele", 1, "dualTangent")
        assert list(ops.eleResponse(1, "material", 1, "tangentMode")) == [0.0, 1.0]
        ops.wipe()


@pytest.mark.parametrize("elem", ["brick", "tet10", "up"])
def test_db_corot_runtime_switch(elem):
    """Built -geom corot (v2), switched to consistent at runtime, one step, saved, restored onto
    a v2 skeleton: the element tangent comes back bit for bit (the method id follows the flag)."""
    import test_corot_consistent_tangent as cct
    cct._rt_model(elem, [])
    assert ops.analyze(1) == 0
    K_v2 = list(ops.eleResponse(1, "stiff"))
    ops.setParameter("-val", 1, "-ele", 1, "corotTangent")
    K_on = list(ops.eleResponse(1, "stiff"))
    assert K_on != K_v2, "VACUOUS: the switch did not change the tangent at this state"
    with tempfile.TemporaryDirectory(prefix="wp274_corot_", ignore_cleanup_errors=True) as td:
        db = os.path.join(td, elem)
        _db_try(db)
        ops.save(1)
        ops.wipe()
        cct._rt_model(elem, [])                          # v2 skeleton
        ops.database("File", db)
        ops.restore(1)
        assert list(ops.eleResponse(1, "tangentMode")) == [1.0]
        got = list(ops.eleResponse(1, "stiff"))
        ops.wipe()
    assert got == K_on


@pytest.mark.parametrize("lane", ["mortar", "nts"])
def test_db_contact_runtime_switch(lane):
    """contactTangent exact before the save: the restored analysis equals a fresh -geomtan twin
    bit for bit (mortar v6 slot / NTS consistentNormal slot) and differs from the default."""
    build, snap = (_mortar_build, _mortar_snap) if lane == "mortar" else (_nts_build, _nts_snap)
    n = CASES[lane]["n"]

    def steps():
        out = []
        for _ in range(n):
            assert ops.analyze(1) == 0
            out.append(snap())
        return out

    build(True)
    twin = steps()
    build(False)
    dflt = steps()
    assert twin != dflt, f"VACUOUS: {lane}: -geomtan and the default agree on this deck"
    with tempfile.TemporaryDirectory(prefix="wp274_ct_", ignore_cleanup_errors=True) as td:
        db = os.path.join(td, lane)
        build(False)
        ops.contactTangent(1, "exact")
        _db_try(db)
        ops.save(1)
        ops.wipe()
        ops.database("File", db)
        ops.restore(1)
        assert ops.contactTangent(1) == 1
        if lane == "mortar":
            import test_wp270_mortar_geomtan as m270
            m270._solver()
            ops.integrator("LoadControl", 0.125)
        else:
            ops.constraints("LadrunoContact")
            ops.numberer("Plain")
            ops.system("FullGeneral")
            ops.integrator("LoadControl", 0.2)
            ops.test("NormDispIncr", 1.0e-11, 60, 0)
            ops.algorithm("Newton")
            ops.analysis("Static")
        got = steps()
        ops.wipe()
    assert got == twin, f"{lane}: the restored runtime -geomtan is not the -geomtan twin"


# =============================================================================
#  gate 6: refusals -- named, mode unchanged, and the command FAILS
# =============================================================================
def _refused(fn, capfd, *needles):
    with pytest.raises(Exception):
        fn()
    err = capfd.readouterr().err
    for s in needles:
        assert s in err, f"the refusal does not name {s!r}:\n{err}"


def test_refuse_corot_without_geom_corot(capfd):
    for el, n in (("LadrunoBrick", 8),):
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 3)
        _grid(1)
        ops.nDMaterial("ElasticIsotropic", 1, 200.0, 0.3)
        ops.element(el, 1, *range(1, n + 1), 1)
        _refused(lambda: ops.setParameter("-val", 1, "-ele", 1, "corotTangent"), capfd,
                 "corotTangent applies to -geom corot only")
        assert list(ops.eleResponse(1, "tangentMode")) == [-1.0]


def test_refuse_corot_on_linear_up(capfd):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 4)
    _grid(1)
    ops.nDMaterial("ElasticIsotropic", 1, 1.0e4, 0.3, 2.0)
    ops.element("LadrunoUP", 1, *range(1, 9), 1, "-Kf", 2.2e6, "-poro", 0.4, "-rhoF", 1.0,
                "-perm", 1e-4, 1e-4, 1e-4)
    _refused(lambda: ops.setParameter("-val", 1, "-ele", 1, "corotTangent"), capfd,
             "corotTangent applies to -geom corot only")


@pytest.mark.parametrize("case", ["brick_corot", "rc", "hs"])
def test_refuse_a_value_that_is_not_0_or_1(case, capfd):
    c = CASES[case]
    c["build"](False)
    tok = {"brick_corot": "corotTangent", "rc": "dualTangent", "hs": "cornerSens"}[case]
    _refused(lambda: ops.setParameter("-val", 0.5, "-ele", 1, tok), capfd, "WP-274")
    assert c["mode"]() == 0


@pytest.mark.parametrize("opts,why", [
    ((3, 2, 1, 1e-7, 1e-7), "needs IntScheme 1"),
    ((1, 1, 1, 1e-7, 1e-7), "TanType 2"),
    ((1, 2, 1, 1e-7, 1e-7, "-implex", "-maxSubsteps", 500), "-implex"),   # -implex needs a cap
])
def test_refuse_sanisand_dual_where_it_cannot_act(opts, why, capfd):
    import test_ladruno_sanisand as sani
    sani._build("LadrunoSANISAND", 1, opts)
    _refused(lambda: ops.setParameter("-val", 1, "-ele", 1, "dualTangent"), capfd,
             "dualTangent 1 refused", why)
    assert list(ops.eleResponse(1, "material", 1, "tangentMode")) == [0.0, 0.0]   # WP-278: [exact, raw mode]
    ops.setParameter("-val", 0, "-ele", 1, "dualTangent")        # robust is always accepted
    # the umbrella does not claim an unqualified SANISAND: nothing in the deck can switch
    _refused(lambda: ops.setParameter("-val", 1, "-ele", 1, "exactTangent"), capfd,
             "no element in the selection has this tangent switch")


def test_refuse_a_switch_nothing_claims(capfd):
    """A switch token no object knows fails the command (a vanilla brick, an elastic material)."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    _grid(1)
    ops.nDMaterial("ElasticIsotropic", 1, 200.0, 0.3)
    ops.element("stdBrick", 1, *range(1, 9), 1)
    for tok in ("dualTangent", "cornerSens", "corotTangent", "exactTangent"):
        _refused(lambda: ops.setParameter("-val", 1, "-ele", 1, tok), capfd,
                 "no element in the selection has this tangent switch")


def test_non_token_refusal_keeps_vanilla_behaviour(capfd):
    """Owner, 2026-11-30: the setParameter strictness is WP-274 scope only. A refused update of
    any OTHER name (LadrunoUP `perm < 0`, WP-271: the element prints its warning and keeps the
    value) still returns OK, as vanilla did; the general fix is #1204's follow-up. The WP-274
    verdict text must not appear."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 4)
    _grid(1)
    ops.nDMaterial("ElasticIsotropic", 1, 1.0e4, 0.3, 2.0)
    ops.element("LadrunoUP", 1, *range(1, 9), 1, "-Kf", 2.2e6, "-poro", 0.4, "-rhoF", 1.0,
                "-perm", 1e-4, 1e-4, 1e-4)
    capfd.readouterr()
    ops.setParameter("-val", -1.0, "-ele", 1, "perm")                # no exception (vanilla)
    err = capfd.readouterr().err
    assert "perm must be >= 0" in err, err                           # the element did refuse
    assert "refused by" not in err and "WP-274" not in err, err      # ... and no verdict ran
    ops.setParameter("-val", 2.0e-4, "-ele", 1, "perm")
    # vanilla's no-selector form of a non-token name stays a silent no-op (no error either)
    ops.setParameter("-val", 2.0e-4, "perm")
    assert "WP-274" not in capfd.readouterr().err


def test_setparameter_without_selector_reaches_every_element():
    """For a WP-274 token, no selector = every element (vanilla consumed the name as the
    selector and did nothing; it still does for every other name)."""
    CASES["brick_corot"]["build"](False)
    ops.setParameter("-val", 1, "corotTangent")
    assert all(list(ops.eleResponse(e, "tangentMode")) == [1.0] for e in range(1, 7))


def test_material_point_selector_switches_one_point():
    _rc_build(False)
    # the point number as a STRING: the trailing args are read with OPS_GetString, which
    # answers "Invalid String Input!" for a Python int (and setParameter then fails)
    ops.setParameter("-val", 1, "-ele", 1, "material", "3", "dualTangent")
    assert list(ops.eleResponse(1, "material", 3, "tangentMode"))[0] == 1.0
    assert list(ops.eleResponse(1, "material", 1, "tangentMode"))[0] == 0.0


@pytest.mark.parametrize("lane,good,bad", [("mortar", "gram", "frozen"), ("nts", "frozen", "gram")])
def test_contact_tangent_refusals(lane, good, bad, capfd):
    CASES[lane]["build"](False)
    _refused(lambda: ops.contactTangent(99, "exact"), capfd, "no NTS or mortar contact")
    _refused(lambda: ops.contactTangent(1, bad), capfd, f"use '{good}'")
    _refused(lambda: ops.contactTangent(1, "bogus"), capfd, "unknown mode")
    assert ops.contactTangent(1) == 0
    assert ops.contactTangent(1, good) == 0
    assert ops.contactTangent(1, "exact") == 1
    # numeric modes, as openseespy passes them (review nit)
    assert ops.contactTangent(1, 0) == 0
    assert ops.contactTangent(1, 1) == 1
    _refused(lambda: ops.contactTangent(1, 2), capfd, "unknown mode")


def test_material_point_without_selector_reaches_every_element():
    """Review m1: `setParameter -val 1 material 2 dualTangent` (no -ele): vanilla DL consumed
    `material` as the selector; for a switch token it is put back, as classic Tcl reads it."""
    _rc_build(False)
    ops.setParameter("-val", 1, "material", "2", "dualTangent")
    for e in range(1, 9):
        assert list(ops.eleResponse(e, "material", 2, "tangentMode"))[0] == 1.0
        assert list(ops.eleResponse(e, "material", 1, "tangentMode"))[0] == 0.0


def test_empty_or_partly_missing_element_list_is_refused(capfd):
    """Review m2: for a switch token, `-ele` with no tag (vanilla: every element) and a tag
    that is not in the domain (vanilla: skipped silently) are refused, nothing switched."""
    CASES["brick_corot"]["build"](False)
    _refused(lambda: ops.setParameter("-val", 1, "-ele", "corotTangent"), capfd, "with no element tag")
    _refused(lambda: ops.setParameter("-val", 1, "-ele", 1, 99, "corotTangent"), capfd,
             "element 99 is not in the domain")
    assert all(list(ops.eleResponse(e, "tangentMode")) == [0.0] for e in range(1, 7))


def test_parameter_route_refuses_the_switch_tokens(capfd):
    """Review M3a: `parameter` / `addToParameter` + `updateParameter` would switch with no D-B
    check and no verdict; the four tokens are not registrable that way."""
    CASES["brick_corot"]["build"](False)
    for tok in ("corotTangent", "exactTangent"):
        _refused(lambda: ops.parameter(1, "element", 1, tok), capfd, "is a WP-274 tangent switch")
    ops.parameter(2)
    _refused(lambda: ops.addToParameter(2, "element", 1, "corotTangent"), capfd,
             "is a WP-274 tangent switch")
    _rc_build(False)
    _refused(lambda: ops.parameter(3, "element", 1, "dualTangent"), capfd, "is a WP-274 tangent switch")


def test_ddm_capable_domain_refuses_robust_without_sensitivity_algorithm(capfd):
    """Review M3b: `computeGradients` runs DDM without the SensitivityKey, so "an integrator AND
    a parameter in the domain" counts as DDM-capable: a switch to robust is refused there."""
    CASES["brick_corot"]["build"](True)
    ops.setParameter("-val", 0, "-ele", 1, "corotTangent")       # no parameter yet: accepted
    ops.setParameter("-val", 1, "-ele", 1, "corotTangent")
    ops.parameter(7)
    _refused(lambda: ops.setParameter("-val", 0, "-ele", 1, "corotTangent"), capfd,
             "computeGradients")
    assert list(ops.eleResponse(1, "tangentMode")) == [1.0]
    ops.setParameter("-val", 1, "-ele", 2, "corotTangent")       # exact: allowed
    ops.remove("parameter", 7)
    ops.setParameter("-val", 0, "-ele", 1, "corotTangent")       # parameter gone: accepted


def test_db_rc_exact_to_robust_round_trip():
    """Review m5: built -dualTangent (robust mode 0), switched to robust, restored onto a
    -dualTangent skeleton: it comes back robust ([0, 0]), and switches to dual again."""
    with tempfile.TemporaryDirectory(prefix="wp274_rc2_", ignore_cleanup_errors=True) as td:
        db = os.path.join(td, "rc")
        mat = ("LadrunoRCConcrete", 1, _RC_E, _RC_NU, *_RC_BACK, "-dualTangent")
        _strain_cube(mat)
        _strain_step(1, -0.1)
        ops.setParameter("-val", 0, "-ele", 1, "dualTangent")
        assert list(ops.eleResponse(1, "material", 1, "tangentMode")) == [0.0, 0.0]
        _db_try(db)
        ops.save(1)
        ops.wipe()
        _strain_cube(mat)
        ops.database("File", db)
        ops.restore(1)
        assert list(ops.eleResponse(1, "material", 1, "tangentMode")) == [0.0, 0.0]
        ops.setParameter("-val", 1, "-ele", 1, "dualTangent")
        assert list(ops.eleResponse(1, "material", 1, "tangentMode")) == [1.0, 3.0]
        ops.wipe()


def test_contact_tangent_refuses_tie_2d_and_smooth(capfd):
    import test_wp270_mortar_geomtan as m270
    # -tie (mortar): the tie tangent is the penalty Gram of the jump
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for t, xyz in enumerate(m270.MASTER + m270.SLAVE, start=1):
        ops.node(t, *xyz)
    ops.contactSurface(1, "-master", 4, 1, 2, 3, 4)
    ops.contactSurface(2, "-slave-segments", 4, 5, 6, 7, 8)
    ops.contact(1, 1, 2, "-mortar", "-epsN", m270.EPS, "-tie")
    _refused(lambda: ops.contactTangent(1, "exact"), capfd, "-geomtan does not apply to -tie")
    assert ops.contactTangent(1) == 0
    ops.contactTangent(1, "robust")                                  # off is always accepted
    # NTS -smoothNormal: the faceted dn/du block is suppressed under smoothing
    _nts_smooth()
    _refused(lambda: ops.contactTangent(1, "exact"), capfd, "-smoothNormal")
    assert ops.contactTangent(1) == 0
    # 2D NTS: -geomtan is a documented no-op there
    _nts_2d()
    _refused(lambda: ops.contactTangent(1, "exact"), capfd, "2D NTS lane")


def _nts_smooth():
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for i, (x, y) in enumerate([(-2, -2), (2, -2), (2, 2), (-2, 2)]):
        ops.node(101 + i, float(x), float(y), 0.0)
        ops.fix(101 + i, 1, 1, 1)
    ops.node(1, 0.0, 0.0, -1.0e-3)
    ops.contactSurface(10, "-master", 4, 101, 102, 103, 104)
    ops.contactSurface(20, "-slave", 1)
    ops.contact(1, 10, 20, 2.0e6, 0.0, 0.0, "-outward", 0.0, 0.0, 1.0, "-smoothNormal")


def _nts_2d():
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.node(101, -1.0, 0.0)
    ops.node(102, 1.0, 0.0)
    ops.fix(101, 1, 1)
    ops.fix(102, 1, 1)
    ops.node(1, 0.0, 1.0e-3)
    ops.contactSurface(10, "-master", 2, 101, 102)
    ops.contactSurface(20, "-slave", 1)
    ops.contact(1, 10, 20, 1.0e6, 0.0, 0.0)


# =============================================================================
#  gate 7: DDM -- D-B (owner, 2026-11-30, revised): a switch to robust is REFUSED while
#  sensitivities are on; a switch to exact stays allowed. Decided at the command (objects
#  cannot see the integrator's SensitivityKey), before any object is touched.
# =============================================================================
_DDM_MSG = "refused -- DDM sensitivities are on"


def test_ddm_refuses_a_switch_to_robust(capfd):
    CASES["brick_corot"]["build"](False)
    ops.setParameter("-val", 0, "-ele", 1, "corotTangent")          # sensitivities OFF: accepted
    ops.sensitivityAlgorithm("-computeAtEachStep")
    ops.setParameter("-val", 1, "-ele", 1, 2, "corotTangent")       # exact: allowed under DDM
    assert list(ops.eleResponse(1, "tangentMode")) == [1.0]
    for args in ((0, "-ele", 1, "corotTangent"), (0, "corotTangent"), (0, "-ele", 1, "exactTangent"),
                 (0, "-eleRange", 1, 6, "corotTangent")):
        _refused(lambda: ops.setParameter("-val", *args), capfd, _DDM_MSG, "WP-274, D-B")
    assert all(list(ops.eleResponse(e, "tangentMode")) == [1.0] for e in (1, 2)),         "a refused switch to robust changed a mode"
    assert list(ops.eleResponse(3, "tangentMode")) == [0.0]        # untouched by the refusals


def test_ddm_refuses_a_material_switch_to_robust(capfd):
    _rc_build(True)
    ops.sensitivityAlgorithm("-computeAtEachStep")
    _refused(lambda: ops.setParameter("-val", 0, "-ele", 1, "dualTangent"), capfd, _DDM_MSG)
    assert list(ops.eleResponse(1, "material", 1, "tangentMode"))[0] == 1.0


@pytest.mark.parametrize("lane,robust", [("mortar", "gram"), ("nts", "robust")])
def test_ddm_refuses_contact_robust(lane, robust, capfd):
    CASES[lane]["build"](True)
    ops.sensitivityAlgorithm("-computeAtEachStep")
    _refused(lambda: ops.contactTangent(1, robust), capfd, _DDM_MSG)
    assert ops.contactTangent(1) == 1
    assert ops.contactTangent(1, "exact") == 1                       # exact: allowed
