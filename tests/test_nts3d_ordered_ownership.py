"""#1227 / #1229 -- 3D faceted NTS ordered ownership (the ADR-85 2D contract ported to 3D).

Before the fix the 3D NTS handler built one stateless adapter per (slave, candidate facet) and each
adapter gated itself on its OWN in-bounds test, so a slave on a facet edge/vertex was claimed by
0..k facets depending on deformed-geometry roundoff (Newton 2-cycles in #1225; a stable 2x force on a
flat shared edge), and the -smoothNormal shared-edge mask could leave a vertex slave with NO owner
(#1229: zero force, converged, silent pass-through). Now exactly one facet owns each slave
(LadrunoContactProjection::resolveOwner3D: nearest closest point, in-bounds or an end-cap within
reach; ties -> committed owner -> lowest segment ordinal).

Gates:
  * corner: the #1225 pound repro (ADR-78 P4 columns, implicit, x10 load, kn 1e9, dt 2e-4, slaves on
    the lone master facet's corner nodes) converges every step with no cutback (was 58 rejections);
  * edge / vertex: a slave on a shared edge / a 4-facet vertex of a flat patch carries EXACTLY 1x the
    load (penetration P/kn, not P/(2kn) or P/(4kn)); a concave-dish vertex also carries it once;
  * cap: a slave a hair outside a free facet corner keeps the force (C0), one past the reach does not;
  * smooth (#1229): a footing whose slaves all sit on interior vertices transmits V with -smoothNormal
    (was 0 with the footing falling through), and agrees with the faceted lane;
  * revert: a rejected step leaves the committed AND trial owner at their pre-attempt value, and a
    retry gives the same owner sequence as the uninterrupted run (the D3 double-buffer).
"""
import math

import pytest

from _testbed import ops

pytestmark = [pytest.mark.zone_a]


def _analysis_static(tol=1e-10, maxit=25):
    ops.constraints("LadrunoContact")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", tol, maxit, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")


def _ground_spring(tag, node, xyz, k, dirs=(3,)):
    """zeroLength spring from a fixed ground node at xyz to `node` in `dirs`."""
    g = 90000 + tag
    ops.node(g, *xyz)
    ops.fix(g, 1, 1, 1)
    ops.uniaxialMaterial("Elastic", g, k)
    ops.element("zeroLength", g, g, node, "-mat", *([g] * len(dirs)), "-dir", *dirs)


def _patch(nx, ny, z=lambda x, y: 0.0, x0=0.0, y0=0.0):
    """Fixed nx-by-ny unit-quad master patch; returns the flattened facet node list (nps=4)."""
    tag = lambda i, j: 1 + i + (nx + 1) * j
    for j in range(ny + 1):
        for i in range(nx + 1):
            x, y = x0 + i, y0 + j
            ops.node(tag(i, j), float(x), float(y), float(z(x, y)))
            ops.fix(tag(i, j), 1, 1, 1)
    facets = []
    for j in range(ny):
        for i in range(nx):
            facets += [tag(i, j), tag(i + 1, j), tag(i + 1, j + 1), tag(i, j + 1)]
    return facets


def _point_on_patch(xy, nx, ny, P=1.0e3, KN=1.0e6, z=lambda x, y: 0.0, x0=0.0, y0=0.0, smooth=False,
                    seed=0.0):
    """One slave at plan point xy, starting `seed` below the patch surface, x/y fixed, pushed down by P.
    A seed > 0 makes the contact active at the first iterate; with seed = 0 the first iterate sees
    only the 1e-6 regularizer spring and throws the slave ~1e9 down, out of every TILTED facet's
    reach (a flat patch still projects in-bounds). Returns (converged, uz, contact force)."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    facets = _patch(nx, ny, z, x0, y0)
    s = 500
    ops.node(s, xy[0], xy[1], float(z(*xy)) - seed)
    ops.fix(s, 1, 1, 0)
    _ground_spring(1, s, (xy[0], xy[1], float(z(*xy))), 1.0e-6)   # first-iteration regularizer
    ops.contactSurface(1, "-master", 4, *facets)
    ops.contactSurface(2, "-slave", s)
    extra = ["-smoothNormal"] if smooth else []
    ops.contact(1, 1, 2, KN, 0.0, 0.0, "-outward", 0.0, 0.0, 1.0, *extra)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(s, 0.0, 0.0, -P)
    _analysis_static()
    ok = ops.analyze(1) == 0
    return ok, ops.nodeDisp(s, 3), ops.ladrunoContactForce(s)


# ------------------------------------------------------------------------------------ edge / vertex
@pytest.mark.parametrize("xy, where", [((1.0, 0.5), "shared edge"), ((1.0, 1.0), "4-facet vertex"),
                                       ((0.5, 0.5), "facet interior")])
def test_flat_patch_slave_carries_the_load_once(xy, where):
    P, KN = 1.0e3, 1.0e6
    ok, uz, f = _point_on_patch(xy, 2, 2, P, KN)
    assert ok, where
    assert f == pytest.approx(P, rel=1e-9), "%s: force %r, not 1x P" % (where, f)
    assert -uz == pytest.approx(P / KN, rel=1e-6), "%s: penetration %r != P/kn" % (where, -uz)


def test_concave_dish_vertex_is_owned_once():
    """A dish: the centre node 0.01 below the rim. A slave at its bottom vertex projects IN-BOUNDS of
    all four facets (pre-#1227: 4 claimants); exactly one owns it now, so the normal traction is
    P / n_z of ONE facet."""
    P, KN, d = 1.0e3, 1.0e6, 0.01
    z = lambda x, y: -d if (x, y) == (1.0, 1.0) else 0.0
    ok, uz, f = _point_on_patch((1.0, 1.0), 2, 2, P, KN, z=z, seed=1.0e-9)
    assert ok
    nz = 1.0 / math.sqrt(1.0 + 2.0 * d * d)          # unit normal of a facet with one corner dipped by d
    assert f == pytest.approx(P / nz, rel=1e-3), "traction %r, expected one facet's P/n_z" % f


# ------------------------------------------------------------------------------------------- cap
@pytest.mark.parametrize("dx, engaged", [(0.0, True), (-1.0e-9, True), (-1.0e-3, True), (-0.2, False)])
def test_free_corner_end_cap(dx, engaged):
    """A lone facet [0,1]^2. A slave on its corner (dx=0), a hair outside it, or 1 mm outside (inside
    the 5%-of-lref reach) keeps the flat-extension contact (force P); 0.2 outside is past the reach
    and gets nothing (the weak spring then carries P)."""
    P = 1.0e3
    ok, uz, f = _point_on_patch((dx, dx), 1, 1, P)
    assert ok
    if engaged:
        assert f == pytest.approx(P, rel=1e-9)
    else:
        assert f == 0.0


# ----------------------------------------------------------------------- smooth (#1229) + faceted
@pytest.mark.parametrize("smooth", [False, True])
def test_footing_on_interior_vertices_transmits_V(smooth):
    """A 1x1x1 brick footing centred on a fixed 3x3 patch: its 4 bottom nodes (the slaves) sit on the
    patch's 4 INTERIOR vertices. #1229: with -smoothNormal every adjacent facet used to reject them
    (zero force, the footing fell 44 m in the #1225 deck); now Σ contact force = V on both lanes."""
    V, KN = 400.0, 1.0e6
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    facets = _patch(3, 3)
    ops.nDMaterial("ElasticIsotropic", 1, 1.0e7, 0.0)
    base = [(1, 1), (2, 1), (2, 2), (1, 2)]
    for k, (x, y) in enumerate(base):
        ops.node(601 + k, float(x), float(y), 0.0)
        ops.node(611 + k, float(x), float(y), 1.0)
        ops.fix(601 + k, 1, 1, 0)
        ops.fix(611 + k, 1, 1, 0)
        _ground_spring(10 + k, 611 + k, (float(x), float(y), 1.0), 1.0)
    ops.element("stdBrick", 600, 601, 602, 603, 604, 611, 612, 613, 614, 1)
    ops.contactSurface(1, "-master", 4, *facets)
    ops.contactSurface(2, "-slave", 601, 602, 603, 604)
    extra = ["-smoothNormal"] if smooth else []
    ops.contact(1, 1, 2, KN, 0.0, 0.0, "-outward", 0.0, 0.0, 1.0, *extra)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for k in range(4):
        ops.load(611 + k, 0.0, 0.0, -V / 4)
    _analysis_static()
    assert ops.analyze(1) == 0
    F = sum(ops.ladrunoContactForce(601 + k) for k in range(4))
    assert F == pytest.approx(V, rel=1e-5), "Σ contact force %r != V (smooth=%s)" % (F, smooth)
    assert ops.nodeDisp(601, 3) > -1.0e-2, "the footing passed through the patch"


# --------------------------------------------------------------------- corner (the #1225 repro)
def test_pound_corner_slaves_converge_without_cutback():
    """The #1225 pound repro: ADR-78 P4 columns (NB=4), implicit Newmark, x10 load, kn 1e9,
    dt 2e-4; the slaves sit exactly over the LONE master facet's corner nodes. Pre-#1227 a deformed
    (warped) facet dropped a diagonal slave pair on alternate iterations (58 rejected attempts);
    now every step converges in a few iterations with no cutback."""
    NB, GAP = 4, 5.0e-3
    XY = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]
    bn = lambda i, j: 100 + 4 * i + j
    tn = lambda i, j: 200 + 4 * i + j
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    ops.nDMaterial("ElasticIsotropic", 1, 2.0e7, 0.0)
    ops.timeSeries("Constant", 1)
    for i in range(NB + 1):
        for j in range(1, 5):
            x, y = XY[j - 1]
            ops.node(bn(i, j), x, y, float(i))
            ops.fix(bn(i, j), 1, 1, 1 if i == 0 else 0)
            ops.mass(bn(i, j), 1.0, 1.0, 1.0)
            ops.node(tn(i, j), x, y, NB + GAP + i)
            ops.fix(tn(i, j), 1, 1, 0)
            ops.mass(tn(i, j), 1.0, 1.0, 1.0)
    for i in range(NB):
        for base, fn in ((100, bn), (200, tn)):
            ops.element("stdBrick", base + i, *[fn(i, j) for j in range(1, 5)],
                        *[fn(i + 1, j) for j in range(1, 5)], 1)
    ops.contactSurface(1, "-master", 4, *[bn(NB, j) for j in range(1, 5)])
    ops.contactSurface(2, "-slave", *[tn(0, j) for j in range(1, 5)])
    ops.contact(1, 1, 2, 1.0e9, 0.0, 0.0, "-outward", 0.0, 0.0, 1.0)
    ops.pattern("Plain", 1, 1)
    for j in range(1, 5):
        ops.load(tn(NB, j), 0.0, 0.0, -25000.0)
    ops.constraints("LadrunoContact")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", 1.0e-8, 25, 0)
    ops.algorithm("Newton")
    ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis("Transient")
    worst, engaged = 0, 0
    for step in range(300):
        assert ops.analyze(1, 2.0e-4) == 0, "step %d (t=%.4f) did not converge" % (step, ops.getTime())
        worst = max(worst, ops.testIter())
        engaged += ops.ladrunoContactForce(tn(0, 1)) > 0.0
    assert engaged > 10, "the columns never came into contact"
    assert worst <= 8, "a step needed %d Newton iterations" % worst


# ----------------------------------------------------------------------------- revert / retry
def _ridge(fail_attempt):
    """A convex ridge (two fixed facets rising to z=h at x=0). A slave above it, x-spring + lateral
    Path load, pushed down: step 1 pushes it to +x (owner B, the x>0 facet), step 2 brings the lateral
    load back to 0. With fail_attempt, a step to t=2.5 (lateral load to the -x side, owner A in its
    trial) is attempted first under a test that cannot converge, then rejected and retried.
    Returns ([owner after each committed step], [committed, trial] right after the rejection)."""
    h, P, KN = 0.1, 1.0e3, 1.0e6
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    pts = {1: (-1, 0, 0), 2: (0, 0, h), 3: (0, 1, h), 4: (-1, 1, 0), 5: (1, 0, 0), 6: (1, 1, 0)}
    for t, (x, y, z) in pts.items():
        ops.node(t, float(x), float(y), float(z))
        ops.fix(t, 1, 1, 1)
    s = 500
    ops.node(s, 0.0, 0.5, h - 1.0e-9)     # seeded 1e-9 penetration: contact active at iterate 1
    ops.fix(s, 0, 1, 0)
    _ground_spring(1, s, (0.0, 0.5, h), 1.0e-6)
    _ground_spring(2, s, (0.0, 0.5, h), 1.0e5, dirs=(1,))
    ops.contactSurface(1, "-master", 4, 1, 2, 3, 4, 2, 5, 6, 3)   # seg 0 = A (x<0), seg 1 = B (x>0)
    ops.contactSurface(2, "-slave", s)
    ops.contact(1, 1, 2, KN, 0.0, 0.0, "-outward", 0.0, 0.0, 1.0)
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(s, 0.0, 0.0, -P)
    # 500 N beats the owner's lateral push (s*tn ~ 100 N): step 1 lands clearly on B's side. (At the
    # start the slave sits exactly on the ridge -- a tie -> seg 0 -- and a weaker load leaves it in the
    # self-consistent A-side equilibrium.) t = 2.5 (the rejected probe) pulls to -500 N: A in trial.
    ops.timeSeries("Path", 2, "-time", 0.0, 1.0, 2.0, 3.0, "-values", 0.0, 500.0, 0.0, -1000.0)
    ops.pattern("Plain", 2, 2)
    ops.load(s, 1.0, 0.0, 0.0)
    _analysis_static()
    seq, after_reject = [], None
    assert ops.analyze(1) == 0
    seq.append(ops.ladrunoNtsOwner(1, s)[0])
    if fail_attempt:
        ops.test("NormDispIncr", 1.0e-30, 2, 0)
        ops.integrator("LoadControl", 1.5)
        assert ops.analyze(1) != 0, "the probe attempt was meant to fail"
        after_reject = list(ops.ladrunoNtsOwner(1, s))
        ops.test("NormDispIncr", 1.0e-10, 25, 0)
        ops.integrator("LoadControl", 1.0)
    assert ops.analyze(1) == 0
    seq.append(ops.ladrunoNtsOwner(1, s)[0])
    return seq, after_reject


def test_rejected_step_restores_the_owner():
    ref, _ = _ridge(False)
    assert ref == [1, 1], "uninterrupted owner sequence %r (expected facet B = seg 1 twice)" % ref
    seq, after = _ridge(True)
    assert after == [1, 1], "after the rejected attempt [committed, trial] = %r, not the pre-attempt owner" % after
    assert seq == ref, "retry owner sequence %r != uninterrupted %r" % (seq, ref)


def test_owner_query_without_engine():
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    assert list(ops.ladrunoNtsOwner(1, 1)) == [-1, -1]
