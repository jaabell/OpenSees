"""WP-276: the corot rotational lever Γᵀ W Γ (closes #1186), owner option B.

Tangents (``-corotTangent``; the residual is the same for all):
  * ``v2`` (alias ``legacy``): the pre-WP-276 tangent, bit for bit. THE DEFAULT
    on LadrunoBrick and BezierTet10.
  * ``lever``: v2 + Γᵀ W Γ. THE DEFAULT on LadrunoUP (its Rayleigh C is a pure
    rotation of a solid-only C, so the tangent never enters a converged
    answer there); opt-in on Brick and Tet10.
  * ``consistent`` (WP-269): the exact tangent, opt-in everywhere.

Binary-level; the orchestrator runs it. The decks are those of
tests/_testbed/corot_consistent_newton.py (imported, not copied):

  * the #1186 forced-iteration probe (LadrunoUP column, q/E = 0.2, Newmark(0.6,
    0.6), step 2 at NormUnbalance 1e-30 for 100 iterations): v2 GROWS (the
    break-the-gate: steady x1.506 per iteration, x1.449 endpoint to endpoint on
    ae06bb6c0, up to 6.8e2); the UP default (lever) stays at round-off;
  * the TILT-perturbed UP column (review minor 4): after step 1 a small
    unsymmetric load (~1e-3 q on two corner lines) and forced iterations: v2
    diverges (2.3e1 -> 8e2 at q/E 0.2), lever contracts linearly at ~0.115 per
    iteration, consistent quadratically (ae06bb6c0). After WP-275 the plain
    columns converge in 1 iteration per step under every tangent, so they can
    no longer tell the tangents apart; this one can;
  * the #1186 battery column, Newmark(0.6, 0.3025), 40 steps: the UP default
    runs every step. NOT a break-the-gate any more: before WP-275 v2 failed it
    at step 2, because the #1180 c2 mismatch kept Newton at ~20 iterations per
    step, long enough for the lever-free mode to grow from round-off; WP-275
    fixed #1180 and v2 now runs it at 1 iteration per step too;
  * the Brick elastic column (large rotation): v2 fails at step 29, lever
    completes on the same curve (a break-the-gate that survives WP-275);
  * converged answers: v2 == lever (and the UP default) on every deck both
    complete;
  * review M1 (a documented trade-off of the opt-in): BezierTet10 + J2, lever
    takes MORE iterations than v2 (x1.05 - x1.32 on ae06bb6c0; x1.22 on the
    pinned case); consistent is the one to use there;
  * review M2: on Brick and Tet10 a Rayleigh beta*K (current or committed)
    damping matrix is built from the TANGENT, so lever (and consistent) change
    the converged transient answer (4.7e-4 Brick, 1.1e-3 Tet10 relative tip
    displacement over 60 steps on ae06bb6c0); alphaM and beta*K0 do not.
"""
from types import SimpleNamespace

import pytest

from _testbed import ops
from _testbed import corot_consistent_newton as deck

pytestmark = [pytest.mark.zone_a]

_T = deck.TANGENTS
_V2, _LEV, _CONS, _DEF = _T["v2"], _T["lever"], _T["consistent"], _T["default"]


def _args(**kw):
    a = SimpleNamespace(nsteps=40, tip=4.0, sigy=3.0, hiso=10.0, tol=1.0e-8, maxit=100,
                        qfrac=0.2, probe_iters=100)
    for k, v in kw.items():
        setattr(a, k, v)
    return a


def _growth(norms):
    """Growth from the smallest residual to the largest one after it."""
    imin = min(range(len(norms)), key=lambda i: norms[i])
    imax = max(range(imin, len(norms)), key=lambda i: norms[i])
    return norms[imin], norms[imax], imin, imax


def _same_answers(r_a, r_b, rel=1.0e-6, min_common=5):
    its_a, t_a, f_a, _, _ = r_a
    its_b, t_b, f_b, _, _ = r_b
    n = min(len(t_a), len(t_b))
    assert n // 2 >= min_common, ("too few common converged steps", its_a, its_b)
    for i in range(n):
        sc = max(abs(t_a[i]), abs(t_b[i]), 1e-12)
        assert abs(t_a[i] - t_b[i]) <= rel * sc, (i // 2 + 1, t_a[i], t_b[i])
    return its_a, its_b, f_a, f_b


# --------------------------------------------------------------------------- #
#  LadrunoUP: the default is lever                                            #
# --------------------------------------------------------------------------- #
def test_issue1186_probe_up_default_does_not_grow():
    a = _args()
    v2 = deck._probe(ops, _V2, a)
    dflt = deck._probe(ops, _DEF, a)
    assert v2 is not None and dflt is not None, "step 1 of the #1186 probe failed"
    lo, hi, i0, i1 = _growth(v2)
    print("v2      %.2e -> %.2e (iterations %d -> %d)" % (lo, hi, i0 + 1, i1 + 1))
    # break-the-gate: v2 expands (endpoint to endpoint x1.449 on ae06bb6c0, to 6.8e2)
    assert hi > 1.0e3 * lo and hi > 1.0e-3, ("v2 should reproduce #1186", v2)
    lo, hi, i0, i1 = _growth(dflt)
    print("default %.2e -> %.2e over %d iterations" % (min(dflt), max(dflt[i0:]), len(dflt)))
    assert hi <= 1.0e2 * lo, ("the UP default still grows on #1186", dflt)
    assert max(dflt[i0:]) <= 1.0e-8, dflt


def _tilt(extra, qf=0.2, iters=40):
    """Review minor 4: the #1186 column (-stab off), step 1, then step 2 with a
    small unsymmetric load on two corner lines and forced iterations."""
    tags, nz = deck._up_build(ops, extra + ["-stab", "off"], qf)
    ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("UmfPack")
    ops.test("NormUnbalance", 1.0e-8, 100, 0); ops.algorithm("Newton")
    ops.integrator("Newmark", 0.6, 0.6); ops.analysis("Transient")
    assert ops.analyze(1, 0.2) == 0, "tilt column step 1 failed"
    ops.timeSeries("Constant", 2); ops.pattern("Plain", 2, 2)
    for k in range(1, nz + 1):
        ops.load(tags[(k, (0, 0))], 0.0, 0.0, -1e-3 * qf * deck.E_UP * (1 + 0.3 * k), 0.0)
        ops.load(tags[(k, (1, 1))], 0.0, 0.0, +0.7e-3 * qf * deck.E_UP, 0.0)
    ops.test("NormUnbalance", 1.0e-30, iters, 0)
    ops.analyze(1, 0.2)
    return list(ops.testNorm())


def test_up_tilt_perturbed_column_separates_the_tangents():
    v2, lev, dflt, cons = _tilt(_V2), _tilt(_LEV), _tilt(_DEF), _tilt(_CONS)
    for name, n in (("v2", v2), ("lever", lev), ("default", dflt), ("consistent", cons)):
        print("TILT %-10s %s" % (name, " ".join("%.1e" % x for x in n[:14])))
    # v2 diverges (ae06bb6c0: 2.3e1 -> 8.0e2 over 10 iterations)
    assert max(v2[:12]) > 10.0 * v2[0], v2[:12]
    # lever contracts linearly at ~0.115 per iteration (ae06bb6c0: 0.94, 0.11, 1.3e-2, ...)
    rates = [lev[k + 1] / lev[k] for k in range(1, 8)]
    assert all(0.05 <= r <= 0.25 for r in rates), rates
    # the UP default IS lever (bit for bit on this path)
    assert dflt == lev, "the LadrunoUP default must be -corotTangent lever"
    # consistent: quadratic (ae06bb6c0: 1.2e-1, 1.9e-7, round-off)
    assert cons[1] <= 1.0e-4 * cons[0], cons[:4]


def test_issue1186_battery_column_runs_with_the_up_default():
    """The UP default completes the battery column. v2 is printed, not
    asserted: after WP-275 (#1180) it completes too (module docstring)."""
    a = _args()
    its_v, _, failed_v, _, _ = deck._up_run(ops, _V2, 0.6, 0.3025, a)
    its_d, _, failed_d, _, _ = deck._up_run(ops, _DEF, 0.6, 0.3025, a)
    print("battery v2      iters", its_v, "failed at", failed_v)
    print("battery default iters", its_d, "failed at", failed_d)
    assert failed_d == 0 and len(its_d) == 40, ("the UP default must run all 40 steps", its_d)


def test_matched_up_column_same_answers():
    a = _args()
    its_v, its_d, f_v, f_d = _same_answers(deck._up_run(ops, _V2, 0.6, 0.6, a),
                                           deck._up_run(ops, _DEF, 0.6, 0.6, a))
    print("matched v2", its_v, "| default", its_d)
    assert f_v == 0 and f_d == 0, (its_v, its_d)


# --------------------------------------------------------------------------- #
#  Brick / Tet10: default v2, lever opt-in                                    #
# --------------------------------------------------------------------------- #
def test_brick_elastic_column_v2_fails_lever_completes():
    """Break-the-gate that survives WP-275: v2 (the Brick default) fails the
    Brick elastic column (step 29 on ae06bb6c0 and on d63dab7b1), lever
    completes it, on the same curve over the common converged prefix."""
    a = _args()
    r_v = deck._solid_run(ops, deck._brick_column, "elastic", _V2, a)
    r_d = deck._solid_run(ops, deck._brick_column, "elastic", _DEF, a)
    r_l = deck._solid_run(ops, deck._brick_column, "elastic", _LEV, a)
    assert r_d[0] == r_v[0] and r_d[1] == r_v[1], "the Brick default must be v2, bit for bit"
    its_v, its_l, f_v, f_l = _same_answers(r_v, r_l)
    print("brick_elastic v2", its_v, "failed at", f_v, "| lever", its_l, "failed at", f_l)
    assert f_v != 0, ("v2 should still fail the Brick elastic column", its_v)
    assert f_l == 0 and len(its_l) == a.nsteps, ("lever must complete it", its_l)


@pytest.mark.parametrize("builder,kind", [(deck._brick_column, "plastic"),
                                          (deck._tet10_column, "elastic")])
def test_solid_columns_same_answers(builder, kind):
    a = _args()
    r_v = deck._solid_run(ops, builder, kind, _V2, a)
    r_l = deck._solid_run(ops, builder, kind, _LEV, a)
    r_d = deck._solid_run(ops, builder, kind, _DEF, a)
    assert r_d[0] == r_v[0] and r_d[1] == r_v[1], "the Brick / Tet10 default must be v2, bit for bit"
    its_v, its_l, f_v, f_l = _same_answers(r_v, r_l)
    print("%s/%s v2 %d iterations (failed %d) | lever %d (failed %d)"
          % (builder.__name__, kind, sum(abs(i) for i in its_v), f_v, sum(abs(i) for i in its_l), f_l))
    if f_v == 0:
        assert f_l == 0, (its_v, its_l)


def test_tet10_j2_lever_is_slower_documented_tradeoff():
    """Review M1, pinned: on BezierTet10 + J2 the opt-in lever takes MORE
    iterations than v2 (tip 2.0, 40 steps, sigY 3, H 10: v2 503, lever 614,
    x1.22 on ae06bb6c0; x1.05 - x1.32 over the review's cases), with the same
    answers. The missing material-frame pair dominates there; prefer
    -corotTangent consistent for Tet10 plasticity (it takes far fewer)."""
    a = _args(tip=2.0)
    r_v = deck._solid_run(ops, deck._tet10_column, "plastic", _V2, a)
    r_l = deck._solid_run(ops, deck._tet10_column, "plastic", _LEV, a)
    r_c = deck._solid_run(ops, deck._tet10_column, "plastic", _CONS, a)
    its_v, its_l, f_v, f_l = _same_answers(r_v, r_l)
    _same_answers(r_v, r_c)
    nv, nl, nc = (sum(abs(i) for i in r[0]) for r in (r_v, r_l, r_c))
    print("tet10 J2 tip 2: v2 %d  lever %d (x%.2f)  consistent %d" % (nv, nl, nl / nv, nc))
    assert f_v == 0 and f_l == 0 and r_c[2] == 0, (its_v, its_l, r_c[0])
    assert 1.0 < nl / nv < 1.5, ("the documented trade-off moved", nv, nl)
    assert nc < nv, (nc, nv)


def _rayleigh_run(builder, extra, ray, P=1.2, dt=0.02, nsteps=60, rho=0.05):
    tags, nz, tip = builder(ops, "elastic", extra, _args())
    for xy in ((0, 0), (1, 0), (1, 1), (0, 1)):
        ops.fix(tags[(0, xy)], 1, 1, 1)
    for (k, xy), t in tags.items():
        if k > 0:
            ops.mass(t, rho, rho, rho)
    ops.timeSeries("Linear", 1); ops.pattern("Plain", 1, 1)
    for xy in ((0, 0), (1, 0), (1, 1), (0, 1)):
        ops.load(tags[(nz, xy)], P / 4, 0.0, 0.0)
    ops.rayleigh(*ray)
    ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("UmfPack")
    ops.test("NormUnbalance", 1e-9, 60, 0); ops.algorithm("Newton")
    ops.integrator("Newmark", 0.5, 0.25); ops.analysis("Transient")
    out = []
    for _ in range(nsteps):
        assert ops.analyze(1, dt) == 0, "Rayleigh column step failed"
        out.append(ops.nodeDisp(tags[(nz, (0, 0))], 1))
    return out


@pytest.mark.parametrize("bname,builder,lo,hi", [("brick", deck._brick_column, 1.0e-4, 2.0e-3),
                                                 ("tet10", deck._tet10_column, 3.0e-4, 5.0e-3)])
def test_rayleigh_betaK_answers_depend_on_the_tangent(bname, builder, lo, hi):
    """Review M2, pinned: Brick / Tet10 build a beta*K Rayleigh C from the
    current (or committed) TANGENT, so lever and consistent change the
    converged transient answer (ae06bb6c0, 60 steps, relative tip ux: Brick
    lever 4.7e-4 / 5.0e-4, consistent 5.1e-4 / 5.4e-4; Tet10 lever 1.1e-3 /
    1.2e-3, consistent 1.6e-3 / 1.7e-3, for beta*K / beta*Kcomm). alphaM and
    beta*K0 (C from the initial stiffness, a zero-force rotation) do not: the
    tangents differ there only within the Newton tolerance. LadrunoUP is exempt
    (it rotates a solid-only C)."""
    for ray in ((0.0, 0.02, 0.0, 0.0), (0.0, 0.0, 0.0, 0.02)):
        v2 = _rayleigh_run(builder, _V2, ray)
        sc = max(abs(x) for x in v2)
        for name, ex in (("lever", _LEV), ("consistent", _CONS)):
            d = max(abs(x - y) for x, y in zip(_rayleigh_run(builder, ex, ray), v2)) / sc
            print("%s rayleigh %s %s vs v2: %.2e" % (bname, ray, name, d))
            assert lo < d < hi, (bname, ray, name, d)
    for ray in ((0.0, 0.0, 0.02, 0.0), (0.5, 0.0, 0.0, 0.0)):
        v2 = _rayleigh_run(builder, _V2, ray)
        sc = max(abs(x) for x in v2)
        d = max(abs(x - y) for x, y in zip(_rayleigh_run(builder, _LEV, ray), v2)) / sc
        print("%s rayleigh %s lever vs v2: %.2e" % (bname, ray, d))
        assert d < 1.0e-8, (bname, ray, d)
