"""WP-278: the safe first step of LadrunoSANISAND's default tangent, on a staged footing.

Owner decision 2026-12-03 (review of #1216, MAJOR-1): on a staged plane-strain strip footing an
explicit `-dualTangent on` fails the first push step after the stage flip, where `off` runs.
The default (mode 2) therefore hands out what `off` hands out during each point's first REAL
plastic step after the flip, then the dual. A hold after the flip (no load, dt = 0.1, strain
increments ~1e-19) does not spend it; a failed step does not; the first converged real step
does (||deps|| > 1e-10; on this deck every point moves > 7e-7 in it).

The deck is the review's (`strip` in its probe 2): 12 x 8 plane-strain `quad`, unit cells,
fixed base, rollers on the sides, self-weight (17 kN/m3) plus a 20 kPa surcharge in stage 0,
the flip, an optional hold, then a strip load of q = 120 kPa on the first three cells (the left
edge is the symmetry plane), LadrunoSANISAND IntScheme 1, TanType 2, -maxSubsteps 2000,
NormDispIncr 1e-4 with 50 iterations, 60 or 240 load steps.

Measured on the WP-278 review binary (1bf9d213f), emulating the default with per-point
`setParameter` switches (off until the point's first real commit, then on), 2026-12-04;
settlement = top-left node displacement minus its value after gravity:
  init,    hold, 60 steps:  on fails step 1; off 5.983 mm; emulated default 5.927 mm (0.95 %)
  init,    hold, 240 steps: on fails step 1; off 5.903 mm; emulated default 5.981 mm (1.3 %)
  vanilla, hold, 60 steps:  on fails step 1; off 7.539 mm; emulated default 7.566 mm (0.35 %)
  vanilla, hold, 240 steps: on fails step 1; off 6.951 mm; emulated default 6.415 mm (7.7 %)
  init, no hold, 60 steps:  on runs (5.471 mm); off 5.469 mm; emulated default 5.471 mm
The loose displacement test lets `off` stop after one or two iterations a step, so its own
settlement moves 6-8 % between 60 and 240 steps under `vanilla`.

THIS DECK SITS ON A KNIFE EDGE, and platforms land on different sides of it. No tangent solves
its first push steps under a force test (quirk WP-278-first-plastic-step-after-the-flip-is-not-
solved), so which tangent "passes" which step at NormDispIncr 1e-4 is decided by round-off. Zone-A
(Ubuntu/gcc) on the same commit as the Windows/MSVC build: the default failed at step 3 of
init_60 (Windows: none), explicit `on` passed step 1 of init_240 (Windows: failed), vanilla_60
landed 4.31 % from off (Windows: 0.35 %), and the dual's step 2 after a cut passed (Windows:
failed). So the tests gate only what WP-278 promises on every platform:
  * the safe first step: each point's first real plastic step after the flip runs on off's
    tangent (bit for bit, by the window logic, gated also by the g++ test);
  * a retry: a failed step re-opens the safe step, so ONE plain retry of `analyze(1)`, as a
    typical script does, runs on off's tangent. The push loop below retries each failed step
    once and counts it; the default and off must both complete every step that way;
  * the settlement within 10 % of off's, printed: at this tolerance off's own answer moves that
    much across step counts and platforms.
Whether explicit `on` fails step 1 is printed, not asserted.

The default's runs are gated against those numbers here; the per-point window logic is also
gated without a binary by tests/test_wp278_sanisand_dual_window_cpp.py.
"""

import pytest

from _testbed import ops

pytestmark = [pytest.mark.zone_a]

P = [264.32, 0.3129, 0.6944, 1.3309, 0.71, 0.027, 0.83, 0.45, 101.0, 0.005, 1.3, 0.968, 3.5,
     0.05, 5.75, 12.5, 1100.0, 2.0]
NX, NY = 12, 8


def nid(i, j):
    return 1 + i + j * (NX + 1)


TOP = nid(0, NY)


def _g(name, ele, gp):
    return list(ops.eleResponse(ele, "material", gp, name))


def _points():
    return [(e, gp) for e in range(1, NX * NY + 1) for gp in range(1, 5)]


def build(mode=(), flip="init", hold=True, nstep=60, q=120.0, scheme=1):
    """Gravity on stage 0, the flip, an optional hold; returns with the push pattern and its
    integrator set up (nothing pushed yet) and the settlement datum u0."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    for j in range(NY + 1):
        for i in range(NX + 1):
            ops.node(nid(i, j), float(i), float(j))
            ops.fix(nid(i, j), 1 if (i in (0, NX) or j == 0) else 0, 1 if j == 0 else 0)
    ops.nDMaterial("LadrunoSANISAND", 1, *P, scheme, 2, 1, 1e-7, 1e-7, "-maxSubsteps", 2000,
                   "-flipAlphaIn", flip, *mode)
    e = 0
    for j in range(NY):
        for i in range(NX):
            e += 1
            ops.element("quad", e, nid(i, j), nid(i + 1, j), nid(i + 1, j + 1), nid(i, j + 1),
                        1.0, "PlaneStrain", 1, 0.0, 1.7, 0.0, -17.0)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for i in range(NX + 1):
        ops.load(nid(i, NY), 0.0, -20.0 * (0.5 if i in (0, NX) else 1.0))
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormDispIncr", 1e-8, 50, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.1)
    ops.analysis("Static")
    ops.updateMaterialStage("-material", 1, "-stage", 0)
    assert ops.analyze(10) == 0, "gravity failed"
    ops.loadConst("-time", 0.0)
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    ops.test("NormDispIncr", 1e-4, 50, 0)
    if hold:
        assert ops.analyze(1) == 0, "the hold failed"
    u0 = ops.nodeDisp(TOP, 2)
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    for i in range(4):
        ops.load(nid(i, NY), 0.0, -q * (0.5 if i in (0, 3) else 1.0))
    ops.integrator("LoadControl", 1.0 / nstep)
    return u0


def step_with_retry():
    """One load step as a typical script runs it: analyze(1), and once more if it failed (in
    mode 2 the failure re-opened the safe step, so the retry runs on off's tangent). Returns
    (rc, retried)."""
    if ops.analyze(1) == 0:
        return 0, False
    return ops.analyze(1), True


def push(nstep):
    """Returns (steps completed, retries)."""
    done = retries = 0
    for _ in range(nstep):
        rc, retried = step_with_retry()
        retries += retried
        if rc != 0:
            break
        done += 1
    return done, retries


def run(mode, **kw):
    """Returns (steps completed, settlement in m, retries)."""
    nstep = kw.get("nstep", 60)
    u0 = build(mode, **kw)
    done, retries = push(nstep)
    return done, -(ops.nodeDisp(TOP, 2) - u0), retries


OFF, ON = ("-dualTangent", "off"), ("-dualTangent", "on")


TOL_SETTLEMENT = 0.10     # see the module note: off's own answer moves this much here


@pytest.mark.parametrize("flip,hold,nstep", [
    ("init", True, 60),
    ("init", True, 240),
    ("vanilla", True, 60),
    ("vanilla", True, 240),
], ids=["init_60", "init_240", "vanilla_60", "vanilla_240"])
def test_default_finishes_the_staged_strip(flip, hold, nstep):
    kw = dict(flip=flip, hold=hold, nstep=nstep)
    n_on, _, _ = run(ON, **kw)
    print(f"\n{flip} hold={hold} {nstep} steps: explicit on stops at step {n_on + 1}"
          if n_on < nstep else f"\n{flip} hold={hold} {nstep} steps: explicit on completes")
    n_off, s_off, r_off = run(OFF, **kw)
    assert n_off == nstep, f"`off` failed step {n_off + 1} twice"
    n_d, s_d, r_d = run((), **kw)
    rel = abs(s_d - s_off) / abs(s_off)
    print(f"settlement default {s_d * 1e3:.3f} mm ({r_d} retries), off {s_off * 1e3:.3f} mm "
          f"({r_off} retries): {rel:.2%}")
    assert n_d == nstep, f"the default failed step {n_d + 1} twice (its retry runs on off's tangent)"
    assert rel <= TOL_SETTLEMENT, f"the default's settlement is {rel:.2%} from off's (gate {TOL_SETTLEMENT:.0%})"
    st = [_g("dualTangentStats", e, gp) for e, gp in _points()]
    assert all(r[9] == 0.0 for r in st), "a point is still in its safe step at the end"
    assert all(r[8] > 0 for r in st), "a point never took its safe step"
    assert sum(r[1] for r in st) > 0, "the dual never ran after the safe step"


def test_default_without_a_hold():
    """No hold after the flip: the default's first push step is the safe one; with at most one
    retry per step both runs complete, and the settlement stays within the module's gate."""
    n_d, s_d, r_d = run((), hold=False)
    n_off, s_off, r_off = run(OFF, hold=False)
    print(f"\nno hold: default {s_d * 1e3:.3f} mm ({r_d} retries), off {s_off * 1e3:.3f} mm ({r_off} retries)")
    assert n_d == n_off == 60, (n_d, n_off)
    assert abs(s_d - s_off) <= TOL_SETTLEMENT * abs(s_off), (s_d, s_off)


def test_window_per_point():
    """The hold does not close it, a failed (cut) step does not, the first converged real step
    does -- at every point; and the hold runs on off's path at every point. Then the re-arm,
    on a failure FORCED (one Newton iteration at 1e-14) after the window closed: whether the
    dual's step 2 fails by itself depends on the platform (it did on Windows, not on Ubuntu;
    module note). In mode 2 a failed step re-opens the safe step at every point whose trial was
    real, so a plain retry runs on off's tangent, passes, and closes it again."""
    build(())
    st = [_g("dualTangentStats", e, gp) for e, gp in _points()]
    assert all(r[9] == 1.0 for r in st), "the stage-0 commits did not arm every point, or the hold closed one"
    assert all(r[1] == 0.0 for r in st), "a dual pass ran before the first real step"
    ops.test("NormDispIncr", 1e-14, 1, 0)                # one iteration: the step fails
    assert ops.analyze(1) != 0, "VACUOUS: the cut step converged"
    st = [_g("dualTangentStats", e, gp) for e, gp in _points()]
    assert all(r[9] == 1.0 for r in st), "a failed step closed the window"
    ops.test("NormDispIncr", 1e-4, 50, 0)
    assert ops.analyze(1) == 0, "the first real step failed under the default"
    st = [_g("dualTangentStats", e, gp) for e, gp in _points()]
    assert all(r[9] == 0.0 for r in st), "the first real step left a point armed"
    assert all(r[10] == 0.0 for r in st), "a re-arm was counted without a failed step after the window"
    ops.test("NormDispIncr", 1e-14, 1, 0)                # a FORCED failure of step 2
    assert ops.analyze(1) != 0, "VACUOUS: the forced one-iteration step converged"
    ops.test("NormDispIncr", 1e-4, 50, 0)
    st = [_g("dualTangentStats", e, gp) for e, gp in _points()]
    assert all(r[9] == 1.0 for r in st), "a failed real step did not re-open the safe step at every point"
    assert all(r[10] == 1.0 for r in st), "the re-arm was not counted once at every point"
    att = sum(r[1] for r in st)
    assert ops.analyze(1) == 0, "the retry on the safe tangent failed"
    st = [_g("dualTangentStats", e, gp) for e, gp in _points()]
    assert all(r[9] == 0.0 for r in st), "the retry's real commit left a point armed"
    assert sum(r[1] for r in st) == att, "a dual pass ran during the retry"
    assert all(r[10] == 1.0 for r in st)


def test_back_to_stage_0_rearms():
    build(())
    assert step_with_retry()[0] == 0 and step_with_retry()[0] == 0
    assert _g("dualTangentStats", 1, 1)[9] == 0.0
    ops.updateMaterialStage("-material", 1, "-stage", 0)
    assert _g("dualTangentStats", 1, 1)[9] == 0.0, "the stage switch alone armed"
    ops.integrator("LoadControl", 0.0)
    assert ops.analyze(1) == 0
    assert all(_g("dualTangentStats", e, gp)[9] == 1.0 for e, gp in _points()), \
        "a stage-0 commit did not re-arm"


_CUBE = {1: (0, 0, 0), 2: (1, 0, 0), 3: (1, 1, 0), 4: (0, 1, 0),
         5: (0, 0, 1), 6: (1, 0, 1), 7: (1, 1, 1), 8: (0, 1, 1)}


def _plastic_from_the_start(mode, fail_at=None):
    """A free-DOF cube on the PLASTIC stage from its first step, so no point ever commits on
    stage 0: the M1 harness cube (symmetry planes, all-round confining loads to 100 kPa in 20
    LoadControl steps from zero stress, then 15 steps of prescribed top u_z), NormUnbalance 1e-2
    (the harness's own tolerance) and Newton. Measured on the review binary (1bf9d213f): every
    step converges, 50 Newton iterations with the dual against 305 with `off`. `fail_at`: that
    push step is first tried with ONE Newton iteration at an impossible tolerance (it fails and
    is reverted), then run normally. Returns (per step (rc, iterations, top displacement hex),
    dualTangentStats of Gauss point 1, the failed step's rc)."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for n, (x, y, z) in _CUBE.items():
        ops.node(n, float(x), float(y), float(z))
        ops.fix(n, 1 if x == 0 else 0, 1 if y == 0 else 0, 1 if z == 0 else 0)
    ops.nDMaterial("LadrunoSANISAND", 1, *P, 1, 2, 1, 1e-7, 1e-7, *mode)
    ops.element("stdBrick", 1, 1, 2, 3, 4, 5, 6, 7, 8, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for n, (x, y, z) in _CUBE.items():
        ops.load(n, -25.0 if x == 1 else 0.0, -25.0 if y == 1 else 0.0, -25.0 if z == 1 else 0.0)
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormUnbalance", 1e-2, 100, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.05)
    ops.analysis("Static")
    ops.updateMaterialStage("-material", 1, "-stage", 1)     # plastic from the first step
    rows, failed = [], None
    for _ in range(20):
        rows.append((ops.analyze(1), ops.testIter(), float(ops.nodeDisp(7, 1)).hex()))
    ops.loadConst("-time", 0.0)
    uz0 = ops.nodeDisp(5, 3)
    ops.timeSeries("Path", 2, "-time", 0.0, 1.0e3, "-values", uz0, uz0 - 1.0e3)
    ops.pattern("Plain", 2, 2)
    for n in (5, 6, 7, 8):
        ops.sp(n, 3, 1.0)
    ops.integrator("LoadControl", 1.0e-4)
    for k in range(15):
        if k == fail_at:
            ops.test("NormUnbalance", 1e-14, 1, 0)
            failed = ops.analyze(1)
            ops.test("NormUnbalance", 1e-2, 100, 0)
        rows.append((ops.analyze(1), ops.testIter(), float(ops.nodeDisp(7, 1)).hex()))
    return rows, _g("dualTangentStats", 1, 1), failed


def test_no_stage_0_commit_runs_as_on_while_no_step_fails():
    """The contract: a default point that never commits on stage 0 never arms, so mode 2 is
    mode 1, bit for bit, AS LONG AS NO STEP FAILS (after a failed step mode 2 re-arms, by
    design, as at any point: the next test). The first version of this test flipped a footing to
    stage 1 before gravity: every step returned -3 in both modes, so it compared two identical
    failures (review of the WP-278 build at 58ad6ee9a). Hence the guard on every step."""
    d, sd, _ = _plastic_from_the_start(())
    o, so, _ = _plastic_from_the_start(ON)
    f, _, _ = _plastic_from_the_start(OFF)
    for name, rows in (("default", d), ("on", o), ("off", f)):
        assert all(r[0] == 0 for r in rows), f"VACUOUS: a step failed under {name}: {rows}"
    assert d != f, "VACUOUS: on this deck the tangent does not change the Newton path"
    assert d == o, "a default point with no stage-0 commit did not run as `on`"
    assert sd == so and sd[8] == 0.0 and sd[9] == 0.0 and sd[10] == 0.0, (sd, so)


def test_no_stage_0_commit_a_failed_step_re_arms_mode_2_only():
    """The same deck with one deliberately failed push step (one Newton iteration): mode 2
    re-arms the point and runs the retry on off's tangent; mode 1 does not re-arm."""
    d, sd, fd = _plastic_from_the_start((), fail_at=3)
    o, so, fo = _plastic_from_the_start(ON, fail_at=3)
    assert fd != 0 and fo != 0, f"VACUOUS: the one-iteration step converged ({fd}, {fo})"
    for name, rows in (("default", d), ("on", o)):
        assert all(r[0] == 0 for r in rows), f"a regular step failed under {name}: {rows}"
    assert sd[10] == 1.0 and sd[8] > 0 and sd[9] == 0.0, f"mode 2: no re-arm, no safe retry, or left open: {sd}"
    assert so[10] == 0.0 and so[8] == 0.0, f"mode 1 re-armed: {so}"
    assert d[:23] == o[:23], "before the failed step mode 2 and mode 1 differ"
    assert d[23:] != o[23:], "VACUOUS: the safe retry changed nothing"


@pytest.mark.parametrize("ps", [True, False], ids=["plane_strain", "3d"])
def test_save_restore_mid_window(ps, tmp_path):
    """A default point saved inside its window (after the flip and the hold) restores armed,
    plane strain and 3D (NIT-6)."""
    if ps:
        build(())
    else:
        import test_ladruno_sanisand as sani
        sani._build("LadrunoSANISAND", 1, ())
        sani._elastic_leg(1)
        ops.updateMaterialStage("-material", 1, "-stage", 1)
    pts = _points() if ps else [(1, gp) for gp in range(1, 9)]
    assert all(_g("dualTangentStats", e, gp)[9] == 1.0 for e, gp in pts)
    db = str(tmp_path / "mid")
    try:
        ops.database("File", db)
    except Exception as exc:  # noqa: BLE001
        pytest.skip(f"database() unsupported in this build: {exc}")
    ops.save(1)
    if ps:
        build(OFF)                                           # an OFF skeleton
    else:
        sani._build("LadrunoSANISAND", 1, ("-dualTangent", "off"))
    assert all(_g("tangentMode", e, gp) == [0.0, 0.0] for e, gp in pts[:4])
    ops.database("File", db)
    ops.restore(1)
    for e, gp in pts:
        assert _g("tangentMode", e, gp) == [1.0, 2.0], (e, gp)
        assert _g("dualTangentStats", e, gp)[9] == 1.0, f"point {(e, gp)} lost its window on restore"
    ops.wipe()


# =============================================================================
#  The re-arm happens only on a revert that undoes a FAILED analysis step
# =============================================================================
def _column_stats(eles):
    return [_g("dualTangentStats", e, gp) for e in eles for gp in range(1, 5)]


def test_staggered_driver_reverts_do_not_re_arm():
    """Review of #1216, MAJOR-A (the reviewer's probe, rebuilt here): LadrunoStaggeredDriver
    reverts at the top of every fixed-stress iteration and before its final resolve, by design.
    Before the failed-step flag those reverts re-opened the safe step on every step (24 re-arms
    per step on this column, ~93 % of the updates on mCep_Consistent, no failure at all). Now:
    no re-arm, the safe step only in staggered step 1, the dual afterwards."""
    nely, L = 6, 6.0
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    nidc = {}
    k = 1
    for j in range(nely + 1):
        for i in range(2):
            ops.node(k, float(i), L * j / nely)
            nidc[(i, j)] = k
            k += 1
    ops.nDMaterial("LadrunoSANISAND", 1, *P, 1, 2, 1, 1e-7, 1e-7, "-maxSubsteps", 2000)
    eles = []
    for j in range(nely):
        ops.element("quad", j + 1, nidc[(0, j)], nidc[(1, j)], nidc[(1, j + 1)], nidc[(0, j + 1)],
                    1.0, "PlaneStrain", 1, 0.0, 1.7, 0.0, -17.0)
        eles.append(j + 1)
    for j in range(nely + 1):
        for i in range(2):
            ops.fix(nidc[(i, j)], 1, 1 if j == 0 else 0)
    top = [nidc[(0, nely)], nidc[(1, nely)]]
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for n in top:
        ops.load(n, 0.0, -20.0)
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormDispIncr", 1e-8, 50, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.1)
    ops.analysis("Static")
    ops.updateMaterialStage("-material", 1, "-stage", 0)
    assert ops.analyze(10) == 0
    ops.loadConst("-time", 0.0)
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    if not hasattr(ops, "LadrunoStaggeredAnalyze"):
        pytest.skip("this build has no LadrunoStaggeredAnalyze")
    ops.pattern("LadrunoPorousOverlay", 77, "-region", *eles, "-Kf", 2.2e4, "-rhoF", 1.0,
                "-perm", 1e-4, 1e-4, "-poro", 0.4, "-moduli", 5e4, 0.3, "-drained", *top)
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    for n in top:
        ops.load(n, 0.0, -50.0)
    ops.wipeAnalysis()
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormDispIncr", 1e-6, 50, 0)
    ops.algorithm("Newton")
    ops.integrator("Newmark", 0.6, 0.3025)
    ops.analysis("Transient")
    after1 = None
    for s in range(10):
        rc = ops.LadrunoStaggeredAnalyze(1, 0.01, "-tol", 1e-4, "-maxIter", 60)
        assert rc == 0, f"VACUOUS: staggered step {s + 1} failed (rc {rc}); the deck must run every step"
        if s == 0:
            after1 = _column_stats(eles)
    end = _column_stats(eles)
    assert all(r[10] == 0.0 for r in end), "a by-design revert of the staggered driver re-armed a point"
    assert all(r[9] == 0.0 for r in after1), "the safe step did not close in staggered step 1"
    assert all(a[8] > 0 for a in after1), "a point did not take its safe step in staggered step 1"
    assert all(b[8] == a[8] for a, b in zip(after1, end)), "safe-step updates after staggered step 1"
    assert sum(b[1] for b in end) > sum(a[1] for a in after1), "the dual did not run after step 1"


def test_transient_failed_step_re_arms():
    """DirectIntegrationAnalysis: the footing, then Newmark steps. The first real step is the
    safe one and closes it; a step forced to fail (one Newton iteration) re-opens it at every
    point (slot 10 = 1), and the plain retry passes on the safe tangent and closes it again."""
    build(())
    ops.wipeAnalysis()
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormDispIncr", 1e-4, 50, 0)
    ops.algorithm("Newton")
    ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis("Transient")
    dt = 1.0 / 60
    assert ops.analyze(1, dt) == 0, "the first (safe) transient step failed"
    st = [_g("dualTangentStats", e, gp) for e, gp in _points()]
    assert all(r[9] == 0.0 for r in st) and all(r[10] == 0.0 for r in st), "the safe step did not close"
    ops.test("NormDispIncr", 1e-14, 1, 0)
    assert ops.analyze(1, dt) != 0, "VACUOUS: the one-iteration transient step converged"
    st = [_g("dualTangentStats", e, gp) for e, gp in _points()]
    assert all(r[9] == 1.0 for r in st), "a failed transient step did not re-open the safe step at every point"
    assert all(r[10] == 1.0 for r in st), "the transient re-arm was not counted once at every point"
    att = sum(r[1] for r in st)
    ops.test("NormDispIncr", 1e-4, 50, 0)
    assert ops.analyze(1, dt) == 0, "the transient retry on the safe tangent failed"
    st = [_g("dualTangentStats", e, gp) for e, gp in _points()]
    assert all(r[9] == 0.0 for r in st), "the transient retry left a point armed"
    assert sum(r[1] for r in st) == att, "a dual pass ran during the transient retry"
