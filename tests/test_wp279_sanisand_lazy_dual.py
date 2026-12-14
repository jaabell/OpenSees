"""WP-279 (dual-number program #1174): LadrunoSANISAND's lazy dual tangent.

WP-278 review MAJOR-2: the dual pass ran inside EVERY integrate(), i.e. every setTrialStrain,
whether anyone read the tangent or not (measured wall cost against `-dualTangent off`: 1.4-1.6x
explicit-on, 1.44x MPM mode F, 3.3x ModifiedNewton -initial, 4.2x Linear, 1.35x the replay
command). WP-279 computes it only when read:

  * an update after which the tangent was READ (full Newton) runs the Dual<6> pass as before
    ("eager": one pass, no double pass);
  * any other update runs the double kernel and RECORDS its inputs (DualRecord); the first read
    (getTangent under TanType 2, the `dualTangent` response) replays the update in Dual<6> from
    the record, into scratch, and accepts the same D through the same cap.

The tangent handed out must be the same bits under every strategy, so Newton runs are bit for
bit the merged engine's. The strategy is a DIAGNOSTIC switch (setParameter `dualTangentStrategy`
0 adaptive, 1 eager, 2 lazy = the default since WP-280); `dualTangentStats` grew 11 -> 18 slots:
  11 eager passes, 12 replays (lazy computations), 13 wanted updates never read (never
  computed), 14 replay value mismatches (must be 0), 15 eager passes nobody read, 16 owed now,
  17 strategy.

Gates here (the orchestrator runs them on the built engine):
  * bit identity of eager / lazy / adaptive: the WP-127 zero-free-DOF cube (IntScheme 1 and 2,
    default and explicit on; tangent, stress, state and substep census per step), the M1
    harness Newton decks (cube_mono, cube_cyc, footing: iterations and load curves), and the
    WP-278 staged strip (which fails and retries steps: a retry reads the FAILED trial's
    tangent before its first update, so the record must survive the revert);
  * savings: ModifiedNewton -initial, an explicit run (CentralDifference) and Linear -factorOnce
    compute no dual (or only for the reads they make) under the default, with wall times printed
    against `off` and eager; the replay command's wall time against `off`;
  * slot 14 (replay mismatches) is 0 everywhere.
The per-point logic (commit, revert, a read after a new update, the replay touching no state)
is gated without a binary by tests/test_wp279_sanisand_lazy_dual_cpp.py.
"""
import contextlib
import time

import pytest

from _testbed import ops
from _testbed import sanisand_newton_count as snc
import wp127_sanisand_byteid as b127
import test_wp278_sanisand_safe_step as strip

pytestmark = [pytest.mark.zone_a]

STRATEGIES = {"adaptive": 0, "eager": 1, "lazy": 2}
S_ON, S_WANTED, S_EAGER, S_REPLAY, S_NEVER, S_MISMATCH, S_UNREAD, S_OWED, S_STRATEGY = \
    0, 1, 11, 12, 13, 14, 15, 16, 17
NSTATS = 18


def _g(name, ele=1, gp=1):
    return list(ops.eleResponse(ele, "material", gp, name))


def _hex(v):
    return [float(x).hex() for x in v]


@pytest.fixture(autouse=True)
def _no_strategy_override(monkeypatch):
    # WP-280: "default" below means the construction default; an inherited
    # LADRUNO_SANISAND_DUAL_STRATEGY would move it
    monkeypatch.delenv("LADRUNO_SANISAND_DUAL_STRATEGY", raising=False)


def set_strategy(code, last_ele=10 ** 6):
    ops.setParameter("-val", float(code), "-eleRange", 1, last_ele, "dualTangentStrategy")


def _stats_all(points):
    return [_g("dualTangentStats", e, gp) for e, gp in points]


def _sum(stats, k):
    return sum(r[k] for r in stats)


def _no_mismatch(stats, what):
    assert all(len(r) == NSTATS for r in stats), f"{what}: dualTangentStats is not {NSTATS} slots"
    assert _sum(stats, S_MISMATCH) == 0.0, f"{what}: a replay missed the double pass's bits"


def _landed(stats, code, what):
    """Slot 17 at EVERY point reads the strategy the test asked for (else a leg compares a
    strategy with itself and proves nothing)."""
    assert all(r[S_STRATEGY] == float(code) for r in stats), \
        f"{what}: the strategy {code} did not land at every point: {sorted({r[S_STRATEGY] for r in stats})}"


def _strategy_census(name, stats, what, full_newton):
    """What each leg must show it did. Lazy: no eager pass, and replays (the deck reads tangents).
    Eager: no replay. Adaptive under FULL Newton: it runs eagerly (every update follows a read),
    so the adaptive == eager comparison says nothing about the replay -- the lazy leg does."""
    _landed(stats, STRATEGIES[name], what)
    _no_mismatch(stats, what)
    if name == "lazy":
        assert _sum(stats, S_EAGER) == 0.0, f"{what}: an eager pass ran under lazy"
        assert _sum(stats, S_REPLAY) > 0.0, f"VACUOUS: {what}: the lazy leg never replayed"
    elif name == "eager":
        assert _sum(stats, S_REPLAY) == 0.0, f"{what}: a replay ran under eager"
    elif full_newton:
        assert _sum(stats, S_EAGER) > 0.0, f"{what}: adaptive under full Newton ran no eager pass"


def _all_points(ngp):
    return [(e, gp) for e in ops.getEleTags() for gp in range(1, ngp + 1)]


# =============================================================================
#  1. bit identity on the WP-127 cube (every read is a `tangent` response)
# =============================================================================
def _cube_rows(positionals, extra, code):
    incs = b127._iso_dev(40, 5.0e-3, 0.5)[:20] + [(2.5e-3 / 40, -5.0e-3 / 40)] * 10
    b127._build_3d("LadrunoSANISAND", b127._PARAMS, tuple(positionals) + tuple(extra), 10,
                   3.0e-6, incs)
    set_strategy(code)
    assert _g("dualTangentStats")[S_STRATEGY] == float(code), "the strategy switch did not land"
    rows = []
    ops.updateMaterialStage("-material", 1, "-stage", 0)
    for _ in range(10):
        rows.append([ops.analyze(1)] + _hex(_g("tangent")) + _hex(_g("stress")))
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    for _ in range(len(incs)):
        rc = ops.analyze(1)
        rows.append([rc] + _hex(_g("tangent")) + _hex(_g("dualTangent")) + _hex(_g("stress"))
                    + _hex(_g("state")) + _hex(_g("substepStats")))
    return rows, _stats_all([(1, gp) for gp in range(1, 9)])


@pytest.mark.parametrize("positionals", [(), (2, 2, 1, 1e-7, 1e-7)], ids=["intscheme1", "intscheme2"])
@pytest.mark.parametrize("extra", [(), ("-dualTangent", "on")], ids=["default", "on"])
def test_strategies_hand_out_the_same_bits_on_the_cube(positionals, extra):
    runs = {name: _cube_rows(positionals, extra, code) for name, code in STRATEGIES.items()}
    ref, st_ref = runs["eager"]
    assert all(r[0] == 0 for r in ref), "VACUOUS: a step failed"
    for name, (rows, st) in runs.items():
        # full Newton plus a `tangent` response every step: adaptive runs eagerly here
        _strategy_census(name, st, f"cube/{name}", full_newton=True)
        assert len(rows) == len(ref)
        for k, (a, b) in enumerate(zip(rows, ref)):
            assert a == b, f"{name}: step {k} differs from eager"
    assert _sum(runs["lazy"][1], S_EAGER) == 0.0 and _sum(runs["lazy"][1], S_REPLAY) > 0.0, \
        "VACUOUS: the lazy run never replayed"
    assert _sum(st_ref, S_REPLAY) == 0.0 and _sum(st_ref, S_EAGER) > 0.0
    # slot 1 (the merged engine's `attempts`) is the same count under every strategy
    assert len({_sum(st, S_WANTED) for _, st in runs.values()}) == 1


def _ps_rows(code):
    """The WP-272 plane-strain deck (test_ladruno_sanisand_dual_tangent._rows_ps, cyclic)."""
    e = 2.0e-3
    incs = [(-e / 10, e / 10)] * 10 + [(e / 10, -e / 10)] * 20 + [(-e / 10, e / 10)] * 20
    b127._build_ps(b127._CAMPAIGN, (1, 2, 1, 1.0e-7, 1.0e-7, "-Presidual", 0.0, "-Pmin", 0.0101),
                   10, 3.0e-6, incs)
    set_strategy(code)
    rows = []
    ops.updateMaterialStage("-material", 1, "-stage", 0)
    for _ in range(10):
        rows.append([ops.analyze(1)] + _hex(_g("stress")))
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    for _ in range(len(incs)):
        rc = ops.analyze(1)
        rows.append([rc] + _hex(_g("tangent")) + _hex(_g("stress")) + _hex(_g("state"))
                    + _hex(_g("substepStats")))
    return rows, _stats_all([(1, gp) for gp in range(1, 5)])


def test_strategies_hand_out_the_same_bits_in_plane_strain():
    runs = {name: _ps_rows(code) for name, code in STRATEGIES.items()}
    ref = runs["eager"][0]
    assert all(r[0] == 0 for r in ref), "VACUOUS: a step failed"
    for name, (rows, st) in runs.items():
        # full Newton (and a `tangent` response every step): adaptive runs eagerly here
        _strategy_census(name, st, f"plane strain/{name}", full_newton=True)
        assert rows == ref, f"plane strain/{name}: a step differs from eager"


# =============================================================================
#  2. bit identity on the M1 Newton decks (iterations and load curves)
# =============================================================================
@contextlib.contextmanager
def _snc_strategy(code):
    orig = snc._solver

    def solver(o, *a):
        set_strategy(code)
        orig(o, *a)
    snc._solver = solver
    try:
        yield
    finally:
        snc._solver = orig


@pytest.mark.parametrize("case", ["cube_mono", "cube_cyc", "footing"])
def test_strategies_run_newton_bit_for_bit(case, monkeypatch):
    if case == "footing":   # the first 15 of its 50 steps (the full deck takes ~30 s a run)
        monkeypatch.setitem(snc.CASES["footing"], "protocol", [(75.0, 15)])
    out = {}
    ngp = 8 if snc.CASES[case]["kind"] == "cube" else 4      # stdBrick / quad
    for name, code in STRATEGIES.items():
        with _snc_strategy(code):
            out[name] = snc.run_one(ops, case, "default", None, 60, "Newton")
        # every element and Gauss point (review: not element 1 / point 1 only). Full Newton:
        # adaptive runs eagerly here (a failed step's fallback algorithms aside), so the
        # adaptive == eager leg is no evidence about the replay; the lazy leg is.
        _strategy_census(name, _stats_all(_all_points(ngp)), f"{case}/{name}", full_newton=True)
    ref = out["eager"]
    assert ref["stopped"] is None and ref["steps"] > 0, f"VACUOUS: {case} stopped: {ref['stopped']}"
    for name, r in out.items():
        assert r["iters"] == ref["iters"], f"{case}/{name}: Newton iterations differ from eager"
        assert r["failed"] == ref["failed"] and r["stopped"] == ref["stopped"]
        assert [tuple(float(x).hex() for x in p) for p in r["curve"]] == \
               [tuple(float(x).hex() for x in p) for p in ref["curve"]], f"{case}/{name}: the curve moved"
    print(f"\n{case}: {ref['steps']} steps, {ref['total']} iterations; wall "
          + ", ".join(f"{n} {r['wall_s']:.2f} s" for n, r in out.items()))


# =============================================================================
#  3. bit identity on the WP-278 staged strip (failed steps, retries: reads after a revert)
# =============================================================================
@pytest.mark.parametrize("flip", ["init", "vanilla"])
def test_strategies_run_the_staged_strip_bit_for_bit(flip):
    nstep = 60
    out = {}
    for name, code in STRATEGIES.items():
        u0 = strip.build((), flip=flip, hold=True, nstep=nstep)
        set_strategy(code)
        rows, retries = [], 0
        for _ in range(nstep):
            rc, retried = strip.step_with_retry()
            retries += retried
            rows.append((rc, retried, ops.testIter(), float(ops.nodeDisp(strip.TOP, 2) - u0).hex()))
            if rc != 0:
                break
        st = _stats_all(strip._points())
        # full Newton (retries included): adaptive runs eagerly here
        _strategy_census(name, st, f"strip {flip}/{name}", full_newton=True)
        out[name] = (rows, retries, st)
    ref = out["eager"]
    for name, (rows, retries, _) in out.items():
        assert rows == ref[0], f"strip {flip}/{name}: a step differs from eager"
    print(f"\nstrip {flip}: {len(ref[0])} steps, {ref[1]} retries; replays "
          f"lazy {_sum(out['lazy'][2], S_REPLAY):.0f}, adaptive {_sum(out['adaptive'][2], S_REPLAY):.0f}; "
          f"eager passes adaptive {_sum(out['adaptive'][2], S_EAGER):.0f} vs eager {_sum(ref[2], S_EAGER):.0f}")


# =============================================================================
#  3b. a parameter changed BETWEEN an update and the tangent read
# =============================================================================
def _set_g0(v):
    # ManzariDafalias id 6 (`ShearModulus` / `refShearModulus`: m_G0), the element route: Brick
    # forwards the args to every point, and the base wants the material tag in argv[1]. The tag goes
    # as a STRING: the element args are read with OPS_GetString, which answers an int with the
    # placeholder "Invalid String Input!", so atoi() never sees the tag and the command fails.
    ops.setParameter("-val", float(v), "-ele", 1, "ShearModulus", "1")


def _g0_rows(code, when):
    """The WP-127 cube, IntScheme 1, the default mode, strategy `code`; five plastic steps. G0
    (it feeds the kernel's Params: the hardening b0 = G0 h0 (1 - ch e) / sqrt(p/P_atm)) is scaled
    by 1.5 either AFTER step 4 (its updates and its commit are done; no tangent read since),
    BEFORE step 4, or never. Returns step 4's tangent read right after the change, the GP-1
    census around that read, and step 5's tangent and stress."""
    incs = b127._iso_dev(40, 5.0e-3, 0.5)[:6]
    b127._build_3d("LadrunoSANISAND", b127._PARAMS, (), 10, 3.0e-6, incs)
    set_strategy(code)
    ops.updateMaterialStage("-material", 1, "-stage", 0)
    for _ in range(10):
        assert ops.analyze(1) == 0
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    g0 = b127._PARAMS[0]
    out = {}
    for k in range(1, 6):
        if k == 4 and when == "before":
            _set_g0(1.5 * g0)
        assert ops.analyze(1) == 0, (code, when, k)
        if k == 4:
            if when == "after":
                _set_g0(1.5 * g0)
            st0 = _g("dualTangentStats")
            out["read4"] = _hex(_g("tangent"))
            out["census4"] = (st0, _g("dualTangentStats"))
    out["tan5"] = _hex(_g("tangent"))
    out["sig5"] = _hex(_g("stress"))
    return out


def test_parameter_change_between_update_and_read():
    """What the code does, and what eager always did: the tangent handed out belongs to the
    UPDATE, so a parameter changed after the update and before the read does not reach it (the
    replay uses the record's Params, the ones the update ran with); it reaches the next update.
    Lazy must therefore equal eager -- and equal a run where nothing changed -- at that read,
    with the read really being a replay."""
    eager = _g0_rows(STRATEGIES["eager"], "after")
    lazy = _g0_rows(STRATEGIES["lazy"], "after")
    never = _g0_rows(STRATEGIES["eager"], "never")
    before = _g0_rows(STRATEGIES["eager"], "before")
    st0, st1 = lazy["census4"]
    assert st0[S_STRATEGY] == 2.0 and st0[S_OWED] == 1.0, f"the lazy read owed nothing: {st0}"
    assert st1[S_REPLAY] == st0[S_REPLAY] + 1.0 and st1[S_EAGER] == 0.0, \
        f"the read after the change was not a replay: {st0} -> {st1}"
    assert st1[S_MISMATCH] == 0.0, st1
    assert lazy["read4"] == eager["read4"], "the lazy tangent took the parameter set after its update"
    assert eager["read4"] == never["read4"], "the eager tangent moved with a parameter set after its update"
    assert before["read4"] != never["read4"], \
        "VACUOUS: G0 at the update does not move this step's tangent"
    assert lazy["tan5"] == eager["tan5"] and lazy["sig5"] == eager["sig5"], "step 5 differs"
    assert eager["sig5"] != never["sig5"] or eager["tan5"] != never["tan5"], \
        "VACUOUS: the G0 change never reached the material"


# =============================================================================
#  4. savings: where nothing (or little) reads the tangent, nothing is computed
# =============================================================================
def _free_cube(extra=(), confine=True):
    """The M1 cube: confinement by loads on stage 0, the flip, then the top u_z prescribed by
    sp through a Path series; returns uz0. The analysis is left to the caller."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for n, (x, y, z) in snc._CUBE.items():
        ops.node(n, float(x), float(y), float(z))
        ops.fix(n, 1 if x == 0 else 0, 1 if y == 0 else 0, 1 if z == 0 else 0)
    ops.nDMaterial("LadrunoSANISAND", 1, *snc.PARAMS, 1, 2, 1, 1e-7, 1e-7, *extra)
    ops.element("stdBrick", 1, 1, 2, 3, 4, 5, 6, 7, 8, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for n, (x, y, z) in snc._CUBE.items():
        ops.load(n, -25.0 if x == 1 else 0.0, -25.0 if y == 1 else 0.0, -25.0 if z == 1 else 0.0)
    snc._solver(ops, 1.0e-2, 100, "Newton")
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
    return uz0


def _push_static(algorithm, nstep=40, du=2.0e-4):
    ops.test("NormUnbalance", 1.0e-2, 500, 0)     # -initial converges slowly; Linear ignores it
    ops.algorithm(*algorithm)
    ops.integrator("LoadControl", du)
    rcs = [ops.analyze(1) for _ in range(nstep)]
    return rcs


def _push_explicit(nstep=400, dt=2.0e-5):
    ops.wipeAnalysis()
    ops.constraints("Transformation")             # the top's sp is non-homogeneous
    ops.numberer("RCM")
    ops.system("FullGeneral")
    ops.algorithm("Linear")
    ops.integrator("CentralDifference")
    ops.analysis("Transient")
    ops.setTime(0.0)
    return [ops.analyze(1, dt) for _ in range(nstep)]


_SAVINGS = {
    "ModifiedNewton_initial": lambda: _push_static(("ModifiedNewton", "-initial")),
    "Linear_factorOnce": lambda: _push_static(("Linear", "-factorOnce")),
    "explicit": _push_explicit,
}


def _savings_run(case, extra, code):
    _free_cube(extra)
    if code is not None:
        set_strategy(code)
    t0 = time.perf_counter()
    rcs = _SAVINGS[case]()
    wall = time.perf_counter() - t0
    pts = [(1, gp) for gp in range(1, 9)]
    state = [_hex(_g("stress", 1, gp)) + _hex(_g("state", 1, gp)) for _, gp in pts]
    return rcs, state, _stats_all(pts), wall


@pytest.mark.parametrize("case", sorted(_SAVINGS))
def test_lazy_computes_only_what_is_read(case):
    off = _savings_run(case, ("-dualTangent", "off"), None)
    eager = _savings_run(case, (), STRATEGIES["eager"])
    dflt = _savings_run(case, (), None)                 # the default strategy (lazy, WP-280)
    lazy = _savings_run(case, (), STRATEGIES["lazy"])
    adapt = _savings_run(case, (), STRATEGIES["adaptive"])
    assert all(rc == 0 for rc in eager[0]), f"VACUOUS: {case} failed a step: {eager[0]}"
    for name, run in (("default", dflt), ("lazy", lazy), ("adaptive", adapt)):
        assert run[0] == eager[0] and run[1] == eager[1], f"{case}/{name}: the state moved"
        _no_mismatch(run[2], f"{case}/{name}")
    assert dflt[2][0][S_STRATEGY] == 2.0, "WP-280: lazy is the construction default"
    assert adapt[2][0][S_STRATEGY] == 0.0
    wanted = _sum(eager[2], S_WANTED)
    assert wanted > 0, f"VACUOUS: {case} ran no plastic update with the dual wanted"
    assert _sum(eager[2], S_EAGER) == wanted, "eager: one Dual<6> pass per wanted update"
    computed = {n: _sum(r[2], S_EAGER) + _sum(r[2], S_REPLAY) for n, r in
                (("eager", eager), ("default", dflt), ("lazy", lazy), ("adaptive", adapt))}
    if case == "Linear_factorOnce":
        # one tangent read, when the first step factors: at most one dual per point
        assert max(computed["default"], computed["lazy"], computed["adaptive"]) <= 8, computed
    else:
        assert computed["default"] == 0 and computed["lazy"] == 0 and computed["adaptive"] == 0, \
            computed
        assert _sum(dflt[2], S_NEVER) > 0, "the default's records were never retired as unread"
    print(f"\n{case}: wanted {wanted:.0f} duals, computed {computed}; wall off {off[3]:.3f} s, "
          f"eager {eager[3]:.3f} s, default {dflt[3]:.3f} s ({dflt[3] / off[3]:.2f}x off; "
          f"eager {eager[3] / off[3]:.2f}x off), lazy {lazy[3]:.3f} s")


def test_replay_command_costs_what_off_costs():
    """ladrunoSANISANDReplay integrates a private getCopy(type) of the PROTOTYPE once per call and
    never reads its tangent: under the default (lazy since WP-280; adaptive acts the same here,
    nothing is read) that fresh copy runs the double kernel
    and owes a dual that nobody computes. The command deletes the copy, so WP-279 appends the
    copy's dual census to its output (tag 279: eager passes, replays, owed). Gated: under the
    default no eager pass and no replay ran and the dual IS owed (so it was wanted: not
    vacuous); under `off` nothing is owed; and the two replay the SAME input state to the same
    bits, census and trace included. The wall time against `off` is printed, not gated
    (WP-278 measured 1.35x before WP-279).

    The input state is built ONCE, on an `off` free cube. On a free-DOF deck the tangent moves
    the converged path (the WP-278 free-cube pins), so states taken from a Newton run in each
    mode differ (the first version of this test did that, and failed)."""
    import sys
    import os
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                    "Ladruno_scripts"))
    import sanisand_replay as sr
    _free_cube(("-dualTangent", "off"))
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 2.0e-4)
    assert ops.analyze(5) == 0
    sig, alpha, ain, z = _g("stress"), _g("alpha"), _g("alpha_in"), _g("fabric")
    e = _g("state")[24]
    de = [-1.0e-4, -1.0e-4, 4.0e-4, 0.0, 0.0, 0.0]

    def digest(r):
        return ([r["rc"]] + _hex(r["sigma"]) + _hex(r["alpha"]) + _hex(r["alpha_in"]) + _hex(r["z"])
                + _hex([r["e"]]) + _hex(list(r["stats"].values()))
                + [(x["code"], float(x["T"]).hex(), float(x["dT"]).hex()) for x in r["trace"]])

    walls, outs, duals = {}, {}, {}
    for name, extra in (("off", ("-dualTangent", "off")), ("default", ())):
        # only the prototype (tag 1) matters: the command copies it and loads the state above
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 3)
        ops.nDMaterial("LadrunoSANISAND", 1, *snc.PARAMS, 1, 2, 1, 1e-7, 1e-7, *extra)
        t0 = time.perf_counter()
        res = [sr.replay(ops, 1, sig, alpha, ain, z, e, de, "tensionPositive") for _ in range(200)]
        walls[name] = time.perf_counter() - t0
        outs[name] = [digest(r) for r in res]
        duals[name] = [r["dual"] for r in res]
    assert all(d is not None for ds in duals.values() for d in ds), "no WP-279 tail in the output"
    assert all(d["eager"] == 0.0 and d["replays"] == 0.0 for ds in duals.values() for d in ds), \
        f"a dual was computed during a replay: {duals['default'][0]}, {duals['off'][0]}"
    assert all(d["owed"] == 1.0 for d in duals["default"]), \
        f"VACUOUS: the default's replay owed no dual (was it wanted?): {duals['default'][0]}"
    assert all(d["owed"] == 0.0 for d in duals["off"]), duals["off"][0]
    assert all(r[0] == 0 for r in outs["off"]), "VACUOUS: a replay was refused"
    assert all(r == outs["off"][0] for r in outs["off"]), "the replay is not repeatable"
    assert outs["default"] == outs["off"], "the replay's output moved with the tangent mode"
    print(f"\nreplay x200: off {walls['off']:.3f} s, default {walls['default']:.3f} s "
          f"({walls['default'] / walls['off']:.2f}x)")
