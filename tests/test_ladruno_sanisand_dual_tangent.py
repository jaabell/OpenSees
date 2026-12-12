"""WP-272 (D-SAN, #1174): LadrunoSANISAND -dualTangent, binary-level gates.

The C++ gates (test_ladruno_sanisand_kernel_cpp.py) prove the extracted kernel
and its glue bit-identical to vanilla ManzariDafalias and the Dual<6> tangent
equal to a finite difference of the executed map. These run the ENGINE:

  * `-dualTangent off` unchanged: the WP-127/129/130 byte-identity baselines
    (test_ladruno_sanisand_replay_counters.py, test_ladruno_sanisand_sasme.py,
    test_ladruno_sanisand_cppm_newton.py) pin LadrunoSANISAND IntScheme 1 and 2
    to the pre-WP binary, run with `-dualTangent off` where the dual could act
    (WP-278 made `on` the parser default there; test_wp278_sanisand_dual_default.py);
  * STATE identical with the flag: -dualTangent on runs the update in Dual<6>,
    whose value path must leave every committed stress / strain / state slot and
    the substep census bit-identical to the `-dualTangent off` run (3D cube and
    plane-strain quad, cyclic, with a reversal);
  * the TANGENT the element gets (eleResponse 'tangent' = getTangent) is the
    `dualTangent` response, and equals a one-sided, direction-safe finite
    difference of the engine's own map (ladrunoSANISANDReplay from the committed
    state; per column the sign whose replay keeps alpha_in, the path and the
    substep outcome record) -- while the TanType-2 chain (`consistentTangent`)
    is O(1) off it (break-the-gate, and the measured defect: quirk
    WP-272-tantype2-chain-reset-by-drift-correction);
  * IntScheme 2: the implicit-function tangent at the CPPM root equals the FD of the
    replayed return at a tight local TolR (1e-12);
  * the parser refuses -dualTangent where it cannot act.
"""
import math
import os
import sys

import pytest

from _testbed import ops
import test_ladruno_sanisand as sani
import wp127_sanisand_byteid as b127

pytestmark = [pytest.mark.zone_a]

_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(_HERE), "Ladruno_scripts"))

OPTS = (1, 2, 1, 1e-7, 1e-7)          # IntScheme 1, TanType 2
DUAL = ("-dualTangent", "on")
OFF = ("-dualTangent", "off")         # WP-278: the parser default is now on


def _snap():
    g = lambda name: [float(x).hex() for x in ops.eleResponse(1, "material", 1, name)]
    return g("stress") + g("strain") + g("state") + g("substepStats")


def _rows3d(incs, extra):
    b127._build_3d("LadrunoSANISAND", b127._PARAMS, OPTS + tuple(extra), 10, 3.0e-6, incs)
    rows = []
    ops.updateMaterialStage("-material", 1, "-stage", 0)
    for _ in range(10):
        rows.append([ops.analyze(1)] + _snap())
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    for _ in range(len(incs)):
        rows.append([ops.analyze(1)] + _snap())
    return rows


def _rows_ps(incs, extra):
    b127._build_ps(b127._CAMPAIGN, (1, 2, 1, 1.0e-7, 1.0e-7, "-Presidual", 0.0, "-Pmin", 0.0101)
                   + tuple(extra), 10, 3.0e-6, incs)
    rows = []
    ops.updateMaterialStage("-material", 1, "-stage", 0)
    for _ in range(10):
        rows.append([ops.analyze(1)] + _snap())
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    for _ in range(len(incs)):
        rows.append([ops.analyze(1)] + _snap())
    return rows


def _cyc(e=2.0e-3):
    return ([(-e / 10, e / 10)] * 10 + [(e / 10, -e / 10)] * 20 + [(-e / 10, e / 10)] * 20)


@pytest.mark.parametrize("which", ["3d_mono", "3d_cyc", "ps_cyc"])
def test_dual_pass_leaves_the_state_bit_identical(which):
    if which == "3d_mono":
        f, incs = _rows3d, b127._iso_dev(40, 5.0e-3, 0.5)
    elif which == "3d_cyc":
        f, incs = _rows3d, _cyc()
    else:
        f, incs = _rows_ps, _cyc()
    a = f(incs, OFF)
    b = f(incs, DUAL)
    assert len(a) == len(b)
    for k, (ra, rb) in enumerate(zip(a, b)):
        assert ra == rb, f"{which}: step {k} differs with -dualTangent on"


def _stats():
    return list(ops.eleResponse(1, "material", 1, "dualTangentStats"))


def _mat(rows):
    return [[rows[6 * i + j] for j in range(6)] for i in range(6)]


def _rel(A, B):
    num = math.sqrt(sum((A[i][j] - B[i][j]) ** 2 for i in range(6) for j in range(6)))
    den = math.sqrt(sum(B[i][j] ** 2 for i in range(6) for j in range(6)))
    return num / den


def _fd_case(incs, n_before, opts=OPTS, e_conf=3.0e-6):
    """Run the 3D cube to step n_before + 1 with -dualTangent on; return the
    element tangent, the dualTangent and consistentTangent responses after that
    step, and a direction-safe one-sided second-order FD of the step's map by
    ladrunoSANISANDReplay from the committed state at n_before."""
    import sanisand_replay as sr

    b127._build_3d("LadrunoSANISAND", b127._PARAMS, tuple(opts) + DUAL, 10, e_conf, incs)
    ops.updateMaterialStage("-material", 1, "-stage", 0)
    for _ in range(10):
        assert ops.analyze(1) == 0
    ops.updateMaterialStage("-material", 1, "-stage", 1)

    def grab():
        g = lambda name: list(ops.eleResponse(1, "material", 1, name))
        return dict(sig=g("stress"), eps=g("strain"), alpha=g("alpha"), ain=g("alpha_in"),
                    z=g("fabric"), e=g("state")[24], tan=g("tangent"), dual=g("dualTangent"),
                    cons=g("consistentTangent"), st=g("dualTangentStats"))
    for _ in range(n_before - 1):
        assert ops.analyze(1) == 0
    prev = grab()
    assert ops.analyze(1) == 0
    k = grab()
    assert ops.analyze(1) == 0
    k1 = grab()
    de = [a - b for a, b in zip(k1["eps"], k["eps"])]
    dn = math.sqrt(sum((a - b) ** 2 for a, b in zip(k["eps"][:3], prev["eps"][:3]))
                   + 0.5 * sum((a - b) ** 2 for a, b in zip(k["eps"][3:], prev["eps"][3:])))
    run = lambda d: sr.replay(ops, 1, k["sig"], k["alpha"], k["ain"], k["z"], k["e"], d,
                              "tensionPositive", prev_incr_norm=dn)
    base = run(de)
    rep = max(abs(a - b) for a, b in zip(base["sigma"], k1["sig"])) / max(map(abs, k1["sig"]))
    codes0 = [r["outcome"] for r in base["trace"]]
    D = [[0.0] * 6 for _ in range(6)]
    ncols = 0
    for j in range(6):
        for sgn in (1.0, -1.0):
            h = 2.0e-9 * sgn
            outs = []
            for m in (1, 2):
                dp = list(de); dp[j] += m * h
                r = run(dp)
                if (r["alpha_in"] != base["alpha_in"] or r["path"] != base["path"]
                        or [x["outcome"] for x in r["trace"]] != codes0):
                    break
                outs.append(r["sigma"])
            if len(outs) == 2:
                for i in range(6):
                    D[i][j] = (-3.0 * base["sigma"][i] + 4.0 * outs[0][i] - outs[1][i]) / (2.0 * h)
                ncols += 1
                break
    return dict(tan=_mat(k1["tan"]), dual=_mat(k1["dual"]), cons=_mat(k1["cons"]), fd=D,
                ncols=ncols, rep=rep, stats=k1["st"])


def _rev_incs(e=5.0e-3):
    """The mono deck's loading leg for 20 steps, then the axial strain reversed (30
    steps). The first reversed step (21) resets alpha_in := alpha; steps 22 on are
    plastic in the opposite direction. ladrunoSANISANDReplay reproduces every step
    of it to ~1e-14 (a deck confined at e_conf = 2e-4 does NOT replay: 5e-3 .. 8e-2)."""
    return b127._iso_dev(40, e, 0.5)[:20] + [(0.5 * e / 40, -e / 40)] * 30


# Measured on the 00b73f76b binary (2026-11-29), ||D - D_fd|| / ||D_fd||:
#   mono (k1 = step 6)                 dual 1.5e-6   TanType 2 2.25
#   reversal_plastic (k1 = step 24)    dual 1.4e-7   TanType 2 2.23
#   degenerate (_cyc(), k1 = step 15)  both 7.3e-11
# The `degenerate` state is the one the first version of this test called
# "reversal": the e_conf = 3e-6 cube (p0 ~ 0.3 kPa) sits at the p_min clamp on its
# extension leg (stress = p_min I, tangent 0) and then follows a leg on which every
# ModifiedEuler substep takes the dGamma < 0 elastic branch and no drift correction
# succeeds, so BOTH tangents reduce to Ce and agree with the map. The TanType-2
# defect (quirk WP-272-tantype2-chain-reset-by-drift-correction) needs a plastic
# substep that Stress_Correction pulls back to the surface; there it is O(1).
@pytest.mark.parametrize("case", ["mono", "mono_p100", "reversal_plastic", "degenerate"])
def test_element_tangent_is_the_derivative_of_the_executed_map(case):
    if case == "mono":
        r = _fd_case(b127._iso_dev(40, 5.0e-3, 0.5), 5)
    elif case == "reversal_plastic":
        r = _fd_case(_rev_incs(), 23)
    elif case == "mono_p100":            # review MINOR-5: a state at p ~ 100 kPa
        r = _fd_case(b127._iso_dev(40, 5.0e-3, 0.5), 5, e_conf=2.0e-4)
    else:
        r = _fd_case(_cyc(), 14)
    assert r["rep"] < 1e-12, f"the replay does not reproduce the step ({r['rep']:.2e})"
    assert r["ncols"] == 6, f"only {r['ncols']} direction-safe FD columns"
    on, att, nonfin, capped, other, off, valid, lastcap = r["stats"][:8]   # WP-278 appends 3
    assert on == 1.0 and att > 0 and other == 0 and valid == 1.0, r["stats"]
    # getTangent under TanType 2 IS the dual tangent
    assert r["tan"] == r["dual"]
    e_dual = _rel(r["dual"], r["fd"])
    e_cons = _rel(r["cons"], r["fd"])
    print(f"\n{case}: ||D_dual - D_fd|| / ||D_fd|| = {e_dual:.3e}; TanType-2 chain: {e_cons:.3e}")
    assert e_dual < 1e-5
    if case == "degenerate":
        assert e_cons < 1e-5, "agree where both should: both tangents are Ce on this leg"
    else:
        assert e_cons > 0.1, "break-the-gate: the TanType-2 chain should be O(1) off the map's derivative"


CAP = 3.0   # kLadrunoDualNormCap (LadrunoSANISAND.cpp), x ||Ce||, Frobenius


def _fro(A):
    return math.sqrt(sum(x * x for x in A))


def _check_cap_consistency(g, step, record):
    """After one analyze step: the tangent the element gets is the dual one when it
    is within CAP ||Ce||, the CONTINUUM tangent mCep (TanType 1) when it is a
    finite dual above the cap, and the TanType-2 one only off both. dualTangentStats
    counts integrate() CALLS (the Newton path sets how many), so the per-step test
    reads the LAST call's flags, not counts."""
    # WP-279/280: slots 6/7 describe a COMPUTED dual and read 0 while one is owed (slot 16 = 1);
    # lazy is the default since WP-280, so a reader (`dualTangent`) computes it first.
    g("dualTangent")
    on, att, nonfin, capped, other, off, valid, lastcap = g("dualTangentStats")[:8]   # WP-278 appends 2
    tan, dual, ce = g("tangent"), g("dualTangent"), g("elasticTangent")
    if lastcap == 1.0:
        record.append(step)
        assert valid == 0.0
        assert _fro(dual) > CAP * _fro(ce), (step, _fro(dual) / _fro(ce))
        assert tan == g("continuumTangent"), f"step {step}: capped, but the tangent is not mCep"
    elif valid == 1.0:
        assert _fro(dual) <= CAP * _fro(ce), (step, _fro(dual) / _fro(ce))
        assert tan == dual
    else:
        assert tan == g("consistentTangent")
    return att, capped


def test_ill_conditioned_dual_tangent_falls_back():
    """The conditioning cap on a PROPORTIONAL deck (review MAJOR-1). One identified
    source of a dual tangent far above ||Ce||: a step that STARTS with alpha_in ==
    alpha -- the first plastic step after the stage flip (-flipAlphaIn init) and a
    loading reversal (alpha_in := alpha_n) -- where (alpha - alpha_in):n is 0 at
    the first substep and a hair above the 1e-10 sentinel at the next. On _rev_incs
    those are steps 1 and 21 (measured on df63173fe, at the old 20 ||Ce|| cap); at
    3 ||Ce|| other steps may join them, so this test asserts that 1 and 21 are
    capped and that every step hands out the right tangent."""
    b127._build_3d("LadrunoSANISAND", b127._PARAMS, OPTS + DUAL, 10, 3.0e-6, _rev_incs())
    ops.updateMaterialStage("-material", 1, "-stage", 0)
    for _ in range(10):
        assert ops.analyze(1) == 0
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    g = lambda name: list(ops.eleResponse(1, "material", 1, name))
    fired = []
    for step in range(1, 25):
        assert ops.analyze(1) == 0
        _check_cap_consistency(g, step, fired)
    assert 1 in fired and 21 in fired, f"the cap fired on steps {fired}"


def _brick_random(seed, nsteps, p0=100.0, magmax=1.0e-3, extra=()):
    """A fully strain-driven stdBrick (all 24 DOFs prescribed: the Gauss points see
    exactly the strain history) on a random NON-PROPORTIONAL path: segments of
    triaxial, pure-shear and random 3D directions, reversed or redrawn every 4-20
    steps (the out-of-family review's brick.py, condensed)."""
    import random
    PAR = list(b127._PARAMS)
    G0 = PAR[0] * PAR[8] * (2.97 - PAR[2]) ** 2 / (1 + PAR[2])
    K0 = 2 / 3 * (1 + PAR[1]) / (1 - 2 * PAR[1]) * G0
    e_conf = p0 / K0 / 3.0
    rng = random.Random(seed)
    hist = [[e_conf * i / 10] * 3 + [0.0] * 3 for i in range(11)]

    def newdir():
        k = rng.random()
        d = [0.0] * 6
        if k < 0.35:
            d[2] = rng.uniform(-1, 1); d[0] = d[1] = -rng.uniform(0, 1) * d[2]
        elif k < 0.6:
            d[3] = rng.uniform(-1, 1)
        else:
            d = [rng.uniform(-1, 1) for _ in range(6)]
        n = math.sqrt(sum(x * x for x in d))
        mag = math.exp(rng.uniform(math.log(magmax / 30), math.log(magmax)))
        return [x / n * mag for x in d]
    d, left = newdir(), rng.randint(5, 20)
    for _ in range(nsteps):
        if left == 0:
            d = [-x for x in d] if rng.random() < 0.5 else newdir()
            left = rng.randint(4, 20)
        left -= 1
        hist.append([a + b for a, b in zip(hist[-1], d)])
    hist.append(hist[-1])
    XYZ = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for n, (x, y, z) in enumerate(XYZ):
        ops.node(n + 1, float(x), float(y), float(z))
    ops.nDMaterial("LadrunoSANISAND", 1, *PAR, *OPTS, *DUAL, *extra)
    ops.element("stdBrick", 1, 1, 2, 3, 4, 5, 6, 7, 8, 1)
    ts = 0
    for n, (x, y, z) in enumerate(XYZ):
        for dof in range(3):
            vals = []
            for e in hist:   # internal compression-positive -> element tension-positive
                E = [[-e[0], -e[3] / 2, -e[5] / 2], [-e[3] / 2, -e[1], -e[4] / 2], [-e[5] / 2, -e[4] / 2, -e[2]]]
                vals.append(E[dof][0] * x + E[dof][1] * y + E[dof][2] * z)
            if all(v == 0.0 for v in vals):
                ops.fix(n + 1, *[1 if q == dof else 0 for q in range(3)])
                continue
            ts += 1
            ops.timeSeries("Path", ts, "-dt", 1.0, "-values", *vals)
            ops.pattern("Plain", ts, ts)
            ops.sp(n + 1, dof + 1, 1.0)
    ops.constraints("Transformation")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", 1e-13, 25, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    ops.updateMaterialStage("-material", 1, "-stage", 0)
    for _ in range(10):
        assert ops.analyze(1) == 0
    ops.updateMaterialStage("-material", 1, "-stage", 1)


@pytest.mark.parametrize("seed", [1, 2])
def test_cap_on_a_non_proportional_path(seed):
    """Review MAJOR-1(a): on random non-proportional loading the cap fires away from
    any alpha_in reset too (the review: ~1-2.5 % of plastic updates on g++ paths,
    10 of 480 brick steps at the old 20 ||Ce|| cap). Per step: the element's
    tangent is the dual one within CAP ||Ce||, mCep above it; the cap rate is
    printed and bounded loosely: it is a property of the PATH, not a target.
    Measured on 86f7ff652: seed 1 caps 20 of 160 steps (40 of 320 dual attempts,
    two integrate() calls per step), 16 % of its 122 plastic steps; seed 2 caps 0
    of 158 plastic steps. Seed 1's capped states are NOT the (3, 20] ||Ce|| band
    the lower cap added (1 of 20 is there; 10 lie in (20, 1e3], 9 above 1e3, up
    to 5e10), and all its increments are below 1e-4 -- the review's 6.1 % for
    |d_eps| > 1e-3 does not apply. Half (10) fall within 3 updates of an alpha_in
    reset (the path reverses or turns every 4-20 steps: 9 resets in 160); the
    other 10 sit 4-14 updates after one, in two clusters (steps 116-124, 156-160).
    See the quirk WP-272-tantype2-chain-reset-by-drift-correction."""
    _brick_random(seed, 160)
    g = lambda name: list(ops.eleResponse(1, "material", 1, name))
    fired = []
    for step in range(1, 161):
        assert ops.analyze(1) == 0, f"step {step}"
        att, capped = _check_cap_consistency(g, step, fired)
    print(f"\nseed {seed}: cap fired on {len(fired)} of 160 steps; "
          f"{capped:.0f} of {att:.0f} dual attempts ({100.0 * capped / max(att, 1):.1f} %)")
    assert att > 0 and capped / att < 0.25


def test_plane_strain_tangent_is_the_dual_subblock():
    """Review MINOR-5: the plane-strain wrapper hands out the [0, 1, 3] rows and
    columns of the dual tangent, or of mCep when capped. On _rev_incs (measured on
    86f7ff652) steps 1-20 and 22-31 have a valid dual tangent and the reversal step
    21 is capped (the first version of this test, on _cyc(), reached no valid state
    at all and was vacuous)."""
    b127._build_ps(b127._CAMPAIGN, (1, 2, 1, 1.0e-7, 1.0e-7, "-Presidual", 0.0, "-Pmin", 0.0101) + DUAL,
                   10, 3.0e-6, _rev_incs())
    ops.updateMaterialStage("-material", 1, "-stage", 0)
    for _ in range(10):
        assert ops.analyze(1) == 0
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    g = lambda name: list(ops.eleResponse(1, "material", 1, name))
    idx = (0, 1, 3)
    valid_steps, capped_steps = 0, 0
    for step in range(1, 31):
        assert ops.analyze(1) == 0
        # WP-279/280: slots 6/7 describe a COMPUTED dual and read 0 while one is owed (slot 16 = 1);
        # lazy is the default since WP-280, so a reader (`dualTangent`) computes it first.
        g("dualTangent")
        st = g("dualTangentStats")
        if st[6] == 1.0:
            src = g("dualTangent"); valid_steps += 1
        elif st[7] == 1.0:
            src = g("continuumTangent"); capped_steps += 1
        else:
            src = g("consistentTangent")
        want = [src[6 * i + j] for i in idx for j in idx]
        assert g("tangent") == want, f"step {step}"
    assert valid_steps >= 20 and capped_steps >= 1, (valid_steps, capped_steps)


def test_db_roundtrip_carries_dual_tangent():
    """Review MAJOR-2: LWIRE_DUAL crosses the wire new -> new. A database written
    by a PRE-WP-272 engine does NOT restore into this one: FileDatastore keys
    vectors by size and the block grew by one, so recvVector fails and restore()
    raises -- it fails closed, never silently (measured by the review)."""
    import tempfile
    tag = 30
    with tempfile.TemporaryDirectory(prefix="wp272_db_", ignore_cleanup_errors=True) as td:
        dbpath = os.path.join(td, "rt")
        sani._build("LadrunoSANISAND", tag, DUAL)
        sani._elastic_leg(tag)
        ops.updateMaterialStage("-material", tag, "-stage", 1)
        for _ in range(5):
            assert ops.analyze(1) == 0
        mid = sani._stress()
        try:
            ops.database("File", dbpath)
        except Exception as exc:          # noqa: BLE001
            pytest.skip(f"database() unsupported in this build: {exc}")
        ops.save(1)
        sani._build("LadrunoSANISAND", tag, OFF)         # an OFF skeleton (WP-278: no flag is on)
        ops.database("File", dbpath)
        ops.restore(1)
        assert sani._stress() == mid
        st = list(ops.eleResponse(1, "material", 1, "dualTangentStats"))
        assert st[0] == 1.0, f"the restored material lost -dualTangent: {st}"
        ops.wipe()


def test_cppm_ift_tangent_is_the_derivative_of_the_return():
    """IntScheme 2 with -dualTangent: the implicit-function tangent at the CPPM root.
    With a tight local TolR (1e-12) the executed return IS its root, so the element
    tangent must equal the FD of the replayed return; the CPPM's own +CSigma
    (consistentTangent) is one iterate stale and misses the void-ratio term."""
    r = _fd_case(b127._iso_dev(40, 5.0e-3, 0.5), 5, opts=(2, 2, 1, 1e-7, 1e-12))
    assert r["rep"] < 1e-12, f"the replay does not reproduce the step ({r['rep']:.2e})"
    assert r["ncols"] == 6
    on, att, nonfin, capped, other, off, valid, lastcap = r["stats"][:8]   # WP-278 appends 3
    assert on == 1.0 and att > 0 and nonfin == 0 and valid == 1.0, r["stats"]
    assert r["tan"] == r["dual"]
    e_dual = _rel(r["dual"], r["fd"])
    e_cons = _rel(r["cons"], r["fd"])
    print(f"\ncppm: ||D_ift - D_fd|| / ||D_fd|| = {e_dual:.3e}; CPPM +CSigma: {e_cons:.3e}")
    assert e_dual < 1e-5
    assert e_cons > e_dual


@pytest.mark.parametrize("opts", [
    (129, 2, 1, 1e-7, 1e-7, "-dualTangent"),            # SAS-ME
    (1, 2, 1, 1e-7, 1e-7, "-dualTangent", "on", "-dualTangent", "off"),   # given twice
    (1, 1, 1, 1e-7, 1e-7, "-dualTangent", "on"),        # TanType 1 never reads it
    (1, 0, 1, 1e-7, 1e-7, "-dualTangent"),              # TanType 0
    (1, 2, 1, 1e-7, 1e-7, "-implex", "-dualTangent"),   # -implex: tangent is Ce(p_n)
])
def test_parser_refuses_dual_tangent_where_it_cannot_act(opts):
    with pytest.raises(Exception):
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 3)
        ops.nDMaterial("LadrunoSANISAND", 1, *sani._PARAMS, *opts)


@pytest.mark.parametrize("opts", [
    (1, 2, 1, 1e-7, 1e-7, "-dualTangent"),
    (1, 2, 1, 1e-7, 1e-7, "-dualTangent", "on", "-maxSubsteps", 500),
    (1, 2, 1, 1e-7, 1e-7, "-dualTangent", "off"),
    (1, 2, 1, 1e-7, 1e-7, "-dualTangent", "-Pmin", 0.05),
    (2, 2, 1, 1e-7, 1e-10, "-dualTangent", "on"),        # IntScheme 2: the IFT tangent
    (1, 2, 1, 1e-7, 1e-7, "-dualTangent", 1),            # numeric on (openseespy)
    (1, 2, 1, 1e-7, 1e-7, "-dualTangent", 0),
    # WP-278 (owner): an explicit `off` is accepted where the dual cannot act (a no-op)
    (129, 2, 1, 1e-7, 1e-7, "-dualTangent", "off"),
    (1, 1, 1, 1e-7, 1e-7, "-dualTangent", "off"),
])
def test_parser_accepts(opts):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    ops.nDMaterial("LadrunoSANISAND", 1, *sani._PARAMS, *opts)
