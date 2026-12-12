# ------------------------------------------------------------------------------
# Ladruno OpenSees fork — file added by the Ladruno project
# Author:    Nicolas Mora Bowen — APE Ingenieria (ladruno.com)
# Provenance: Original fork-authored source; not present in upstream OpenSees.
# License:   See root LICENSE.md (upstream academic/non-commercial terms apply
#            to upstream-derived portions; fork additions are (c) the author).
# ------------------------------------------------------------------------------
"""WP-285 gap G08: the HSsmall extended-Masing rejoin is measured from the last small-strain reset.

LadrunoHSSmall resets its small-strain history (H, is_virgin, gamma_hist_max) at the stage
0 -> 1 flip and at `resetSmallStrain` (id 29). Before WP-285 the extended-Masing rejoin still
measured the deviatoric strain from the STRAIN ORIGIN: the rejoin test gam_dev_new >
gamma_hist_max, gamma_hist_max itself and the H re-seed on a rejoin (H := e_dev) all used
|dev(eps)|. After a flip with stage-0 gravity strain, the first rejoin loaded the K0 gravity strain
into H (|H| 6e-4 to 1.1e-3 against a stage-1 history of 1e-5). That is a wrong result (T1, T4),
and every later per-direction reset decision became a 30-45 % jump in G_sec, on which Newton falls
into an exact 2-cycle (T2, T3).

The fix (F1): HSState::e_dev_ref, the deviatoric strain at the last small-strain reset (0 at the
start, dev(eps) at the flip and at resetSmallStrain). The rejoin test, gamma_hist_max, the H
re-seed and the split-branch dG_sec/deps use e_rel = e_dev - e_dev_ref. de_dev, the stress update
and the returned e_dev = dev(eps) are unchanged. A point without a reset at nonzero strain keeps
its bits (e_dev_ref = 0 and x - 0.0 == x). The wire grows 77 -> 83 doubles (e_dev_ref appended).

Measured on the build before the fix (ladrunoBuild df609c50c, source ab2ad72ac, WP-285 G15 A + B):
  * T1 twin, pure shear (C = 0): max |dsig| 1.1953 kPa (6.857e-3 relative), first above the
    tolerance at step 50 (the rejoin past +1e-4); end tau 13.44270 (staged) vs 14.63805 (-sig03);
  * T1 twin, shear with compaction (C = 0.2): 11.180 kPa (6.233e-2), first at step 10 (the first
    reverse step: the total norm keeps growing); end tau 11.63646 vs 13.48587;
  * T2 static cyclic column: first failure at reverse step 40 (u_top 1.2197e-19), fd and dual;
  * T3 Newmark column: first failure at step 7 (t = 0.035), fd and dual;
  * T4 Masing closed form: sig03 1.776e-14 kPa (passes, the control); flip 2.979 kPa (1.326e-1),
    first at step 50, end tau 19.486740 vs 22.465540; reset 4.409 kPa (1.680e-1), first at step 50,
    end tau 21.834219 vs 26.243701;
  * W database round trip: passes (the wire gate, not the gap gate).

Measured after the fix (2026-12-10): T1 1.99e-13 kPa (C = 0) and 1.68e-11 kPa (C = 0.2), end tau
14.63805 and 13.48587 on both points; T2 200/200 steps, mean 1.90 Newton iterations, max 3 (fd and
dual; plain HS on the same deck 2.00 / 3); T3 400/400, mean 2.96, max 4 (fd and dual); T4 flip
1.8e-14 kPa, reset 1.2e-14 kPa.

Every deck names -cornerSens, so no result depends on the parser default (fd; a WP-285 flip to dual
was reverted in review). T1, T4 and W prescribe
every displacement (zero free equations), so the tangent never enters and fd / dual give the same
stress bits; T2 and T3 run both.

T3-OCR2 pins a regression G08 brings and does not cure (owner decision 2026-12-10: pin it, ship
G08; issue #1262): the T3 column with -OCR 2 (probe_skeptic dyn_hss_ocr2) converged every step on
85479c9fa, and after G08 Newton enters an exact 2-cycle at step 78 (Esmeralda job 14367 on
1fa753c38): element 5 toggles its per-trial small-strain reset between iterates, G_sec 51962 <->
101436. It is a strict xfail that accepts only that failure; a fix of #1262 turns it into XPASS,
which fails, so the mark must then go.
"""
import math
import os
import tempfile

import numpy as np
import pytest

import ladruno_hs_reference as ref
from _testbed import ops

pytestmark = [pytest.mark.zone_a]

# ---------------------------------------------------------------------------------------------
# Tolerances, fixed 2026-12-10 before the first run, each with its reason.
# ---------------------------------------------------------------------------------------------
# T1: the staged point and its -sig03 twin run the same mathematics from origins that differ by a
# constant strain. Round-off of (eps0 + d) against d at |eps0| = 1e-3 is ~1e-19, below 1e-13
# relative in the increments; the oracle with the F1 origin measures 0 (C = 0) and 4.8e-14 (C = 0.2).
TOL_TWIN = 1.0e-9           # max_k |sig_A - sig_B|_inf <= TOL_TWIN * max_k |sig_A|_inf
# T4: the fork's extended-Masing rule is exact for a paraelastic point at constant p; the -sig03
# leg measures 1.776e-14 kPa (7.9e-16 relative) on the build before the fix.
TOL_CF = 1.0e-9             # max |tau - tau_cf| <= TOL_CF * max |tau_cf|
# T2 / T3: no tolerance. The defect is a hard Newton 2-cycle that sub-stepping does not cure, so
# every step must converge at the deck's own NormDispIncr 1e-8 / 50, with no retry and no sub-step.
# W: exact (==). The path is fully strain-controlled, so the restored tangent does not enter.

CORE = [40000.0, 40000.0, 120000.0, 0.5, 1.0, 35.0, 5.0, 150000.0, 2.0e-4]   # the G08 column set
SQ = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]
EY0 = -1.0e-3                       # stage-0 vertical strain (tension positive)
OPTS_T4 = ["-OCR", 20.0, "-stiffStress", "p"]   # paraelastic (regime 0), G0 = G0_ref s(p), p constant
S03_T4 = [74.3447, 174.3447, 74.3447]           # about the stage-0 stress at EY0 (compression +)
GA = 1.0e-4                         # T4 amplitude: 2 GA stays below the Hardin-Drnevich cutoff
EY1 = -3.0e-4                       # T4 reset leg: the stage-1 vertical strain before the reset


# ---------------------------------------------------------------------------------------------
# single point: a 1 x 1 PlaneStrain quad, every node fixed, strain by setNodeDisp -commit
# ---------------------------------------------------------------------------------------------
def _point(*opts):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.nDMaterial("LadrunoHSSmall", 1, *CORE, "-cornerSens", "fd", *opts)
    for i, (x, y) in enumerate(SQ, 1):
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


def _impose(eyy, g):
    """Impose eps_yy = eyy and gamma_xy = g (tension positive); return (stress [sxx, syy, sxy],
    regime) of Gauss point 1. +gamma gives +tau."""
    for i, (_, y) in enumerate(SQ, 1):
        ops.setNodeDisp(i, 1, g * y, "-commit")
        ops.setNodeDisp(i, 2, eyy * y, "-commit")
    assert ops.analyze(1) == 0
    return (np.array(ops.eleResponse(1, "material", 1, "stress"), dtype=float),
            int(ops.eleResponse(1, "material", 1, "regime")[0]))


def _start_snapshot():
    """The committed start of the stage-1 path: stress, (p, q, Theta q, gamma_p, p_p), regime and
    the HSsmall moduli (H = 0 gives G_sec = G_tan = G0 s). The void ratio (state[5]) is left out:
    the staged point is compacted, the twin starts at e0, and emax is off (default -1), so it is
    inert."""
    st = ops.eleResponse(1, "material", 1, "state")
    return (tuple(ops.eleResponse(1, "material", 1, "stress")), tuple(st[:5]), st[6],
            tuple(ops.eleResponse(1, "material", 1, "smallStrainModulus")))


def _cycle(n_up, n_down, n_re, amp_up, amp_re):
    """gamma: 0 -> +amp_up (n_up steps) -> -amp_up (n_down) -> amp_re (n_re)."""
    return (list(np.linspace(0.0, amp_up, n_up + 1)[1:]) + list(np.linspace(amp_up, -amp_up, n_down + 1)[1:])
            + list(np.linspace(-amp_up, amp_re, n_re + 1)[1:]))


# ---------------------------------------------------------------------------------------------
# T1. a staged point against its -sig03 twin
# ---------------------------------------------------------------------------------------------
@pytest.mark.parametrize("C", [0.0, 0.2], ids=["shear", "shear_compaction"])
def test_g08_staged_point_matches_its_sig03_twin(C):
    """A: stage 0, eps_yy = -1e-3, flip. B: -sig03 at A's stage-0 stress (uniaxial strain gives
    szz == sxx exactly). Both take the same stage-1 strain increments: gamma 0 -> +1e-4 (10) ->
    -1e-4 (20) -> +1.5e-4 (25), eps_yy = (eps0 +) dy with dy = -C cumulative |dgamma|. Before the
    fix A rejoined the backbone with its gravity strain in H; B is not moved by the fix, so A must
    reproduce B."""
    gam = _cycle(10, 20, 25, 1.0e-4, 1.5e-4)
    path, cum, gp = [], 0.0, 0.0
    for g in gam:
        cum += abs(g - gp)
        gp = g
        path.append((-C * cum, g))

    _point("-stage", 0)
    s0, _ = _impose(EY0, 0.0)
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    start_a = _start_snapshot()
    SA = [_impose(EY0 + dy, g)[0] for dy, g in path]

    _point("-sig03", -s0[0], -s0[1], -s0[0])
    start_b = _start_snapshot()
    SB = [_impose(dy, g)[0] for dy, g in path]

    # precondition (critic 3): the same committed start -- stress, p, q, gamma_p, p_p, regime and
    # the zero history. Both initialise through the K0nc route, which for this normally consolidated
    # set is the memory-free primitive (the flip's NC gamma_p cap is a no-op inside the failure
    # line). A different init route would show here, not as a twin mismatch.
    assert start_a == start_b, (start_a, start_b)

    smax = max(np.abs(a).max() for a in SA)
    d = [float(np.abs(a - b).max()) for a, b in zip(SA, SB)]
    first = next((k for k, x in enumerate(d) if x > TOL_TWIN * smax), None)
    assert max(d) <= TOL_TWIN * smax, (
        f"C={C}: max |sigA - sigB| = {max(d):.4e} kPa (rel {max(d) / smax:.3e}), first above "
        f"{TOL_TWIN:g} rel at step {first}; end tau A {SA[-1][2]:.5f} B {SB[-1][2]:.5f}")


# ---------------------------------------------------------------------------------------------
# T2 / T3. the 10-quad HSsmall column, staged
# ---------------------------------------------------------------------------------------------
N_COL = 10
COL_TOL, COL_MAXIT = 1.0e-8, 50     # the column decks' NormDispIncr


def _column(corner, *opts):
    """10 PlaneStrain quads 1 x 1, equalDOF levels, -stage 0 -rho 2, gravity in LoadControl 0.1 x 10,
    flip, loadConst (probes-old/probe_static_cyc.py with -cornerSens named; opts are appended to the
    material, e.g. -OCR 2 for probe_skeptic dyn_hss_ocr2)."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.nDMaterial("LadrunoHSSmall", 1, *CORE, "-stage", 0, "-rho", 2.0, "-cornerSens", corner, *opts)
    for j in range(N_COL + 1):
        ops.node(2 * j + 1, 0.0, float(j))
        ops.node(2 * j + 2, 1.0, float(j))
    ops.fix(1, 1, 1)
    ops.fix(2, 1, 1)
    for j in range(1, N_COL + 1):
        ops.equalDOF(2 * j + 1, 2 * j + 2, 1, 2)
    for e in range(N_COL):
        n1, n2 = 2 * e + 1, 2 * e + 2
        ops.element("quad", e + 1, n1, n2, n2 + 2, n1 + 2, 1.0, "PlaneStrain", 1, 0.0, 0.0, 0.0, -9.81 * 2.0)
    ops.system("UmfPack")
    ops.numberer("RCM")
    ops.constraints("Transformation")
    ops.test("NormDispIncr", COL_TOL, COL_MAXIT, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.1)
    ops.analysis("Static")
    assert ops.analyze(10) == 0
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    ops.loadConst("-time", 0.0)
    ops.wipeAnalysis()
    ops.system("UmfPack")
    ops.numberer("RCM")
    ops.constraints("Transformation")
    ops.test("NormDispIncr", COL_TOL, COL_MAXIT, 0)
    ops.algorithm("Newton")
    return 2 * N_COL + 1


@pytest.mark.parametrize("corner", ["fd", "dual"])
def test_g08_static_cyclic_column_converges(corner):
    """DisplacementControl at the top node, UMAX 2e-3: legs of 40 / 80 / 80 steps of +-UMAX/40.
    Before the fix Newton 2-cycled at reverse step 40 (u_top 1.2e-19) for fd and dual; plain HS on
    the same deck converges every step (mean 2.00 iterations)."""
    top = _column(corner)
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    ops.load(top, 1.0, 0.0)
    umax = 2.0e-3
    done = 0
    for name, du, n in (("monotonic", umax / 40, 40), ("reverse", -umax / 40, 80), ("reload", umax / 40, 80)):
        ops.integrator("DisplacementControl", top, 1, du)
        ops.analysis("Static")
        for k in range(n):
            rc = ops.analyze(1)
            assert rc == 0, f"{corner}: {name} step {k} failed (rc {rc}) at u_top {ops.nodeDisp(top, 1):.4e}"
            done += 1
    assert done == 200


def _newmark(corner, *opts):
    """The T3 shaking on the staged column; returns dt."""
    _column(corner, *opts)
    dt = 0.005
    ops.timeSeries("Trig", 2, 0.0, 2.0, 0.5, "-factor", 0.2 * 9.81)
    ops.pattern("UniformExcitation", 2, 1, "-accel", 2)
    w1, w2, xi = 2.0 * math.pi * 2.0, 2.0 * math.pi * 10.0, 0.02
    ops.rayleigh(2.0 * xi * w1 * w2 / (w1 + w2), 0.0, 0.0, 2.0 * xi / (w1 + w2))
    ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis("Transient")
    return dt


@pytest.mark.parametrize("corner", ["fd", "dual"])
def test_g08_newmark_column_converges(corner):
    """Trig 0.2 g at 2 Hz (UniformExcitation dof 1), Rayleigh 2 % at 2 and 10 Hz, Newmark 0.5 / 0.25,
    dt 0.005, 400 steps. Before the fix the first failure was step 7 (t = 0.035) for fd and dual;
    plain HS converges every step (mean 2.23 iterations)."""
    dt = _newmark(corner)
    for k in range(400):
        rc = ops.analyze(1, dt)
        assert rc == 0, f"{corner}: Newmark step {k} failed (rc {rc}) at t = {ops.getTime():.3f}"


# ---------------------------------------------------------------------------------------------
# T3-OCR2. the T3 column with -OCR 2: a Newton 2-cycle G08 brings and does not cure (issue #1262)
# ---------------------------------------------------------------------------------------------
# probe_skeptic dyn_hss_ocr2, measured on Esmeralda (Linux, 1 thread), job 14367:
#   85479c9fa (before G08): 400/400 steps, 0 failed, mean 2.95 iterations;
#   1fa753c38 (G08 + review round 1): step 78 (t 0.390 -> 0.395) fails. |dU| stays at 1.47108e-6 and
#   Norm R alternates 1.44976 / 0.950589 for all 50 iterations; the FixedNumIter iterates show element
#   5 (GP 1, regime 1) toggling G_sec 51962 <-> 101436 and tau 30.0312 <-> 30.0249. 4 x dt/4 recovers
#   the step, so the run completes, but plain Newton does not.
#
# Criterion, fixed 2026-12-10 before the first run of this test: T3's own -- every one of the 400
# steps converges with plain Newton at the deck's NormDispIncr 1e-8 / 50, no retry, no sub-step. The
# xfail accepts only the measured defect (raises=_Ocr2TwoCycle); any other failure raises a plain
# AssertionError, which pytest reports as FAILED, not XFAIL. The measured defect is:
K_CYCLE = 78            # the first failed step, 0-based (job 14367)
K_SLACK = 2             # +-2 steps = +-0.01 s, 2 % of the 0.5 s Trig period: room for a platform
                        # round-off shift of the same reversal, not for another failure
CYCLE_TAIL = 10         # the last 10 of the 50 displacement-increment norms of the failed step agree
CYCLE_RTOL = 1.0e-4     # to 1e-4 relative and stay above COL_TOL: a period-2 orbit U_a <-> U_b has a
                        # constant |dU_k| (1.47108e-6 printed to 6 digits from iteration 5 to 50 in
                        # job 14367), a slow or diverging Newton has a monotone one; and the
                        # convergence test itself ran out (testIter > COL_MAXIT), which a material
                        # refusal or a solver failure does not reach.


class _Ocr2TwoCycle(AssertionError):
    """The #1262 2-cycle near step 78: the only failure the xfail below accepts."""


@pytest.mark.xfail(strict=True, raises=_Ocr2TwoCycle, reason=(
    "issue #1262 (HSsmall per-trial small-strain reset toggle): since G08 the -OCR 2 Newmark column "
    "2-cycles at step 78, |dU| 1.47108e-6 for 50 iterations, element 5 G_sec 51962 <-> 101436 "
    "(Esmeralda job 14367, 1fa753c38; 85479c9fa converged). Owner decision 2026-12-10: pin it, "
    "ship G08"))
def test_g08_ocr2_newmark_column_two_cycle():
    """T3 with -OCR 2 (probe_skeptic dyn_hss_ocr2, -cornerSens fd named; fd is also the parser
    default the probe ran on). Must converge every step; it does not (issue #1262), and the failure
    must be the measured 2-cycle (see the criterion above)."""
    dt = _newmark("fd", "-OCR", 2.0)
    for k in range(400):
        rc = ops.analyze(1, dt)
        if rc == 0:
            continue
        n_test = int(ops.testIter())
        norms = [float(x) for x in ops.testNorm()]
        tail = norms[COL_MAXIT - CYCLE_TAIL:COL_MAXIT]
        msg = (f"Newmark step {k} failed (rc {rc}) at t = {ops.getTime():.3f}: testIter {n_test}, "
               f"last {CYCLE_TAIL} |dU| " + " ".join(f"{x:.6e}" for x in tail))
        two_cycle = (abs(k - K_CYCLE) <= K_SLACK and n_test > COL_MAXIT and len(tail) == CYCLE_TAIL
                     and min(tail) > COL_TOL and max(tail) - min(tail) <= CYCLE_RTOL * max(tail))
        raise (_Ocr2TwoCycle if two_cycle else AssertionError)(msg)


# ---------------------------------------------------------------------------------------------
# T4. the Masing closed form after the flip and after resetSmallStrain
# ---------------------------------------------------------------------------------------------
def _closed_form(p0, gam):
    """Benz (2007) / the fork's extended Masing rule for pure shear at constant p (gamma =
    sqrt(2 e:e) = gamma_xy): virgin backbone tv, Masing branch tm (2 gamma_07), the loop 0 -> +GA ->
    -GA -> +2 GA, rejoining the backbone past +GA."""
    P = ref.HSParams(*CORE[:7], nu_ur=0.2, OCR=20.0, use_small_strain=True, G0_ref=CORE[7],
                     gamma_07=CORE[8], stiff_stress="p")
    G0 = P.G0_ref * ref._stiffness_scale_and_derivs(P, p0, 0.0)[0]
    g7 = P.gamma_07

    def tv(g):
        return G0 * g / (1.0 + 0.385 * abs(g) / g7)

    def tm(d):
        return G0 * d / (1.0 + 0.385 * abs(d) / (2.0 * g7))

    cf = []
    for k, g in enumerate(gam):
        if k < 10:
            cf.append(tv(g))
        elif k < 30:
            cf.append(tv(GA) + tm(g - GA))
        elif g <= GA:
            cf.append(-tv(GA) + tm(g + GA))
        else:
            cf.append(tv(g))
    return np.array(cf)


def _t4_leg(leg):
    """Set up the leg and return (eps_yy of the cycle, p0 at the cycle start, compression +)."""
    if leg == "sig03":
        _point(*OPTS_T4, "-sig03", *S03_T4)
        eyy = 0.0
    elif leg == "flip":
        _point(*OPTS_T4, "-stage", 0)
        _impose(EY0, 0.0)
        ops.updateMaterialStage("-material", 1, "-stage", 1)
        eyy = EY0
    else:
        _point(*OPTS_T4, "-sig03", *S03_T4)
        for k in range(1, 6):
            _impose(EY1 * k / 5, 0.0)
        ops.setParameter("-val", 1.0, "-ele", 1, "resetSmallStrain")
        eyy = EY1
    return eyy, ops.eleResponse(1, "material", 1, "state")[0]


@pytest.mark.parametrize("leg", ["sig03", "flip", "reset"])
def test_g08_masing_closed_form_after_flip_and_reset(leg):
    """OCR 20, -stiffStress p: the point stays paraelastic (regime 0) and p, hence G0, is constant
    under pure shear at constant eps_yy. gamma 0 -> +1e-4 (10) -> -1e-4 (20) -> +2e-4 (30) from
    the last small-strain reset must follow the closed form. sig03 is the control (no reset with
    strain; bit-identical under the fix); flip and reset carried the pre-reset deviatoric strain
    into the rejoin before the fix."""
    gam = _cycle(10, 20, 30, GA, 2.0 * GA)
    eyy, p0 = _t4_leg(leg)
    res = [_impose(eyy, g) for g in gam]
    regimes = sorted({r for _, r in res})
    assert regimes == [0], f"{leg}: regimes {regimes}"
    tau = np.array([s[2] for s, _ in res])
    cf = _closed_form(p0, gam)
    err = np.abs(tau - cf)
    first = next((k for k, x in enumerate(err) if x > TOL_CF * np.abs(cf).max()), None)
    assert err.max() <= TOL_CF * np.abs(cf).max(), (
        f"{leg}: max |tau - tau_cf| = {err.max():.3e} kPa (rel {err.max() / np.abs(cf).max():.3e}), first "
        f"at step {first}; end tau {tau[-1]:.6f} vs {cf[-1]:.6f}")


# ---------------------------------------------------------------------------------------------
# W. the strain origin rides the wire (77 -> 83 doubles)
# ---------------------------------------------------------------------------------------------
# A stdBrick unit cube, every node fixed, with the T4 strain field (ux = gamma y, uy = eps_yy y,
# uz = 0: the same 3D strain at every Gauss point). Not the quad of T1 / T4: the broker builds a
# restored quad with FourNodeQuad's default constructor, which overwrites the class-static Gauss
# points with a 15-digit literal (-0.577350269189626 against -0.5773502691896258), so after ANY
# restore every quad in the process interpolates its strain with other round-off (measured on the
# build before the fix: gamma_xy 4 ulp off from step 5 on, stress 3.6e-15 to 2.8e-14 kPa). Brick's
# Gauss points are a const static (quirk WP-285-quad-default-ctor-moves-static-gauss-points).
CUBE = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]


def _cube(*opts):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    ops.nDMaterial("LadrunoHSSmall", 1, *CORE, "-cornerSens", "fd", *opts)
    for i, xyz in enumerate(CUBE, 1):
        ops.node(i, *map(float, xyz))
        ops.fix(i, 1, 1, 1)
    ops.element("stdBrick", 1, *range(1, 9), 1)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-12, 20, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")


def _impose_cube(eyy, g):
    for i, (_, y, _) in enumerate(CUBE, 1):
        ops.setNodeDisp(i, 1, g * y, "-commit")
        ops.setNodeDisp(i, 2, eyy * y, "-commit")
        ops.setNodeDisp(i, 3, 0.0, "-commit")
    assert ops.analyze(1) == 0
    return np.array(ops.eleResponse(1, "material", 1, "stress"), dtype=float)


def _cube_flip():
    _cube(*OPTS_T4, "-stage", 0)
    _impose_cube(EY0, 0.0)
    ops.updateMaterialStage("-material", 1, "-stage", 1)


def test_g08_strain_origin_survives_database_roundtrip():
    """The flip leg of T4 to step 59, continuous against restored: saved at step 15 (past the first
    reversal, before the rejoin), wiped, restored into a stage-0 skeleton, steps 16-59. Equal stress
    bits (==): the path is strain-controlled, so the rebuilt tangent does not enter. This is the
    wire gate, not the gap gate: it passes on the build before the fix (the old rule measured from
    the origin, which needs no state). Break-the-gate, by hand (2026-12-10): recvSelf setting
    e_dev_ref = 0 after reading makes it fail from the first restored step (16, 0.86 kPa: the
    restored point is non-virgin with a post-flip gamma_hist_max, so the total-strain norm rejoins
    at once; max 8.1 kPa at step 29, 4.8 kPa at step 50)."""
    gam = _cycle(10, 20, 30, GA, 2.0 * GA)
    _cube_flip()
    cont = [_impose_cube(EY0, g) for g in gam]

    with tempfile.TemporaryDirectory(prefix="ladruno_g08_", ignore_cleanup_errors=True) as td:
        db = os.path.join(td, "g08")
        _cube_flip()
        for g in gam[:16]:
            _impose_cube(EY0, g)
        try:
            ops.database("File", db)
        except Exception as exc:  # noqa: BLE001 - build without FE_Datastore
            pytest.skip(f"database() unsupported in this build: {exc}")
        ops.save(1)
        ops.wipe()
        _cube(*OPTS_T4, "-stage", 0)                  # the skeleton, never loaded
        ops.database("File", db)
        ops.restore(1)
        rest = [_impose_cube(EY0, g) for g in gam[16:]]
        ops.wipe()                                    # release the FE_Datastore file handles
    for k, (a, b) in enumerate(zip(cont[16:], rest), 16):
        assert np.array_equal(a, b), (k, a, b)
