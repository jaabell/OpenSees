# ------------------------------------------------------------------------------
# Ladruno OpenSees fork — file added by the Ladruno project
# Author:    Nicolas Mora Bowen — APE Ingenieria (ladruno.com)
# Provenance: Original fork-authored source; not present in upstream OpenSees.
# License:   See root LICENSE.md (upstream academic/non-commercial terms apply
#            to upstream-derived portions; fork additions are (c) the author).
# ------------------------------------------------------------------------------
"""WP-285 (G07 floor): a 1e-3 C_e tangent floor at a fully detached tension point.

Owner decision, 2026-12-10: "Floor by default: keep a 1e-3*C_e tangent floor at a fully detached
tension point, in both apex cases. Only the tangent changes: Newton paths move, converged stresses
don't. This also fixes the c' = 1 failure that exists today."

LadrunoHS cuts tension on the mean stress, p >= p_cut = max(p_min - c cot phi, -sigma_t). Above the
floored apex (case b: c cot phi > p_min, e.g. c' = 1, phi 35: 1.43 > 0.1) every trial with
p_tr <= p_cut goes through solve_tension_corner, which holds p = p_cut and puts q in one of four
modes: 0 q = q_tr, 1 on the hardening shear surface, 2 on the failure line at p_cut, 3 on the cap
at p_cut. "Fully detached" (the trigger, fixed before any run) is modes 2 and 3: there q is pinned
as well as p, both independent of the trial, so the consistent tangent annihilates the whole
meridional plane (the volumetric direction and the radial deviator) and along an axisymmetric
deviator every strain (an oedometer). Modes 0 and 1 keep a deviatoric stiffness (2 G I_dev, or
dq/dq_tr in (0, 1]) and get no floor -- except (owner decision 2026-12-10, WP-285 part 3) mode 0
where q_lim = 0, the stress-free c' = 0 apex point: test_stress_free_apex_first_tangent below. The floor form: C_alg = C_consistent + 1e-3 C_e (C_e the
predictor tangent), the matrix and factor the floored-apex collapse (case a) returned from WP-210
until WP-285 G07; where the consistent tangent vanishes it is that tangent bit for bit. Stress, history and
regime keep their bits (kernel_check 34, the dual check's floor rows).

The deck that shows it is WP-282's bare InitialStateAnalysis hold
(test_wp282_hs_initial_state_analysis.py::test_bare_isa_off_keeps_the_state_and_resettles) with
c' = 1: one stdBrick unit-cube oedometer, HS 30000 30000 90000 m 0.5 c 1 phi 35 psi 5 -nu 0.2
-pref 100 -Rf 0.9, gravity 100 kPa in 10 steps with InitialStateAnalysis on, then off (bare, the
zeroed displacements unload the point to zero strain), then a hold step. After `off` the point sits
in the tension corner, mode 2 with an axisymmetric deviator, and its consistent tangent is singular
along the oedometer: C_yy at round-off against C_e,yy = 6.6e4 (3.2e-11 kPa MC / 4.0e-14 MN in
kernel_check 34, the oedo line; 1.2e-11 in the G07 report's probe of the binary). Measured on the build
before the floor (ladrunoBuild 6c9b36b31, source = HEAD 153841d50), 2026-12-10: the hold fails,
analyze rc -3 (NormDispIncr 1e-10 not met in 50 iterations). c' = 5 passes there (guard); c' = 0
passes only through the case-(a) collapse, which WP-285 G07 removes; since G07 its return is the
tension corner in mode 2 with this floor (C_yy 63.94 = 1e-3 C_e,yy, kernel_check 34 oedo_c0), and
WP-282's own test, which runs that c' = 0 deck, passes.
"""
import numpy as np
import pytest

import ladruno_hs_reference as ref
from _testbed import ops

pytestmark = [pytest.mark.zone_a]

CUBE = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]

# ---------------------------------------------------------------------------------------------
# Criteria: test_wp282_hs_initial_state_analysis.py's bare-hold bars, unchanged, with its reasons
# (fixed there 2026-12-09; taken over here 2026-12-10 before the first run).
# ---------------------------------------------------------------------------------------------
# NormDispIncr 1e-10 bounds a hold step from an equilibrium state to ~1e-10 m, about 1e-8 of the
# 9.3e-3 m settlement: the hold must re-settle to the gravity displacement.
T_HOLD_UY = 1.0e-6          # |uy_hold / uy_grav - 1|
# stiffness <= 1e5 kPa times 1e-10 m: 1e-5 kPa; 1e-4 kPa is 1e-6 of the applied stress.
T_HOLD_SYY = 1.0e-4         # kPa, absolute
T_HOLD_STATE = 1.0e-8       # p_p, relative

# c': "gap" fails today (the singular detached tangent), "guard" passes today and must keep passing.
ROWS = {"c1": (1.0, "gap"), "c5": (5.0, "guard")}


@pytest.fixture(autouse=True)
def _isa_flag_off():
    """ops_InitialStateAnalysis is a process global that wipe() does not reset (see the WP-282
    file): clear it before and after every test."""
    ops.wipe()
    ops.InitialStateAnalysis("off")
    yield
    ops.wipe()
    ops.InitialStateAnalysis("off")


def _build(c):
    """WP-282's bare oedometer deck (stdBrick unit cube: ux, uz fixed everywhere, uy fixed at y = 0,
    25 kPa per top node), with cohesion c."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for i, (x, y, z) in enumerate(CUBE, 1):
        ops.node(i, float(x), float(y), float(z))
        ops.fix(i, 1, int(y == 0), 1)
    ops.nDMaterial("LadrunoHS", 1, 30000.0, 30000.0, 90000.0, 0.5, c, 35.0, 5.0, "-nu", 0.2,
                   "-pref", 100.0, "-Rf", 0.9)
    ops.element("stdBrick", 1, *range(1, 9), 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    top = [i for i, (x, y, z) in enumerate(CUBE, 1) if y == 1]
    for n in top:
        ops.load(n, 0.0, -100.0 / len(top), 0.0)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-10, 50, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.1)
    ops.analysis("Static")
    return top


def _snap(top):
    s = [float(a) for a in ops.eleResponse(1, "stresses")]
    return {
        "syy": sum(s[6 * k + 1] for k in range(8)) / 8,
        "uy": sum(float(ops.nodeDisp(n, 2)) for n in top) / len(top),
        "p_p": float(ops.eleResponse(1, "material", 1, "p_p")[0]),
        "regime": float(ops.eleResponse(1, "material", 1, "regime")[0]),
    }


@pytest.mark.parametrize("row", list(ROWS))
def test_bare_isa_off_hold_resettles(row):
    """InitialStateAnalysis on, gravity, off (bare), hold: the hold step converges and re-settles to
    the gravity state (the WP-282 bars). c' = 1: the point is fully detached after `off` (tension
    corner mode 2, axisymmetric deviator) and needs the floor; c' = 5 is the guard."""
    c, _ = ROWS[row]
    top = _build(c)
    ops.InitialStateAnalysis("on")
    rc_g = ops.analyze(10)
    assert rc_g == 0, f"{row}: gravity failed, rc {rc_g}"
    ops.loadConst("-time", 0.0)
    g = _snap(top)
    ops.InitialStateAnalysis("off")
    o = _snap(top)
    ops.integrator("LoadControl", 0.0)
    rc = ops.analyze(1)
    h = _snap(top)
    why = f"{row}: gravity {g}, after off {o}, after hold {h}"
    assert rc == 0, f"bare hold rc {rc}: {why}"
    assert abs(h["uy"] / g["uy"] - 1.0) <= T_HOLD_UY, f"bare hold did not re-settle: {why}"
    assert abs(h["syy"] + 100.0) <= T_HOLD_SYY, f"bare hold syy: {why}"
    assert abs(h["p_p"] - g["p_p"]) <= T_HOLD_STATE * abs(g["p_p"]), f"bare hold p_p: {why}"


# ---------------------------------------------------------------------------------------------
# WP-285 part 3: the stress-free c' = 0 apex point. Owner decision 2026-12-10: "Floor it: floor mode
# 0 only where q_lim = 0, the stress-free c' = 0 point. That keeps the old apex floor as 'keep' said."
# At a stress-free stage-1 point the element's first update (zero strain) is a tension-corner return
# at p_cut = p_min - c cot phi. With c' = 0 and p_p = p_min the cap has collapsed to the apex there:
# q_lim = min(q_fail, q_cap) is exactly 0.0 (the solver's own value), q_tr == 0, mode 0, and its
# consistent tangent 2 G I_dev has ZERO bulk stiffness (since G07; before G07 the floored-apex
# collapse shipped 1e-3 C_e). The floor now adds 1e-3 C_e there: bulk m^T C m / 9 = 1e-3 K_e, the
# pre-G07 apex tangent's bulk part. Mode 0 with q_lim > 0 (c' = 1; c' = 0.02, the T5 cohesion, whose
# cap at the floored apex has not collapsed) keeps the unfloored 2 G I_dev. Issue #1271: an
# isotropic force-driven start from this point still fails, bounded as before G07.
# Bars, fixed before the first run (commit dbba1d893): the binary's first tangent (prescribed
# cube, zero strain) against the Python mirror (tests/ladruno_hs_reference.py, which moves with the
# kernel): c' = 0 |bulk / (1e-3 K_e) - 1| <= 1e-6 (the I_dev part's m-projection is round-off,
# 2.1e-13 of 1e-3 K_e = 1.581 kPa measured), K_e = m^T C_e m / 9 of the mirror's predictor at the
# stress-free state; every deck: the 6x6 equals the mirror's (floored) tangent to 1e-9 of its largest
# entry, regime tension; c' = 1 and 0.02: bulk <= 1e-6 * 1e-3 K_e (not floored). Before (14c6fa0cc):
# the c' = 0 bulk is ~2e-13 kPa.
# ---------------------------------------------------------------------------------------------
T_SF_BULK = 1.0e-6
T_SF_MIRROR = 1.0e-9
SF_ROWS = {"c0": (0.0, True), "c002": (0.02, False), "c1": (1.0, False)}


@pytest.mark.parametrize("row", list(SF_ROWS))
def test_stress_free_apex_first_tangent(row):
    """The first tangent of a stress-free stage-1 LadrunoHS point (the G14 sand, 30000/30000/90000
    m 0.5 phi 35 psi 5, no -sig0): c' = 0 carries the 1e-3 C_e floor (bulk 1e-3 K_e), c' = 0.02 and 1
    keep the unfloored mode-0 tangent (bulk ~0)."""
    c, floored = SF_ROWS[row]
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for i, (x, y, z) in enumerate(CUBE, 1):
        ops.node(i, float(x), float(y), float(z))
        ops.fix(i, 1, 1, 1)
    ops.nDMaterial("LadrunoHS", 1, 30000.0, 30000.0, 90000.0, 0.5, c, 35.0, 5.0)
    ops.element("stdBrick", 1, *range(1, 9), 1)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-10, 20, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.0)
    ops.analysis("Static")
    assert ops.analyze(1) == 0, row
    C = np.array(ops.eleResponse(1, "material", 1, "tangent"), dtype=float).reshape(6, 6)
    regime = float(ops.eleResponse(1, "material", 1, "regime")[0])
    ops.wipe()

    p = ref.HSParams(30000.0, 30000.0, 90000.0, 0.5, c, 35.0, 5.0)
    st = ref.initialize_state_with_history(p, np.zeros(6))
    _, C_ref, reg_ref = ref.return_map_3d(p, st, np.zeros(6))
    s_n = ref._stiffness_scale_and_derivs(p, 0.0, 0.0)[0]
    Ce = ref._hssmall_predictor(p, st, np.zeros(6), s_n)[5]
    one = np.ones(3)
    bulk = one @ C[:3, :3] @ one / 9.0
    K_e = one @ Ce[:3, :3] @ one / 9.0
    why = (row, regime, bulk, K_e, C.tolist())
    assert regime == 6.0 and reg_ref == "tension", why
    assert np.max(np.abs(C - C_ref)) <= T_SF_MIRROR * np.max(np.abs(C_ref)), (why, C_ref.tolist())
    if floored:
        assert abs(bulk / (1.0e-3 * K_e) - 1.0) <= T_SF_BULK, why
    else:
        assert abs(bulk) <= T_SF_BULK * 1.0e-3 * K_e, why
