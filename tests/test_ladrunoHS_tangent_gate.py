"""WP-268: LadrunoHS binary tangent gate -- element K == d(resisting force)/d(u) at a plastic state.

The C++ oracle (tests/test_ladruno_hs_dual_cpp.py) proves the KERNEL tangent against
dual numbers. This file checks the compiled material through an element, the way the
WP-265 CONTINUUM gate does for LadrunoJ2 (tests/test_continuum_tangent_gate.py on the
WP-265 branch):

  * one distorted LadrunoBrick (std) on LadrunoHS / LadrunoHSSmall, initial K0-type
    stress from -sig03, every DOF imposed by `sp` under the Lagrange handler (the
    constraint rows land u exactly whatever the tangent, so a wrong K cannot fool the rig);
  * two COMMITTED steps along OTHER deformation modes (compression + shear xy, then
    compression + shear xz), then the probe to the target deformation as one more
    committed step. The path is non-proportional, and HS is non-associated
    (psi = 10 < phi = 38), so the consistent tangent is unsymmetric: ASYM_MIN asserts it;
  * K = eleResponse('stiff') at the probe; the FD re-runs the same committed path and
    perturbs only the probe target (central, FD_H).

Legs (OCR 2 puts the rig in the shear+cap corner, OCR 8 in shear hardening):
  hs_corner       LadrunoHS, the shipped corner tangent (central-FD sens);
  hs_corner_dual  LadrunoHS -cornerSens dual (the WP-268 Dual<6> IFT sens);
  hs_shear        LadrunoHS, hand-coded regime-1 sens;
  hss_corner, hss_shear   LadrunoHSSmall, implicit;
  hs_implex       LadrunoHS -implex (G = Gur s_n: the tangent was already exact);
  hss_implex, hss_implex_shear   LadrunoHSSmall -implex: the WP-268 fix. Before it the
                material shipped C_e(G_sec) and dropped (kappa deps_v m + 2 deps_dev) (x) dG_sec/deps,
                18.5 % of the tangent at first loading (kernel gate); this leg is the
                binary twin of the IMPLEX lines of tests/ladruno_hs_dual_check.cpp.

Asserted per leg: the probe is plastic (the FD departs from 'stiffInitial'), the FD is
unsymmetric (ASYM_MIN), max|K - K_fd| <= TOL * max|K|. Break-the-gate, in process: the
initial (elastic) tangent and the symmetrized sym(K) must miss by > MISS_FACTOR x TOL.

TOL: ~100x the error measured with _diag() on the WP-268 build (see TOL).
Also the binary twin of the partial-reversal fix: on the pre-WP engine the implicit
HSsmall legs miss by 4.5-6.8 % (per Gauss point 1-13 %; quirk
WP-268-hssmall-dgsec-drops-the-reversal-projector).

Also here: -cornerSens parse guards, the stress of -cornerSens dual bit-identical to the
default along a plastic path (only the tangent may differ), and a database round trip
that proves the new wire field (kLadrunoHSWireSize 76 -> 77) travels.

WP-285 (G15, issue 1201): test_virgin_isotropic_cap_tangent_is_the_shear_limit is the binary
twin of the QTR0VT / QTR0VD kernel rows: the first tangent of an isotropic compression step
from a gamma_p-virgin isotropic -sig0 start (q_tr = 0, regime 3) against a ONE-SIDED FD2 of the
element force: exact along TXC (x = +1), and better than the pre-WP-285 cap-only tangent along
TXE and shear xy, where no q_tr = 0 tangent is exact.

WP-285 review round 1: test_default_corner_sens_is_fd pins the parser default (fd). A flip to dual
was reverted (no measured gain; the condensed PlateFiber leg of test_condensed_hssmall_paths_pinned,
which runs the default deck, refused at step 13 against the pin's 18 under it).
"""
import numpy as np
import pytest

from _testbed import ops

pytestmark = [pytest.mark.zone_a]

_CORNERS = [
    (0.00, 0.00, 0.00), (1.00, 0.10, 0.05), (1.10, 1.00, 0.00), (0.05, 0.95, 0.10),
    (0.00, 0.05, 1.00), (1.00, 0.00, 1.05), (1.05, 1.00, 1.10), (0.00, 1.00, 0.95),
]
# the probe: compression + shear + a per-node wiggle (yield strain ~ 5e-4 at this stress)
_FBAR = np.array([[0.9955, 0.0025, -0.0010],
                  [0.0010, 0.9990, 0.0015],
                  [-0.0005, 0.0010, 0.9985]])
_WIGGLE_AMP = 3.0e-4
# the committed path: two OTHER modes (non-proportional), each past yield
_F_PATH = (np.array([[0.9980, 0.0020, 0.0000], [0.0000, 0.9995, 0.0000], [0.0000, 0.0000, 0.9995]]),
           np.array([[0.9970, 0.0000, 0.0015], [0.0000, 0.9990, 0.0000], [0.0000, 0.0000, 0.9992]]))
FD_H = 1.0e-7
PLASTIC_MIN = 0.05
ASYM_MIN = 1.0e-5
MISS_FACTOR = 10.0

# WP-282 (G03): -ocrPath radial keeps the pre-G03 initial state of these decks bit for bit. The
# decks are tuned for regimes 4 (OCR 2) / 1 (OCR 8) and a corner at step 21; the K0nc default
# (anisotropic -sig03) moves step 21 to cap-only.
def _hs(ocr):
    return ("LadrunoHS", 1, 37000.0, 29600.0, 90000.0, 0.5, 5.0, 38.0, 10.0,
            "-K0nc", 0.38, "-OCR", ocr, "-sig03", 120.0, 60.0, 60.0, "-ocrPath", "radial")


def _hss(ocr):
    return ("LadrunoHSSmall", 1, 30000.0, 30000.0, 90000.0, 0.55, 0.0, 38.0, 10.0, 112500.0, 2.0e-4,
            "-K0nc", 0.38, "-OCR", ocr, "-sig03", 120.0, 60.0, 60.0, "-ocrPath", "radial")


_HS = _hs(2.0)
# OCR 2: every committed step and the probe sit in the shear+cap corner (regime 4: the
# corner sens); OCR 8: shear hardening (regime 1: the hand sens). Checked on the kernel
# with the homogeneous part of the rig's deformations.
MATS = {
    "hs_corner": _hs(2.0),
    "hs_corner_dual": _hs(2.0) + ("-cornerSens", "dual"),
    "hs_shear": _hs(8.0),
    "hss_corner": _hss(2.0),
    "hss_shear": _hss(8.0),
    "hs_implex": _hs(2.0) + ("-implex",),
    "hss_implex": _hss(2.0) + ("-implex",),
    "hss_implex_shear": _hss(8.0) + ("-implex",),
}
# max|K - K_fd| / max|K|, tol ~100x the error measured 2026-11-29 on the WP-268 MSVC
# build (ladrunoBuild 43110c52f); the pre-WP-268 engine (dist built 2026-11-15, HS kernel
# and material behaving as abdcf1026's) in brackets:
#   hs_shear 4.2e-10 [4.2e-10]   hs_corner 4.4e-9 [4.4e-9]   hs_corner_dual 9.5e-11 [n/a]
#   hs_implex 9.5e-12 [9.5e-12]  hss_shear 2.0e-9 [6.8e-2]   hss_corner 6.7e-9 [4.5e-2]
#   hss_implex 2.0e-9 [8.5e-2]   hss_implex_shear 2.0e-9 [8.5e-2]
# The HSsmall brackets are the partial-reversal dG_sec/deps defect (implicit) plus the
# dropped (kappa deps_v m + 2 deps_dev) (x) dG_sec/deps IMPL-EX term: 1e5-1e7 x the tol.
TOL = {
    "hs_shear": 5e-8,
    "hs_corner": 5e-7,
    "hs_corner_dual": 1e-9,   # review m3: below the FD corner's 4.4e-9, so an ignored flag fails
    "hs_implex": 1e-9,
    "hss_shear": 2e-7,
    "hss_corner": 7e-7,
    "hss_implex": 2e-7,
    "hss_implex_shear": 2e-7,
}
# The HS IMPL-EX map is affine in the strain (G = Gur s_n from the committed stress):
# its tangent is symmetric and close to 'stiffInitial', so the plastic / asymmetry /
# sym(K) legs do not apply to it; K == K_fd and the initial-tangent miss still do.
AFFINE = {"hs_implex"}


def _nodes():
    return {i + 1: c for i, c in enumerate(_CORNERS)}


def _affine(nodes, F):
    u = np.zeros(3 * len(nodes))
    for tag, X in nodes.items():
        u[3 * (tag - 1):3 * tag] = (F - np.eye(3)) @ np.asarray(X)
    return u


def _target(nodes):
    u = _affine(nodes, _FBAR)
    for tag in nodes:
        u[3 * (tag - 1):3 * tag] += _WIGGLE_AMP * np.array(
            [np.sin(3.1 * tag), np.cos(1.7 * tag), np.sin(2.3 * tag + 0.5)])
    return u


def _build(nodes, mat):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for tag, (x, y, z) in nodes.items():
        ops.node(tag, x, y, z)
    ops.nDMaterial(*MATS[mat])
    ops.element("LadrunoBrick", 1, *sorted(nodes), 1, "-formulation", "std")
    ops.constraints("Lagrange")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", 1.0e-12, 50, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    ops.timeSeries("Constant", 1)


def _step_to(nodes, u, k):
    pat = 100 + k
    ops.pattern("Plain", pat, 1)
    for tag in nodes:
        for d in range(3):
            ops.sp(tag, d + 1, float(u[3 * (tag - 1) + d]))
    assert ops.analyze(1) == 0, f"imposed step {k} failed"
    ops.remove("loadPattern", pat)


def _probe(nodes, mat, u_probe, want_k=False):
    """Committed path, then the probe as one more imposed, committed step. Rebuilt per
    call, so every FD probe starts from a bit-identical committed history."""
    _build(nodes, mat)
    for k, F in enumerate(_F_PATH):
        _step_to(nodes, _affine(nodes, F), k)
    _step_to(nodes, u_probe, len(_F_PATH))
    f = np.array(ops.eleForce(1), dtype=float)
    if not want_k:
        return f
    n = len(u_probe)
    K = np.array(ops.eleResponse(1, "stiff"), dtype=float).reshape(n, n)
    K0 = np.array(ops.eleResponse(1, "stiffInitial"), dtype=float).reshape(n, n)
    return f, K, K0


def _diag(mat):
    """The measurements the gate asserts on (also printed by hand when re-measuring)."""
    nodes = _nodes()
    u = _target(nodes)
    Kfd = np.zeros((len(u), len(u)))
    for d in range(len(u)):
        up = u.copy(); up[d] += FD_H
        um = u.copy(); um[d] -= FD_H
        Kfd[:, d] = (_probe(nodes, mat, up) - _probe(nodes, mat, um)) / (2.0 * FD_H)
    f0, K, K0 = _probe(nodes, mat, u, want_k=True)
    scale = np.abs(K).max()
    fds = np.abs(Kfd).max()
    Ksym = 0.5 * (K + K.T)
    return {"finite": float(np.isfinite(K).all() and np.isfinite(f0).all()),
            "plastic": np.abs(Kfd - K0).max() / np.abs(K0).max(),
            "asym_fd": np.abs(Kfd - Kfd.T).max() / fds,
            "err": np.abs(K - Kfd).max() / scale,
            "sym_err": np.abs(Ksym - Kfd).max() / scale,
            "init_err": np.abs(K0 - Kfd).max() / fds}


@pytest.mark.parametrize("mat", sorted(MATS))
def test_hs_tangent_matches_fd_at_plastic_state(mat):
    m = _diag(mat)
    tol = TOL[mat]
    assert m["finite"] == 1.0
    assert m["err"] <= tol, f"{mat}: max|K - K_fd|/max|K| = {m['err']:.3e} > {tol:.0e}"
    assert m["init_err"] > MISS_FACTOR * tol, f"{mat}: stiffInitial passes ({m['init_err']:.3e})"
    if mat in AFFINE:
        return
    assert m["plastic"] > PLASTIC_MIN, f"{mat}: probe not plastic ({m['plastic']:.3e})"
    assert m["asym_fd"] > ASYM_MIN, f"{mat}: FD symmetric ({m['asym_fd']:.3e}); the gate cannot see sym(K)"
    # break-the-gate
    assert m["sym_err"] > MISS_FACTOR * tol, f"{mat}: sym(K) passes ({m['sym_err']:.3e})"


# WP-285 (G15, issue 1201): binary twin of the QTR0VT / QTR0VD rows of tests/ladruno_hs_dual_check.cpp.
# A gamma_p-virgin isotropic start (-sig0 100, OCR 1: committed gamma_p 0) and one isotropic
# compression step: q_tr = 0, the isotropic branch, regime 3 at every Gauss point. Any q > 0 there
# activates shear, so the one-sided limit of the tangent is the shear+cap return; the branch
# shipped the cap-only limit (the deviatoric block 0.753 / 0.631 = 1.19 x too stiff on this deck).
_G15_CUBE = {1: (0.0, 0.0, 0.0), 2: (1.0, 0.0, 0.0), 3: (1.0, 1.0, 0.0), 4: (0.0, 1.0, 0.0),
             5: (0.0, 0.0, 1.0), 6: (1.0, 0.0, 1.0), 7: (1.0, 1.0, 1.0), 8: (0.0, 1.0, 1.0)}
_G15_MAT = ("LadrunoHS", 1, 37000.0, 29600.0, 90000.0, 0.5, 5.0, 38.0, 10.0, "-K0nc", 0.38, "-sig0", 100.0)
_G15_EPS_ISO = -2.0e-3   # tension-positive: isotropic compression
# deformation-gradient modes G (u = G X), tension-positive. txc = diag(1, 1, -2) is TXC about z
# (x = +1, the kernel's q = 0 Lode convention), where the limit is a linear map: gated at 1e-6, the
# WP-268 QTR0 tolerance (the kernel-level twin measures 4.4e-10 on a one-sided FD2).
_G15_MODES = {"txc": np.diag([1.0, 1.0, -2.0]), "txe": np.diag([-1.0, -1.0, 2.0]),
              "sxy": np.array([[0.0, 0.5, 0.0], [0.5, 0.0, 0.0], [0.0, 0.0, 0.0]])}
_G15_TOL_TXC = 1.0e-6
# Off x = +-1 no q_tr = 0 tangent is exact (the limit depends on the perturbation's Lode angle); the
# criterion is "better than the pre-WP-285 tangent": max|K d - FD2| / max|FD2| measured on the
# pre-fix engine (ladrunoBuild b328fadf0 = source 85479c9fa: txe 3.883134e-1, sxy 2.588756e-1 at
# h = 1e-7 and 1e-8, txc 1.941567e-1), rounded down, strict '<'.
_G15_PRE_FIX = {"txe": 3.883e-1, "sxy": 2.588e-1}


def _g15_probe(u, want_k=False):
    """ONE imposed step from the start state, on a model rebuilt per call: every FD point is an
    evaluation of the same return-map step (same committed start, a different trial strain), not
    a continuation from another committed point. The start is asserted before the step."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for tag, X in _G15_CUBE.items():
        ops.node(tag, *X)
    ops.nDMaterial(*_G15_MAT)
    ops.element("LadrunoBrick", 1, *sorted(_G15_CUBE), 1, "-formulation", "std")
    for g in range(1, 9):   # committed start: exactly isotropic (q = 0) and gamma_p-virgin
        assert list(ops.eleResponse(1, "material", g, "stress")) == [-100.0, -100.0, -100.0, 0.0, 0.0, 0.0]
        assert ops.eleResponse(1, "material", g, "gamma_p")[0] == 0.0
    ops.constraints("Lagrange")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", 1.0e-12, 50, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 100, 1)
    for tag in _G15_CUBE:
        for d in range(3):
            ops.sp(tag, d + 1, float(u[3 * (tag - 1) + d]))
    assert ops.analyze(1) == 0
    f = np.array(ops.eleForce(1), dtype=float)
    reg = [int(ops.eleResponse(1, "material", g, "regime")[0]) for g in range(1, 9)]
    gp = [ops.eleResponse(1, "material", g, "gamma_p")[0] for g in range(1, 9)]
    if not want_k:
        return f, reg
    K = np.array(ops.eleResponse(1, "stiff"), dtype=float).reshape(len(u), len(u))
    return f, reg, gp, K


def test_virgin_isotropic_cap_tangent_is_the_shear_limit():
    u0 = _affine(_G15_CUBE, (1.0 + _G15_EPS_ISO) * np.eye(3))
    f0, reg0, gp0, K = _g15_probe(u0, want_k=True)
    # guard against a vacuous pass: the probe IS the q_tr = 0 isotropic cap branch, gamma_p-virgin
    assert reg0 == [3] * 8, reg0
    assert gp0 == [0.0] * 8, gp0
    errs = {}
    for name, G in _G15_MODES.items():
        d = _affine(_G15_CUBE, np.eye(3) + G)
        for h in (1.0e-7, 1.0e-8):
            f1, r1 = _g15_probe(u0 + h * d)
            f2, r2 = _g15_probe(u0 + 2.0 * h * d)
            assert r1 == [4] * 8 and r2 == [4] * 8, (name, h, r1, r2)   # q > 0: shear+cap
            fd = (-3.0 * f0 + 4.0 * f1 - f2) / (2.0 * h)   # one-sided: a central FD straddles q = 0
            errs[(name, h)] = np.abs(K @ d - fd).max() / np.abs(fd).max()
    for h in (1.0e-7, 1.0e-8):
        e = errs[("txc", h)]
        assert e <= _G15_TOL_TXC, f"txc h={h:.0e}: |K d - FD2| / |FD2| = {e:.3e} > {_G15_TOL_TXC:.0e}"
        for name, pre in _G15_PRE_FIX.items():
            e = errs[(name, h)]
            assert e < pre, f"{name} h={h:.0e}: {e:.4e} not below the pre-WP-285 {pre:.3e}"


def test_corner_sens_parse_guards():
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    with pytest.raises(Exception):
        ops.nDMaterial(*(_HS + ("-cornerSens", "bogus")))
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    with pytest.raises(Exception):
        ops.nDMaterial(*(_HS + ("-cornerSens",)))
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    ops.nDMaterial(*(_HS + ("-cornerSens", "fd")))
    ops.nDMaterial(*((_HS[0], 2) + _HS[2:] + ("-cornerSens", "dual")))


def test_default_corner_sens_is_fd():
    """WP-285 review round 1: the parser default of -cornerSens is fd (tangentMode 0 at every Gauss
    point); -cornerSens dual selects 1. A WP-285 commit (ab2ad72ac) had flipped the default to dual
    with no measured gain and a regression of the condensed PlateFiber leg (quirk
    WP-268-hs-corner-fd-sens-straddles-cap-kink, follow-up); the review reverted it, and flipping it
    is the owner's decision. On the flipped build (ladrunoBuild 60e361f2c, source e86a8a3f8) the
    default deck reads [1.0] at 8 Gauss points."""
    cube = {1: (0, 0, 0), 2: (1, 0, 0), 3: (1, 1, 0), 4: (0, 1, 0),
            5: (0, 0, 1), 6: (1, 0, 1), 7: (1, 1, 1), 8: (0, 1, 1)}

    def modes(extra):
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 3)
        for n, xyz in cube.items():
            ops.node(n, *map(float, xyz))
        ops.nDMaterial(*(_HS + extra))
        ops.element("stdBrick", 1, 1, 2, 3, 4, 5, 6, 7, 8, 1)
        out = [list(ops.eleResponse(1, "material", gp, "tangentMode")) for gp in range(1, 9)]
        ops.wipe()
        return out

    assert modes(()) == [[0.0]] * 8, "the default -cornerSens is not fd"
    assert modes(("-cornerSens", "fd")) == [[0.0]] * 8
    assert modes(("-cornerSens", "dual")) == [[1.0]] * 8


def _path_stresses(mat_args):
    """Prescribed homogeneous strain path on a unit stdBrick; material stress per step."""
    cube = {1: (0, 0, 0), 2: (1, 0, 0), 3: (1, 1, 0), 4: (0, 1, 0),
            5: (0, 0, 1), 6: (1, 0, 1), 7: (1, 1, 1), 8: (0, 1, 1)}
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for n, xyz in cube.items():
        ops.node(n, *xyz)
        ops.fix(n, 1, 1, 1)
    ops.nDMaterial(*mat_args)
    ops.element("stdBrick", 1, 1, 2, 3, 4, 5, 6, 7, 8, 1)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-10, 20, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    out = []
    for k in range(1, 41):
        t = k / 40.0
        exx, eyy, ezz = -6.0e-3 * t, -1.0e-3 * t, -1.5e-3 * t
        gxy, gyz, gxz = 2.0e-3 * np.sin(4 * t), 5.0e-4 * t, -8.0e-4 * t
        for n, (x, y, z) in cube.items():
            ops.setNodeDisp(n, 1, exx * x + 0.5 * gxy * y + 0.5 * gxz * z, "-commit")
            ops.setNodeDisp(n, 2, 0.5 * gxy * x + eyy * y + 0.5 * gyz * z, "-commit")
            ops.setNodeDisp(n, 3, 0.5 * gxz * x + 0.5 * gyz * y + ezz * z, "-commit")
        assert ops.analyze(1) == 0
        out.append((list(ops.eleResponse(1, "material", 1, "stress")),
                    int(ops.eleResponse(1, "material", 1, "regime")[0])))
    return out


def test_corner_sens_dual_leaves_stress_bit_identical():
    """-cornerSens dual changes the tangent only: the stress path is bit-identical."""
    a = _path_stresses(_HS)
    b = _path_stresses(_HS + ("-cornerSens", "dual"))
    assert [r for _, r in a] == [r for _, r in b]
    assert any(r in (4, 5) for _, r in a), "the path never reaches a corner regime"
    for (sa, _), (sb, _) in zip(a, b):
        assert sa == sb   # exact equality, not approx


def test_corner_sens_survives_database_roundtrip():
    """kLadrunoHSWireSize 76 -> 77: corner_sens is sent and received.

    The tangent is NOT on the wire: recvSelf rebuilds Dtan_ as the initial tangent by
    design (pre-WP-268), so the round trip is judged on the NEXT step's tangent. Build
    with -cornerSens dual, save, restore onto a skeleton built with -cornerSens fd, take
    one more (corner-regime) step: that tangent must be the continuous dual run's bit for
    bit, and fd and dual must differ there, or the leg could not see a lost field.
    Measured on the WP-268 build (43110c52f): |fd - dual| / max = 2.5e-9; restored vs
    continuous dual 0 (and the reverse direction, fd onto a dual skeleton, 0).
    A database written by the pre-WP-268 binary (76 doubles) fails CLOSED with this build
    (FileDatastore keys vectors by size: "Domain::recv - Ele ... failed in recvSelf()" and
    restore raises). The fork keeps no legacy wire for this material.
    """
    import os
    import tempfile

    cube = {1: (0, 0, 0), 2: (1, 0, 0), 3: (1, 1, 0), 4: (0, 1, 0),
            5: (0, 0, 1), 6: (1, 0, 1), 7: (1, 1, 1), 8: (0, 1, 1)}

    def skeleton(flag):
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 3)
        for n, xyz in cube.items():
            ops.node(n, *xyz)
            ops.fix(n, 1, 1, 1)
        ops.nDMaterial(*(_HS + ("-cornerSens", flag)))
        ops.element("stdBrick", 1, 1, 2, 3, 4, 5, 6, 7, 8, 1)
        ops.system("FullGeneral")
        ops.numberer("Plain")
        ops.constraints("Plain")
        ops.test("NormDispIncr", 1.0e-10, 20, 0)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0)
        ops.analysis("Static")

    def step(k):
        t = k / 40.0
        exx, eyy, ezz = -6.0e-3 * t, -1.0e-3 * t, -1.5e-3 * t
        gxy, gyz, gxz = 2.0e-3 * np.sin(4 * t), 5.0e-4 * t, -8.0e-4 * t
        for n, (x, y, z) in cube.items():
            ops.setNodeDisp(n, 1, exx * x + 0.5 * gxy * y + 0.5 * gxz * z, "-commit")
            ops.setNodeDisp(n, 2, 0.5 * gxy * x + eyy * y + 0.5 * gyz * z, "-commit")
            ops.setNodeDisp(n, 3, 0.5 * gxz * x + 0.5 * gyz * y + ezz * z, "-commit")
        assert ops.analyze(1) == 0

    def tangent():
        return np.array(ops.eleResponse(1, "material", 1, "tangent"), dtype=float)

    def continuous(flag, n=21):
        skeleton(flag)
        for k in range(1, n + 1):
            step(k)
        reg = int(ops.eleResponse(1, "material", 1, "regime")[0])
        return tangent(), reg

    def restored(build_flag, skel_flag, n=20):
        with tempfile.TemporaryDirectory(prefix="ladruno_hs268_", ignore_cleanup_errors=True) as td:
            db = os.path.join(td, "hs")
            skeleton(build_flag)
            for k in range(1, n + 1):
                step(k)
            try:
                ops.database("File", db)
            except Exception as exc:  # noqa: BLE001 - build without FE_Datastore
                pytest.skip(f"database() unsupported in this build: {exc}")
            ops.save(1)
            ops.wipe()
            skeleton(skel_flag)
            ops.database("File", db)
            ops.restore(1)
            step(n + 1)
            C = tangent()
            ops.wipe()   # release the FE_Datastore file handles before cleanup
        return C

    C_dual, reg = continuous("dual")
    C_fd, _ = continuous("fd")
    assert reg in (4, 5), f"step 21 is not in a corner regime ({reg})"
    scale = np.abs(C_dual).max()
    assert np.abs(C_fd - C_dual).max() / scale > 1e-10, "fd and dual agree: the leg cannot see the field"
    assert np.array_equal(restored("dual", "fd"), C_dual)
    assert np.array_equal(restored("fd", "dual"), C_fd)


# WP-268 review m6: the one stress path WP-268 can move, pinned against the pre-WP engine
# PlateFiber, implicit, amplitude >= 1.5e-3: the shell's condensed HSsmall run is
# ill-conditioned there. The pre-WP engine REFUSES mid-path (steps 11 and 18), the two
# engines separate at one step and stay ~1.6e-4 apart. PlaneStress with the same membrane
# strain does not; pre-existing, issue #1202. Only
# no-regression is asserted: the WP-268 engine must get at least as far.
_UNSTABLE = {"PlateFiber|implex=0|amp=0.0015", "PlateFiber|implex=0|amp=0.004"}
# WP-285 (G07 floor, owner decision 2026-12-10): the implicit PlaneStress paths that cross the
# tension cutoff (amp 1.5e-3: regime 6 at steps 9-15 and 31-37; 4e-3: 7-15 and 29-37) pass fully
# detached tension returns, whose tangent now carries 1e-3 C_e; the sigma_33 condensation slope
# changes there and the paths move by 1.5e-11 / 3.0e-11 of their scale (A/B on one tree, the
# pre-floor engine within 1.8e-15 of the pin). The fixture re-pins them ("repinned", the floored
# engine) and they are held to the re-pin at the unchanged 1e-12, and to the pre-WP-268 path at the
# floor's bound declared before the run: the condensation Newton's own tolerance,
# LadrunoHS::setTrialStrain tol22 = 1e-10 max(1, |sig|).
_FLOOR_MOVE_TOL = 1.0e-10


def test_condensed_hssmall_paths_pinned():
    """Implicit HSsmall in PlaneStress / PlateFiber: the sigma_33 condensation Newton reads its
    slope from C_alg[2][2], which WP-268 changed at partial resets, so these paths may move
    at tolerance level (pinned at 1e-12; measured <= 6.3e-15 on 43110c52f). Under -implex
    the slope is kept (d22Slope_): PlaneStress bit-identical, PlateFiber <= 1.5e-14.
    Fixture written by the pre-WP-268 engine (tests/ladruno_hs_condensed_paths.py); the two
    implicit PlaneStress paths through the tension cutoff are re-pinned by WP-285's G07 floor
    (see _FLOOR_MOVE_TOL above)."""
    import json
    import os

    import ladruno_hs_condensed_paths as cp

    pin = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "ladruno_hs_condensed_pin.json")
    with open(pin, encoding="utf-8") as f:
        data = json.load(f)
    ref, repinned = data["paths"], data.get("repinned", {})
    assert sorted(repinned) == ["PlaneStress|implex=0|amp=0.0015", "PlaneStress|implex=0|amp=0.004"]
    new = cp.paths(ops)
    assert set(new) == set(ref)
    for key, rows in repinned.items():   # WP-285 G07 floor: the pre-WP-268 path, within the declared bound
        a = ref[key]
        b = [r for r in new[key] if r[0] != "failed"]
        assert len(b) == len(a) == len(rows), key
        scale = max(abs(v) for r in a for v in r)
        dev = max(abs(x - y) for r, s in zip(a, b) for x, y in zip(r, s))
        assert dev <= _FLOOR_MOVE_TOL * max(1.0, scale), f"{key}: {dev / scale:.2e} from the pre-WP-268 path"
    for key, old_rows in ref.items():
        old_rows = repinned.get(key, old_rows)
        new_rows = new[key]
        old_fail = [r[1] for r in old_rows if r[0] == "failed"]
        new_fail = [r[1] for r in new_rows if r[0] == "failed"]
        if key in _UNSTABLE:
            reach_old = old_fail[0] if old_fail else cp.NSTEP + 1
            reach_new = new_fail[0] if new_fail else cp.NSTEP + 1
            assert reach_new >= reach_old, f"{key}: refuses at step {reach_new}, pre-WP at {reach_old}"
            continue
        assert old_fail == new_fail, f"{key}: refusal changed ({old_fail} -> {new_fail})"
        a = [r for r in old_rows if r[0] != "failed"]
        b = [r for r in new_rows if r[0] != "failed"]
        scale = max(abs(v) for r in a for v in r)
        dev = max(abs(x - y) for r, s in zip(a, b) for x, y in zip(r, s))
        assert dev <= 1e-12 * scale, f"{key}: {dev / scale:.2e} relative to the pre-WP path"
