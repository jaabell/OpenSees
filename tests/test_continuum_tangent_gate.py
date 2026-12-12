"""WP-265: CONTINUUM tangent gate -- K == d(resisting force)/d(u) at a plastic state.

The mutation gate's IDENT mode (SRC/Ladruno_mutation.h) replaces the element
tangent with the identity and leaves the resisting force exact. Most of the
CONTINUUM suite notices that only indirectly (a K = I solve that does not converge
or lands at the wrong response, or a K read at an ELASTIC state). Before WP-265 the
only CONTINUUM tests comparing K with a finite difference of the force were the
`-geom finite` and `-geom corot` ones, on elastic or path-independent states. A
subtly wrong tangent at a nonlinear state -- a symmetrized one, a dropped history
term -- was seen by nothing.

The rig, per formulation and material:

  * one distorted element on LadrunoJ2 (Voce + two Armstrong-Frederick terms), every
    DOF imposed by `sp` under the Lagrange handler: the constraint rows land u
    exactly whatever the tangent, so the rig cannot be fooled by a wrong K;
  * two COMMITTED steps along OTHER deformation modes (simple shear xy, then
    stretch + shear xz), then the probe to the target deformation. The path is
    non-proportional on purpose: there the AF backstress makes the consistent
    tangent genuinely unsymmetric, so a symmetrized tangent can be told apart
    (on a proportional path it is symmetric to 1e-16 and sym(K) passes);
  * the probe is either one more committed imposed step ("commit") or, for
    `-formulation eas`, a TRIAL state set with setNodeDisp on the committed path
    ("trial"; see _probe_trial and the quirk
    WP-265-eas-stiff-after-commit-is-a-zero-increment-tangent);
  * K = eleResponse('stiff') at the probe; the FD re-runs the same committed path
    (or, trial, re-sets the trial state) and perturbs only the probe target, so the
    central difference is the derivative of the trial map from the same committed
    history -- exactly what the consistent tangent is.

Asserted per leg: the probe is plastic (the FD departs from 'stiffInitial'), the
FD is unsymmetric (ASYM_MIN), and max|K - K_fd| <= tol * max|K| with tol about 100x
the measured error (TOL). Break-the-gate legs, in process: the elastic tangent,
the identity (the IDENT mutant) and the symmetrized sym(K) must all miss by more
than MISS_FACTOR x tol.

Material legs: "j2" (no damage); "lemaitre" (Lemaitre ductile damage, implicit);
"implex" (the same, `-implex`: D~ = D_n + dD_n frozen, LadrunoJ2.cpp:366 -- the
binary twin of tests/test_implex_tangent_gate_cpp.py). Under damage, ssp and uri
`-hourglass stiffness` FAIL: their hourglass force sHg*Kstab*u reads sHg =
damageScale() from the material's live trial damage while the tangent is sHg*Kstab
with no dsHg/du (LadrunoBrick.cpp, a pre-existing defect: issue #1187). Those
legs are strict xfail, so a fix turns them red until the marker goes.

Scope: small-strain (-geom linear) LadrunoBrick std/bbar/eas/ssp/uri(stiffness,
physical) and LadrunoBrick20 std, on J2 without damage for every formulation and
with Lemaitre damage (implicit and -implex) for all but ssp / uri-stiffness. Outside it: -geom corot (1.2e-2 against the FD, the documented
deferred bound of test_ladrunoBrick_corot.py) and -geom hypo (4.8e-2; no K-vs-FD
test anywhere).
"""
import numpy as np
import pytest

from _testbed import ops

pytestmark = [pytest.mark.zone_a]

_E, _NU = 200.0, 0.3
_K = _E / (3.0 * (1.0 - 2.0 * _NU))
_G = _E / (2.0 * (1.0 + _NU))

_CORNERS = [
    (0.00, 0.00, 0.00), (1.00, 0.10, 0.05), (1.10, 1.00, 0.00), (0.05, 0.95, 0.10),
    (0.00, 0.05, 1.00), (1.00, 0.00, 1.05), (1.05, 1.00, 1.10), (0.00, 1.00, 0.95),
]
_EDGES = [(1, 2), (2, 3), (3, 4), (4, 1), (5, 6), (6, 7), (7, 8), (8, 5),
          (1, 5), (2, 6), (3, 7), (4, 8)]

# the probe: stretch + shear + a per-node wiggle (yield strain ~ 0.0015)
_FBAR = np.array([[1.020, 0.008, -0.004],
                  [0.003, 0.990, 0.006],
                  [-0.002, 0.005, 1.012]])
_WIGGLE_AMP = 1.5e-3
# the committed path: two OTHER modes (non-proportional), each past yield
_F_PATH = (np.array([[1.000, 0.020, 0.000], [0.000, 1.000, 0.000], [0.000, 0.000, 1.000]]),
           np.array([[0.985, 0.000, 0.012], [0.000, 1.015, 0.000], [0.000, 0.000, 1.000]]))
FD_H = 1.0e-7
PLASTIC_MIN = 0.05          # max|K_fd - K_initial| / max|K_initial| at the probe
ASYM_MIN = 1.0e-5           # max|K_fd - K_fd^T| / max|K_fd|: the path must make K unsymmetric
MISS_FACTOR = 10.0          # a wrong tangent must miss by > MISS_FACTOR x tol

_J2 = ("LadrunoJ2", 1, _K, _G, "-iso", "voce", 0.30, 0.10, 20.0, 5.0,
       "-kin", 2, 8.0, 50.0, 4.0, 20.0)
_DMG = ("-damage", "lemaitre", 0.004, 1.0, 0.0, 0.9)
MATS = {"j2": _J2, "lemaitre": _J2 + _DMG, "implex": _J2 + _DMG + ("-implex",)}

# probe mode: "commit" = the probe is one more imposed, COMMITTED step and K is read
# after the commit (valid where getTangentStiff re-reads the material's last trial
# tangent); "trial" = setNodeDisp on the committed path, never committed (eas).
CASES = {
    "brick_std":  ("LadrunoBrick", ["-formulation", "std"], "commit"),
    "brick_bbar": ("LadrunoBrick", ["-formulation", "bbar"], "commit"),
    "brick_eas":  ("LadrunoBrick", ["-formulation", "eas"], "trial"),
    "brick_ssp":  ("LadrunoBrick", ["-formulation", "ssp"], "commit"),
    "brick_uri":  ("LadrunoBrick", ["-formulation", "uri", "-hourglass", "stiffness"], "commit"),
    "brick_uri_physical": ("LadrunoBrick", ["-formulation", "uri", "-hourglass", "physical"], "commit"),
    "brick20_std": ("LadrunoBrick20", [], "commit"),
}
# (case, material) -> tolerance, about 100x the error measured 2026-11-29 on the
# WP-265 MSVC build (ladrunoBuild 9487ef843), max|K - K_fd| / max|K| in the comments.
# An unlisted leg (the strict-xfail ones) uses 1e-5, so a fix shows up as an XPASS.
TOL = {
    ("brick_std", "j2"): 2e-8,           ("brick_std", "lemaitre"): 5e-8,           # 1.3e-10, 3.3e-10
    ("brick_std", "implex"): 2e-8,                                                  # 1.1e-10
    ("brick_bbar", "j2"): 3e-8,          ("brick_bbar", "lemaitre"): 5e-8,          # 2.3e-10, 4.5e-10
    ("brick_bbar", "implex"): 3e-8,                                                 # 2.0e-10
    ("brick_eas", "j2"): 1e-6,           ("brick_eas", "lemaitre"): 5e-5,           # 9.2e-9, 4.3e-7
    ("brick_eas", "implex"): 1e-6,                                                  # 9.2e-9
    ("brick_ssp", "j2"): 2e-8,                                                      # 1.6e-10
    ("brick_uri", "j2"): 2e-8,                                                      # 1.7e-10
    ("brick_uri_physical", "j2"): 2e-8,  ("brick_uri_physical", "lemaitre"): 5e-8,  # 1.2e-10, 3.2e-10
    ("brick_uri_physical", "implex"): 2e-8,                                         # 1.2e-10
    ("brick20_std", "j2"): 5e-9,         ("brick20_std", "lemaitre"): 2e-8,         # 3.7e-11, 1.3e-10
    ("brick20_std", "implex"): 5e-9,                                                # 3.5e-11
}
# the pre-existing hourglass-under-damage defect (see the module docstring)
XFAIL = {("brick_ssp", "lemaitre"), ("brick_ssp", "implex"),
         ("brick_uri", "lemaitre"), ("brick_uri", "implex")}


def _nodes(ele):
    nodes = {i + 1: c for i, c in enumerate(_CORNERS)}
    if ele == "LadrunoBrick20":
        for k, (a, b) in enumerate(_EDGES):
            ca, cb = np.array(_CORNERS[a - 1]), np.array(_CORNERS[b - 1])
            nodes[9 + k] = tuple(0.5 * (ca + cb))
    return nodes


def _affine(nodes, F):
    u = np.zeros(3 * len(nodes))
    for tag, X in nodes.items():
        u[3 * (tag - 1):3 * tag] = (F - np.eye(3)) @ np.asarray(X)
    return u


def _target(nodes):
    """Nodal displacement vector of the probe state (deterministic, no RNG)."""
    u = _affine(nodes, _FBAR)
    for tag in nodes:
        u[3 * (tag - 1):3 * tag] += _WIGGLE_AMP * np.array(
            [np.sin(3.1 * tag), np.cos(1.7 * tag), np.sin(2.3 * tag + 0.5)])
    return u


def _build(ele, args, nodes, mat):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for tag, (x, y, z) in nodes.items():
        ops.node(tag, x, y, z)
    ops.nDMaterial(*MATS[mat])
    ops.element(ele, 1, *sorted(nodes), 1, *args)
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


def _committed_path(ele, args, nodes, mat):
    _build(ele, args, nodes, mat)
    for k, F in enumerate(_F_PATH):
        _step_to(nodes, _affine(nodes, F), k)


def _read(n, want_k):
    f = np.array(ops.eleForce(1), dtype=float)
    if not want_k:
        return f
    K = np.array(ops.eleResponse(1, "stiff"), dtype=float)
    K0 = np.array(ops.eleResponse(1, "stiffInitial"), dtype=float)
    assert K.size == n * n and K0.size == n * n
    return f, K.reshape(n, n), K0.reshape(n, n)


def _probe_commit(ele, args, nodes, mat, u_probe, want_k=False):
    """Committed path, then the probe as one more imposed step (committed by
    analyze). Rebuilt per call, so every FD probe starts from a bit-identical
    committed history."""
    _committed_path(ele, args, nodes, mat)
    _step_to(nodes, u_probe, len(_F_PATH))
    return _read(len(u_probe), want_k)


def _probe_trial(nodes, u_probe, want_k=False):
    """The probe as a TRIAL state on the already-committed path (eas).

    `-formulation eas` re-solves its enhanced parameters and re-strains every GP on
    EVERY assembly (formEAStrue, called from getResistingForce and getTangentStiff
    alike), so after a commit 'stiff' is the tangent of a ZERO increment from the
    NEW committed state -- elastic here -- not the converged step's consistent
    tangent (measured on the commit rig: K == K_initial exactly at a plastic
    state). Because eas strains its GPs from the nodal trial displacements on
    every call, setNodeDisp alone drives it. WP-158 quirk: pass '-commit' on each
    component, or each call wipes the ones set before it; it commits the NODE,
    never the materials, which keep the path's committed history.
    """
    for tag in nodes:
        for d in range(3):
            ops.setNodeDisp(tag, d + 1, float(u_probe[3 * (tag - 1) + d]), "-commit")
    return _read(len(u_probe), want_k)


def _diag(case, mat="j2"):
    """The measurements the gate asserts on (also printed by hand when re-measuring)."""
    ele, args, mode = CASES[case]
    nodes = _nodes(ele)
    u = _target(nodes)
    if mode == "trial":
        _committed_path(ele, args, nodes, mat)      # once: trial probes never commit

        def probe(uu, want_k=False):
            return _probe_trial(nodes, uu, want_k)
    else:
        def probe(uu, want_k=False):
            return _probe_commit(ele, args, nodes, mat, uu, want_k)
    Kfd = np.zeros((len(u), len(u)))
    for d in range(len(u)):
        up = u.copy(); up[d] += FD_H
        um = u.copy(); um[d] -= FD_H
        Kfd[:, d] = (probe(up) - probe(um)) / (2.0 * FD_H)
    f0, K, K0 = probe(u, want_k=True)
    scale = np.abs(K).max()
    fds = np.abs(Kfd).max()
    Ksym = 0.5 * (K + K.T)
    return {"finite": float(np.isfinite(K).all() and np.isfinite(f0).all()),
            "plastic": np.abs(Kfd - K0).max() / np.abs(K0).max(),
            "asym_fd": np.abs(Kfd - Kfd.T).max() / fds,
            "err": np.abs(K - Kfd).max() / scale,
            "sym_err": np.abs(Ksym - Kfd).max() / scale,
            "ident_err": np.abs(np.eye(len(u)) - Kfd).max() / fds}


def _legs():
    out = []
    for case in sorted(CASES):
        for mat in MATS:
            marks = [pytest.mark.xfail(strict=True, reason="hourglass sHg*Kstab*u with live "
                                       "sHg = damageScale(): no dsHg/du in the tangent "
                                       "(pre-existing, issue #1187)")] \
                if (case, mat) in XFAIL else []
            out.append(pytest.param(case, mat, marks=marks, id=f"{case}-{mat}"))
    return out


@pytest.mark.parametrize("case,mat", _legs())
def test_continuum_tangent_matches_fd_at_a_plastic_state(case, mat):
    tol = TOL.get((case, mat), 1.0e-5)
    r = _diag(case, mat)
    assert r["finite"] == 1.0
    # the FD (not K, which IDENT replaces) proves the state is nonlinear
    assert r["plastic"] >= PLASTIC_MIN, (
        f"{case}/{mat}: probe not plastic enough (|K_fd-K0|/|K0| = {r['plastic']:.3e})")
    assert r["asym_fd"] >= ASYM_MIN, (
        f"{case}/{mat}: the FD tangent is symmetric ({r['asym_fd']:.2e}); a symmetrized "
        f"tangent would pass -- the path is not non-proportional enough")
    assert r["err"] <= tol, (
        f"{case}/{mat}: element tangent != FD of the resisting force at a plastic state: "
        f"max rel err {r['err']:.3e} (> {tol:.0e})")
    # break-the-gate legs, in process: the elastic tangent, the identity (the IDENT
    # mutant) and the symmetrized tangent must each miss by far more than tol
    for name in ("plastic", "ident_err", "sym_err"):
        assert r[name] >= MISS_FACTOR * tol, (
            f"{case}/{mat}: the '{name}' mutant misses by only {r[name]:.3e} (tol {tol:.0e})")
