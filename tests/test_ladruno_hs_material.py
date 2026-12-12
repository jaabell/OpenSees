# ------------------------------------------------------------------------------
# Ladruno OpenSees fork — file added by the Ladruno project
# Author:    Nicolas Mora Bowen — APE Ingenieria (ladruno.com)
# Provenance: Original fork-authored source; not present in upstream OpenSees.
# License:   See root LICENSE.md (upstream academic/non-commercial terms apply
#            to upstream-derived portions; fork additions are (c) the author).
# ------------------------------------------------------------------------------
"""Zone-A OpenSeesPy + Tcl verification battery for LadrunoHS / LadrunoHSSmall (WP-210, classTag 33029).

Validates the full 4-tier Hardening Soil (Schanz, Vermeer & Bonnier 1999) + HSsmall
(Benz 2007) + Matsuoka-Nakai smooth Lode cross-section (Panteghini & Lagioia 2014)
campaign through the compiled OpenSees binaries (dist/bin/opensees.pyd and dist/bin/OpenSees.exe):

  * Tier 1 (T0m): Parser fail-closed guards, wild-increment refusal & WP-99 commit latch,
                  all response channels, and 3D prescribed-strain parity vs Python oracle.
  * Tier 2 (T1):  Hostun sand virgin oedometer (Eoed_ref, K0nc = 1 - sin(phi)) + unload,
                  CIDC drained triaxial compression (mc == mn parity in TXC, Rowe dilatancy +
                  emax cutoff), HSsmall cyclic simple shear (G0 reset on reversal), and
                  Python vs OpenSees.exe Tcl parity.
  * Tier 3 (T2):  Plane-strain biaxial & strip-footing BVP demonstrating that -lodeShape mn
                  strictly bounds -lodeShape mc from above (while coinciding in TXC/TXE),
                  stage 0 -> 1 (updateMaterialStage) gravity-to-plastic transition, -implex
                  extrapolation, all 5 dimensional views (ThreeDimensional, PlaneStrain,
                  AxiSymmetric, PlaneStress, PlateFiber), and 2-round FileDatastore
                  sendSelf/recvSelf checkpoint/restore.
"""

from __future__ import annotations

import math
import os
import subprocess
import sys
import tempfile

import numpy as np
import pytest

from _testbed import ops
from _testbed.roundtrip import database_roundtrip, setresponse_smoke

sys.path.insert(0, os.path.dirname(__file__))
import ladruno_hs_reference as ref  # noqa: E402

pytestmark = [pytest.mark.zone_a]

_CUBE = {
    1: (0.0, 0.0, 0.0),
    2: (1.0, 0.0, 0.0),
    3: (1.0, 1.0, 0.0),
    4: (0.0, 1.0, 0.0),
    5: (0.0, 0.0, 1.0),
    6: (1.0, 0.0, 1.0),
    7: (1.0, 1.0, 1.0),
    8: (0.0, 1.0, 1.0),
}

_REGIME_NAME_TO_CODE = {
    "elastic": 0,
    "shear": 1,
    "failure": 2,
    "cap": 3,
    "shear_cap": 4,
    "failure_cap": 5,
    "tension": 6,
}


def _hostun_args(tag: int = 1, **kw) -> list:
    """Build argument list for nDMaterial LadrunoHS / LadrunoHSSmall."""
    cmd = kw.pop("cmd", "LadrunoHS")
    E50 = kw.pop("E50_ref", 35000.0)
    Eoed = kw.pop("Eoed_ref", 35000.0)
    Eur = kw.pop("Eur_ref", 105000.0)
    m = kw.pop("m", 0.5)
    c = kw.pop("c", 0.0)
    phi = kw.pop("phi", 42.0)
    psi = kw.pop("psi", 12.0)
    args = [cmd, tag, E50, Eoed, Eur, m, c, phi, psi]
    if cmd == "LadrunoHSSmall":
        g0, gam07 = kw.pop("smallStrain")
        args += [g0, gam07]
    elif "smallStrain" in kw:
        g0, gam07 = kw.pop("smallStrain")
        args += ["-smallStrain", g0, gam07]
    if "nu" in kw:
        args += ["-nu", kw.pop("nu")]
    if "pref" in kw:
        args += ["-pref", kw.pop("pref")]
    if "Rf" in kw:
        args += ["-Rf", kw.pop("Rf")]
    if "K0nc" in kw:
        args += ["-K0nc", kw.pop("K0nc")]
    if "sigmat" in kw:
        args += ["-sigmat", kw.pop("sigmat")]
    if "OCR" in kw:
        args += ["-OCR", kw.pop("OCR")]
    if "pop" in kw:
        args += ["-pop", kw.pop("pop")]
    if "ocrPath" in kw:                       # WP-282 (G03)
        args += ["-ocrPath", kw.pop("ocrPath")]
    if "e0" in kw:
        args += ["-e0", kw.pop("e0")]
    if "emax" in kw:
        args += ["-emax", kw.pop("emax")]
    if "rho" in kw:
        args += ["-rho", kw.pop("rho")]
    if "lodeShape" in kw:
        args += ["-lodeShape", kw.pop("lodeShape")]
    if "stiffStress" in kw:
        args += ["-stiffStress", kw.pop("stiffStress")]
    if "alphaCap" in kw:
        args += ["-alphaCap", kw.pop("alphaCap")]
    if "betaCap" in kw:
        args += ["-betaCap", kw.pop("betaCap")]
    if "pMinRatio" in kw:                     # WP-282 (G19)
        args += ["-pMinRatio", kw.pop("pMinRatio")]
    if "sig0" in kw:
        args += ["-sig0", kw.pop("sig0")]
    if "sig03" in kw:
        s11, s22, s33 = kw.pop("sig03")
        args += ["-sig03", s11, s22, s33]
    if "stage" in kw:
        args += ["-stage", kw.pop("stage")]
    if kw.pop("implex", False):
        args += ["-implex"]
    assert not kw, f"Unconsumed keyword args: {kw}"
    return args


def _build_prescribed_cube(mat_args: list):
    """Single stdBrick unit cube with all 8 nodes prescribed (homogeneous strain probe)."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for n, xyz in _CUBE.items():
        ops.node(n, *xyz)
        ops.fix(n, 1, 1, 1)
    ops.nDMaterial(*mat_args)
    ops.element("stdBrick", 1, 1, 2, 3, 4, 5, 6, 7, 8, mat_args[1])
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-10, 20, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")


def _impose_cube_strain_open(eps6_open: np.ndarray) -> int:
    """Prescribe nodal displacements on the unit cube for OpenSees (tension-positive) Voigt strain."""
    exx, eyy, ezz, gxy, gyz, gxz = [float(v) for v in eps6_open]
    for n, (x, y, z) in _CUBE.items():
        ux = exx * x + 0.5 * gxy * y + 0.5 * gxz * z
        uy = 0.5 * gxy * x + eyy * y + 0.5 * gyz * z
        uz = 0.5 * gxz * x + 0.5 * gyz * y + ezz * z
        ops.setNodeDisp(n, 1, ux, "-commit")
        ops.setNodeDisp(n, 2, uy, "-commit")
        ops.setNodeDisp(n, 3, uz, "-commit")
    return ops.analyze(1)


# ==============================================================================
# Tier 1 (T0m): Parser Guards, Wild-Increment Refusal, Responses & Oracle Parity
# ==============================================================================


def test_parser_fail_closed_guards():
    """Verify parser rejects invalid parameters, unknown flags, and malformed options."""
    bad_cases = [
        # Missing required args
        ["LadrunoHS", 1, 35000.0, 35000.0],
        # Non-positive E50_ref
        _hostun_args(1, E50_ref=0.0),
        # Eur_ref < E50_ref
        _hostun_args(1, E50_ref=35000.0, Eur_ref=20000.0),
        # Eur_ref > E50_ref but Eur_ref < 1.001 * Ei_ref (Ei_ref = 2*35000/(2-0.9) = 63636.36)
        _hostun_args(1, E50_ref=35000.0, Eur_ref=50000.0, Rf=0.9),
        # m outside [0, 1]
        _hostun_args(1, m=1.2),
        _hostun_args(1, m=-0.1),
        # phi out of (0, 89)
        _hostun_args(1, phi=0.0),
        _hostun_args(1, phi=89.5),
        # psi out of [0, phi]
        _hostun_args(1, phi=30.0, psi=35.0),
        _hostun_args(1, phi=30.0, psi=-1.0),
        # nu out of (-1, 0.5)
        _hostun_args(1, nu=0.5),
        # Rf out of (0, 1]
        _hostun_args(1, Rf=0.0),
        _hostun_args(1, Rf=1.05),
        # OCR < 1
        _hostun_args(1, OCR=0.8),
        # Unknown flag
        _hostun_args(1) + ["-bogusFlag", 1.0],
        # Unknown lodeShape
        _hostun_args(1, lodeShape="vonMises"),
        # Unknown stiffStress
        _hostun_args(1, stiffStress="octahedral"),
        # LadrunoHSSmall without G0_ref / gamma_07
        ["LadrunoHSSmall", 1, 35000.0, 35000.0, 105000.0, 0.5, 0.0, 42.0, 12.0],
        # -smallStrain with non-positive G0_ref
        _hostun_args(1, smallStrain=(0.0, 1.5e-4)),
        # Negative -sig0
        _hostun_args(1, sig0=-100.0),
    ]
    for case in bad_cases:
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 3)
        with pytest.raises(Exception):
            ops.nDMaterial(*case)


def test_prescribed_cube_matches_python_oracle_mc_and_mn():
    """Drive a 3D stdBrick through general 3D compression + shear and compare GP1 to Python oracle."""
    for shape in ("mc", "mn"):
        p = ref.HSParams(
            E50_ref=35000.0,
            Eoed_ref=35000.0,
            Eur_ref=105000.0,
            m=0.5,
            c=5.0,
            phi_deg=38.0,
            psi_deg=8.0,
            nu_ur=0.2,
            p_ref=100.0,
            Rf=0.9,
            OCR=1.2,
            e0=0.65,
            emax=0.85,
            lode_shape=shape,
            use_small_strain=True,
            G0_ref=140000.0,
            gamma_07=2.0e-4,
        )
        sig0_comp = np.array([100.0, 80.0, 120.0, 0.0, 0.0, 0.0])
        # WP-282 (G03): an anisotropic -sig03 with OCR > 1 starts on the K0nc line (the default)
        st = ref.initialize_state_with_history(p, sig0_comp, path="k0nc")

        _build_prescribed_cube(
            _hostun_args(
                1,
                E50_ref=35000.0,
                Eoed_ref=35000.0,
                Eur_ref=105000.0,
                m=0.5,
                c=5.0,
                phi=38.0,
                psi=8.0,
                nu=0.2,
                pref=100.0,
                Rf=0.9,
                OCR=1.2,
                e0=0.65,
                emax=0.85,
                lodeShape=shape,
                smallStrain=(140000.0, 2.0e-4),
                sig03=(100.0, 80.0, 120.0),
            )
        )

        # Check all response channels before stepping
        setresponse_smoke(
            1,
            [
                ("material", 1, "stress"),
                ("material", 1, "strain"),
                ("material", 1, "tangent"),
                ("material", 1, "state"),
                ("material", 1, "gamma_p"),
                ("material", 1, "pp"),
                ("material", 1, "voidRatio"),
                ("material", 1, "regime"),
                ("material", 1, "capParams"),
            ],
        )

        cap_ops = np.array(ops.eleResponse(1, "material", 1, "capParams"))
        assert abs(cap_ops[0] - p.alpha_cap) < 1e-12
        assert abs(cap_ops[1] - p.beta_cap) < 1e-12

        # Multi-step general 3D geotechnical (compression-positive) strain path
        deps_comp = np.array([5.0e-4, -1.5e-4, -1.0e-4, 6.0e-4, -2.0e-4, 1.5e-4])
        eps_comp = np.zeros(6)
        for _ in range(8):
            eps_comp = eps_comp + deps_comp
            st, _, regime_name = ref.return_map_3d(p, st, eps_comp)
            assert _impose_cube_strain_open(-eps_comp) == 0

            # OpenSees stress is tension-positive (-st.sig)
            sig_ops = np.array(ops.eleResponse(1, "material", 1, "stress"))
            state_ops = np.array(ops.eleResponse(1, "material", 1, "state"))
            np.testing.assert_allclose(sig_ops, -st.sig, rtol=1e-11, atol=1e-10)
            assert abs(state_ops[3] - st.gamma_p) < 1e-12
            assert abs(state_ops[4] - st.p_p) < 1e-10
            assert abs(state_ops[5] - st.void_ratio) < 1e-12
            assert int(round(state_ops[6])) == _REGIME_NAME_TO_CODE[regime_name]


def test_wild_strain_increment_refusal_and_commit_latch():
    """Verify a wild strain increment (||deps|| > 5.0) refuses setTrialStrain and commitState."""
    _build_prescribed_cube(_hostun_args(1, sig0=100.0))
    # First valid step (eps_xx_open = -1.0e-3 -> compressive +1.0e-3)
    assert _impose_cube_strain_open(np.array([-1.0e-3, 0.0, 0.0, 0.0, 0.0, 0.0])) == 0
    sig_committed = np.array(ops.eleResponse(1, "material", 1, "stress"))

    # Impose a wild strain jump (deps_xx = -10.0 > 5.0 limit) -> analyze(1) must fail (< 0)
    rc = _impose_cube_strain_open(np.array([-10.0, 0.0, 0.0, 0.0, 0.0, 0.0]))
    assert rc < 0

    # Restore valid displacement and re-solve -> matches committed state
    assert _impose_cube_strain_open(np.array([-1.0e-3, 0.0, 0.0, 0.0, 0.0, 0.0])) == 0
    sig_after = np.array(ops.eleResponse(1, "material", 1, "stress"))
    np.testing.assert_allclose(sig_after, sig_committed, rtol=1e-12, atol=1e-12)


# ==============================================================================
# Tier 2 (T1): Oedometer, Drained Triaxial (mc == mn), HSsmall Cyclic & Tcl Parity
# ==============================================================================


def test_oedometer_virgin_compression_k0nc_and_unload():
    """Single stdBrick in 1D oedometer compression: verifies K0nc = 1 - sin(phi) and Eoed_ref."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for n, (x, y, z) in _CUBE.items():
        ops.node(n, x, y, z)
        # Fix x and y everywhere (zero lateral strain), fix z=0 at bottom, free z at top (5,6,7,8)
        ops.fix(n, 1, 1, 1 if z == 0.0 else 0)

    # Start at K0nc state: compressive sig_v0 = 50 kPa, sig_h0 = K0nc * 50 kPa
    phi_deg = 35.0
    k0nc = 1.0 - math.sin(math.radians(phi_deg))
    sig_v0 = 50.0
    sig_h0 = k0nc * sig_v0

    ops.nDMaterial(
        *_hostun_args(
            1,
            E50_ref=30000.0,
            Eoed_ref=30000.0,
            Eur_ref=90000.0,
            m=0.5,
            c=0.0,
            phi=phi_deg,
            psi=5.0,
            nu=0.2,
            pref=100.0,
            K0nc=k0nc,
            Rf=0.9,
            OCR=1.0,
            sig03=(sig_h0, sig_h0, sig_v0),
        )
    )
    ops.element("stdBrick", 1, 1, 2, 3, 4, 5, 6, 7, 8, 1)

    for n in (6, 7, 8):
        ops.equalDOF(5, n, 3)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(5, 0.0, 0.0, -1.0)

    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-10, 30, 0)
    ops.algorithm("Newton")
    ops.analysis("Static")

    # Compress axially by eps_zz = -0.008 in 40 steps
    ops.integrator("DisplacementControl", 5, 3, -0.008 / 40)
    for _ in range(40):
        assert ops.analyze(1) == 0

    sig = np.array(ops.eleResponse(1, "material", 1, "stress"))
    sig_h, sig_v = -sig[0], -sig[2]
    # Along virgin oedometer compression, K0 = sig_h / sig_v stays close to 1 - sin(phi)
    assert abs((sig_h / sig_v) - k0nc) / k0nc < 0.04
    pp_after_load = ops.eleResponse(1, "material", 1, "pp")[0]
    assert pp_after_load > 180.0

    # Unload by +0.001 in 10 steps -> purely elastic unload (pp unchanged)
    ops.integrator("DisplacementControl", 5, 3, +0.001 / 10)
    for _ in range(10):
        assert ops.analyze(1) == 0
    pp_after_unload = ops.eleResponse(1, "material", 1, "pp")[0]
    assert abs(pp_after_unload - pp_after_load) < 1e-9


def test_isotropic_ncc_consolidation_keeps_shear_tangent():
    """Force-controlled isotropic consolidation of an NC brick past p_p (WP-210 round 3).

    The cap-regime tangent at q_tr = 0 used to drop its deviatoric block (zero shear
    stiffness, C11 = C12): the first stage of every CIU/CID test. Gate: Newton converges
    on every step, the state is on the cap, and the material tangent keeps C44 > 0 and a
    positive deviatoric stiffness C11 - C12 > 0.
    """
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for n, (x, y, z) in _CUBE.items():
        ops.node(n, x, y, z)
        ops.fix(n, 1 if x == 0.0 else 0, 1 if y == 0.0 else 0, 1 if z == 0.0 else 0)
    p0, p1 = 50.0, 200.0
    ops.nDMaterial(*_hostun_args(1, phi=35.0, psi=5.0, K0nc=0.45, OCR=1.0, sig0=p0))
    ops.element("stdBrick", 1, 1, 2, 3, 4, 5, 6, 7, 8, 1)

    def face_loads(pressure: float) -> None:
        for n, (x, y, z) in _CUBE.items():
            ops.load(n, -0.25 * pressure * x, -0.25 * pressure * y, -0.25 * pressure * z)

    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    face_loads(p0)  # balances the -sig0 initial stress
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    face_loads(p1 - p0)

    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormUnbalance", 1.0e-8, 25, 0)
    ops.algorithm("Newton")
    nsteps = 15
    ops.integrator("LoadControl", 1.0 / nsteps)
    ops.analysis("Static")
    for k in range(nsteps):
        assert ops.analyze(1) == 0, f"isotropic consolidation step {k} did not converge"
        assert ops.testIter() <= 10, f"step {k}: {ops.testIter()} Newton iterations"

    sig = -np.array(ops.eleResponse(1, "material", 1, "stress"))
    assert np.allclose(sig[:3], p1, rtol=1e-6) and np.allclose(sig[3:], 0.0, atol=1e-6)
    assert ops.eleResponse(1, "material", 1, "regime")[0] == _REGIME_NAME_TO_CODE["cap"]
    assert ops.eleResponse(1, "material", 1, "pp")[0] > 0.99 * p1

    C = np.array(ops.eleResponse(1, "material", 1, "tangent")).reshape(6, 6)
    assert C[3, 3] > 0.0 and C[4, 4] > 0.0 and C[5, 5] > 0.0, "cap tangent lost its shear stiffness"
    assert C[0, 0] - C[0, 1] > 0.0, "cap tangent is purely volumetric (C11 == C12)"


def test_drained_triaxial_compression_mc_equals_mn_and_tcl_parity():
    """Drained triaxial compression (CIDC) on a 3D stdBrick: verifies mc == mn parity and Tcl parity."""
    def run_cidc_py(lode_shape: str):
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 3)
        for n, (x, y, z) in _CUBE.items():
            ops.node(n, x, y, z)
        ops.fix(1, 1, 1, 1)
        ops.fix(2, 0, 1, 1)
        ops.fix(3, 0, 0, 1)
        ops.fix(4, 1, 0, 1)
        ops.fix(5, 1, 1, 0)
        ops.fix(6, 0, 1, 0)
        ops.fix(8, 1, 0, 0)
        for n in (3, 6, 7):
            ops.equalDOF(2, n, 1)
        for n in (3, 7, 8):
            ops.equalDOF(4, n, 2)
        for n in (6, 7, 8):
            ops.equalDOF(5, n, 3)

        ops.nDMaterial(
            *_hostun_args(
                1,
                E50_ref=35000.0,
                Eoed_ref=35000.0,
                Eur_ref=105000.0,
                m=0.5,
                c=0.0,
                phi=42.0,
                psi=12.0,
                nu=0.2,
                pref=100.0,
                Rf=0.9,
                OCR=1.5,
                e0=0.65,
                emax=0.653,
                lodeShape=lode_shape,
                sig0=100.0,
            )
        )
        ops.element("stdBrick", 1, 1, 2, 3, 4, 5, 6, 7, 8, 1)

        # Constant lateral confining load (-100 kPa on +x and +y faces) held by Constant timeSeries
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(2, -100.0, 0.0, 0.0)
        ops.load(4, 0.0, -100.0, 0.0)

        # Axial reference load on node 5 z-DOF for DisplacementControl
        ops.timeSeries("Linear", 2)
        ops.pattern("Plain", 2, 2)
        ops.load(5, 0.0, 0.0, -1.0)

        ops.system("FullGeneral")
        ops.numberer("Plain")
        ops.constraints("Plain")
        ops.test("NormDispIncr", 1.0e-9, 40, 0)
        ops.algorithm("Newton")
        ops.integrator("DisplacementControl", 5, 3, -0.04 / 40)
        ops.analysis("Static")

        q_hist = []
        ev_hist = []
        e_hist = []
        for _ in range(40):
            assert ops.analyze(1) == 0
            sig = np.array(ops.eleResponse(1, "material", 1, "stress"))
            eps = np.array(ops.eleResponse(1, "material", 1, "strain"))
            vr = ops.eleResponse(1, "material", 1, "voidRatio")[0]
            q_hist.append(sig[0] - sig[2])  # (-sig3) - (-sig1) = sig1_comp - sig3_comp > 0
            ev_hist.append(-(eps[0] + eps[1] + eps[2]))  # geotechnical volumetric strain
            e_hist.append(vr)
        return np.array(q_hist), np.array(ev_hist), np.array(e_hist)

    q_mc, ev_mc, e_mc = run_cidc_py("mc")
    q_mn, ev_mn, e_mn = run_cidc_py("mn")

    # 1. Exact TXC parity between Mohr-Coulomb (-lodeShape mc) and Matsuoka-Nakai (-lodeShape mn)
    np.testing.assert_allclose(q_mc, q_mn, rtol=1e-12, atol=1e-10)
    np.testing.assert_allclose(ev_mc, ev_mn, rtol=1e-12, atol=1e-12)

    # 2. Hyperbolic mobilization toward q_f = 100 * (2 sin 42) / (1 - sin 42) = 404.4 kPa
    assert 330.0 < q_mc[-1] < 405.0
    # 3. Rowe stress-dilatancy: initially contractive (ev > 0), then dilative, then capped at emax=0.653
    assert np.max(ev_mc[:5]) > 0.0
    assert e_mc[-1] >= 0.653 - 1e-4
    assert abs(ev_mc[-1] - ev_mc[-2]) < 1.5e-4

    # 4. Tcl parity check via dist/bin/OpenSees.exe subprocess
    repo_root = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
    exe_path = os.path.join(repo_root, "dist", "bin", "OpenSees.exe")
    if os.path.isfile(exe_path):
        tcl_script = """
model basic -ndm 3 -ndf 3
node 1 0.0 0.0 0.0; node 2 1.0 0.0 0.0; node 3 1.0 1.0 0.0; node 4 0.0 1.0 0.0
node 5 0.0 0.0 1.0; node 6 1.0 0.0 1.0; node 7 1.0 1.0 1.0; node 8 0.0 1.0 1.0
fix 1 1 1 1; fix 2 0 1 1; fix 3 0 0 1; fix 4 1 0 1
fix 5 1 1 0; fix 6 0 1 0; fix 8 1 0 0
equalDOF 2 3 1; equalDOF 2 6 1; equalDOF 2 7 1
equalDOF 4 3 2; equalDOF 4 7 2; equalDOF 4 8 2
equalDOF 5 6 3; equalDOF 5 7 3; equalDOF 5 8 3
nDMaterial LadrunoHS 1 35000.0 35000.0 105000.0 0.5 0.0 42.0 12.0 -nu 0.2 -pref 100.0 -Rf 0.9 -OCR 1.5 -e0 0.65 -emax 0.653 -lodeShape mn -sig0 100.0
element stdBrick 1 1 2 3 4 5 6 7 8 1
timeSeries Constant 1
pattern Plain 1 1 {
    load 2 -100.0 0.0 0.0
    load 4 0.0 -100.0 0.0
}
timeSeries Linear 2
pattern Plain 2 2 {
    load 5 0.0 0.0 -1.0
}
system FullGeneral
numberer Plain
constraints Plain
test NormDispIncr 1.0e-9 40 0
algorithm Newton
integrator DisplacementControl 5 3 -0.001
analysis Static
analyze 40
set s [eleResponse 1 material 1 stress]
puts "TCL_Q_FINAL [expr {[lindex $s 0] - [lindex $s 2]}]"
exit
"""
        with tempfile.TemporaryDirectory() as td:
            tcl_file = os.path.join(td, "cidc.tcl")
            with open(tcl_file, "w", encoding="utf-8") as f:
                f.write(tcl_script)
            proc = subprocess.run(
                [exe_path, tcl_file],
                stdin=subprocess.DEVNULL,
                capture_output=True,
                text=True,
                timeout=30,
                check=True,
            )
            out = proc.stdout + proc.stderr
            q_tcl = None
            for line in out.splitlines():
                if line.startswith("TCL_Q_FINAL"):
                    q_tcl = float(line.split()[1])
            assert q_tcl is not None
            assert abs(q_tcl - q_mn[-1]) < 1e-9


def test_hssmall_alias_cyclic_simple_shear_reversal():
    """Verify LadrunoHSSmall degrades shear tangent inside the elastic domain and resets to G0 on reversal."""
    _build_prescribed_cube(
        _hostun_args(
            1,
            cmd="LadrunoHSSmall",
            OCR=2.5,
            smallStrain=(140000.0, 1.5e-4),
            stiffStress="p",
            sig0=100.0,
        )
    )

    # First pre-expand the shear yield cone to gamma_xy = +5.0e-3 so subsequent unload/reload is inside the cone
    assert _impose_cube_strain_open(np.array([0.0, 0.0, 0.0, 5.0e-3, 0.0, 0.0])) == 0

    # Unload from +5.0e-3 down to +3.5e-3 in 15 steps (inside the shear cone -> Regime 0 elastic HSsmall)
    g_tan_unload = []
    for k in range(1, 16):
        eps_open = np.array([0.0, 0.0, 0.0, 5.0e-3 - 1.0e-4 * k, 0.0, 0.0])
        assert _impose_cube_strain_open(eps_open) == 0
        tan = np.array(ops.eleResponse(1, "material", 1, "tangent")).reshape((6, 6))
        g_tan_unload.append(tan[3, 3])

    # Immediately upon reversal (k=1, dgamma = 1.0e-4), tangent shear modulus resets near G0,
    # then degrades monotonically down to Gur(p) = 43,750 * (p / 100)^0.5 kPa
    sig_end = np.array(ops.eleResponse(1, "material", 1, "stress"))
    p_end = -float(np.mean(sig_end[:3]))
    gur_expected = 43750.0 * (p_end / 100.0) ** 0.5
    assert g_tan_unload[0] > 70000.0
    assert abs(g_tan_unload[-1] - gur_expected) < 1e-6
    assert all(g_tan_unload[i] >= g_tan_unload[i + 1] - 1e-9 for i in range(len(g_tan_unload) - 1))

    # Second reversal (+3.5e-3 -> +3.5e-3 + 1.0e-5) -> Benz (2007) history tensor resets tangent near G0 again!
    eps_rev2 = np.array([0.0, 0.0, 0.0, 3.5e-3 + 1.0e-5, 0.0, 0.0])
    assert _impose_cube_strain_open(eps_rev2) == 0
    tan_rev2 = np.array(ops.eleResponse(1, "material", 1, "tangent")).reshape((6, 6))
    assert tan_rev2[3, 3] > 120000.0


# ==============================================================================
# Tier 3 (T2): Plane-Strain Bounding (mn > mc), Multi-Dim Views, Stage & DB
# ==============================================================================


def test_plane_strain_biaxial_and_footing_mn_strictly_bounds_mc():
    """Verify User Decision 1: in PlaneStrain, -lodeShape mn strictly bounds -lodeShape mc from above."""
    def run_plane_strain_cell(lode_shape: str) -> float:
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 2)
        ops.node(1, 0.0, 0.0)
        ops.node(2, 1.0, 0.0)
        ops.node(3, 1.0, 1.0)
        ops.node(4, 0.0, 1.0)
        ops.fix(1, 1, 1)
        ops.fix(2, 0, 1)
        ops.fix(4, 1, 0)
        ops.equalDOF(2, 3, 1)
        ops.equalDOF(4, 3, 2)

        ops.nDMaterial(
            *_hostun_args(
                1,
                E50_ref=35000.0,
                Eoed_ref=35000.0,
                Eur_ref=105000.0,
                m=0.5,
                c=5.0,
                phi=38.0,
                psi=8.0,
                nu=0.2,
                pref=100.0,
                Rf=0.9,
                OCR=1.5,
                lodeShape=lode_shape,
                sig0=100.0,
            )
        )
        ops.element("quad", 1, 1, 2, 3, 4, 1.0, "PlaneStrain", 1)

        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(2, -100.0, 0.0)

        ops.timeSeries("Linear", 2)
        ops.pattern("Plain", 2, 2)
        ops.load(4, 0.0, -1.0)

        ops.system("FullGeneral")
        ops.numberer("Plain")
        ops.constraints("Plain")
        ops.test("NormDispIncr", 1.0e-9, 40, 0)
        ops.algorithm("Newton")
        ops.integrator("DisplacementControl", 4, 2, -0.025 / 25)
        ops.analysis("Static")

        for _ in range(25):
            assert ops.analyze(1) == 0
        sig = np.array(ops.eleResponse(1, "material", 1, "stress"))
        return float(-sig[1])

    sig_v_mc = run_plane_strain_cell("mc")
    sig_v_mn = run_plane_strain_cell("mn")
    # In plane strain (intermediate principal stress sigma_2 between sigma_1 and sigma_3),
    # Matsuoka-Nakai (-lodeShape mn) strictly bounds Mohr-Coulomb (-lodeShape mc) from above
    assert sig_v_mn > sig_v_mc * 1.05
    assert sig_v_mn < sig_v_mc * 1.25

    # Multi-element plane-strain strip-footing BVP (4x2 quad mesh, footing on left half x in [0, 1]):
    def run_strip_footing_bvp(lode_shape: str) -> float:
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 2)
        nx, ny = 4, 2
        xs = np.linspace(0.0, 2.0, nx + 1)
        ys = np.linspace(0.0, 1.0, ny + 1)
        for j, y in enumerate(ys):
            for i, x in enumerate(xs):
                nid = j * (nx + 1) + i + 1
                ops.node(nid, float(x), float(y))
                if j == 0:
                    ops.fix(nid, 1, 1)
                elif i == 0 or i == nx:
                    ops.fix(nid, 1, 0)
        ops.nDMaterial(
            *_hostun_args(
                1,
                E50_ref=35000.0,
                Eoed_ref=35000.0,
                Eur_ref=105000.0,
                m=0.5,
                c=10.0,
                phi=38.0,
                psi=8.0,
                nu=0.2,
                pref=100.0,
                Rf=0.9,
                OCR=1.5,
                lodeShape=lode_shape,
                sig0=100.0,
            )
        )
        eid = 1
        for j in range(ny):
            for i in range(nx):
                n1 = j * (nx + 1) + i + 1
                n2 = n1 + 1
                n3 = n2 + (nx + 1)
                n4 = n1 + (nx + 1)
                ops.element("quad", eid, n1, n2, n3, n4, 1.0, "PlaneStrain", 1)
                eid += 1
        top_left = ny * (nx + 1) + 1
        top_mid1 = top_left + 1
        top_mid2 = top_left + 2
        ops.equalDOF(top_left, top_mid1, 2)
        ops.equalDOF(top_left, top_mid2, 2)
        # Constant top-surface overburden traction (100 kPa) balancing -sig0 100.0 at u = 0;
        # add P_pattern10_on_footing = 100.0 * 1.0 kN/m back for consistent total bearing reaction:
        ops.timeSeries("Constant", 10)
        ops.pattern("Plain", 10, 10)
        p0_footing = 100.0 * 1.0
        for i in range(nx + 1):
            nid = ny * (nx + 1) + i + 1
            trib_w = 0.25 if (i == 0 or i == nx) else 0.50
            ops.load(nid, 0.0, -100.0 * trib_w)
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(top_left, 0.0, -1.0)
        ops.system("FullGeneral")
        ops.numberer("Plain")
        ops.constraints("Plain")
        ops.test("NormDispIncr", 1.0e-8, 40, 0)
        ops.algorithm("Newton")
        ops.integrator("DisplacementControl", top_left, 2, -0.015 / 30)
        ops.analysis("Static")
        for _ in range(30):
            assert ops.analyze(1) == 0
        ops.reactions()
        r_total = float(ops.getLoadFactor(1)) + p0_footing
        bot_ry = sum(float(ops.nodeReaction(i + 1, 2)) for i in range(nx + 1))
        assert abs((bot_ry - 100.0) - r_total) < 1.0e-6
        return r_total

    r_mc = run_strip_footing_bvp("mc")
    r_mn = run_strip_footing_bvp("mn")
    assert r_mn > r_mc * 1.02


def test_stage_transition_and_implex_mode(capfd):
    """Verify -stage 0 (elastic gravity) -> updateMaterialStage -stage 1 (plastic), -implex, and user cap preservation across multiple elements."""
    for use_implex in (False, True):
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 2)
        node_coords = ((1, (0.0, 0.0)), (2, (1.0, 0.0)), (3, (1.0, 1.0)), (4, (0.0, 1.0)), (5, (2.0, 0.0)), (6, (2.0, 1.0)))
        for n, (x, y) in node_coords:
            ops.node(n, x, y)
            ops.fix(n, 1, 1)

        ops.nDMaterial(
            *_hostun_args(
                1,
                cmd="LadrunoHSSmall",
                smallStrain=(140000.0, 1.5e-4),
                alphaCap=0.85,
                betaCap=1.2e-4,
                stage=0,
                implex=use_implex,
                sig0=100.0,
            )
        )
        ops.element("quad", 1, 1, 2, 3, 4, 1.0, "PlaneStrain", 1)
        ops.element("quad", 2, 2, 5, 6, 3, 1.0, "PlaneStrain", 1)
        ops.system("FullGeneral")
        ops.numberer("Plain")
        ops.constraints("Plain")
        ops.test("NormDispIncr", 1.0e-10, 20, 0)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0)
        ops.analysis("Static")

        # Step 1 in stage 0 (elastic): gamma_p must remain 0.0 under elastic shear (tau = 21.875 kPa < tau_f)
        # Apply both compressive vertical strain and shear strain in stage 0 so committed gravity stress
        # differs from sig0, making the Stage 0 -> Stage 1 p_p re-initialization observable before analyze(1):
        for n, (x, y) in node_coords:
            ops.setNodeDisp(n, 1, 0.0005 * y, "-commit")
            ops.setNodeDisp(n, 2, -0.001 * y, "-commit")
        assert ops.analyze(1) == 0
        assert ops.eleResponse(1, "material", 1, "gamma_p")[0] == 0.0
        assert ops.eleResponse(2, "material", 1, "gamma_p")[0] == 0.0
        pp_before_switch = ops.eleResponse(2, "material", 1, "pp")[0]
        sig_stage0 = np.array(ops.eleResponse(1, "material", 1, "stress"))

        # Switch to stage 1 (plastic) via updateMaterialStage (must flip both element 1 and element 2!)
        ops.updateMaterialStage("-material", 1, "-stage", 1)
        # Immediately query element 2 BEFORE ops.analyze(1) to verify syncStageFromRegistry() inside getResponse():
        pp_ele1_after = ops.eleResponse(1, "material", 1, "pp")[0]
        pp_ele2_after = ops.eleResponse(2, "material", 1, "pp")[0]
        state_ele2_after = np.array(ops.eleResponse(2, "material", 1, "state"))
        assert pp_ele1_after > pp_before_switch + 10.0
        assert abs(pp_ele2_after - pp_ele1_after) < 1.0e-12
        assert abs(state_ele2_after[4] - pp_ele1_after) < 1.0e-12

        # First small step in stage 1 (dgamma = 2e-5) must increment from end-of-stage-0 strain (no jump!)
        for n, (x, y) in node_coords:
            ops.setNodeDisp(n, 1, (0.0005 + 2.0e-5) * y, "-commit")
        assert ops.analyze(1) == 0
        sig_step1 = np.array(ops.eleResponse(1, "material", 1, "stress"))
        assert abs(sig_step1[2] - sig_stage0[2]) < 5.0

        for k in range(2, 6):
            for n, (x, y) in node_coords:
                ops.setNodeDisp(n, 1, 0.002 * k * y, "-commit")
            assert ops.analyze(1) == 0
        assert ops.eleResponse(1, "material", 1, "gamma_p")[0] > 1.0e-3
        assert ops.eleResponse(2, "material", 1, "gamma_p")[0] > 1.0e-3

        # Verify adding a new element (eid=3) in Stage 1 via prototype getCopy() adopts stage 1
        # and does NOT clobber existing elements back to stage 0 ([M-2]):
        ops.node(7, 3.0, 0.0)
        ops.node(8, 3.0, 1.0)
        ops.fix(7, 1, 1)
        ops.fix(8, 1, 1)
        ops.element("quad", 3, 5, 7, 8, 6, 1.0, "PlaneStrain", 1)
        for n, (x, y) in (*node_coords, (7, (3.0, 0.0)), (8, (3.0, 1.0))):
            ops.setNodeDisp(n, 1, 0.012 * y, "-commit")
        assert ops.analyze(1) == 0
        assert ops.eleResponse(3, "material", 1, "gamma_p")[0] > 1.0e-3

        # WP-282 (G19): after stage-1 commits, id 13 = 0 is refused (stage 0 is the gravity law, and
        # the 0 -> 1 that followed re-initialised p_p, gamma_p and the small-strain history from the
        # current stress), and the 1 that follows is a same-stage no-op: nothing is re-initialised.
        # The id-13 registry coverage ([M-1]) moved to
        # test_g19_stage_one_to_zero_refused_after_stage1_commit.
        ops.parameter(20, "element", 1, "material", 1, "stage")
        held = [(ops.eleResponse(e, "material", 1, "pp")[0], ops.eleResponse(e, "material", 1, "gamma_p")[0])
                for e in (1, 2, 3)]
        capfd.readouterr()
        ops.updateParameter(20, 0)
        ops.updateParameter(20, 1)
        assert "stage 1 -> 0 refused" in capfd.readouterr().err
        assert [(ops.eleResponse(e, "material", 1, "pp")[0], ops.eleResponse(e, "material", 1, "gamma_p")[0])
                for e in (1, 2, 3)] == held
        for n, (x, y) in (*node_coords, (7, (3.0, 0.0)), (8, (3.0, 1.0))):
            ops.setNodeDisp(n, 1, 0.015 * y, "-commit")
        assert ops.analyze(1) == 0
        assert ops.eleResponse(1, "material", 1, "gamma_p")[0] > 1.5e-3
        assert ops.eleResponse(2, "material", 1, "gamma_p")[0] > 1.5e-3

        # Verify parameter update preserves explicit user -alphaCap / -betaCap:
        ops.parameter(10, "element", 1, "material", 1, "E50")
        ops.updateParameter(10, 40000.0)
        cap_after = np.array(ops.eleResponse(1, "material", 1, "capParams"))
        assert abs(cap_after[0] - 0.85) < 1e-12
        assert abs(cap_after[1] - 1.2e-4) < 1e-15

    # Verify (a) tag reuse with -stage 0 after wipe resets registry to 0,
    # (b) overconsolidated (OCR = 2.5) Stage 0 -> Stage 1 transition initializes the prior shear cone gamma_p
    #     on the PLAXIS K0nc line through sigma_1 = OCR * sigma_1(stage-0 stress) (WP-282 G03; the default
    #     path is k0nc at the flip even for an isotropic -sig0), while preserving virgin small-strain
    #     state (is_virgin == True), and
    # (c) multi-threaded assembly under ladrunoThreads(2) safely synchronizes stage across all elements:
    _build_prescribed_cube(
        _hostun_args(
            1,
            cmd="LadrunoHSSmall",
            smallStrain=(140000.0, 1.5e-4),
            OCR=2.5,
            stage=0,
            sig0=100.0,
        )
    )
    assert _impose_cube_strain_open(np.array([0.0, 0.0, 0.0, 5.0e-4, 0.0, 0.0])) == 0
    assert ops.eleResponse(1, "material", 1, "gamma_p")[0] == 0.0  # Still in Stage 0 (not polluted by prior run!)
    # sigma_1 of the stage-0 stress just before the flip (100 + |tau|, tau ~ 21.875):
    s_open = np.array(ops.eleResponse(1, "material", 1, "stress"))
    sig1_flip = float(np.max(np.linalg.eigvalsh(ref.stress_voigt_to_tensor(-s_open))))
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    gam_oc_after = ops.eleResponse(1, "material", 1, "gamma_p")[0]
    # Exact analytical preconsolidation shear cone at sigma_1 = 2.5 sigma_1(flip),
    # sigma_3 = K0_nc sigma_1 along K0_nc = 1 - sin(42 deg) (PLAXIS MMM Eq 2.45, c = 0):
    sin_phi = math.sin(math.radians(42.0))
    k0_nc = 1.0 - sin_phi
    sigma1_pre = 2.5 * sig1_flip
    q_pre = (1.0 - k0_nc) * sigma1_pre
    sig3_pre = k0_nc * sigma1_pre
    qf_pre = (2.0 * sin_phi / (1.0 - sin_phi)) * sig3_pre
    qa_pre = qf_pre / 0.9
    ei_pre = (2.0 * 35000.0 / (2.0 - 0.9)) * (sig3_pre / 100.0) ** 0.5
    eur_pre = 105000.0 * (sig3_pre / 100.0) ** 0.5
    gam_oc_expected = (2.0 / ei_pre) * (q_pre / (1.0 - q_pre / qa_pre)) - (2.0 * q_pre / eur_pre)
    assert abs(gam_oc_after - gam_oc_expected) < 1.0e-12
    # Verify is_virgin remained True after Stage 0 -> Stage 1 (so first loading increment uses gamma_0.7, not 2*gamma_0.7):
    assert _impose_cube_strain_open(np.array([0.0, 0.0, 0.0, 5.0e-4 + 1.5e-4, 0.0, 0.0])) == 0
    g_sec_virgin = ops.eleResponse(1, "material", 1, "G_sec")[0]
    sig_after = np.array(ops.eleResponse(1, "material", 1, "stress"))
    sig3_after = 100.0 - abs(sig_after[3])
    g0_at_sig3 = 140000.0 * (sig3_after / 100.0) ** 0.5
    # At dgamma = gamma_0.7 = 1.5e-4 on virgin loading, G_sec / G0 = 1 / (1 + 0.385) = 0.72202
    assert abs(g_sec_virgin / g0_at_sig3 - 1.0 / 1.385) < 1.0e-3

    # Multi-threaded stage transition test with ladrunoThreads(2) over 8 elements:
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.ladrunoThreads(2)
    try:
        for i in range(9):
            ops.node(i + 1, float(i), 0.0)
            ops.node(i + 10, float(i), 1.0)
            ops.fix(i + 1, 1, 1)
            ops.fix(i + 10, 1, 1)
        ops.nDMaterial(*_hostun_args(1, stage=0, sig0=100.0))
        for e in range(1, 9):
            ops.element("quad", e, e, e + 1, e + 10, e + 9, 1.0, "PlaneStrain", 1)
        ops.system("FullGeneral")
        ops.numberer("Plain")
        ops.constraints("Plain")
        ops.test("NormDispIncr", 1.0e-10, 20, 0)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0)
        ops.analysis("Static")
        for i in range(9):
            ops.setNodeDisp(i + 10, 1, 0.001, "-commit")
            ops.setNodeDisp(i + 10, 2, -0.001, "-commit")
        assert ops.analyze(1) == 0
        ops.updateMaterialStage("-material", 1, "-stage", 1)
        for i in range(9):
            ops.setNodeDisp(i + 10, 1, 0.006, "-commit")
        assert ops.analyze(1) == 0
        for e in range(1, 9):
            assert ops.eleResponse(e, "material", 1, "gamma_p")[0] > 1.0e-3
    finally:
        ops.ladrunoThreads(1)


# ==============================================================================
# WP-282 (G19): runtime ids m / nu / Rf / K0nc / sigmat / pMinRatio, the stage 1 -> 0 rule and
# the PLAXIS-style "Reset small strain"
# ==============================================================================
# Every comparison below is EXACT (tuple ==, i.e. np.array_equal on the raw doubles): a runtime
# update leaves params_ equal to a fresh finalize() of the same primaries, the start states used
# do not depend on the updated parameter, and prescribed displacements give the kernel identical
# inputs. The one tolerance (test 3's modulus ratio) is stated where it is used.


def _g19_gp(ele: int = 1, gp: int = 1) -> tuple:
    """One Gauss point as exact floats: stress, state (p, q, Theta q, gamma_p, p_p, e, regime), capParams."""
    return (tuple(ops.eleResponse(ele, "material", gp, "stress")),
            tuple(ops.eleResponse(ele, "material", gp, "state")),
            tuple(ops.eleResponse(ele, "material", gp, "capParams")))


# (name, deck, old, new, runtime value, invalid value). Decks:
#   general (m, nu, Rf, K0nc): -sig0 100 (isotropic, q = 0: the start state does not depend on these
#     parameters), then test_prescribed_cube's 8-step general 3D path;
#   sigmat: c 20, phi 30, psi 0, -sig0 20, then 10 steps of isotropic extension (open +2e-4 per normal
#     component and step) into the mean-stress cutoff p_cut = max(p_min - a, -sigma_t);
#   pMinRatio: -stage 0, stress-free, no strain, then the 0 -> 1 flip, where p_p = p_min.
_G19_GENERAL = dict(c=5.0, phi=38.0, psi=8.0, sig0=100.0)
_G19_SIGMAT = dict(c=20.0, phi=30.0, psi=0.0, sig0=20.0)
_G19_CASES = (
    ("m", _G19_GENERAL, dict(m=0.5), dict(m=0.7), 0.7, 1.5),
    ("nu", _G19_GENERAL, dict(nu=0.2), dict(nu=0.3), 0.3, 0.5),
    ("Rf", _G19_GENERAL, dict(Rf=0.9), dict(Rf=0.8), 0.8, 1.0),
    ("K0nc", _G19_GENERAL, dict(), dict(K0nc=0.45), 0.45, 1.0),
    ("sigmat", _G19_SIGMAT, dict(sigmat=0.0), dict(sigmat=10.0), 10.0, -1.0),
    ("pMinRatio", dict(stage=0), dict(), dict(pMinRatio=1.0e-2), 1.0e-2, 0.0),
)
_G19_REF_NAME = {"m": "m", "c": "c", "phi": "phi_deg", "psi": "psi_deg", "nu": "nu_ur", "Rf": "Rf",
                 "K0nc": "K0nc", "sigmat": "sigma_t", "pMinRatio": "p_min_ratio"}


def _g19_ref(deck: dict, kw: dict):
    d = dict(E50_ref=35000.0, Eoed_ref=35000.0, Eur_ref=105000.0, m=0.5, c=0.0, phi_deg=42.0, psi_deg=12.0)
    for k, v in {**deck, **kw}.items():
        if k not in ("sig0", "stage"):
            d[_G19_REF_NAME[k]] = v
    return ref.HSParams(**d)


def _g19_path(name: str) -> list:
    """The case's path on the built cube: GP1 (stress, state, capParams) after every step."""
    if name == "pMinRatio":
        ops.updateMaterialStage("-material", 1, "-stage", 1)
        return [_g19_gp()]
    out = []
    if name == "sigmat":
        eps_open = np.zeros(6)
        for _ in range(10):
            eps_open[:3] += 2.0e-4
            assert _impose_cube_strain_open(eps_open) == 0
            out.append(_g19_gp())
        return out
    deps_comp = np.array([5.0e-4, -1.5e-4, -1.0e-4, 6.0e-4, -2.0e-4, 1.5e-4])
    eps_comp = np.zeros(6)
    for _ in range(8):
        eps_comp = eps_comp + deps_comp
        assert _impose_cube_strain_open(-eps_comp) == 0
        out.append(_g19_gp())
    return out


@pytest.mark.parametrize("name,deck,old,new,value,bad", _G19_CASES, ids=[c[0] for c in _G19_CASES])
def test_g19_runtime_ids_equal_a_fresh_material(capfd, name, deck, old, new, value, bad):
    """WP-282 (G19): m, nu, Rf, K0nc, sigmat and pMinRatio are runtime ids. A material built with the
    old value and updated before the first step (A) runs exactly as one built with the new value (B);
    an invalid value is refused and keeps the valid one. Before G19 none of these names was answered
    (`parameter` prints "no objects were able to identify parameter"), so A ran as the old material (C)."""
    def runtime(*values):
        _build_prescribed_cube(_hostun_args(1, **deck, **old))
        ops.parameter(1, "element", 1, name)
        for v in values:
            ops.updateParameter(1, v)

    _build_prescribed_cube(_hostun_args(1, **deck, **new))
    path_b = _g19_path(name)
    _build_prescribed_cube(_hostun_args(1, **deck, **old))
    path_c = _g19_path(name)
    assert path_b != path_c, "sensitivity guard: the deck does not see the parameter"
    p_new = _g19_ref(deck, new)
    # abs 1e-12 on alpha / beta of order 1: ref.HSParams.finalize mirrors the C++ calibration
    # operation for operation (the mirror rule), so only the last-bit round-off of libm may differ.
    assert abs(path_b[0][2][0] - p_new.alpha_cap) < 1e-12
    assert abs(path_b[0][2][1] - p_new.beta_cap) < 1e-12

    runtime(value)
    path_a = _g19_path(name)
    assert path_a == path_b
    if name == "pMinRatio":
        assert path_a[0][1][4] == max(1.0e-6, 1.0e-2 * 100.0)

    # An invalid value is refused: warned, capParams and state unchanged, and the rest of the path
    # is the valid runtime value's.
    runtime(value)
    before = _g19_gp()
    capfd.readouterr()
    ops.updateParameter(1, bad)
    err = capfd.readouterr().err
    assert "refused" in err, err
    assert _g19_gp() == before
    assert _g19_path(name) == path_b

    if name == "K0nc":
        # K0nc <= 0 at runtime means "back to Jaky at the current phi": C exactly.
        runtime(value, -1.0)
        assert _g19_path(name) == path_c


def test_g19_runtime_non_finite_value_refused(capfd):
    """WP-282 (G19): a non-finite runtime value is refused for every double-valued id, the state
    and parameters kept. Before, finalize()'s range tests (all false for NaN) let a NaN E50, phi
    or G0 through, and the next step's stress was NaN."""
    for name in ("E50", "phi", "G0", "m", "K0nc", "sigmat"):
        _build_prescribed_cube(_hostun_args(1, cmd="LadrunoHSSmall", smallStrain=(140000.0, 1.5e-4), sig0=100.0))
        before = _g19_gp()
        ops.parameter(1, "element", 1, name)
        capfd.readouterr()
        ops.updateParameter(1, float("nan"))
        assert "wants a finite value" in capfd.readouterr().err, name
        assert _g19_gp() == before, name
        assert _impose_cube_strain_open(np.array([-1.0e-4, 0.0, 0.0, 1.0e-4, 0.0, 0.0])) == 0, name
        assert all(math.isfinite(v) for v in ops.eleResponse(1, "material", 1, "stress")), name


def _g19_gp18() -> list:
    """GP1 and GP8 of element 1: (stress, state) as exact floats."""
    return [(tuple(ops.eleResponse(1, "material", k, "stress")),
             tuple(ops.eleResponse(1, "material", k, "state"))) for k in (1, 8)]


def test_g19_stage_one_to_zero_refused_after_stage1_commit(capfd):
    """WP-282 (G19): once a Gauss point has committed a stage-1 step, stage 1 -> 0 is refused.
    Before G19 it was accepted, and the 0 -> 1 that follows re-ran the initialisation from the
    current stress: an unloaded point lost its preconsolidation (p_p -> p_eq(current)) and gamma_p
    was re-seeded, silently. Positive controls: the PDMY habit (stage 0 on a default stage-1 tag
    before any analysis) and `reset` followed by stage 0 keep working."""
    eps = np.array([3.0e-4, 3.0e-4, 3.0e-4, 0.0, 0.0, 0.0])          # compression positive

    def deck(calls):
        _build_prescribed_cube(_hostun_args(1, stage=0, sig0=100.0))
        assert _impose_cube_strain_open(-eps) == 0                   # stage 0
        ops.parameter(20, "element", 1, "material", 1, "stage")      # id 13 on GP1 only
        ops.updateParameter(20, 1)
        flip = ops.eleResponse(1, "material", 8, "pp")[0]            # GP8: lazy, via the registry
        e = eps.copy()
        for _ in range(3):                                           # oedometric, stage 1
            e[0] += 2.0e-3
            assert _impose_cube_strain_open(-e) == 0
        e[0] -= 1.0e-3                                               # unload: p_p > p_eq(current)
        assert _impose_cube_strain_open(-e) == 0
        held = _g19_gp18()
        capfd.readouterr()
        raised = calls()
        err = capfd.readouterr().err
        after = _g19_gp18()
        e[0] += 1.0e-3                                               # reload
        assert _impose_cube_strain_open(-e) == 0
        return flip, held, err, raised, after, _g19_gp18()

    def refused_calls():
        raised = False
        try:
            ops.updateMaterialStage("-material", 1, "-stage", 0)    # 8 refusals: OpenSeesPy raises
        except Exception:  # noqa: BLE001 - OpenSeesError
            raised = True
        ops.updateParameter(20, 0)                                   # id 13: warns, no exception (#1204)
        ops.updateParameter(20, 1)                                   # same stage: a no-op
        return raised

    # The id-13 flip on GP1 reaches GP8 only through the tag registry ([M-1]): GP8's p_p is the one
    # of an eager flip of every point (updateMaterialStage), not the unflipped start value 100.
    # (GP1 and GP8 of the cube differ by round-off, so GP8 is compared with GP8.)
    _build_prescribed_cube(_hostun_args(1, stage=0, sig0=100.0))
    assert _impose_cube_strain_open(-eps) == 0
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    pp8_eager = ops.eleResponse(1, "material", 8, "pp")[0]

    flip, held, err, raised, after, reload = deck(refused_calls)
    assert flip == pp8_eager and flip > 101.0, (flip, pp8_eager)
    # the deck is sensitive: an unloaded point, p_p above the cap through the current stress
    p, q, pp = held[0][1][0], held[0][1][1], held[0][1][4]
    alpha = ops.eleResponse(1, "material", 1, "capParams")[0]
    assert pp > math.sqrt(p * p + (q / alpha) ** 2) * (1.0 + 1.0e-3), (p, q, pp)
    assert after == held                                             # p_p, gamma_p, stress kept
    assert "stage 1 -> 0 refused" in err, err
    assert raised

    # `InitialStateAnalysis off` reverts the Domain while the flag is still on, and the point keeps
    # its state (G02): it has still committed at stage 1, so 1 -> 0 stays refused.
    ops.InitialStateAnalysis("on")
    ops.InitialStateAnalysis("off")
    capfd.readouterr()
    with pytest.raises(Exception):
        ops.updateMaterialStage("-material", 1, "-stage", 0)
    assert "stage 1 -> 0 refused" in capfd.readouterr().err

    # (b) `reset` re-initialises the point, so stage 0 is accepted again and the next stage-0 step
    # is the fresh -stage 0 deck's first step, exactly.
    capfd.readouterr()
    ops.reset()
    ops.updateMaterialStage("-material", 1, "-stage", 0)
    assert "refused" not in capfd.readouterr().err
    assert _impose_cube_strain_open(-eps) == 0
    reset_step = _g19_gp18()
    _build_prescribed_cube(_hostun_args(1, stage=0, sig0=100.0))
    assert _impose_cube_strain_open(-eps) == 0
    assert reset_step == _g19_gp18()

    # The reload after the refused calls is the control's (no stage calls), exactly.
    _, held_c, _, _, _, reload_c = deck(lambda: False)
    assert held_c == held
    assert reload == reload_c

    # (a) The PDMY habit: stage 0 on a default (stage 1) tag before any analysis, the stage-0 step,
    # the flip and a stage-1 step equal the same deck created with -stage 0.
    def habit(**stage_kw):
        _build_prescribed_cube(_hostun_args(1, sig0=100.0, **stage_kw))
        if not stage_kw:
            ops.updateMaterialStage("-material", 1, "-stage", 0)
        assert _impose_cube_strain_open(-eps) == 0
        s0 = _g19_gp18()
        ops.updateMaterialStage("-material", 1, "-stage", 1)
        e = eps.copy()
        e[0] += 2.0e-3
        assert _impose_cube_strain_open(-e) == 0
        return s0, _g19_gp18()

    capfd.readouterr()
    assert habit() == habit(stage=0)
    assert "refused" not in capfd.readouterr().err


def test_g19_reset_small_strain_history(capfd):
    """WP-282 (G19): `resetSmallStrain` (PLAXIS "Reset small strain") zeroes the HSsmall strain
    history H, sets is_virgin and clears gamma_hist_max at the Gauss points it reaches, i.e. the
    three fields the 0 -> 1 flip resets; stress, strain, gamma_p, p_p and void ratio are kept.
    Before G19 the name was not answered and H kept the 5e-4 history."""
    _build_prescribed_cube(_hostun_args(1, cmd="LadrunoHSSmall", smallStrain=(140000.0, 1.5e-4), sig0=100.0))
    for k in range(1, 6):                                            # monotonic simple shear to 5e-4
        assert _impose_cube_strain_open(np.array([0.0, 0.0, 0.0, 1.0e-4 * k, 0.0, 0.0])) == 0

    def gp(k):
        return {w: tuple(ops.eleResponse(1, "material", k, w))
                for w in ("stress", "strain", "state", "smallStrainModulus")}

    gp1, gp2 = gp(1), gp(2)
    assert gp1["smallStrainModulus"][0] != gp1["smallStrainModulus"][1]   # past gam_cut ~3.07e-4

    ops.parameter(30, "element", 1, "material", 1, "resetSmallStrain")
    ops.updateParameter(30, 1.0)
    r1 = gp(1)
    g_sec, g_tan = r1["smallStrainModulus"]
    # H = 0: both are G0 s (gam = 0 in evalSmallStrainModuli and phi_hssmall_integral)
    assert g_sec == g_tan and g_sec > gp1["smallStrainModulus"][0], (g_sec, g_tan)
    for w in ("stress", "strain", "state"):
        assert r1[w] == gp1[w], w
    assert gp(2) == gp2                                              # per Gauss point

    ops.setParameter("-val", 1.0, "-ele", 1, "resetSmallStrain")    # every point of element 1
    g = gp(2)["smallStrainModulus"]
    assert g[0] == g[1], g
    snap = [gp(k) for k in range(1, 9)]
    capfd.readouterr()
    ops.updateParameter(30, 0.0)                                     # 0: a no-op
    assert [gp(k) for k in range(1, 9)] == snap
    ops.updateParameter(30, 2.0)
    assert "resetSmallStrain wants" in capfd.readouterr().err
    assert [gp(k) for k in range(1, 9)] == snap

    # One more shear step dgamma = gamma07 from the reset (virgin) history: G_sec / G_tan =
    # 1 + 0.385 dgamma / gamma07 = 1.385. Tolerance 1e-10 relative, fixed before the first run: both
    # moduli come from one phi_hssmall_integral call, so the ratio is exactly 1 + c_h |H|, and |H| goes
    # through sym_eigen_3x3 with ~1e-14 relative rotation round-off. Without the reset it is ~1.2.
    assert _impose_cube_strain_open(np.array([0.0, 0.0, 0.0, 5.0e-4 + 1.5e-4, 0.0, 0.0])) == 0
    g_sec, g_tan = ops.eleResponse(1, "material", 1, "smallStrainModulus")
    assert abs(g_sec / g_tan - 1.385) <= 1.0e-10 * 1.385, g_sec / g_tan


def test_g19_ocr_pop_runtime_act_at_the_flip_or_revert_to_start(capfd):
    """WP-282 (G19), a declared guard, not fail-first: G22 already refuses OCR < 1 and pop < 0 at
    runtime (test_wp282_hs_input_guards.py, which also covers OCR at the flip). This pins the
    documented semantics: a runtime OCR / POP is an initial-state parameter. It acts at the next
    stage 0 -> 1 flip or the next revertToStart (`reset`), never on the current p_p or gamma_p."""
    def flip(parsed: dict, runtime: tuple):
        _build_prescribed_cube(_hostun_args(1, stage=0, sig0=100.0, **parsed))
        assert _impose_cube_strain_open(np.array([-3.0e-4, 0.0, 0.0, 0.0, 0.0, 0.0])) == 0
        for i, (nm, values) in enumerate(runtime):
            ops.parameter(40 + i, "element", 1, "material", 1, nm)
            for v in values:
                ops.updateParameter(40 + i, v)
        ops.updateMaterialStage("-material", 1, "-stage", 1)
        return (ops.eleResponse(1, "material", 1, "pp")[0], ops.eleResponse(1, "material", 1, "gamma_p")[0])

    twin = flip(dict(pop=20.0), ())
    assert twin != flip({}, ())
    capfd.readouterr()
    assert flip({}, (("pop", (20.0, -1.0)),)) == twin
    assert "pop wants pop >= 0" in capfd.readouterr().err

    # Stage 1, -sig0 100 (radial start): the update does not move the current cap; `reset` applies it.
    for parsed, nm, v in ((dict(OCR=2.0), "OCR", 2.0), (dict(pop=20.0), "pop", 20.0)):
        _build_prescribed_cube(_hostun_args(1, sig0=100.0, **parsed))
        want = ops.eleResponse(1, "material", 1, "pp")[0]
        _build_prescribed_cube(_hostun_args(1, sig0=100.0))
        ops.parameter(50, "element", 1, "material", 1, nm)
        ops.updateParameter(50, v)
        assert ops.eleResponse(1, "material", 1, "pp")[0] == 100.0, nm
        ops.reset()
        assert ops.eleResponse(1, "material", 1, "pp")[0] == want and want > 100.0, (nm, want)


def test_reduced_dimensional_views_planestress_and_platefiber():
    """Verify PlaneStress and PlateFiber dimensional projections with -sig0 and non-trivial plastic response."""
    # 1. PlaneStress (order 3: [exx, eyy, gxy] with condensed sig_zz = 0)
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.node(1, 0.0, 0.0)
    ops.node(2, 1.0, 0.0)
    ops.node(3, 1.0, 1.0)
    ops.node(4, 0.0, 1.0)
    for n in (1, 2, 3, 4):
        ops.fix(n, 1, 1)
    ops.nDMaterial(*_hostun_args(1, c=25.0, sigmat=20.0, OCR=1.2, sig0=50.0))
    ops.element("quad", 1, 1, 2, 3, 4, 1.0, "PlaneStress", 1)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1e-10, 20, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    for k in range(1, 5):
        for n, (x, y) in ((1, (0, 0)), (2, (1, 0)), (3, (1, 1)), (4, (0, 1))):
            ops.setNodeDisp(n, 1, -0.001 * k * x + 0.0005 * k * y, "-commit")
        assert ops.analyze(1) == 0
    sig_ps = np.array(ops.eleResponse(1, "material", 1, "stress"))
    tan_ps = np.array(ops.eleResponse(1, "material", 1, "tangent")).reshape((3, 3))
    gam_ps = ops.eleResponse(1, "material", 1, "gamma_p")[0]
    assert len(sig_ps) == 3
    assert -sig_ps[0] > 60.0  # non-trivial compressive stress growth above initial 50 kPa
    assert gam_ps > 1.0e-4    # active plastic shear mobilization in PlaneStress
    assert np.all(np.diag(tan_ps) > 1000.0)

    # 2. PlateFiber via LayeredShellFiberSection + ASDShellQ4 (order 5)
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, 1.0, 0.0, 0.0)
    ops.node(3, 1.0, 1.0, 0.0)
    ops.node(4, 0.0, 1.0, 0.0)
    for n in (1, 2, 3, 4):
        ops.fix(n, 1, 1, 1, 1, 1, 1)
    ops.nDMaterial(*_hostun_args(1, c=25.0, sigmat=20.0, OCR=1.2, sig0=50.0))
    ops.section("LayeredShell", 1, 3, 1, 0.1, 1, 0.1, 1, 0.1)
    ops.element("ASDShellQ4", 1, 1, 2, 3, 4, 1)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1e-10, 20, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    for k in range(1, 5):
        for n, (x, y) in ((1, (0, 0)), (2, (1, 0)), (3, (1, 1)), (4, (0, 1))):
            ops.setNodeDisp(n, 1, -0.001 * k * x + 0.0005 * k * y, "-commit")
        assert ops.analyze(1) == 0
    ops.reactions()
    r_shell_x = sum(abs(ops.nodeReaction(n, 1)) for n in (1, 2, 3, 4))
    assert r_shell_x > 10.0  # non-trivial shell membrane force from PlateFiber condensation


def test_database_roundtrip_two_rounds_mid_plastic_hssmall():
    """Verify 2-round FileDatastore sendSelf/recvSelf checkpoint/restore mid-plastic path."""
    def build_and_step():
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 3)
        for n, (x, y, z) in _CUBE.items():
            ops.node(n, x, y, z)
        ops.fix(1, 1, 1, 1)
        ops.fix(2, 0, 1, 1)
        ops.fix(3, 0, 0, 1)
        ops.fix(4, 1, 0, 1)
        ops.fix(5, 1, 1, 0)
        ops.fix(6, 0, 1, 0)
        ops.fix(8, 1, 0, 0)
        for n in (3, 6, 7):
            ops.equalDOF(2, n, 1)
        for n in (3, 7, 8):
            ops.equalDOF(4, n, 2)
        for n in (6, 7, 8):
            ops.equalDOF(5, n, 3)

        ops.nDMaterial(
            *_hostun_args(
                1,
                cmd="LadrunoHSSmall",
                OCR=1.2,
                lodeShape="mn",
                smallStrain=(140000.0, 1.5e-4),
                sig0=100.0,
            )
        )
        ops.element("stdBrick", 1, 1, 2, 3, 4, 5, 6, 7, 8, 1)
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(2, -100.0, 0.0, 0.0)
        ops.load(4, 0.0, -100.0, 0.0)
        ops.timeSeries("Linear", 2)
        ops.pattern("Plain", 2, 2)
        ops.load(5, 0.0, 0.0, -1.0)
        ops.system("FullGeneral")
        ops.numberer("Plain")
        ops.constraints("Plain")
        ops.test("NormDispIncr", 1.0e-9, 40, 0)
        ops.algorithm("Newton")
        ops.integrator("DisplacementControl", 5, 3, -0.002)
        ops.analysis("Static")
        assert ops.analyze(5) == 0

    def probe_state():
        return (
            list(ops.eleResponse(1, "material", 1, "stress"))
            + list(ops.eleResponse(1, "material", 1, "state"))
            + list(ops.eleResponse(1, "material", 1, "capParams"))
            # WP-282 (G06): the resolved K0nc; the wire's slot 11 carries its auto/user status in
            # the sign, so the restore must give back the magnitude exactly
            + list(ops.eleResponse(1, "material", 1, "K0nc"))
        )

    database_roundtrip(
        build_and_step,
        probe_nodes=[2, 4, 5, 7],
        ndf=3,
        dbname="ladruno_hs_rt",
        probe_fn=probe_state,
        rounds=2,
    )


def test_drained_triaxial_extension_and_non_auxetic_hssmall():
    """Verify:
      1. Drained Triaxial Extension (TXE, constant minor principal stress sig3 = 100 kPa on z-face,
         equal radial compression on x and y faces) gives exact mc == mn parity and matches the
         analytical constant-sig3 hyperbolic curve.
      2. Non-auxetic LadrunoHSSmall with G0_ref / Gur_ref = 5.0 preserves nu_eff == nu_ur = 0.20 > 0.
    """
    def run_cide_py(lode_shape: str):
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 3)
        for n, (x, y, z) in _CUBE.items():
            ops.node(n, x, y, z)
        ops.fix(1, 1, 1, 1)
        ops.fix(2, 0, 1, 1)
        ops.fix(3, 0, 0, 1)
        ops.fix(4, 1, 0, 1)
        ops.fix(5, 1, 1, 0)
        ops.fix(6, 0, 1, 0)
        ops.fix(8, 1, 0, 0)
        for n in (3, 6, 7):
            ops.equalDOF(2, n, 1)
        for n in (3, 7, 8):
            ops.equalDOF(4, n, 2)
        for n in (6, 7, 8):
            ops.equalDOF(5, n, 3)

        ops.nDMaterial(
            *_hostun_args(
                1,
                E50_ref=35000.0,
                Eoed_ref=35000.0,
                Eur_ref=105000.0,
                m=0.5,
                c=0.0,
                phi=42.0,
                psi=12.0,
                nu=0.2,
                pref=100.0,
                Rf=0.9,
                OCR=10.0,
                lodeShape=lode_shape,
                sig0=100.0,
            )
        )
        ops.element("stdBrick", 1, 1, 2, 3, 4, 5, 6, 7, 8, 1)

        # Constant axial stress sig_3 = 100 kPa on +z face; equal radial compression on +x and +y faces:
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(5, 0.0, 0.0, -100.0)

        ops.timeSeries("Linear", 2)
        ops.pattern("Plain", 2, 2)
        ops.load(2, -1.0, 0.0, 0.0)
        ops.load(4, 0.0, -1.0, 0.0)

        ops.system("FullGeneral")
        ops.numberer("Plain")
        ops.constraints("Plain")
        ops.test("NormDispIncr", 1.0e-10, 40, 0)
        ops.algorithm("Newton")
        ops.integrator("DisplacementControl", 2, 1, -0.015 / 30)
        ops.analysis("Static")

        q_hist = []
        gam_hist = []
        for _ in range(30):
            assert ops.analyze(1) == 0
            sig = np.array(ops.eleResponse(1, "material", 1, "stress"))
            gam_p = ops.eleResponse(1, "material", 1, "gamma_p")[0]
            # In TXE: sig1_comp = sig2_comp = -sig[0], sig3_comp = -sig[2] = 100 kPa
            assert abs(-sig[2] - 100.0) < 1e-6
            assert abs(sig[0] - sig[1]) < 1e-8
            q_hist.append((-sig[0]) - (-sig[2]))
            gam_hist.append(gam_p)
        return np.array(q_hist), np.array(gam_hist)

    q_mc, gam_mc = run_cide_py("mc")
    q_mn, gam_mn = run_cide_py("mn")
    np.testing.assert_allclose(q_mc, q_mn, rtol=1e-11, atol=1e-10)
    np.testing.assert_allclose(gam_mc, gam_mn, rtol=1e-11, atol=1e-12)

    # Check exact constant-sig3 hyperbolic formula at step 15:
    sin_phi = math.sin(math.radians(42.0))
    qf = 100.0 * (2.0 * sin_phi / (1.0 - sin_phi))
    qa = qf / 0.9
    ei_ref = 2.0 * 35000.0 / (2.0 - 0.9)
    q_mid = q_mc[14]
    gam_ana = (2.0 / ei_ref) * (q_mid / (1.0 - q_mid / qa)) - (2.0 * q_mid / 105000.0)
    assert abs(gam_mc[14] - gam_ana) < 1e-5

    # Check non-auxetic LadrunoHSSmall tangent with G0_ref / Gur_ref = 5.0:
    # First mobilize the shear yield locus to eps_x = -2e-4, then apply a small elastic
    # unloading reversal (eps_x = -1.99e-4) where regime == 0 and Ge resets to G0_ref:
    _build_prescribed_cube(
        _hostun_args(
            1,
            cmd="LadrunoHSSmall",
            E50_ref=25000.0,
            Eoed_ref=25000.0,
            Eur_ref=72000.0,
            nu=0.20,
            OCR=20.0,
            smallStrain=(150000.0, 2.0e-4),
            sig0=100.0,
        )
    )
    assert _impose_cube_strain_open(np.array([-2.0e-4, 0.0, 0.0, 0.0, 0.0, 0.0])) == 0
    sig_pre = np.array(ops.eleResponse(1, "material", 1, "stress"))
    assert _impose_cube_strain_open(np.array([-1.999e-4, 0.0, 0.0, 0.0, 0.0, 0.0])) == 0
    assert int(ops.eleResponse(1, "material", 1, "regime")[0]) == 0
    sig_hss = np.array(ops.eleResponse(1, "material", 1, "stress"))
    dsig_hss = sig_hss - sig_pre
    nu_eff = dsig_hss[1] / (dsig_hss[0] + dsig_hss[1])
    assert abs(nu_eff - 0.20) < 1e-6
    ctan = np.array(ops.eleResponse(1, "material", 1, "tangent")).reshape(6, 6)
    assert ctan[0, 1] > 0.0
    assert abs(ctan[0, 1] / (ctan[0, 0] + ctan[0, 1]) - 0.20) < 1e-4


def test_implex_hssmall_and_condensed_planestress_and_responses():
    """Verify:
      1. LadrunoHSSmall -implex uses the non-auxetic small-strain secant modulus Ge and
         Ke = (Kur_ref/Gur_ref)*Ge (preserving nu_ur = 0.20 and SPD tangent), with zero
         spurious dsig_p drift across purely elastic steps.
      2. Recordable response aliases plasticStrain, void_ratio, G_sec, G_tan, and
         smallStrainModulus return the exact internal variables.
      3. Condensed PlaneStress mode enforces sig_zz == 0 and produces a consistent 3x3 tangent.
    """
    _build_prescribed_cube(
        _hostun_args(
            1,
            cmd="LadrunoHSSmall",
            E50_ref=25000.0,
            Eoed_ref=25000.0,
            Eur_ref=72000.0,
            nu=0.20,
            OCR=20.0,
            smallStrain=(150000.0, 2.0e-4),
            sig0=100.0,
            implex=True,
        )
    )
    # Mobilize shear cone first, then take two consecutive purely elastic unloading steps:
    assert _impose_cube_strain_open(np.array([-2.0e-4, 0.0, 0.0, 0.0, 0.0, 0.0])) == 0
    assert _impose_cube_strain_open(np.array([-1.999e-4, 0.0, 0.0, 0.0, 0.0, 0.0])) == 0
    assert int(ops.eleResponse(1, "material", 1, "regime")[0]) == 0

    ctan_imp = np.array(ops.eleResponse(1, "material", 1, "tangent")).reshape(6, 6)
    g_sec = ops.eleResponse(1, "material", 1, "G_sec")[0]
    g_tan = ops.eleResponse(1, "material", 1, "G_tan")[0]
    ss_mod = ops.eleResponse(1, "material", 1, "smallStrainModulus")
    assert abs(ss_mod[0] - g_sec) < 1e-12
    assert abs(ss_mod[1] - g_tan) < 1e-12
    assert g_sec > 140000.0  # Near G0_ref = 150000 kPa on elastic reversal (vs Gur ~ 31500 kPa)
    assert abs(ctan_imp[3, 3] - g_sec) / g_sec < 1e-4
    # WP-268: the IMPL-EX tangent is now the exact derivative of the executed map,
    #   C = C_e(Ge, Ke = (Kur/Gur) Ge) + u (x) dG_sec/deps,  u = kappa deps_v m + 2 deps_dev,
    # so C01 / (C00 + C01) is no longer exactly nu: it is 0.2000533 here. On the WP-268
    # MSVC build (43110c52f) a central FD of the executed IMPL-EX stress gives the same
    # 0.2000533 and matches C to 1.1e-9, while C_e(G_sec) alone misses the FD by 6.7e-5
    # (quirk WP-268-hssmall-implex-tangent-drops-dgsec). nu_ur is still preserved exactly
    # by the isotropic part. The shear rows carry no correction (u_3..5 = 0), so Ge = C33.
    # This step is uniaxial in x, so u_1 = u_2 and u_1 * row0 - u_0 * row1 eliminates the
    # rank-1 term. Ke then follows from its zz column (measured nu = 0.2 to 7e-17).
    kap = (2.0 * (1.0 + 0.20)) / (3.0 * (1.0 - 2.0 * 0.20))   # Kur_ref / Gur_ref
    u = np.array([kap + 4.0 / 3.0, kap - 2.0 / 3.0, kap - 2.0 / 3.0])
    ge = ctan_imp[3, 3]
    r = u[1] * ctan_imp[0, :] - u[0] * ctan_imp[1, :]
    ke = r[2] / (u[1] - u[0]) + 2.0 * ge / 3.0
    nu_iso = (3.0 * ke - 2.0 * ge) / (2.0 * (3.0 * ke + ge))
    assert abs(nu_iso - 0.20) < 1e-12
    assert np.abs(r[3:]).max() <= 1e-9 * np.abs(ctan_imp).max()

    # Second elastic unloading step: verify IMPL-EX stress matches implicit elastic stress
    # (confirming dsig_p was identically zero on the preceding elastic step!)
    assert _impose_cube_strain_open(np.array([-1.998e-4, 0.0, 0.0, 0.0, 0.0, 0.0])) == 0
    sig_imp2 = np.array(ops.eleResponse(1, "material", 1, "stress"))

    _build_prescribed_cube(
        _hostun_args(
            1,
            cmd="LadrunoHSSmall",
            E50_ref=25000.0,
            Eoed_ref=25000.0,
            Eur_ref=72000.0,
            nu=0.20,
            OCR=20.0,
            smallStrain=(150000.0, 2.0e-4),
            sig0=100.0,
            implex=False,
        )
    )
    assert _impose_cube_strain_open(np.array([-2.0e-4, 0.0, 0.0, 0.0, 0.0, 0.0])) == 0
    assert _impose_cube_strain_open(np.array([-1.999e-4, 0.0, 0.0, 0.0, 0.0, 0.0])) == 0
    assert _impose_cube_strain_open(np.array([-1.998e-4, 0.0, 0.0, 0.0, 0.0, 0.0])) == 0
    sig_std2 = np.array(ops.eleResponse(1, "material", 1, "stress"))
    np.testing.assert_allclose(sig_imp2, sig_std2, rtol=1e-12, atol=1e-10)

    # Check response aliases plasticStrain and void_ratio:
    gam_p1 = ops.eleResponse(1, "material", 1, "gamma_p")[0]
    gam_p2 = ops.eleResponse(1, "material", 1, "plasticStrain")[0]
    assert abs(gam_p1 - gam_p2) < 1e-15
    vr1 = ops.eleResponse(1, "material", 1, "voidRatio")[0]
    vr2 = ops.eleResponse(1, "material", 1, "void_ratio")[0]
    assert abs(vr1 - vr2) < 1e-15

    # Check 2D PlaneStress condensed mode central-FD 3x3 tangent consistency:
    def eval_planestress(eps_inplane: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 2)
        ops.node(1, 0.0, 0.0)
        ops.node(2, 1.0, 0.0)
        ops.node(3, 1.0, 1.0)
        ops.node(4, 0.0, 1.0)
        for n in (1, 2, 3, 4):
            ops.fix(n, 1, 1)
        ops.nDMaterial(*_hostun_args(1, c=25.0, sigmat=20.0, OCR=1.2, sig0=50.0))
        ops.element("quad", 1, 1, 2, 3, 4, 1.0, "PlaneStress", 1)
        ops.system("FullGeneral")
        ops.numberer("Plain")
        ops.constraints("Plain")
        ops.test("NormDispIncr", 1e-10, 20, 0)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0)
        ops.analysis("Static")
        exx, eyy, gxy = float(eps_inplane[0]), float(eps_inplane[1]), float(eps_inplane[2])
        for n, (x, y) in ((1, (0.0, 0.0)), (2, (1.0, 0.0)), (3, (1.0, 1.0)), (4, (0.0, 1.0))):
            ops.setNodeDisp(n, 1, exx * x + 0.5 * gxy * y, "-commit")
            ops.setNodeDisp(n, 2, eyy * y + 0.5 * gxy * x, "-commit")
        assert ops.analyze(1) == 0
        sig3 = np.array(ops.eleResponse(1, "material", 1, "stress"))
        tan3 = np.array(ops.eleResponse(1, "material", 1, "tangent")).reshape(3, 3)
        return sig3, tan3

    eps_ps0 = np.array([-1.2e-3, -0.4e-3, 0.5e-3])
    _, tan_ps = eval_planestress(eps_ps0)
    delta_ps = 1.0e-7
    tan_ps_fd = np.zeros((3, 3))
    for j in range(3):
        ep = eps_ps0.copy()
        em = eps_ps0.copy()
        ep[j] += delta_ps
        em[j] -= delta_ps
        sp, _ = eval_planestress(ep)
        sm, _ = eval_planestress(em)
        tan_ps_fd[:, j] = (sp - sm) / (2.0 * delta_ps)
    rel_err_ps = np.linalg.norm(tan_ps - tan_ps_fd) / max(1.0, np.linalg.norm(tan_ps_fd))
    assert rel_err_ps < 1.0e-5



# ==============================================================================
# WP-282 (G03): one PLAXIS K0nc-line OCR/POP initial state for every route
# ==============================================================================
# Deck: HOST (E50 = Eoed = 35000, Eur = 105000, m 0.5, c 0, phi 42, psi 12, Rf 0.9, pref 100)
# with K0nc = 0.5, one prescribed stdBrick. Tolerances, fixed before the first run:
#   p_p      rel 1e-12 against the closed form: the kernel differs only in the order of one
#            3-term sum and a sqrt (~1e-16);
#   gamma_p  abs 1e-12, the bar the stage test below already uses for its closed form;
#   route independence (p_p, gamma_p) rel 1e-12.
_G03_K0NC = 0.5
_G03_REL = 1.0e-12
_G03_GAM_ABS = 1.0e-12


def _g03_cone_gamma(sig3_pre: float, q_pre: float) -> float:
    """HOST hyperbolic cone in TXC, Phi = (2/Ei) q / (1 - q/qa) - 2 q / Eur (the closed form of the
    stage test below), at sigma_3 = sig3_pre, q = q_pre."""
    sin_phi = math.sin(math.radians(42.0))
    qa = (2.0 * sin_phi / (1.0 - sin_phi)) * sig3_pre / 0.9
    ei = (2.0 * 35000.0 / (2.0 - 0.9)) * (sig3_pre / 100.0) ** 0.5
    eur = 105000.0 * (sig3_pre / 100.0) ** 0.5
    return (2.0 / ei) * (q_pre / (1.0 - q_pre / qa)) - 2.0 * q_pre / eur


def _g03_plaxis_pair(alpha: float, sigma_p: float, K0nc: float = _G03_K0NC):
    """PLAXIS 2015 Material Models Manual Eqs 2.45-2.46 (c = 0): p_p is the cap through
    sigma_1 = sigma_p, sigma_2 = sigma_3 = K0nc sigma_p; gamma_p is the cone through that state."""
    p_pre = (1.0 + 2.0 * K0nc) / 3.0 * sigma_p
    q_pre = (1.0 - K0nc) * sigma_p
    p_p = math.sqrt(p_pre * p_pre + (q_pre / alpha) ** 2)
    return p_p, _g03_cone_gamma(K0nc * sigma_p, q_pre)


def _g03_read():
    return (ops.eleResponse(1, "material", 1, "pp")[0],
            ops.eleResponse(1, "material", 1, "gamma_p")[0])


def _g03_start(**kw):
    """(p_p, gamma_p) at the start (constructor / revertToStart route)."""
    _build_prescribed_cube(_hostun_args(1, K0nc=_G03_K0NC, **kw))
    return _g03_read()


def _g03_flip(**kw):
    """(p_p, gamma_p) right after updateMaterialStage 0 -> 1, with no strain (stage route)."""
    _build_prescribed_cube(_hostun_args(1, K0nc=_G03_K0NC, stage=0, **kw))
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    return _g03_read()


def _g03_assert_pair(got, want, label):
    assert abs(got[0] - want[0]) <= _G03_REL * abs(want[0]), f"{label}: p_p {got[0]!r} vs {want[0]!r}"
    assert abs(got[1] - want[1]) <= _G03_GAM_ABS, f"{label}: gamma_p {got[1]!r} vs {want[1]!r}"


def test_g03_ocr_pop_initialisation_is_plaxis_and_route_independent():
    """WP-282 (G03): OCR and POP build the initial state on the PLAXIS K0nc line on every route.

    PLAXIS (MMM 2015 Eqs 2.41-2.46) takes sigma_p = max(OCR sigma_v, sigma_v + POP) with
    sigma_v = sigma_1 here, and puts the cap through sigma_1 = sigma_p, sigma_2 = sigma_3 =
    K0nc sigma_p. Before G03 the -sig03 route added POP to p_eq (case A +6.2 %), scaled p_eq of an
    OC K0 input radially (case D +1.8 %), took gamma_p at the current stress, the stage route
    seeded gamma_p on another line (+22 %), and the stress-free start seeded no gamma_p.
    `-ocrPath radial` keeps the pre-G03 -sig0/-sig03 arithmetic (POP = 0); the default (`auto`)
    is radial at an isotropic -sig0/-sig03 start and k0nc everywhere else.
    """
    # The expected pair at sigma_1 = 100 with OCR 1.5 or POP 50 (sigma_p = 150):
    _build_prescribed_cube(_hostun_args(1, K0nc=_G03_K0NC))
    alpha = ops.eleResponse(1, "material", 1, "capParams")[0]
    pair150 = _g03_plaxis_pair(alpha, 150.0)

    # Every route with sigma_1 = 100 and OCR 1.5 or POP 50 gives the PLAXIS pair:
    cases = {
        "A  -sig03 100 50 50 -pop 50": _g03_start(sig03=(100.0, 50.0, 50.0), pop=50.0),
        "B  -sig03 100 50 50 -OCR 1.5": _g03_start(sig03=(100.0, 50.0, 50.0), OCR=1.5),
        "C  stage flip, -pop 50": _g03_flip(sig03=(100.0, 50.0, 50.0), pop=50.0),
        "C2 stage flip, -OCR 1.5": _g03_flip(sig03=(100.0, 50.0, 50.0), OCR=1.5),
        "D  -sig03 100 70 70 -OCR 1.5 (OC K0 input)": _g03_start(sig03=(100.0, 70.0, 70.0), OCR=1.5),
        "F' -sig0 100 -OCR 1.5 -ocrPath k0nc": _g03_start(sig0=100.0, OCR=1.5, ocrPath="k0nc"),
        "G  -sig0 100 -OCR 1.5, stage flip (auto: k0nc at the flip)": _g03_flip(sig0=100.0, OCR=1.5),
        "H  -sig03 100 50 50 -OCR 1.2 -pop 50 (max: POP wins)":
            _g03_start(sig03=(100.0, 50.0, 50.0), OCR=1.2, pop=50.0),
    }
    for label, got in cases.items():
        _g03_assert_pair(got, pair150, label)
    ref_pair = cases["A  -sig03 100 50 50 -pop 50"]
    for label, got in cases.items():      # route independence, among the measured pairs
        assert abs(got[0] - ref_pair[0]) <= _G03_REL * ref_pair[0], label
        assert abs(got[1] - ref_pair[1]) <= _G03_REL * ref_pair[1], label

    # E: stress-free start, -pop 50 -> sigma_p = POP = 50 on the K0nc line (p_p as before G03;
    # gamma_p was 0). An explicit -ocrPath radial falls back to k0nc: no stress to scale. Read in
    # stage 0: in stage 1 the element's first update (zero strain) moves a stress-free c = 0 point
    # to the floored apex p_min I (integrate3D runs the return map on a zero increment too; the
    # tension cutoff runs before the nil-step shortcut), so the trial stress there is not the start
    # stress. Before WP-285 G07 that return also booked ~1.8e-5 of gamma_p and returned a 1e-3 C_e
    # tangent; since G07 it books none and returns the tension corner's 2 G I_dev (here p_p = 50 >
    # p_min, so q_lim > 0 and the WP-285 part-3 floor, mode 0 at q_lim = 0 only, does not apply).
    pair50 = _g03_plaxis_pair(alpha, 50.0)
    _g03_assert_pair(_g03_start(pop=50.0, stage=0), pair50, "E  stress-free -pop 50 (start)")
    _g03_assert_pair(_g03_start(pop=50.0, stage=0, ocrPath="radial"), pair50, "E' stress-free radial")
    _g03_assert_pair(_g03_flip(pop=50.0), pair50, "E  stress-free -pop 50 (flip)")

    # F: isotropic -sig0 with OCR > 1 keeps the radial (FLAC3D) arithmetic exactly: p_p = OCR p_eq.
    for kw in (dict(), dict(ocrPath="auto"), dict(ocrPath="radial")):
        pp, gp = _g03_start(sig0=100.0, OCR=1.5, **kw)
        assert pp == 150.0 and gp == 0.0, (kw, pp, gp)
    # ... and an explicit radial at the flip stays radial:
    pp, gp = _g03_flip(sig0=100.0, OCR=1.5, ocrPath="radial")
    assert pp == 150.0 and gp == 0.0, (pp, gp)

    # D-radial: -ocrPath radial on an anisotropic -sig03 is the pre-G03 arithmetic (POP = 0):
    # p_p = OCR p_eq(current), gamma_p = Phi_s(current), i.e. the memory-free oracle primitive.
    p_host = ref.HSParams(35000.0, 35000.0, 105000.0, 0.5, 0.0, 42.0, 12.0, K0nc=_G03_K0NC, OCR=1.5)
    st_old = ref.initialize_state_from_stress(p_host, np.array([100.0, 70.0, 70.0, 0.0, 0.0, 0.0]))
    got = _g03_start(sig03=(100.0, 70.0, 70.0), OCR=1.5, ocrPath="radial")
    _g03_assert_pair(got, (st_old.p_p, st_old.gamma_p), "D-radial")
    assert got[0] > pair150[0] * (1.0 + 1.0e-3)       # 128.65, not the K0nc-line 126.38

    # Normally consolidated: unchanged, the memory-free primitive at the current stress.
    p_nc = ref.HSParams(35000.0, 35000.0, 105000.0, 0.5, 0.0, 42.0, 12.0, K0nc=_G03_K0NC)
    for sig, route in (((100.0, 50.0, 50.0), _g03_start), ((100.0, 50.0, 50.0), _g03_flip)):
        st_nc = ref.initialize_state_from_stress(p_nc, np.array([*sig, 0.0, 0.0, 0.0]))
        _g03_assert_pair(route(sig03=sig), (st_nc.p_p, st_nc.gamma_p), f"NC {route.__name__}")

    # The parser refuses an unknown or missing -ocrPath word.
    for bad in (_hostun_args(1, ocrPath="plaxis"), _hostun_args(1) + ["-ocrPath"]):
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 3)
        with pytest.raises(Exception):
            ops.nDMaterial(*bad)


def test_g03_ocr_path_survives_database_roundtrip(capfd):
    """WP-282 (G03): -ocrPath rides in the has_sig0 wire slot (bit 0 has_sig0, bits 1-2 the ocr code
    1 k0nc / 2 radial / 3 auto-isotropic), so a restored LadrunoHS reverts and flips on the path it
    was SAVED with, not on the path of the skeleton it was restored into (built here with the other
    path on purpose). Round 2 restores with no skeleton (the broker builds the material)."""
    base = dict(K0nc=0.38, OCR=2.0)
    decks = (
        # (label, saved deck, skeleton deck, printed path, stage route?)
        ("radial", dict(sig03=(120.0, 60.0, 60.0), ocrPath="radial"), dict(sig03=(120.0, 60.0, 60.0)),
         "radial", False),
        ("default k0nc", dict(sig03=(120.0, 60.0, 60.0)), dict(sig03=(120.0, 60.0, 60.0), ocrPath="radial"),
         "k0nc", False),
        ("auto iso", dict(sig0=100.0, stage=0), dict(sig0=100.0, stage=0, ocrPath="radial"),
         "auto", True),
    )

    def build(deck):
        _build_prescribed_cube(_hostun_args(1, **base, **deck))

    def probe():
        return (list(ops.eleResponse(1, "material", 1, "stress"))
                + list(ops.eleResponse(1, "material", 1, "state")))

    def fresh(deck, flip):
        build(deck)
        start = _g03_read()
        if not flip:
            return start, None
        ops.updateMaterialStage("-material", 1, "-stage", 1)
        return start, _g03_read()

    for label, deck, skel, printed, staged in decks:
        start, flipped = fresh(deck, staged)
        start_s, flipped_s = fresh(skel, staged)
        # non-vacuous: the skeleton's path gives another start (or flip) state
        assert start != start_s or flipped != flipped_s, label

        build(deck)
        assert _impose_cube_strain_open(np.array([-2.0e-4, 0.0, 0.0, 1.0e-4, 0.0, 0.0])) == 0
        before = probe()
        with tempfile.TemporaryDirectory(prefix="ladruno_g03_", ignore_cleanup_errors=True) as td:
            dbpath = os.path.join(td, "g03")
            try:
                ops.database("File", dbpath)
            except Exception as exc:  # noqa: BLE001 - build without FE_Datastore
                pytest.skip(f"database() unsupported in this build: {exc}")
            for commit_tag in (1, 2):
                ops.save(commit_tag)
                ops.wipe()
                if commit_tag == 1:
                    build(skel)          # round 1 lands on a skeleton with the OTHER path
                ops.database("File", dbpath)
                ops.restore(commit_tag)
                after = probe()
                # restore copies the doubles; the shared database_roundtrip bar (rtol 1e-10)
                for i, (b, a) in enumerate(zip(before, after)):
                    assert abs(a - b) <= 1.0e-10 * abs(b) + 1.0e-12, (label, commit_tag, i, b, a)

            capfd.readouterr()
            ops.printModel("-ele", 1)
            out = capfd.readouterr()
            assert f"ocrPath={printed}" in out.out + out.err, (label, out.out[-400:], out.err[-400:])

            ops.reset()                  # revertToStart on the restored instance: its start route
            got = _g03_read()
            assert abs(got[0] - start[0]) <= _G03_REL * start[0], (label, got, start)
            assert abs(got[1] - start[1]) <= _G03_REL * max(start[1], 1.0e-300), (label, got, start)
            if staged:                   # ... and its flip route
                ops.updateMaterialStage("-material", 1, "-stage", 1)
                got = _g03_read()
                assert abs(got[0] - flipped[0]) <= _G03_REL * flipped[0], (label, got, flipped)
                assert abs(got[1] - flipped[1]) <= _G03_REL * flipped[1], (label, got, flipped)
            ops.wipe()


# ==============================================================================
# WP-282 review fixes (findings 2 and 3 of the PR #1237 review)
# ==============================================================================
def _g03_view_start(view: str, **kw):
    """(p_p, gamma_p) of GP1 at the start in `view` ("3D" = the prescribed stdBrick, else one quad
    on four fixed nodes with that plane type). Read in stage 0, for the reason given at case E of
    test_g03_ocr_pop_initialisation_is_plaxis_and_route_independent."""
    mat = _hostun_args(1, stage=0, **kw)
    if view == "3D":
        _build_prescribed_cube(mat)
    else:
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 2)
        for n, (x, y) in ((1, (0.0, 0.0)), (2, (1.0, 0.0)), (3, (1.0, 1.0)), (4, (0.0, 1.0))):
            ops.node(n, x, y)
            ops.fix(n, 1, 1)
        ops.nDMaterial(*mat)
        ops.element("quad", 1, 1, 2, 3, 4, 1.0, view, 1)
    return _g03_read()


def test_g03_auto_iso_start_keeps_the_pre_wp282_arithmetic():
    """WP-282 review (finding 3): the default `-ocrPath auto` at an isotropic -sig0/-sig03 START keeps
    the pre-WP-282 arithmetic bit for bit, p_p = max(p_min, max(OCR p_eq, p_eq + POP)) and gamma_p at
    the given stress (the memory-free primitive). G03 routed it through radial, p_p = max(OCR,
    1 + POP/sigma_1) p_eq, which is the same number only in exact arithmetic and only for an
    isotropic stress: with POP > 0 it moved by 1 ulp in about a third of the inputs (-sig0 73.1
    -pop 50: 123.09999999999998, was 123.1), by 15 % in the condensed PlaneStress view, whose start
    stress is (s, s, 0) (-sig0 73.1 -pop 50: 85.68, was 100.88), and below p_min it took the K0nc
    line (-sig0 0 -pop 50: 28.49, was 50.1). None of these moves was declared.

    Expected values come from the normally consolidated deck of the same view and stress: its p_p
    is max(p_min, p_eq) = p_eq here (c = 0; at sigma = 0 p_eq = sqrt(p_min^2) = p_min exactly), so
    the pre-WP-282 value is the same one-flop expression evaluated in Python, compared with ==.
    gamma_p does not depend on OCR / POP in the primitive, so it equals the NC deck's exactly."""
    for view in ("3D", "PlaneStrain", "PlaneStress"):
        for s in (73.1, 100.0, 0.0):
            sig_kw = [dict(sig0=s)] + ([dict(sig03=(s, s, s))] if view == "3D" else [])
            for sk in sig_kw:
                pp_nc, gam_nc = _g03_view_start(view, **sk)
                for ocr, pop in ((1.0, 50.0), (1.7, 0.0), (1.2, 50.0)):
                    oc = dict(pop=pop) if ocr == 1.0 else dict(OCR=ocr, pop=pop)
                    pp, gam = _g03_view_start(view, **sk, **oc)
                    want = max(pp_nc * ocr, pp_nc + pop)
                    assert (pp, gam) == (want, gam_nc), (view, sk, oc, pp, want, gam, gam_nc)


def test_g19_stage1_commit_mark_rides_the_wire(capfd):
    """WP-282 review (finding 2): the per-point "committed a stage-1 step" mark rides the wire
    (slot 30 bit 4). Before, recvSelf set it to (stage == 1), so a stage-1 point restored from a
    database (or received by an OpenSeesSP partition) before any analysis refused
    `updateMaterialStage 0`, the PDMY habit, with the false message "this material point has
    committed stage-1 steps". Guard leg: a point that did commit a stage-1 step stays refused after
    the restore. Each leg is also run without the round trip, as the control."""
    eps = np.array([3.0e-4, 3.0e-4, 3.0e-4, 0.0, 0.0, 0.0])          # compression positive

    def deck(steps: bool):
        _build_prescribed_cube(_hostun_args(1, sig0=100.0))          # default stage 1
        if steps:
            assert _impose_cube_strain_open(-eps) == 0               # one committed stage-1 step

    def stage0():
        capfd.readouterr()
        raised = False
        try:
            ops.updateMaterialStage("-material", 1, "-stage", 0)
        except Exception:  # noqa: BLE001 - OpenSeesError on a refusal
            raised = True
        err = capfd.readouterr().err
        return raised, "stage 1 -> 0 refused" in err, list(ops.eleResponse(1, "material", 1, "updateRefusals"))

    for steps, refused in ((False, False), (True, True)):
        deck(steps)
        want = (refused, refused, [1.0, 1.0] if refused else [0.0, 0.0])
        assert stage0() == want, ("control", steps)
        with tempfile.TemporaryDirectory(prefix="ladruno_g19_", ignore_cleanup_errors=True) as td:
            dbpath = os.path.join(td, "g19")
            deck(steps)
            try:
                ops.database("File", dbpath)
            except Exception as exc:  # noqa: BLE001 - build without FE_Datastore
                pytest.skip(f"database() unsupported in this build: {exc}")
            ops.save(1)
            ops.wipe()
            deck(False)                  # the skeleton never committed: the mark must come from the wire
            ops.database("File", dbpath)
            ops.restore(1)
            assert stage0() == want, ("restored", steps)
            ops.wipe()                   # release the datastore files


_G14_CUBE = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
_G14_CLAY = [3000.0, 2000.0, 12000.0, 1.0, 4.0, 23.0, 0.0, "-nu", 0.2, "-pref", 100.0, "-Rf", 0.9,
             "-K0nc", 0.61, "-cornerSens", "fd", "-sig0", 10.0]


def test_g14_substep_rides_the_wire():
    """WP-285 (G14): -substep rides the wire (slot 30 bits 5-8, 32 k for -substep 1e-k). The soft-clay
    oedometer of test_wp285_hs_substep.py (-sig0 10, -substep 1e-4, N = 16) is saved after load step 8,
    wiped, restored into a skeleton built WITHOUT -substep and finished (8 load steps, 16 unload
    steps): eps@400 and eps@50 equal the uninterrupted run to rtol 1e-10, the database_roundtrip
    default (load control: the restored point rebuilds its tangent, so the first restored Newton
    iterate differs and only the converged answer, NormDispIncr 1e-12, is compared). Control,
    defined before the run: the same deck without -substep from the start (the default map) differs
    from the uninterrupted run by more than 1e-4 relative in eps@400, so a restore that dropped the
    option would fail. Break-the-gate, by hand: see the WP-285 ledger fragment (G14)."""
    def deck(substep: bool):
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 3)
        for i, (x, y, z) in enumerate(_G14_CUBE, 1):
            ops.node(i, float(x), float(y), float(z))
            ops.fix(i, 1, 1, int(z == 0))
        ops.nDMaterial("LadrunoHS", 1, *_G14_CLAY, *(["-substep", 1.0e-4] if substep else []))
        ops.element("stdBrick", 1, *range(1, 9), 1)
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        for n in (5, 6, 7, 8):
            ops.load(n, 0.0, 0.0, -0.25 * 10.0)
        ops.timeSeries("Linear", 2)
        ops.pattern("Plain", 2, 2)
        for n in (5, 6, 7, 8):
            ops.load(n, 0.0, 0.0, -0.25 * 390.0)
        ops.system("FullGeneral")
        ops.numberer("Plain")
        ops.constraints("Plain")
        ops.test("NormDispIncr", 1.0e-12, 100, 0)
        ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0 / 16)
        ops.analysis("Static")

    def finish():
        assert ops.analyze(8) == 0
        e400 = -ops.nodeDisp(5, 3)
        ops.loadConst("-time", 0.0)
        ops.timeSeries("Linear", 3)
        ops.pattern("Plain", 3, 3)
        for n in (5, 6, 7, 8):
            ops.load(n, 0.0, 0.0, 0.25 * 350.0)
        ops.integrator("LoadControl", 1.0 / 16)
        assert ops.analyze(16) == 0
        return np.array([e400, -ops.nodeDisp(5, 3)])

    deck(True)
    assert ops.analyze(8) == 0
    cont = finish()
    deck(False)
    assert ops.analyze(8) == 0
    ctrl = finish()
    assert abs(ctrl[0] - cont[0]) > 1.0e-4 * abs(cont[0]), (ctrl, cont)

    with tempfile.TemporaryDirectory(prefix="ladruno_g14_", ignore_cleanup_errors=True) as td:
        dbpath = os.path.join(td, "g14")
        deck(True)
        assert ops.analyze(8) == 0
        try:
            ops.database("File", dbpath)
        except Exception as exc:  # noqa: BLE001 - build without FE_Datastore
            pytest.skip(f"database() unsupported in this build: {exc}")
        ops.save(1)
        ops.wipe()
        deck(False)                      # the skeleton has no -substep: the option must come from the wire
        ops.database("File", dbpath)
        ops.restore(1)
        rest = finish()
        ops.wipe()                       # release the FE_Datastore file handles
    assert np.allclose(rest, cont, rtol=1.0e-10, atol=0.0), (rest, cont, ctrl)
