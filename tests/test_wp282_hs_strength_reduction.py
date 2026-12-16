# ------------------------------------------------------------------------------
# Ladruno OpenSees fork — file added by the Ladruno project
# Author:    Nicolas Mora Bowen — APE Ingenieria (ladruno.com)
# Provenance: Original fork-authored source; not present in upstream OpenSees.
# License:   See root LICENSE.md (upstream academic/non-commercial terms apply
#            to upstream-derived portions; fork additions are (c) the author).
# ------------------------------------------------------------------------------
"""WP-282 gap G06: phi-c strength reduction of LadrunoHS (runtime `Msf`), K0nc that follows a
phi update, and a record of refused runtime updates.

Measured on the WP-282 tip before this gap (ladrunoBuild 9a52e6b0e, the G19 dist of 01dd77e99)
and in the spec probes (scratch g06spec/probe_g06*.py, the c3cc9d85f dist):
  * a `phi` update recalibrates the cap with the K0nc of the FIRST finalize (Jaky(phi_parse)):
    phi 35 -> 30 gives capParams [5.0 (clamped), 1.559e-5] against a fresh phi-30 material's
    [1.159, 1.393e-5]; 35 -> 25 gives [5.0, 2.123e-5] against [0.875, 1.329e-5]; 35 -> 22 is
    refused (the frozen K0nc path reaches the shear limit, finalize fails closed);
  * a refused update leaves no record (ops.updateParameter returns normally, #1204): the
    `updateRefusals` and `K0nc` responses do not exist;
  * `Msf` is unknown ("no objects were able to identify parameter Msf", no exception), so a
    drained TXC after `Msf 2` still reaches q = MC(35, 5) = 288.227;
  * a zero strain increment never returns a committed stress that a strength reduction made
    inadmissible: after phi/c are reduced by F = 1.5 at a simple-shear state, f_MC(reduced) stays
    +18.47 kPa bit for bit through `analyze 1` (the kernel's nil-step shortcut).

Fix (G06): `HSParams::user_K0nc` (the parser's -K0nc, or <= 0 = auto) and the update path resets
K0nc to it before finalize, so an auto K0nc follows phi (Jaky); `updateRefusals` = [count, last
refused id] and `K0nc` responses; a strength-reduction mode entered by the runtime parameter
`Msf` (aliases `SRF`, `strengthReductionFactor`; id 30): tan(phi) = tan(phi_ref)/F, c = c_ref/F,
sigma_t = sigma_t_ref/F, psi = min(psi_ref, phi_red) (PLAXIS SumMsf), references captured at the
first Msf update, the cap (alpha, beta) and K0nc frozen; direct strength / calibration updates
are refused during the reduction; the nil-step shortcut is off in this mode only, so the reduced
strength is enforced at the next analyze; a database restore ends the mode (state -1, Msf
refused); the `strengthReduction` response reads [state, F, phi, c, psi, sigma_t, K0nc].

Deck: LadrunoHS 35000 35000 105000 0.5 c phi psi -sig0 100 (parser defaults Rf 0.9, nu_ur 0.2,
p_ref 100), no -K0nc unless a test says so; one stdBrick. `parameter <k> element 1 <name>`
(no "material" selector) reaches all 8 Gauss points, and every check reads GPs 1..8.

Tolerances (fixed when the file was written, 2026-12-09, before the first run):
  * exact (==): a runtime update against a fresh material (params_ equals a fresh finalize of
    the same primaries), frozen values (capParams, K0nc), c_ref / F (one IEEE division in both
    languages), restored values, counters;
  * 1e-15 absolute: K0nc against 1 - sin(phi) computed in Python (sin may differ by 1 ulp);
  * 1e-14 relative: phi_red = atan(tan(phi_ref)/F) against Python (tan / atan may differ by 1
    ulp between Python's libm and the C++ build);
  * 1e-9 relative: q at the end of a drained TXC against the MC closed form. q on the failure
    line is exact up to the local return and the NormDispIncr 1e-9 tolerances; the unmodified
    control measured 7.2e-13 (spec probe g06c) before any fix existed;
  * 1e-9 p: f_MC from principal stresses after the zero-step return (the kernel's MC Lode
    smoothing gamma_mc = 1 - 1e-7 and the local tolerance);
  * 1e-8 p: |dsigma| of a second zero step (re-entering the local solver at a converged point).
"""

from __future__ import annotations

import math
import os
import tempfile

import numpy as np
import pytest

from _testbed import ops

pytestmark = [pytest.mark.zone_a]

_CUBE = {1: (0.0, 0.0, 0.0), 2: (1.0, 0.0, 0.0), 3: (1.0, 1.0, 0.0), 4: (0.0, 1.0, 0.0),
         5: (0.0, 0.0, 1.0), 6: (1.0, 0.0, 1.0), 7: (1.0, 1.0, 1.0), 8: (0.0, 1.0, 1.0)}
_GPS = range(1, 9)
_PHI0 = 35.0


def _mat(phi=_PHI0, c=0.0, psi=5.0, extra=()):
    return ["LadrunoHS", 1, 35000.0, 35000.0, 105000.0, 0.5, c, phi, psi, "-sig0", 100.0, *extra]


def _cube(mat):
    """One stdBrick unit cube, every DOF prescribed (homogeneous strain)."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for n, xyz in _CUBE.items():
        ops.node(n, *xyz)
        ops.fix(n, 1, 1, 1)
    ops.nDMaterial(*mat)
    ops.element("stdBrick", 1, *_CUBE.keys(), 1)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-10, 20, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")


def _impose(e):
    """Prescribe the OpenSees (tension-positive) Voigt strain [exx eyy ezz gxy gyz gxz] and analyze 1."""
    exx, eyy, ezz, gxy, gyz, gxz = (float(v) for v in e)
    for n, (x, y, z) in _CUBE.items():
        ops.setNodeDisp(n, 1, exx * x + 0.5 * gxy * y + 0.5 * gxz * z, "-commit")
        ops.setNodeDisp(n, 2, 0.5 * gxy * x + eyy * y + 0.5 * gyz * z, "-commit")
        ops.setNodeDisp(n, 3, 0.5 * gxz * x + 0.5 * gyz * y + ezz * z, "-commit")
    return ops.analyze(1)


def _gp(k, key):
    return list(ops.eleResponse(1, "material", k, key))


def _all(key):
    return [_gp(k, key) for k in _GPS]


def _update(tag, name, value):
    ops.parameter(tag, "element", 1, name)
    ops.updateParameter(tag, value)


def _phi_red(F, phi=_PHI0):
    return math.degrees(math.atan(math.tan(math.radians(phi)) / F))


def _f_mc(sig, phi, c):
    """Mohr-Coulomb from principal stresses, compression positive; sig in the OpenSees order."""
    s = -np.array([[sig[0], sig[3], sig[5]], [sig[3], sig[1], sig[4]], [sig[5], sig[4], sig[2]]])
    ev = np.sort(np.linalg.eigvalsh(s))
    s1, s3 = ev[2], ev[0]
    sp, cp = math.sin(math.radians(phi)), math.cos(math.radians(phi))
    return (s1 - s3) - (s1 + s3) * sp - 2.0 * c * cp


def _p(sig):
    return -(sig[0] + sig[1] + sig[2]) / 3.0


# ----------------------------------------------------------------------------------------------
# 1. A phi update on an auto-K0nc material equals a fresh material at the new phi
# ----------------------------------------------------------------------------------------------
def _path20():
    """20 prescribed steps (eps_zz = -5e-4 k, gam_xy = 2.5e-4 k): stress and state of GP1 / GP8."""
    out = []
    for k in range(1, 21):
        assert _impose((0.0, 0.0, -5.0e-4 * k, 2.5e-4 * k, 0.0, 0.0)) == 0
        out.append([(_gp(g, "stress"), _gp(g, "state")) for g in (1, 8)])
    return out


@pytest.mark.parametrize("phi_new", [30.0, 25.0, 22.0])
def test_phi_update_follows_jaky_k0nc(phi_new):
    """c = 0, so a_apex = 0 and the isotropic -sig0 start (p_p = 100, gamma_p = 0) is the same in A
    and B. Before G06 the cap was recalibrated with K0nc = Jaky(35) (alpha clamped to 5.0 at 30 and
    25) and the 22 update was refused."""
    _cube(_mat(phi_new))
    cap_b, k0_b = _all("capParams"), _all("K0nc")
    path_b = _path20()

    _cube(_mat(_PHI0))
    _update(1, "phi", phi_new)
    assert _all("capParams") == cap_b
    assert _all("K0nc") == k0_b
    for k0 in _all("K0nc"):
        assert len(k0) == 1 and abs(k0[0] - (1.0 - math.sin(math.radians(phi_new)))) <= 1.0e-15
    assert _all("updateRefusals") == [[0.0, 0.0]] * 8
    assert _path20() == path_b


def test_user_k0nc_stays_fixed_on_phi_update():
    """Guard (passes before and after G06): a -K0nc given by the user does not follow phi."""
    _cube(_mat(30.0, extra=("-K0nc", 0.5)))
    twin = _all("capParams")
    _cube(_mat(_PHI0, extra=("-K0nc", 0.5)))
    _update(1, "phi", 30.0)
    assert _all("capParams") == twin


# ----------------------------------------------------------------------------------------------
# 2. Refused updates are counted
# ----------------------------------------------------------------------------------------------
def test_refused_update_is_recorded(capfd):
    _cube(_mat(_PHI0, c=0.0, psi=5.0))
    capfd.readouterr()
    _update(1, "psi", 40.0)                       # psi > phi: refused by finalize
    assert "update refused" in capfd.readouterr().err
    assert _all("updateRefusals") == [[1.0, 7.0]] * 8
    for srf in _all("strengthReduction"):
        assert srf[2:5] == [35.0, 0.0, 5.0]
    # `parameter ... cornerSens` is refused by the interpreter (WP-274), so the value goes through
    # setParameter, which FAILS the command on a WP-274 token refusal.
    with pytest.raises(Exception):
        ops.setParameter("-val", 0.5, "-ele", 1, "cornerSens")
    assert _all("updateRefusals") == [[2.0, 14.0]] * 8


# ----------------------------------------------------------------------------------------------
# 3. Msf: PLAXIS SumMsf on frozen cap and K0nc
# ----------------------------------------------------------------------------------------------
def test_msf_reduces_strength_with_frozen_cap():
    _cube(_mat(_PHI0, c=5.0, psi=5.0))
    cap0, k00 = _all("capParams"), _all("K0nc")
    assert all(len(k) == 1 for k in k00)
    ops.parameter(2, "element", 1, "Msf")
    for F in (1.3, 2.0, 10.0):
        ops.updateParameter(2, F)
        phi_r = _phi_red(F)
        for k, srf in zip(_GPS, _all("strengthReduction")):
            assert srf[0:2] == [1.0, F], (F, k, srf)
            assert abs(srf[2] - phi_r) <= 1.0e-14 * phi_r, (F, k, srf[2], phi_r)
            assert srf[3] == 5.0 / F and srf[5] == 0.0, (F, k, srf)
            assert srf[4] == min(5.0, srf[2]), (F, k, srf)
            assert srf[6] == k00[k - 1][0]
        assert _all("capParams") == cap0
        assert _all("K0nc") == k00
        assert _all("updateRefusals") == [[0.0, 0.0]] * 8
    assert _gp(1, "strengthReduction")[2] < 5.0           # F = 10: the psi clamp acted
    ops.updateParameter(2, 1.0)
    for k, srf in zip(_GPS, _all("strengthReduction")):
        assert srf == [1.0, 1.0, 35.0, 5.0, 5.0, 0.0, k00[k - 1][0]]


# ----------------------------------------------------------------------------------------------
# 4. Msf in a drained TXC reaches the reduced Mohr-Coulomb line
# ----------------------------------------------------------------------------------------------
def _q_mc(phi, c, p0=100.0):
    s = math.sin(math.radians(phi))
    M = 6.0 * s / (3.0 - s)
    a = c * math.cos(math.radians(phi)) / s
    return M * (p0 + a) / (1.0 - M / 3.0)


def _txc(updates=(), nsteps=150, emax=0.15):
    """Drained TXC on stdBrick (test_ladruno_hs_material's fixity / equalDOF rig), lateral 100,
    DisplacementControl to 15 % axial in 150 steps. Returns (q, regime) at the end."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for n, xyz in _CUBE.items():
        ops.node(n, *xyz)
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
    ops.nDMaterial(*_mat(_PHI0, c=5.0, psi=5.0))
    ops.element("stdBrick", 1, *_CUBE.keys(), 1)
    for k, (name, val) in enumerate(updates):
        _update(10 + k, name, val)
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
    ops.integrator("DisplacementControl", 5, 3, -emax / nsteps)
    ops.analysis("Static")
    for i in range(nsteps):
        assert ops.analyze(1) == 0, f"step {i}"
    s = _gp(1, "stress")
    return s[0] - s[2], _gp(1, "regime")[0]


def test_msf_drained_txc_reaches_reduced_mc():
    q, _ = _txc()
    q_f = _q_mc(_PHI0, 5.0)
    assert abs(q - q_f) <= 1.0e-9 * q_f, (q, q_f)          # control: passes before G06 too

    F = 2.0
    phi_r = _phi_red(F)
    assert phi_r < 22.3                                   # below the old plain-path refusal
    q, reg = _txc(updates=[("Msf", F)])
    q_r = _q_mc(phi_r, 5.0 / F)
    assert abs(q - q_r) <= 1.0e-9 * q_r, (q, q_r)
    assert reg in (2.0, 5.0), reg


# ----------------------------------------------------------------------------------------------
# 5. In SRF mode a zero strain increment returns an inadmissible committed stress
# ----------------------------------------------------------------------------------------------
def _shear60():
    _cube(_mat(_PHI0, c=5.0, psi=5.0))
    g = 0.0
    for _ in range(60):
        g += 2.5e-4
        assert _impose((0.0, 0.0, 0.0, g, 0.0, 0.0)) == 0
    return g


def test_msf_returns_at_zero_strain_increment():
    F = 1.5
    g = _shear60()
    sig0 = _all("stress")
    ops.parameter(2, "element", 1, "Msf")
    ops.updateParameter(2, F)
    srf = _gp(1, "strengthReduction")
    phi_r, c_r = srf[2], srf[3]
    for s in sig0:
        assert _f_mc(s, phi_r, c_r) > 0.0                 # vacuity: the reduction made it inadmissible

    assert _impose((0.0, 0.0, 0.0, g, 0.0, 0.0)) == 0     # zero strain increment
    sig1 = _all("stress")
    for k, s in zip(_GPS, sig1):
        assert s != sig0[k - 1], k
        assert _gp(k, "regime")[0] != 0.0, k
        assert _f_mc(s, phi_r, c_r) <= 1.0e-9 * _p(s), (k, _f_mc(s, phi_r, c_r))

    assert _impose((0.0, 0.0, 0.0, g, 0.0, 0.0)) == 0     # second zero step
    for k, s in zip(_GPS, _all("stress")):
        d = np.linalg.norm(np.array(s) - np.array(sig1[k - 1]))
        assert d <= 1.0e-8 * _p(s), (k, d)


def test_plain_phi_c_update_keeps_the_nil_step_shortcut():
    """Pin (passes before and after G06): without Msf the default path is unchanged, a zero step
    after plain phi / c updates leaves the stress bit-identical."""
    g = _shear60()
    sig0 = _all("stress")
    cap0 = _all("capParams")
    _update(2, "phi", _phi_red(1.5))
    _update(3, "c", 5.0 / 1.5)
    assert _all("capParams") != cap0                      # the updates were accepted
    assert _impose((0.0, 0.0, 0.0, g, 0.0, 0.0)) == 0
    assert _all("stress") == sig0


# ----------------------------------------------------------------------------------------------
# 6. Strength reduction freezes the strength / calibration ids; a restore ends it
# ----------------------------------------------------------------------------------------------
def _db_try(path):
    try:
        ops.database("File", path)
    except Exception as exc:  # noqa: BLE001 - build without FE_Datastore
        pytest.skip(f"database() unsupported in this build: {exc}")


def _probe():
    return [(_gp(k, "stress"), _gp(k, "state"), _gp(k, "capParams"), _gp(k, "K0nc")) for k in _GPS]


def test_msf_freezes_updates_and_restore_ends_srf(capfd):
    g = 0.0
    _cube(_mat(_PHI0, c=5.0, psi=5.0))
    for _ in range(10):
        g += 2.5e-4
        assert _impose((0.0, 0.0, 0.0, g, 0.0, 0.0)) == 0
    ops.parameter(2, "element", 1, "Msf")
    ops.updateParameter(2, 1.5)
    srf = _gp(1, "strengthReduction")
    capfd.readouterr()
    _update(3, "phi", 30.0)
    assert _all("updateRefusals") == [[1.0, 6.0]] * 8
    assert _gp(1, "strengthReduction") == srf
    _update(4, "Eoed", 30000.0)
    assert _all("updateRefusals") == [[2.0, 3.0]] * 8
    err = capfd.readouterr().err
    assert "Msf" in err and "strength reduction" in err, err
    g += 2.5e-4
    assert _impose((0.0, 0.0, 0.0, g, 0.0, 0.0)) == 0
    saved = _probe()
    srf_saved = _all("strengthReduction")
    # Vanilla, not G06: ElementParameter::sendSelf / recvSelf use dbTag 0, so every
    # ElementParameter of a database restores with the tag of the last one sent and the second
    # addParameter fails ("parameter with tag 4 already exists", restore returns -1; seen on the
    # first G06 build). The parameters are removed before the save: the material state is what is
    # under test.
    for tag in (2, 3, 4):
        ops.remove("parameter", tag)

    with tempfile.TemporaryDirectory(prefix="wp282_g06_", ignore_cleanup_errors=True) as td:
        db = os.path.join(td, "rt")
        _db_try(db)
        ops.save(1)
        _cube(_mat(_PHI0, c=5.0, psi=5.0))               # a fresh, unreduced skeleton
        ops.database("File", db)
        ops.restore(1)
        assert _probe() == saved
        # state -1 (the factor and the references are not on the wire, so F reads 1); the reduced
        # strengths, the frozen cap and K0nc came back
        restored = [[-1.0, 1.0] + s[2:] for s in srf_saved]
        assert _all("strengthReduction") == restored
        assert _all("updateRefusals") == [[0.0, 0.0]] * 8       # the counters are not on the wire
        ops.parameter(12, "element", 1, "Msf")
        capfd.readouterr()
        ops.updateParameter(12, 1.6)
        assert "Msf" in capfd.readouterr().err
        assert _all("updateRefusals") == [[1.0, 30.0]] * 8
        assert _all("strengthReduction") == restored
        ops.wipe()


# ----------------------------------------------------------------------------------------------
# 7. The auto status of K0nc survives a database round trip (slot 11 sign)
# ----------------------------------------------------------------------------------------------
def test_auto_k0nc_survives_database_round_trip():
    _cube(_mat(25.0))
    k0_25 = _all("K0nc")
    _cube(_mat(30.0))
    k0_30, cap_30 = _all("K0nc"), _all("capParams")
    assert all(len(k) == 1 for k in k0_25 + k0_30)

    _cube(_mat(_PHI0))
    _update(1, "phi", 25.0)
    assert _impose((0.0, 0.0, -5.0e-4, 2.5e-4, 0.0, 0.0)) == 0
    with tempfile.TemporaryDirectory(prefix="wp282_g06k_", ignore_cleanup_errors=True) as td:
        db = os.path.join(td, "rt")
        _db_try(db)
        ops.save(1)
        _cube(_mat(_PHI0))
        ops.database("File", db)
        ops.restore(1)
        assert _all("K0nc") == k0_25
        _update(11, "phi", 30.0)                       # parameter 1 came back with the database
        assert _all("K0nc") == k0_30
        assert _all("capParams") == cap_30
        ops.wipe()
