# ------------------------------------------------------------------------------
# Ladruno OpenSees fork — file added by the Ladruno project
# Author:    Nicolas Mora Bowen — APE Ingenieria (ladruno.com)
# Provenance: Original fork-authored source; not present in upstream OpenSees.
# License:   See root LICENSE.md (upstream academic/non-commercial terms apply
#            to upstream-derived portions; fork additions are (c) the author).
# ------------------------------------------------------------------------------
"""WP-282 gap G04: per-Gauss-point initial-stress writes and a K0 procedure for LadrunoHS.

New setParameter / updateParameter tokens (ids 15-22), stage 0 only, in the ThreeDimensional,
PlaneStrain and AxiSymmetric views:
  * `K0y` / `K0z`: the horizontal normal stresses of each Gauss point become K0 times its own
    committed vertical stress and the shears are zeroed; K0 = 0 asks for the PLAXIS
    overconsolidated K0 (MMM 2015 section 2.9), from the tag's OCR, POP, K0nc and nu_ur;
  * `initStress11/22/33/12/23/13` (`initStress31` an alias of 13): one component, in the
    OpenSees sign convention (the `stress` response's).
A written point is projected onto the admissible set (Theta q <= M_c (p + a), p >= p_cut) at
the stage 0 -> 1 flip, radially in the deviatoric plane at constant Lode angle, before p_p and
gamma_p are seeded; a K0y / K0z write also hands its vertical axis to G03's OC construction.

Measured on the WP-282 tip before this gap (ladrunoBuild 9db7176ac, the G03 dist):
  * `initStress22` / `K0y` are unknown names: setParameter returns None and the Gauss-point
    stress stays the stage-0 value [-86.533, -261.533, 0] (probe of the spec, scratch
    probes/G04-spec/spec_probe.out, and this file's first assertion);
  * `-sig03 10 100 10 -stage 0` flipped to stage 1 keeps the stress outside the failure
    surface (f_fail = +21.10); only gamma_p is capped (0.04928521338737498). That parser route
    is NOT projected after G04 either (test 4 pins it), because only the new ids set the mark;
  * the MPM host answers `parameter ... loadPattern <mpm> K0y` with "no particle material
    answers parameter 'K0y'", and a mode-A particle element ignores the token silently.

Deck: one `quad` PlaneStrain element on four fixed nodes; LadrunoHS 35000 35000 105000 0.5 0 42
12 (the Hostun set of tests/test_ladruno_hs_material.py), parser defaults Rf 0.9, nu_ur 0.2,
p_ref 100, K0nc = 1 - sin 42. Every expected number is computed here from closed forms.

Tolerances (fixed when the file was written, 2026-12-09, before any run):
  * exact (==): sign copies and plain copies (a component write, an untouched component, a
    revert to the written state, a no-op flip, a nil step, threaded vs serial);
  * 1e-12 relative: one or a few flops away from the closed form (K0 v, the auto-K0 formula,
    p and q of a K0 state, the K0nc-line p_p): a handful of ulps, and sin(42 deg) may differ
    by 1 ulp between C++ and Python;
  * 1e-9 relative: the projected state. Theta(x near 1) goes through asin with gamma_mc =
    1 - 1e-7, which amplifies a 1-ulp error in x by about 2000 (about 1e-13), and gamma_p
    divides by 1 - r with r = Rf = 0.9 (a factor 10). A projection at constant sigma_3 or at
    constant sigma_1 instead of constant p would differ by more than 10 %;
  * 1e-10 relative: a database round trip (the bound of _testbed.roundtrip.database_roundtrip).

Route notes: in OpenSeesPy the Gauss-point index of `setParameter ... material <k>` must be a
STRING (OPS_setParameter reads the trailing words with OPS_GetString; an int aborts the command
with "Invalid String Input!"), and a refusal does not fail plain setParameter (#1204), so the
refusal tests read stderr and the state.
"""

from __future__ import annotations

import json
import math
import os
import tempfile

import pytest

from _testbed import ops

pytestmark = [pytest.mark.zone_a]

HOSTUN = [35000.0, 35000.0, 105000.0, 0.5, 0.0, 42.0, 12.0]   # E50ref Eoedref Eurref m c phi psi
E50, EUR, M_EXP = HOSTUN[0], HOSTUN[2], HOSTUN[3]
RF, NU_UR, PREF = 0.9, 0.2, 100.0                             # parser defaults
SIN_PHI = math.sin(math.radians(HOSTUN[5]))
K0NC_JAKY = 1.0 - SIN_PHI                                      # finalize: max(0.15, 1 - sin phi)
M_C = 6.0 * SIN_PHI / (3.0 - SIN_PHI)

REG_ELASTIC, REG_FAILURE = 0.0, 2.0

NODES = ((1, (0.0, 0.0)), (2, (1.0, 0.0)), (3, (1.0, 1.0)), (4, (0.0, 1.0)))
CUBE = ((1, (0.0, 0.0, 0.0)), (2, (1.0, 0.0, 0.0)), (3, (1.0, 1.0, 0.0)), (4, (0.0, 1.0, 0.0)),
        (5, (0.0, 0.0, 1.0)), (6, (1.0, 0.0, 1.0)), (7, (1.0, 1.0, 1.0)), (8, (0.0, 1.0, 1.0)))


def _rel(a, b, tol):
    return abs(a - b) <= tol * max(abs(b), 1.0e-300)


def _analysis():
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-10, 20, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")


def _quad(*opts, view="PlaneStrain"):
    """One quad on four fixed nodes (homogeneous zero strain unless prescribed)."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    for n, (x, y) in NODES:
        ops.node(n, x, y)
        ops.fix(n, 1, 1)
    ops.nDMaterial("LadrunoHS", 1, *HOSTUN, *opts)
    ops.element("quad", 1, 1, 2, 3, 4, 1.0, view, 1)
    _analysis()


def _cube(*opts):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for n, xyz in CUBE:
        ops.node(n, *xyz)
        ops.fix(n, 1, 1, 1)
    ops.nDMaterial("LadrunoHS", 1, *HOSTUN, *opts)
    ops.element("stdBrick", 1, *range(1, 9), 1)
    _analysis()


def _write(tok, value, k=None, ele=1):
    """setParameter on element `ele`, at Gauss point k (a string, see the module notes) or all."""
    ops.setParameter("-val", float(value), "-ele", ele, *(["material", str(k)] if k else []), tok)


def _gp(k, what, ele=1):
    return [float(x) for x in ops.eleResponse(ele, "material", k, what)]


def _auto_k0_sh(sv, ocr=1.0, pop=0.0, k0nc=K0NC_JAKY, nu=NU_UR):
    """PLAXIS overconsolidated K0 (MMM 2015 Eqs 2.48-2.50): the horizontal stress at sigma_v."""
    sp = max(ocr * sv, sv + pop)
    return k0nc * sp - nu / (1.0 - nu) * (sp - sv)


def _projected_txc(sv, sh):
    """(sigma_v', sigma_h', p, q', gamma_p) of a TXC stress (sv, sh, sh) projected onto the
    failure line at constant p and constant Lode angle (c = 0, so a = 0; Theta(TXC) = 1)."""
    p = (sv + 2.0 * sh) / 3.0
    q = sv - sh
    qt = M_C * p
    sc = qt / q
    svp = p + (sv - p) * sc
    shp = p + (sh - p) * sc
    ei = 2.0 * E50 / (2.0 - RF)
    c_hyp = 2.0 / (ei * (1.0 - RF)) - 2.0 / EUR          # r = q / q_a = Rf on the failure line
    s = (shp / PREF) ** M_EXP                            # sigma_3 = p - q / 3 = sigma_h'
    return svp, shp, p, qt, c_hyp * qt / s


# --------------------------------------------------------------------------------------------
# 1. per-Gauss-point writes, the K0 procedure, revertToStart and the stage-1 refusal
# --------------------------------------------------------------------------------------------
def test_g04_per_gauss_point_writes_k0_and_revert():
    _quad("-stage", 0)
    for n, (x, y) in NODES:
        ops.setNodeDisp(n, 2, -0.002 * y, "-commit")
    assert ops.analyze(1) == 0
    grav = [_gp(k, "stress") for k in range(1, 5)]
    assert all(g == grav[0] for g in grav) and grav[0][1] < -200.0, grav

    # per-point component writes: a sign copy, the other components untouched
    for k in range(1, 5):
        _write("initStress22", -50.0 * k, k)
    for k in range(1, 5):
        s = _gp(k, "stress")
        assert s[1] == -50.0 * k, (k, s, "initStress22 did not reach this Gauss point")
        assert s[0] == grav[k - 1][0] and s[2] == grav[k - 1][2], (k, s)

    _write("initStress12", 5.0, 1)
    for k in range(1, 5):
        assert _gp(k, "stress")[2] == (5.0 if k == 1 else 0.0), k

    # K0 procedure, broadcast to the four points: each uses its own sigma_v
    _write("K0y", 0.6)
    written = []
    for k in range(1, 5):
        v = 50.0 * k
        s = _gp(k, "stress")
        st = _gp(k, "state")
        assert _rel(s[0], -0.6 * v, 1.0e-12), (k, s)
        assert s[1] == -v and s[2] == 0.0, (k, s)
        assert _rel(st[0], (1.0 + 2.0 * 0.6) / 3.0 * v, 1.0e-12), (k, st)   # fixes sigma_zz
        assert _rel(st[1], 0.4 * v, 1.0e-12), (k, st)
        written.append(s)

    # revertToStart restores the written state at zero strain
    ops.reset()
    for k in range(1, 5):
        assert _gp(k, "stress") == written[k - 1], k
        assert _gp(k, "strain") == [0.0, 0.0, 0.0], k

    # the written state is admissible: the flip projects nothing
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    for k in range(1, 5):
        assert _gp(k, "stress") == written[k - 1], k
        assert _gp(k, "regime") == [REG_ELASTIC], k

    # stage 1 refuses writes
    _write("initStress22", -999.0, 1)
    assert _gp(1, "stress") == written[0]


# --------------------------------------------------------------------------------------------
# 2. K0 = 0: the PLAXIS overconsolidated K0 from the tag's OCR / POP
# --------------------------------------------------------------------------------------------
@pytest.mark.parametrize("opt, ocr, pop", [(("-OCR", 2.0), 2.0, 0.0), (("-pop", 50.0), 1.0, 50.0)],
                         ids=["OCR2", "pop50"])
def test_g04_auto_oc_k0(opt, ocr, pop):
    _quad(*opt, "-stage", 0)
    _write("initStress22", -100.0)
    _write("K0y", 0.0)
    sh = _auto_k0_sh(100.0, ocr, pop)
    assert 0.33 < sh / 100.0 < 0.42                     # the spec's 0.4117 / 0.3713
    for k in range(1, 5):
        s = _gp(k, "stress")
        assert _rel(s[0], -sh, 1.0e-12), (k, s, -sh)
        assert s[1] == -100.0 and s[2] == 0.0, (k, s)


# --------------------------------------------------------------------------------------------
# 3. the flip projects an inadmissible WRITTEN stress (and only a written one, test 4)
# --------------------------------------------------------------------------------------------
@pytest.mark.parametrize("shape", ["mc", "mn"])
def test_g04_flip_projects_an_inadmissible_written_stress(shape):
    _quad("-lodeShape", shape, "-stage", 0)
    _write("initStress22", -100.0)
    _write("K0y", 0.1)                                   # (10, 100, 10): K0 0.1 < Ka 0.198
    st0 = _gp(1, "state")
    assert st0[2] - M_C * st0[0] > 20.0, st0             # f_fail = +21.10 before the flip
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    svp, shp, p, qt, gam = _projected_txc(100.0, 0.1 * 100.0)
    assert _rel(svp / shp, (1.0 + SIN_PHI) / (1.0 - SIN_PHI), 1.0e-12)   # Kp: on the MC line
    flipped = []
    for k in range(1, 5):
        s = _gp(k, "stress")
        st = _gp(k, "state")
        alpha = _gp(k, "capParams")[0]
        assert _rel(s[1], -svp, 1.0e-9) and _rel(s[0], -shp, 1.0e-9), (k, s, svp, shp)
        assert s[2] == 0.0, (k, s)
        assert _rel(st[0], p, 1.0e-12), (k, st)
        assert _rel(st[2], M_C * st[0], 1.0e-9), (k, st)
        assert _gp(k, "regime") == [REG_FAILURE], k
        assert _rel(st[3], gam, 1.0e-9), (k, st[3], gam)
        assert _rel(st[4], math.sqrt(p * p + (qt / alpha) ** 2), 1.0e-9), (k, st[4])
        flipped.append(s)
    assert ops.analyze(1) == 0                           # a nil step keeps the projected state
    for k in range(1, 5):
        assert _gp(k, "stress") == flipped[k - 1], k
    # a stage-1 revertToStart projects the written start state the same way (same input, same
    # arithmetic: the stress is exact; gamma_p skips the flip's no-op cap, so it gets the 1e-9 bar)
    ops.reset()
    for k in range(1, 5):
        assert _gp(k, "stress") == flipped[k - 1], k
        assert _gp(k, "regime") == [REG_FAILURE], k
        assert _rel(_gp(k, "state")[3], gam, 1.0e-9), k


# --------------------------------------------------------------------------------------------
# 4. bit-identity guard: the -sig03 parser route is NOT projected (passes before and after)
# --------------------------------------------------------------------------------------------
def test_g04_parser_route_flip_is_unchanged():
    _quad("-sig03", 10.0, 100.0, 10.0, "-stage", 0)
    assert ops.analyze(1) == 0
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    for k in range(1, 5):
        assert _gp(k, "stress") == [-10.0, -100.0, 0.0], k
        assert _gp(k, "regime") == [REG_ELASTIC], k
        assert _gp(k, "state")[3] == 0.04928521338737498, k   # the pre-G04 build's value


# --------------------------------------------------------------------------------------------
# 5. the written mark rides the wire (slot 31, bit 3)
# --------------------------------------------------------------------------------------------
def test_g04_written_mark_survives_database_restore():
    def written():
        _quad("-stage", 0)
        _write("initStress22", -100.0)
        _write("K0y", 0.1)
        assert ops.analyze(1) == 0

    svp, shp, *_ = _projected_txc(100.0, 0.1 * 100.0)
    with tempfile.TemporaryDirectory(prefix="ladruno_g04_", ignore_cleanup_errors=True) as td:
        dbpath = os.path.join(td, "g04")
        written()
        try:
            ops.database("File", dbpath)
        except Exception as exc:  # noqa: BLE001 - build without FE_Datastore
            pytest.skip(f"database() unsupported in this build: {exc}")
        saved = ops.save(1)
        if saved is not None and saved < 0:
            pytest.skip("database save returned failure on this build")
        ops.wipe()
        _quad("-stage", 0)                               # the skeleton has no writes
        ops.database("File", dbpath)
        ops.restore(1)
        for k in range(1, 5):
            s = _gp(k, "stress")
            for a, b in zip(s, [-10.0, -100.0, 0.0]):
                assert abs(a - b) <= 1.0e-10 * abs(b) + 1.0e-12, (k, s)
        ops.updateMaterialStage("-material", 1, "-stage", 1)
        for k in range(1, 5):
            s = _gp(k, "stress")
            assert _rel(s[1], -svp, 1.0e-9) and _rel(s[0], -shp, 1.0e-9), (k, s)
            assert _gp(k, "regime") == [REG_FAILURE], k
        ops.wipe()                                       # release the datastore files


# --------------------------------------------------------------------------------------------
# 6. the projection inside the lazy flip is deterministic on worker threads
# --------------------------------------------------------------------------------------------
_THREAD_CHILD = r'''
import json, sys
sys.path.insert(0, sys.argv[1])
import opensees as ops
assert ops.__file__ == sys.argv[2], (ops.__file__, sys.argv[2])
nthreads = int(sys.argv[3])
hs = json.loads(sys.argv[4])
ops.wipe()
ops.model("basic", "-ndm", 3, "-ndf", 3)
nid = lambda i, j, k: 1 + i + 9 * (j + 2 * k)
for k in range(2):
    for j in range(2):
        for i in range(9):
            ops.node(nid(i, j, k), float(i), float(j), float(k))
            ops.fix(nid(i, j, k), 1, 1, 1)
ops.nDMaterial("LadrunoHS", 1, *hs, "-stage", 0)
for e in range(8):   # a shuffled tag order, as test_wp258_soil_threads.py
    i = (3 * e + 1) % 8
    ops.element("stdBrick", e + 1, nid(i, 0, 0), nid(i + 1, 0, 0), nid(i + 1, 1, 0), nid(i, 1, 0),
                nid(i, 0, 1), nid(i + 1, 0, 1), nid(i + 1, 1, 1), nid(i, 1, 1), 1)
ops.system("FullGeneral"); ops.numberer("Plain"); ops.constraints("Plain")
ops.test("NormDispIncr", 1.0e-10, 20, 0); ops.algorithm("Newton")
ops.integrator("LoadControl", 1.0); ops.analysis("Static")
ops.ladrunoThreads(nthreads)
for e in range(1, 9):
    ops.setParameter("-val", -40.0 - 10.0 * e, "-ele", e, "initStress33")
ops.setParameter("-val", 0.1, "-eleRange", 1, 8, "K0z")
ops.updateMaterialStage("-material", 1, "-stage", 1)    # eager on element 1, lazy elsewhere
for i in range(9):
    for j in range(2):
        ops.setNodeDisp(nid(i, j, 1), 1, 0.0005, "-commit")
rc = ops.analyze(1)
out = {"rc": rc, "gp": []}
for e in range(1, 9):
    for g in range(1, 9):
        out["gp"].append([x.hex() for x in ops.eleResponse(e, "material", g, "stress")]
                         + [x.hex() for x in ops.eleResponse(e, "material", g, "state")])
ops.ladrunoThreads(1)
print("RESULT " + json.dumps(out))
'''


def test_g04_flip_projection_threads_bit_identical():
    from _testbed.subprocess_run import run_python_script
    pyd = os.path.abspath(ops.__file__)
    probe = run_python_script(
        "import sys; sys.path.insert(0, %r)\nimport opensees as ops\n"
        "print('HW', ops.ladrunoThreads(1 << 20))\n" % os.path.dirname(pyd))
    if "built WITHOUT LADRUNO_OPENMP" in probe[1]:
        pytest.skip("binary built with LADRUNO_OPENMP=OFF")
    hw = [ln for ln in probe[1].splitlines() if ln.startswith("HW ")]
    if hw and int(hw[0].split()[1]) < 2:
        pytest.skip("single hardware thread")

    def run(n):
        rc, text = run_python_script(
            _THREAD_CHILD, argv=[os.path.dirname(pyd), pyd, str(n), json.dumps(HOSTUN)])
        assert rc == 0, text[-3000:]
        res = [ln for ln in text.splitlines() if ln.startswith("RESULT ")]
        assert res, text[-3000:]
        return json.loads(res[-1][len("RESULT "):]), text

    one, _ = run(1)
    two, text = run(2)
    assert one["rc"] == 0 and two["rc"] == 0
    assert "element update loop THREADED on 2 threads (8 elements)" in text, text[-3000:]
    # non-vacuous: every point carries its written vertical stress (50..120 kPa, about 0.86 of
    # it after the projection; entry 2 = sigma_zz) and was sheared plastically (entry 12 = the
    # state response's regime)
    assert len(one["gp"]) == 64, len(one["gp"])
    assert all(float.fromhex(g[2]) < -30.0 for g in one["gp"]), [g[2] for g in one["gp"]]
    assert all(float.fromhex(g[12]) > 0.0 for g in one["gp"]), [g[12] for g in one["gp"]]
    assert one["gp"] == two["gp"]


# --------------------------------------------------------------------------------------------
# 7. K0 > 1 (auto, OCR 4): G03's OC construction takes sigma_v from the written vertical axis
# --------------------------------------------------------------------------------------------
def test_g04_auto_k0_above_one_seeds_the_cap_from_the_vertical_axis():
    _quad("-K0nc", 0.5, "-OCR", 4.0, "-stage", 0)
    _write("initStress22", -100.0)
    _write("K0y", 0.0)
    sh = _auto_k0_sh(100.0, 4.0, 0.0, k0nc=0.5)
    assert sh == 125.0                                   # K0 = 1.25 > 1: sigma_1 is horizontal
    assert _rel(_gp(1, "stress")[0], -sh, 1.0e-12)
    ops.updateMaterialStage("-material", 1, "-stage", 1)

    def pp_k0nc_line(sv, alpha):
        sp = 4.0 * sv                                    # sigma_p = OCR sigma_v
        p = (sp + 2.0 * 0.5 * sp) / 3.0                  # pre-state (sp, K0nc sp, K0nc sp)
        q = sp - 0.5 * sp
        return math.sqrt(p * p + (q / alpha) ** 2)       # c = 0: a = 0, p_hat = p

    for k in range(1, 5):
        alpha = _gp(k, "capParams")[0]
        pp = _gp(k, "state")[4]
        assert _rel(pp, pp_k0nc_line(100.0, alpha), 1.0e-12), (k, pp, pp_k0nc_line(100.0, alpha))
        assert not _rel(pp, pp_k0nc_line(125.0, alpha), 0.1)   # sigma_1 = 125 gives +25 %


# --------------------------------------------------------------------------------------------
# 8. 3D: K0z, the shear writes, the initStress31 alias
# --------------------------------------------------------------------------------------------
def test_g04_three_dimensional_k0z_and_shear_writes():
    _cube("-stage", 0)
    _write("initStress33", -100.0)
    _write("initStress23", 3.0)
    _write("initStress31", 4.0)
    _write("initStress12", 2.0, 5)
    s = _gp(5, "stress")
    assert s == [0.0, 0.0, -100.0, 2.0, 3.0, 4.0], s
    assert _gp(1, "stress") == [0.0, 0.0, -100.0, 0.0, 3.0, 4.0]
    _write("K0z", 0.5)
    for g in range(1, 9):
        assert _gp(g, "stress") == [-50.0, -50.0, -100.0, 0.0, 0.0, 0.0], g


# --------------------------------------------------------------------------------------------
# 9. refusals: each prints why and leaves the stress unchanged
# --------------------------------------------------------------------------------------------
def test_g04_refusals_leave_the_stress_unchanged(capfd):
    def refused(tok, value, why, k=None):
        before = [_gp(g, "stress") for g in range(1, 5)]
        capfd.readouterr()
        _write(tok, value, k)
        err = capfd.readouterr().err
        assert why in err, (tok, value, err)
        assert [_gp(g, "stress") for g in range(1, 5)] == before, (tok, value)

    _quad("-stage", 0)
    _write("initStress22", -100.0)
    refused("K0z", 0.5, "needs ThreeDimensional")                  # PlaneStrain has no z axis
    refused("initStress23", 1.0, "needs ThreeDimensional")
    refused("initStress13", 1.0, "needs ThreeDimensional")
    refused("initStress11", 5.0, "wants a compressive normal stress")
    refused("K0y", -0.5, "wants K0 > 0")
    refused("initStress22", float("nan"), "wants a finite value")

    _quad("-nu", 0.45, "-OCR", 10.0, "-stage", 0)
    _write("initStress22", -100.0)
    assert _auto_k0_sh(100.0, 10.0, 0.0, nu=0.45) < 0.0
    refused("K0y", 0.0, "auto K0 is negative")

    _quad("-stage", 0)                                             # a tensile vertical stress
    for n, (x, y) in NODES:
        ops.setNodeDisp(n, 2, 0.001 * y, "-commit")
    assert ops.analyze(1) == 0
    assert _gp(1, "stress")[1] > 0.0
    refused("K0y", 0.5, "vertical stress is tensile")

    _quad("-stage", 0, view="PlaneStress")                         # a condensed view
    refused("initStress22", -100.0, "need ThreeDimensional, PlaneStrain or AxiSymmetric")

    _quad("-stage", 1)
    refused("initStress22", -100.0, "stage-0 operation")


# --------------------------------------------------------------------------------------------
# 10. K0 > 1 on every route: -vertical names the vertical axis (WP-282 review, finding 1)
# --------------------------------------------------------------------------------------------
# Deck: HOSTUN with -K0nc 0.5 -OCR 4, sigma_v = 60 on y and sigma_h = 100 (K0 = 1.67 > 1, a
# heavily overconsolidated clay). PLAXIS (MMM 2015 Eqs 2.41-2.46) builds the cap on the K0nc line
# at sigma_p = OCR sigma_v = 240. G03 took sigma_v = sigma_1 unless a K0y / K0z write named the
# axis, so `-sig03 100 60 100` and a stage-0 state written component by component got sigma_p =
# 400 (p_p +67 %, measured 317.61 against 190.57 on the review's phi-30 deck). Tolerances, fixed
# before the first run: the K0nc-line p_p rel 1e-12 (as test 7); route independence of
# (p_p, gamma_p) rel 1e-12 (the G03 bar); a database round trip 1e-10 (module notes).
_OC4 = ("-K0nc", 0.5, "-OCR", 4.0)
_K0GT1 = (100.0, 60.0, 100.0)


def _pp_k0nc_line(sv, alpha, ocr=4.0, k0nc=0.5):
    """p_p of the PLAXIS K0nc-line pre-state at sigma_p = OCR sv (c = 0: a = 0, p_hat = p)."""
    sp = ocr * sv
    p = (sp + 2.0 * k0nc * sp) / 3.0
    q = sp - k0nc * sp
    return math.sqrt(p * p + (q / alpha) ** 2)


def _pp_gam(gps=(1, 8)):
    return [(_gp(g, "pp")[0], _gp(g, "gamma_p")[0]) for g in gps]


def _flip_cube(write, *opts):
    _cube(*_OC4, *opts, "-stage", 0)
    write()
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    return _pp_gam()


def _write_components():
    for tok, v in (("initStress11", -100.0), ("initStress22", -60.0), ("initStress33", -100.0)):
        _write(tok, v)


def _write_k0y():
    _write("initStress22", -60.0)
    _write("K0y", 100.0 / 60.0)


def test_review_vertical_axis_gives_one_k0_above_one_state_on_every_route(capfd):
    _cube(*_OC4)
    alpha = _gp(1, "capParams")[0]
    pp_v = _pp_k0nc_line(60.0, alpha)                     # sigma_v = 60, the PLAXIS value
    pp_1 = _pp_k0nc_line(100.0, alpha)                    # sigma_v = sigma_1 = 100

    # The reference route of G04 (no -vertical): a K0y write names y. Passes before this fix.
    ref_route = _flip_cube(_write_k0y)
    assert all(_rel(pp, pp_v, 1.0e-12) for pp, _ in ref_route), (ref_route, pp_v)
    assert all(g > 0.0 for _, g in ref_route), ref_route           # the pre-state's shear memory
    assert _gp(1, "stress")[:3] == [-100.0, -60.0, -100.0]

    capfd.readouterr()
    routes = {}
    _cube(*_OC4, "-sig03", *_K0GT1, "-vertical", 2)
    routes["-sig03 -vertical 2 (auto: k0nc)"] = _pp_gam()
    _cube(*_OC4, "-sig03", *_K0GT1, "-vertical", 2, "-ocrPath", "k0nc")
    routes["-sig03 -vertical 2 -ocrPath k0nc"] = _pp_gam()
    routes["-sig03 -vertical 2 -stage 0, flip"] = _flip_cube(lambda: None, "-sig03", *_K0GT1, "-vertical", 2)
    routes["components -vertical 2, flip"] = _flip_cube(_write_components, "-vertical", 2)
    routes["K0y -vertical 2, flip"] = _flip_cube(_write_k0y, "-vertical", 2)
    _quad(*_OC4, "-sig03", *_K0GT1, "-vertical", 2)
    routes["PlaneStrain -sig03 -vertical 2"] = _pp_gam((1, 4))
    assert "-vertical" not in capfd.readouterr().err               # no hint once the axis is named
    for label, got in routes.items():
        for (pp, gam), (pp_r, gam_r) in zip(got, ref_route):
            assert _rel(pp, pp_r, 1.0e-12) and _rel(gam, gam_r, 1.0e-12), (label, got, ref_route)

    # 3D with z vertical: the same state rotated (sigma_v = 60 on z).
    _cube(*_OC4, "-sig03", 100.0, 100.0, 60.0, "-vertical", 3)
    for (pp, gam), (pp_r, gam_r) in zip(_pp_gam(), ref_route):
        assert _rel(pp, pp_r, 1.0e-12) and _rel(gam, gam_r, 1.0e-12), (pp, gam, ref_route)

    # The default (no -vertical) keeps sigma_v = sigma_1, now with a hint at parse time; a written
    # point without a K0 write likewise (no hint there: the flip runs on worker threads).
    capfd.readouterr()
    _cube(*_OC4, "-sig03", *_K0GT1)
    err = capfd.readouterr().err
    assert "-vertical" in err and "K0 > 1" in err, err
    assert all(_rel(pp, pp_1, 1.0e-12) for pp, _ in _pp_gam()), (_pp_gam(), pp_1)
    assert all(_rel(pp, pp_1, 1.0e-12) for pp, _ in _flip_cube(_write_components)), pp_1
    assert pp_1 > 1.5 * pp_v                                         # non-vacuous: +67 %
    capfd.readouterr()
    _cube(*_OC4, "-sig03", 100.0, 60.0, 60.0)                       # K0 < 1: sigma_1 is vertical
    assert "-vertical" not in capfd.readouterr().err

    # A zero vertical stress on the named axis means sigma_p = max(OCR 0, 0 + POP) = 0: no OC memory,
    # the normally consolidated state exactly (before, sigma_v <= 0 fell back to sigma_1).
    _cube("-K0nc", 0.5, "-sig03", 50.0, 0.0, 50.0)
    nc = _pp_gam()
    _cube(*_OC4, "-sig03", 50.0, 0.0, 50.0, "-vertical", 2)
    assert _pp_gam() == nc, (_pp_gam(), nc)


def test_review_vertical_axis_refusals_and_database(capfd):
    # parse: only 2 (y) or 3 (z), the axes of K0y / K0z
    for bad in ((1,), (4,), (0,), ("y",), ()):
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 3)
        with pytest.raises(Exception):
            ops.nDMaterial("LadrunoHS", 1, *HOSTUN, "-vertical", *bad)

    # a K0 write that names another axis than -vertical is refused, the stress unchanged
    def refused(tok, why):
        before = [_gp(g, "stress") for g in range(1, 9)]
        capfd.readouterr()
        _write(tok, 0.5)
        err = capfd.readouterr().err
        assert why in err and "-vertical" in err, (tok, err)
        assert [_gp(g, "stress") for g in range(1, 9)] == before, tok

    _cube("-vertical", 2, "-stage", 0)
    _write("initStress33", -100.0)
    refused("K0z", "names z")
    _cube("-vertical", 3, "-stage", 0)
    _write("initStress22", -100.0)
    refused("K0y", "names y")

    # -vertical survives a database restore into a skeleton WITHOUT it (slot 31 bits 6-7): the
    # restored point flips on sigma_v = s22, and printModel shows the axis.
    _cube(*_OC4, "-sig03", *_K0GT1, "-vertical", 2, "-stage", 0)
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    want = _pp_gam()
    with tempfile.TemporaryDirectory(prefix="ladruno_vax_", ignore_cleanup_errors=True) as td:
        dbpath = os.path.join(td, "vax")
        _cube(*_OC4, "-sig03", *_K0GT1, "-vertical", 2, "-stage", 0)
        try:
            ops.database("File", dbpath)
        except Exception as exc:  # noqa: BLE001 - build without FE_Datastore
            pytest.skip(f"database() unsupported in this build: {exc}")
        ops.save(1)
        ops.wipe()
        _cube(*_OC4, "-sig03", *_K0GT1, "-stage", 0)              # skeleton: sigma_1 route
        ops.database("File", dbpath)
        ops.restore(1)
        capfd.readouterr()
        ops.printModel("-ele", 1)
        out = capfd.readouterr()
        assert "vertical=y" in out.out + out.err, (out.out[-600:], out.err[-600:])
        ops.updateMaterialStage("-material", 1, "-stage", 1)
        for (pp, gam), (pp_w, gam_w) in zip(_pp_gam(), want):
            assert _rel(pp, pp_w, 1.0e-10) and _rel(gam, gam_w, 1.0e-10), (_pp_gam(), want)
        ops.wipe()


_VERTICAL_Z_2D_CHILD = r'''
import sys
sys.path.insert(0, sys.argv[1])
import opensees as ops
hs = [float(v) for v in sys.argv[2].split(",")]
ops.wipe()
ops.model("basic", "-ndm", 2, "-ndf", 2)
for n, (x, y) in ((1, (0.0, 0.0)), (2, (1.0, 0.0)), (3, (1.0, 1.0)), (4, (0.0, 1.0))):
    ops.node(n, x, y)
ops.nDMaterial("LadrunoHS", 1, *hs, "-vertical", 3)
print("PARSED", flush=True)
ops.element("quad", 1, 1, 2, 3, 4, 1.0, "PlaneStrain", 1)
print("ELEMENT BUILT", flush=True)
'''


def test_review_vertical_z_is_refused_in_a_two_dimensional_view():
    """-vertical 3 names z, which a 2D view does not have as a vertical axis (out of plane in
    PlaneStrain, hoop in AxiSymmetric, zero in PlaneStress): the 2D copy is refused. The vanilla
    quad exits on a refused copy, hence the child process."""
    from _testbed.subprocess_run import run_python_script
    pyd = os.path.abspath(ops.__file__)
    rc, text = run_python_script(_VERTICAL_Z_2D_CHILD,
                                 argv=[os.path.dirname(pyd), ",".join(map(str, HOSTUN))])
    assert "PARSED" in text, text[-3000:]
    assert "ELEMENT BUILT" not in text, text[-3000:]
    assert "-vertical 3" in text and "PlaneStrain" in text, text[-3000:]
