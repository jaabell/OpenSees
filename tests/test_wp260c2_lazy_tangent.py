"""WP-260c2 -- the lazy material tangent of LadrunoConcrete3D and the IMPL-EX trial work of LadrunoHS.

LAZY TANGENT (G-BYTE). A LadrunoConcrete3D trial on a non-condensed, non-confined view records what its tangent
needs and forms none; getTangent() forms it from that record on the first request after the trial. `-eagerTangent`
(a test switch) is the pre-WP path. The gates:

  * kernel (g++, tests/_testbed/concrete3d_lazy_tangent_check.cpp): returnMap with a TangentPlan + planTangent
    == the eager returnMap, bit for bit (stress, every State field, status, the 36 tangent entries), a second
    planTangent gives the same bits, and the deferred trial never writes its Dtan6 argument; every planTangent
    branch is reached (direct return, sub-incremented chain, failed return, Duvaut-Lions, the tension-dead cut,
    crushed, IMPL-EX);
  * material point (classic Tcl `ndTest`, every view): one random sequence of trials, tangent requests (each one
    twice), commits and reverts, run on the lazy material and on `-eagerTangent`: every printed stress and tangent
    is identical (%.17g round-trips), the two requests of a pair are identical, and a tangent requested after trials
    whose tangents were never requested is the eager one AT THAT TRIAL (a stale tangent fails);
  * finite elements (Ladruno_scripts/wp260c2_gbyte.py): lazy vs -eagerTangent in this build, bit-identical step
    return codes, load factors, displacements and Gauss-point stress / strain / tangent / damage / kappa_p /
    sub-step / failure counters, on stdBrick, LadrunoBrick (bbar, std), plane strain, plane stress, a layered shell
    and the d1b deck, under Newton, ModifiedNewton and KrylovNewton with factor reuse; the lazy run forms fewer
    tangents where the element or the algorithm asks for none (`tangentForms`).
  The battery against a reference BUILD (origin/ladruno) is the script's `compare` mode; see the ledger fragment.

LADRUNOHS -implex (G-BYTE): the trial no longer forms the implicit tangent it never reports (kernel check in
tests/_testbed/hs_implex_skip_check.cpp). `LadrunoHS -implexGe frozen` (G-OPT, HSsmall) freezes Ge at the committed
state, so a step is linear and the IMPL-EX tangent symmetric (kernel check there + the FE test below).

The commit-deferred IMPL-EX (-implexCommit) was dropped from this WP: Domain::commit() aborts the analysis after a
WP-99 commit refusal, so moving a refusal from the trial to the commit turns a recoverable cut step into an abort.
"""
import json
import os
import random
import shutil
import subprocess
import sys
import zlib

import pytest

from _cxx import cxx_runtime_flags

pytestmark = [pytest.mark.zone_a]

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, os.pardir))
TESTBED = os.path.join(HERE, "_testbed")
sys.path.insert(0, os.path.join(REPO, "Ladruno_scripts"))
import wp260c2_gbyte as gb  # noqa: E402

_DIST_BIN = os.environ.get("LADRUNO_DIST_BIN") or os.path.join(REPO, "dist", "bin")
_EXE = os.environ.get("LADRUNO_TCL_EXE") or os.path.join(_DIST_BIN, "OpenSees.exe" if os.name == "nt" else "OpenSees")
_HAVE_PYD = os.path.exists(os.path.join(_DIST_BIN, "opensees.pyd" if os.name == "nt" else "opensees.so"))
_HAVE_EXE = os.path.exists(_EXE)


# ------------------------------------------------------------------------------------------------ kernels (g++)
def _gxx_run(src, tmp_path, name):
    gpp = shutil.which("g++")
    exe = os.path.join(tmp_path, name + ".exe")
    subprocess.run([gpp, "-std=c++17", "-O2", "-ffp-contract=off", "-I", os.path.join(REPO, "SRC", "material", "nD"),
                    os.path.join(TESTBED, src), "-o", exe, *cxx_runtime_flags()],
                   stdin=subprocess.DEVNULL, check=True, cwd=REPO)
    return subprocess.run([exe], stdin=subprocess.DEVNULL, cwd=REPO, capture_output=True, text=True, timeout=1200)


@pytest.mark.skipif(shutil.which("g++") is None, reason="g++ not available")
def test_concrete3d_kernel_lazy_equals_eager(tmp_path):
    out = _gxx_run("concrete3d_lazy_tangent_check.cpp", tmp_path, "c3dlazy")
    assert out.returncode == 0 and "LAZY TANGENT CHECK: ALL PASS" in out.stdout, out.stdout + out.stderr


@pytest.mark.skipif(shutil.which("g++") is None, reason="g++ not available")
def test_hs_kernel_implex_skip_and_frozen_ge(tmp_path):
    out = _gxx_run("hs_implex_skip_check.cpp", tmp_path, "hsskip")
    assert out.returncode == 0 and "HS IMPLEX SKIP CHECK: ALL PASS" in out.stdout, out.stdout + out.stderr


# ------------------------------------------------------------------------------------------------ material point
C3D = "LadrunoConcrete3D 1 30000.0 0.2 30.0 3.0 0.1 5.0 -lch 50.0"
_ORDER = {"ThreeDimensional": 6, "PlaneStrain": 3, "PlaneStress": 3, "PlateFiber": 5, "BeamFiber": 3}


def _sequence(seed, order, scale, nsteps=40):
    """A random trial / tangent / commit / revert script. Tangent requests come in pairs and skip some trials."""
    rng = random.Random(seed)
    d = [rng.uniform(-1.0, 1.0) for _ in range(order)]
    eps = [0.0] * order
    ops = []
    for s in range(nsteps):
        if rng.random() < 0.2:                                    # change direction (unloading / reloading)
            d = [rng.uniform(-1.0, 1.0) for _ in range(order)]
        target = [e + scale * x for e, x in zip(eps, d)]
        nit = rng.randint(1, 4)
        for it in range(nit):
            amp = 0.3 * scale * (nit - 1 - it)
            trial = [t + amp * rng.uniform(-1.0, 1.0) for t in target]
            ops.append(("strain", trial))
            ops.append(("stress",))
            if rng.random() < 0.45:
                ops += [("tan",), ("tan",)]
        if rng.random() < 0.12:
            ops += [("revert",), ("tan",)]
        else:
            ops.append(("commit",))
            eps = trial
            if rng.random() < 0.5:
                ops.append(("tan",))
    return ops


def _tcl(matcmd, view, ops):
    lines = ["wipe", "model testNDMaterial", "nDMaterial " + matcmd, "ndTest material 1 %s" % view]
    for op in ops:
        if op[0] == "strain":
            lines.append("if {[catch {ndTest strain %s}]} {puts R} else {puts T}" % " ".join("%.17g" % x for x in op[1]))
        elif op[0] == "stress":
            lines.append("puts \"S [ndTest getStress]\"")
        elif op[0] == "tan":
            lines.append("puts \"K [ndTest getTangent]\"")
        elif op[0] == "commit":
            lines.append("if {[catch {ndTest commit}]} {puts CR} else {puts C}")
        else:
            lines.append("if {[catch {ndTest revert}]} {puts VR} else {puts V}")
    return "\n".join(lines) + "\nputs DONE\n"


def _run_tcl(script, tmp_path, name):
    path = os.path.join(tmp_path, name + ".tcl")
    with open(path, "w") as f:
        f.write(script)
    env = dict(os.environ, LADRUNO_OPENSEES_QUIET="1")
    p = subprocess.run([_EXE, path], capture_output=True, text=True, timeout=600, env=env, cwd=str(tmp_path),
                       stdin=subprocess.DEVNULL)
    out = p.stdout + p.stderr                           # classic OpenSees.exe writes Tcl `puts` to stderr
    lines = [ln.strip() for ln in out.splitlines() if ln[:2] in ("S ", "K ") or ln.strip() in
             ("T", "R", "C", "CR", "V", "VR", "DONE")]
    assert lines and lines[-1] == "DONE", p.stdout[-3000:] + p.stderr[-3000:]
    return lines


_MP_CASES = [(v, f, sc) for v in _ORDER for f, sc in (("", 1.5e-4), ("", 1.2e-3), ("-implex", 1.5e-4),
                                                         ("-eta 0.05", 3.0e-4), ("-subIncr refuse", 2.0e-3))]


@pytest.mark.skipif(not _HAVE_EXE, reason="classic OpenSees exe not built")
@pytest.mark.parametrize("view,flags,scale", _MP_CASES)
def test_material_point_lazy_equals_eager(view, flags, scale, tmp_path):
    ops = _sequence(zlib.crc32(("%s|%s|%g" % (view, flags, scale)).encode()), _ORDER[view], scale)
    lazy = _run_tcl(_tcl(C3D + " " + flags, view, ops), tmp_path, "lazy")
    eager = _run_tcl(_tcl(C3D + " " + flags + " -eagerTangent", view, ops), tmp_path, "eager")
    assert len(lazy) == len(eager)
    for i, (a, b) in enumerate(zip(lazy, eager)):
        assert a == b, "line %d differs (%s, %s):\nlazy  %s\neager %s" % (i, view, flags, a, b)
    # a tangent requested twice is identical
    for i in range(1, len(lazy)):
        if lazy[i].startswith("K ") and lazy[i - 1].startswith("K "):
            assert lazy[i] == lazy[i - 1]
    # the sequence really loads the material: several distinct tangents, and commits (or, on the refuse cases, refusals)
    ks = sorted(set(ln for ln in lazy if ln.startswith("K ")))
    assert len(ks) > 2 and (lazy.count("C") > 10 or lazy.count("R") > 5), (len(ks), lazy.count("C"), lazy.count("R"))


@pytest.mark.skipif(not _HAVE_EXE, reason="classic OpenSees exe not built")
@pytest.mark.parametrize("view", ["ThreeDimensional", "PlaneStrain", "PlaneStress"])
def test_implex_non_finite_trial_still_refuses(view, tmp_path):
    """Under -implex a trial whose strain overflows (the elastic predictor goes to inf) is refused at the trial, and
    the material stays usable: revert, then an ordinary strain integrates and commits."""
    n = {"ThreeDimensional": 6, "PlaneStrain": 3, "PlaneStress": 3}[view]
    small = [-1.0e-4] + [0.0] * (n - 1)
    huge = [1.0e305] + [0.0] * (n - 1)
    out = _run_tcl(_tcl(C3D + " -implex", view, [("strain", small), ("commit",), ("strain", huge), ("revert",),
                                                  ("strain", small), ("commit",)]), tmp_path, "nf")
    assert out == ["T", "C", "R", "V", "T", "C", "DONE"], out


# ------------------------------------------------------------------------------------------------ finite elements
_FE_LAZY = ["brick3d/newton/default", "brick3d/modnewton/default", "lbrick3d/krylov/default",
            "lbrickstd/newton/default", "brick3dc/krylov/default", "brick3dcr/newton/refuse", "apex/newton/default",
            "pe/krylov/default", "ps/newton/default", "shell/krylov/default", "brick3d/newton/eta",
            "brick3d/krylov/implex", "d1b/krylov/default"]


@pytest.mark.skipif(not _HAVE_PYD, reason="opensees.pyd not built")
@pytest.mark.parametrize("key", _FE_LAZY)
def test_fe_lazy_equals_eager(key):
    lazy = gb.run_case(_DIST_BIN, key)
    eager = gb.run_case(_DIST_BIN, key, ["-eagerTangent"])
    assert gb.diff(eager, lazy) == "", (key, gb.diff(eager, lazy))
    trials_l, formed_l = lazy["forms"]
    trials_e, formed_e = eager["forms"]
    assert trials_l == trials_e and formed_e == trials_e           # eager: one tangent per kernel trial
    host = key.split("/")[0]
    if host in ("ps", "shell"):                                    # condensed views stay eager
        assert formed_l == formed_e
    else:
        assert formed_l <= formed_e
        if "modnewton" in key or "krylov" in key or host.startswith("lbrick") or host == "d1b":
            assert formed_l < formed_e, (key, lazy["forms"])


@pytest.mark.skipif(not _HAVE_PYD, reason="opensees.pyd not built")
@pytest.mark.parametrize("key", ["brick3d/krylov/default", "brick3d/krylov/implex", "shell/krylov/implex"])
def test_fe_threaded_equals_serial(key):
    """The lazy tangent is formed on the threaded tangent loop (stdBrick, ASDShellQ4): 8 threads give the 1-thread
    bits."""
    one = gb.run_case(_DIST_BIN, key)
    eight = gb.run_case(_DIST_BIN, key, threads=8)
    assert gb.diff(one, eight) == "", gb.diff(one, eight)
    assert one["forms"] == eight["forms"]


_HS_FE = r'''
import json, os, sys
dist = sys.argv[1]
os.environ["PATH"] = dist + os.pathsep + os.environ.get("PATH", "")
os.add_dll_directory(dist)
sys.path.insert(0, dist)
import opensees as ops
mat = json.loads(sys.argv[2])
GAMMA, Q_SUR, NG, W, H, B, DS = 18.0, 20.0, 8, 6.0, 3.0, 1.0, 2.0e-4
NX, NY, NZ, D = 8, 2, 4, 1.0
ops.wipe()
ops.model("basic", "-ndm", 3, "-ndf", 3)
dx, dy, dz = W / NX, D / NY, H / NZ
nid = lambda i, j, k: 1 + i + (NX + 1) * (j + (NY + 1) * k)
for k in range(NZ + 1):
    for j in range(NY + 1):
        for i in range(NX + 1):
            ops.node(nid(i, j, k), -0.5 * W + i * dx, j * dy, -H + k * dz)
ops.nDMaterial(mat[0], 1, *mat[1:])
tag = 0
for k in range(NZ):
    for j in range(NY):
        for i in range(NX):
            tag += 1
            ops.element("stdBrick", tag, nid(i, j, k), nid(i + 1, j, k), nid(i + 1, j + 1, k), nid(i, j + 1, k),
                        nid(i, j, k + 1), nid(i + 1, j, k + 1), nid(i + 1, j + 1, k + 1), nid(i, j + 1, k + 1), 1)
for k in range(NZ + 1):
    for j in range(NY + 1):
        for i in range(NX + 1):
            n = nid(i, j, k)
            if k == 0:
                ops.fix(n, 1, 1, 1)
            else:
                ops.fix(n, 1 if i in (0, NX) else 0, 1 if j in (0, NY) else 0, 0)
ops.timeSeries("Linear", 1)
ops.pattern("Plain", 1, 1)
fz = GAMMA * dx * dy * dz / 8.0
for k in range(NZ):
    for j in range(NY):
        for i in range(NX):
            for a in (i, i + 1):
                for b in (j, j + 1):
                    for c in (k, k + 1):
                        ops.load(nid(a, b, c), 0.0, 0.0, -fz)
for j in range(NY + 1):
    for i in range(NX + 1):
        ops.load(nid(i, j, NZ), 0.0, 0.0, -Q_SUR * (dx if 0 < i < NX else 0.5 * dx) * (dy if 0 < j < NY else 0.5 * dy))
ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("BandGeneral")
ops.test("NormDispIncr", 1.0e-8, 60, 0); ops.algorithm("Newton"); ops.integrator("LoadControl", 1.0 / NG)
ops.analysis("Static")
ops.updateMaterialStage("-material", 1, "-stage", 0)
rcs = [ops.analyze(1) for _ in range(NG)]
ops.loadConst("-time", 0.0)
ops.updateMaterialStage("-material", 1, "-stage", 1)
ops.timeSeries("Linear", 2)
ops.pattern("Plain", 2, 2)
foot = [nid(i, j, NZ) for j in range(NY + 1) for i in range(NX + 1) if abs(-0.5 * W + i * dx) <= 0.5 * B + 1e-9]
master = nid(NX // 2, 0, NZ)
for n in foot:
    if n != master:
        ops.equalDOF(master, n, 3)
ops.load(master, 0.0, 0.0, -1.0)
ops.algorithm("KrylovNewton", "-maxDim", 20, "-reuseFactor", 3, "-reuseIter", 8)
ops.integrator("DisplacementControl", master, 3, -DS)
nodes = [nid(i, j, k) for k in range(NZ + 1) for j in range(NY + 1) for i in range(NX + 1)]
steps = []
for s in range(8):
    r = ops.analyze(1)
    steps.append([r, ops.getLoadFactor(2).hex(), [x.hex() for n in nodes for x in ops.nodeDisp(n)]])
pts = [[float(v).hex() for v in ops.eleResponse(e, "material", gp, w)] for e in range(1, tag + 1) for gp in range(1, 9)
       for w in ("stress", "strain", "tangent", "state", "regime", "implexError")]
print("RESULT " + json.dumps({"rcs": rcs, "steps": steps, "pts": pts}))
'''

_HS = ["LadrunoHS", 35000.0, 35000.0, 105000.0, 0.5, 10.0, 38.0, 8.0, "-nu", 0.2, "-pref", 100.0, "-Rf", 0.9,
       "-OCR", 1.5, "-stage", 0, "-implex"]


def _hs_fe(mat):
    p = subprocess.run([sys.executable, "-S", "-c", _HS_FE, _DIST_BIN, json.dumps(mat)], capture_output=True, text=True,
                       timeout=900, stdin=subprocess.DEVNULL)
    res = [ln for ln in p.stdout.splitlines() if ln.startswith("RESULT ")]
    assert p.returncode == 0 and res, p.stdout[-3000:] + p.stderr[-3000:]
    return json.loads(res[-1][len("RESULT "):])


def _tangents(r):
    return [[float.fromhex(v) for v in p] for p in r["pts"][2::6]]


@pytest.mark.skipif(not _HAVE_PYD, reason="opensees.pyd not built")
def test_fe_hs_implex_frozen_ge():
    """HSsmall -implex on the footing: the default (secant Ge) IMPL-EX tangent is unsymmetric somewhere; with
    -implexGe frozen every Gauss-point tangent is symmetric, the run converges, the push yields, the results differ
    from the secant run (the option is not inert), and implexError (getImplexError) is finite, >= 0 and > 0 somewhere."""
    mat = _HS + ["-smallStrain", 1.0e5, 1.0e-4]
    sec = _hs_fe(mat)
    frz = _hs_fe(mat + ["-implexGe", "frozen"])
    for r in (sec, frz):
        assert all(x == 0 for x in r["rcs"]) and all(st[0] == 0 for st in r["steps"])
        err = [float.fromhex(p[0]) for p in r["pts"][5::6] if p]
        assert err and all(e >= 0.0 and e == e and e != float("inf") for e in err) and max(err) > 0.0
    assert frz["steps"] != sec["steps"]

    def asym(K):
        assert len(K) == 36, len(K)
        scale = max(abs(x) for x in K) or 1.0
        return max(abs(K[6 * i + j] - K[6 * j + i]) for i in range(6) for j in range(6)) / scale

    assert max(asym(K) for K in _tangents(sec)) > 1.0e-8
    assert max(asym(K) for K in _tangents(frz)) <= 1.0e-12
    regimes = {float.fromhex(p[0]) for p in frz["pts"][4::6] if p}
    assert any(x > 0 for x in regimes), regimes


# ------------------------------------------------------------------------------------------------ -implexGe on the wire
# Merged with WP-282 (#1237): sendSelf slot 30 is WP-282's bit field; bit 1 carries -implexGe frozen. A database written
# by a frozen material and restored into a secant (-implex only) model must come back frozen.
_HS_DB = r'''
import json, os, sys
d = sys.argv[1]
os.add_dll_directory(d); sys.path.insert(0, d); os.environ["LADRUNO_OPENSEES_QUIET"] = "1"
import opensees as ops
mat, mode, db = json.loads(sys.argv[2]), sys.argv[3], sys.argv[4]
CUBE = {1: (0., 0., 0.), 2: (1., 0., 0.), 3: (1., 1., 0.), 4: (0., 1., 0.),
        5: (0., 0., 1.), 6: (1., 0., 1.), 7: (1., 1., 1.), 8: (0., 1., 1.)}
def cube(m):
    ops.wipe(); ops.model("basic", "-ndm", 3, "-ndf", 3)
    for n, xyz in CUBE.items():
        ops.node(n, *xyz); ops.fix(n, 1, 1, 1)
    ops.nDMaterial(*m); ops.element("stdBrick", 1, *CUBE.keys(), 1)
    ops.system("FullGeneral"); ops.numberer("Plain"); ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-10, 20, 0); ops.algorithm("Newton"); ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
def step(k):
    exx, eyy, ezz, gxy = 0.0, 0.0, -2.0e-4 * k, 1.5e-4 * k
    for n, (x, y, z) in CUBE.items():
        ops.setNodeDisp(n, 1, exx * x + 0.5 * gxy * y, "-commit")
        ops.setNodeDisp(n, 2, 0.5 * gxy * x + eyy * y, "-commit")
        ops.setNodeDisp(n, 3, ezz * z, "-commit")
    return ops.analyze(1)
def gps():
    return [[float(v).hex() for w in ("stress", "tangent", "implexError")
             for v in ops.eleResponse(1, "material", g, w)] for g in range(1, 9)]
cube(mat)
rcs = []
if mode == "restore":
    ops.database("File", db); ops.restore(1); first = 6
else:
    first = 1
for k in range(first, 11):
    rcs.append(step(k))
    if mode == "save" and k == 5:
        ops.database("File", db); ops.save(1)
print("RESULT " + json.dumps({"rcs": rcs, "gps": gps()}))
'''


def _hs_db(mat, mode, db):
    p = subprocess.run([sys.executable, "-S", "-c", _HS_DB, _DIST_BIN, json.dumps(mat), mode, db], capture_output=True,
                       text=True, timeout=600, stdin=subprocess.DEVNULL)
    res = [ln for ln in p.stdout.splitlines() if ln.startswith("RESULT ")]
    assert p.returncode == 0 and res, p.stdout[-3000:] + p.stderr[-3000:]
    return json.loads(res[-1][len("RESULT "):])


@pytest.mark.skipif(not _HAVE_PYD, reason="opensees.pyd not built")
def test_hs_implex_frozen_ge_survives_database_restore(tmp_path):
    """Save a frozen HSsmall -implex cube at step 5, restore it into a model built WITHOUT -implexGe frozen, run steps
    6-10: bit for bit the uninterrupted frozen run (stress, tangent, implexError), so slot 30 bit 1 came back. Control:
    the secant run differs, and a secant database restored into a frozen-built model runs as secant."""
    base = ["LadrunoHS", 1, 35000.0, 35000.0, 105000.0, 0.5, 5.0, 35.0, 5.0, "-sig0", 100.0, "-implex",
            "-smallStrain", 1.0e5, 1.0e-4]
    frozen = base + ["-implexGe", "frozen"]
    db_f, db_s = str(tmp_path / "frz"), str(tmp_path / "sec")
    full_f = _hs_db(frozen, "save", db_f)
    full_s = _hs_db(base, "save", db_s)
    assert all(r == 0 for r in full_f["rcs"] + full_s["rcs"])
    assert full_f["gps"] != full_s["gps"]                      # the option is not inert on this path
    back_f = _hs_db(base, "restore", db_f)                     # secant-built model, frozen database
    back_s = _hs_db(frozen, "restore", db_s)                   # frozen-built model, secant database
    assert back_f["rcs"] == full_f["rcs"][5:] and back_f["gps"] == full_f["gps"]
    assert back_s["rcs"] == full_s["rcs"][5:] and back_s["gps"] == full_s["gps"]
