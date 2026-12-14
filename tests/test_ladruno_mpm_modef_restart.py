"""WP-301 (issue #1221): mode-F (explicit) database restart, with the `mpm contact` rows and
tallies in the pack. Gates G1-G5 of the WP-301 brief (.claude/skills/ladruno-mpm/references/
wp-briefs.md), the frozen observable list of Ladruno_implementation/301_mpm_modef_restart_design.md
section 7 with the Round-1 rulings applied (Q2: host-held items at the restore point,
material-derived items after every continued step; Q4: route S's grid pressure after steps
only; Q5: G3 on the two Python shapes, plus same-process Tcl for LadrunoJ2; Q7: restore without
`wipe` and `mpm reset` after a restore).

* G1 -- a DruckerPrager body hit by an elastic body through a frictional contact row, a ramped
  gravity series: saved at step K, restored and continued to N in every shape (Python one
  process, Python fresh process, Tcl one exe, Tcl two exes), serial and at 1/2/4/8 threads and
  saved at 1 / restored at 8; bit for bit against the uninterrupted run. Preconditions (a DP
  particle yielded, contact live at the save) are asserted, never skipped: without them the G1m
  mutants could not go red.
* G2 -- 232m's C4 slide deck saved mid-slide (step 2500 of 5000).
* G3 -- one deck per admitted material family, and a route-S two-phase body.
* G4 -- pack v6 next to v5 in mode A; a hand-patched v5 "mode F" pack is refused; D3's upgrade
  WARNINGs.
* G5 -- D5 (a mode-F save before the first step), and mode A's pre-step refusal still in force.

Every run is a child process (tests/ladruno_mpm_modef_restart_harness.py); "equal" is a digest
of the raw float64 bytes. Each engine is compared with itself.
"""
from __future__ import annotations

import struct
import sys
import tempfile
from pathlib import Path

import pytest

TESTS = Path(__file__).resolve().parent
sys.path.insert(0, str(TESTS))
import ladruno_mpm_modef_restart_harness as H  # noqa: E402

pytestmark = pytest.mark.zone_a

DP = ["DruckerPrager", 1, 1.6666666666666666e7, 7.6923076923076922e6, 50.0, 0.21, 0.0, 0.0,
      0.0, 0.0, 0.0, 0.0, 0.0, 0.0]


def _ops():
    try:
        from _testbed import ops
    except Exception as exc:  # pragma: no cover - environment
        pytest.skip(f"opensees module not importable: {exc}")
    if not hasattr(ops, "mpm"):
        pytest.skip("this opensees build has no `mpm` command")
    return ops


_HW = []


def _hw():
    if not _HW:
        ops = _ops()
        _HW.append(int(ops.ladrunoThreads(1024)))
        ops.ladrunoThreads(1)
    return _HW[0]


def _need_threads(*ns):
    hw = _hw()
    for n in ns:
        if n is not None and n > hw:
            pytest.skip(f"{n} threads asked, the machine has {hw} (Q8: the desktop runs them)")


def _ids(t):
    if t is None:
        return "serial"
    if isinstance(t, tuple):
        return "%dto%d" % t
    return "t%d" % t


# --------------------------------------------------------------------------- #
#  G1                                                                          #
# --------------------------------------------------------------------------- #
G1_K, G1_N = 100, 200


def _g1_setup():
    return [("wipe", []), ("model", ["basic", "-ndm", 2, "-ndf", 2]),
            ("nDMaterial", DP),
            ("nDMaterial", ["ElasticIsotropic", 2, 2.0e7, 0.3]),
            ("timeSeries", ["Path", 9001, "-time", [0.0, 0.015, 1.0e9], "-values", [0.0, 1.0, 1.0]]),
            ("mpm", ["grid", H.HOST, "-origin", 0.0, 0.0, "-h", 0.1, "-cells", 24, 12,
                     "-basis", "gimp"]),
            ("mpm", ["body", 1, "box", 0.6, 0.0, 1.8, 0.5, "-ppc", 2, "-mat", 1, "-rho", 2000.0]),
            ("mpm", ["body", 2, "box", 1.0, 0.5, 1.4, 0.9, "-ppc", 2, "-mat", 2, "-rho", 2000.0]),
            ("mpm", ["velocity", 2, "uniform", 0.0, -3.0]),
            ("mpm", ["contact", 1, 2, "-mu", 0.3]),
            ("mpm", ["fix", "xmin", "x"]), ("mpm", ["fix", "xmax", "x"]),
            ("mpm", ["wall", "ymin", 0.3]),
            ("mpm", ["gravity", 0.0, -10.0]),
            ("mpm", ["timeSeries", 9001]),
            ("mpm", ["flip", 1.0])]


G1_PRE = [("stateSize", ["particleResponse", "-size", "state"]),
          ("state", ["particleResponse", "state"]),
          ("contact", ["debug", "contact"])]


def _g1(threads=None, K=G1_K, N=G1_N):
    t0, t1 = threads if isinstance(threads, tuple) else (threads, threads)
    name = "g1_%s_K%d" % (_ids(threads), K)
    return H.plan(name, _g1_setup(), 1.0e-4, K, N, threads=t0, threads_after=t1, pre=G1_PRE)


def _dp_norm_ep(pre):
    """max over the DP particles of `state` index 4 (norm_ep, DruckerPrager.cpp:466-470)."""
    best, i = 0.0, 0
    for s in pre["stateSize"]:
        s = int(s)
        if s <= 0:
            continue
        if s > 4:
            best = max(best, pre["state"][i + 4])
        i += s
    return best


def _g1_preconditions(pre):
    assert _dp_norm_ep(pre) > 0.0, "G1 precondition: no DruckerPrager particle has yielded at the save"
    c = pre["contact"]
    assert len(c) == 16, c
    assert c[0] == 1.0 and c[2] > 0 and c[10] > 0 and c[7] != 0.0, \
        f"G1 precondition: contact is not live at the save (nPair, ctSteps, Jn) = {c[2], c[10], c[7]}"


_REF: dict = {}


def _ref_py(p):
    if p["name"] not in _REF:
        _REF[p["name"]] = H.run_python(p, "ref")
    return _REF[p["name"]]


_REF_TCL: dict = {}


def _ref_tcl(p, exe):
    if p["name"] not in _REF_TCL:
        _REF_TCL[p["name"]] = H.run_tcl(p, "ref", exe)
    return _REF_TCL[p["name"]]


def _check(ref, got, exclude=()):
    assert "build" not in got or got["build"] == ref["build"], (got.get("build"), ref.get("build"))
    host = got["obs"].get("restore", {})
    for k in ("debug contact nodes", "debug contact grid"):   # D2: no dump survives a restore
        assert host.get(k, "").startswith("0:"), (k, host.get(k))
    bad = H.compare(ref, got, exclude)
    assert not bad, "\n".join(bad)


G1_THREADS = [None, 1, 2, 4, 8, (1, 8)]


@pytest.mark.parametrize("threads", G1_THREADS, ids=_ids)
@pytest.mark.parametrize("shape", ["one", "two"])
def test_g1_python(shape, threads):
    """G1, Python shapes 1 (wipe + restore in one process) and 2 (restore in a fresh one)."""
    _ops()
    _need_threads(*(threads if isinstance(threads, tuple) else (threads,)))
    t0 = threads[0] if isinstance(threads, tuple) else threads
    ref = _ref_py(_g1(t0))
    _g1_preconditions(ref["pre"])
    got = H.python_shape(_g1(threads), shape)
    _g1_preconditions(got["pre"])
    _check(ref, got)
    t1 = threads[1] if isinstance(threads, tuple) else threads
    if t1 is not None and t1 > 1:
        assert int(got["thr"][0]) == t1, got["thr"]       # the transfer loops threaded


@pytest.mark.parametrize("threads", G1_THREADS, ids=_ids)
@pytest.mark.parametrize("shape", ["one", "two"])
def test_g1_tcl(shape, threads):
    """G1, classic Tcl shapes 3 (wipe + restore in one OpenSees.exe) and 4 (two exes)."""
    exe = H.tcl_exe()
    if exe is None:
        pytest.skip("classic OpenSees exe not found (build it, or set LADRUNO_TCL_EXE)")
    _need_threads(*(threads if isinstance(threads, tuple) else (threads,)))
    t0 = threads[0] if isinstance(threads, tuple) else threads
    ref = _ref_tcl(_g1(t0), exe)
    got = H.run_tcl(_g1(threads), shape, exe)
    for r in (ref, got):
        _g1_preconditions(r["pre"])
    _check(ref, got)


def test_g1_restore_without_wipe():
    """Q7: the live host moves on past the save, then `restore` reaches it in place (no
    `wipe`: Domain::recvSelf's unchanged-geometry branch); the continuation is bit for bit."""
    _ops()
    p = _g1()
    ref = _ref_py(p)
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as td:
        got = H.run_python(p, "nowipe", str(Path(td) / "mpmdb"))
    _g1_preconditions(got["pre"])
    _check(ref, got)


def test_g1_mpm_reset_after_restore():
    """Q7: `mpm reset` after a restore returns to the state at the first `mpm analyze` (the
    snapshot travels in the pack) with every material at its start; the same N steps as a
    fresh epoch are bit for bit the uninterrupted run's. Only the epoch counter differs."""
    _ops()
    p = _g1()
    ref = _ref_py(p)
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as td:
        got = H.run_python(p, "reset", str(Path(td) / "mpmdb"))
    _g1_preconditions(got["pre"])
    _check(ref, got, exclude=("info epoch",))


# --------------------------------------------------------------------------- #
#  G2: 232m's C4 slide, saved mid-slide                                        #
# --------------------------------------------------------------------------- #
def _lists(a):
    return [_lists(x) for x in a] if isinstance(a, (list, tuple)) else a


def _g2(threads=None):
    import test_ladruno_mpm_contact_c0 as T0
    name = "c4_incline_slide_2d"
    H0, c = T0._harness_case(name)
    cmds = [(n, _lists(a)) for n, a in T0._ordered(H0.setup_commands(c))]
    for t in T0.CASES[name]:
        if t[0] == "contact":
            cmds.append(("mpm", ["contact", int(t[1]), int(t[2]), "-mu", float(t[3])]))
    assert c["steps"] == 5000
    return H.plan("g2_%s" % _ids(threads), cmds, c["dt"], 2500, 5000, threads=threads,
                  per_step="material", pre=[("contact", ["debug", "contact"])])


def _g2_preconditions(pre):
    c = pre["contact"]
    assert c[3] > 0, f"G2 precondition: no approaching pair node at the save ({c})"
    assert c[2] - c[4] > 0, f"G2 precondition: no sliding pair node at the save ({c})"


def _com_x(r):
    x = H.raw_floats(r, "step5000", "particleData x")
    b = H.raw_floats(r, "step5000", "particleData body")
    m = H.raw_floats(r, "step5000", "particleData m")
    num = sum(mi * xi for mi, xi, bi in zip(m, x[0::2], b) if bi == 1.0)
    return num / sum(mi for mi, bi in zip(m, b) if bi == 1.0)


@pytest.mark.parametrize("threads", [None, 8], ids=_ids)
@pytest.mark.parametrize("shape", ["one", "two"])
def test_g2_python(shape, threads):
    _ops()
    _need_threads(threads)
    p = _g2(threads)
    ref = _ref_py(p)
    _g2_preconditions(ref["pre"])
    got = H.python_shape(p, shape)
    _g2_preconditions(got["pre"])
    _check(ref, got)
    assert struct.pack("<d", _com_x(got)) == struct.pack("<d", _com_x(ref))


@pytest.mark.parametrize("threads", [None, 8], ids=_ids)
@pytest.mark.parametrize("shape", ["one", "two"])
def test_g2_tcl(shape, threads):
    exe = H.tcl_exe()
    if exe is None:
        pytest.skip("classic OpenSees exe not found (build it, or set LADRUNO_TCL_EXE)")
    _need_threads(threads)
    p = _g2(threads)
    ref = _ref_tcl(p, exe)
    got = H.run_tcl(p, shape, exe)
    for r in (ref, got):
        _g2_preconditions(r["pre"])
    _check(ref, got)


# --------------------------------------------------------------------------- #
#  G3: one deck per material family                                            #
# --------------------------------------------------------------------------- #
J2 = ["LadrunoJ2", 1, 1.6666666666666666e7, 7.6923076923076922e6, "-iso", "voce", 100.0, 0.0,
      0.0, 0.0]
SANISAND = [264.32, 0.3129, 0.6944, 1.3309, 0.71, 0.027, 0.83, 0.45, 101.0, 0.005, 1.3, 0.968,
            3.5, 0.05, 5.75, 12.5, 1100.0, 2.0]
HS = ["LadrunoHS", 3, 35000.0, 35000.0, 105000.0, 0.5, 10.0, 38.0, 8.0, "-nu", 0.2, "-pref",
      100.0, "-Rf", 0.9, "-OCR", 1.5, "-stage", 0]
SAN = ["LadrunoSANISAND", 3, *SANISAND, 2, 2, 1, 1e-7, 1e-7, "-Presidual", 0.0, "-Pmin",
       1.0e-4 * 101.0]


def _column(mat):
    """WP-253's 2D collapsing column (gimp, a frictional floor)."""
    return [("wipe", []), ("model", ["basic", "-ndm", 2, "-ndf", 2]), ("nDMaterial", mat),
            ("mpm", ["grid", H.HOST, "-origin", 0.0, 0.0, "-h", 0.25, "-cells", 10, 12,
                     "-basis", "gimp"]),
            ("mpm", ["body", 1, "box", 0.0, 0.0, 1.0, 2.0, "-ppc", 2, "-mat", 1, "-rho", 2000.0]),
            ("mpm", ["fix", "xmin", "x"]), ("mpm", ["wall", "ymin", 0.3]),
            ("mpm", ["gravity", 0.0, -10.0])]


def _soil(mat):
    """WP-258's staged soil column (bspline2): stage 0 settles, `mpm stage 3 1` at step 8 and a
    rigid plate pushes the top down (the plastic branch at every particle)."""
    setup = [("wipe", []), ("model", ["basic", "-ndm", 2, "-ndf", 2]), ("nDMaterial", mat),
             ("mpm", ["grid", H.HOST, "-origin", 0.0, 0.0, "-h", 0.25, "-cells", 5, 9,
                      "-basis", "bspline2"]),
             ("mpm", ["body", 1, "box", 0.0, 0.0, 1.25, 2.0, "-ppc", 2, "-mat", 3, "-rho", 2.0]),
             ("mpm", ["fix", "xmin", "x"]), ("mpm", ["fix", "xmax", "x"]),
             ("mpm", ["fix", "ymin", "xy"]), ("mpm", ["gravity", 0.0, -9.81])]
    staged = [(8, [("mpm", ["stage", 3, 1]),
                   ("mpm", ["gridvel", "plate", "box", 0.001, 1.9, 1.249, 3.0, "v", "free", -0.05])])]
    return setup, staged


def _route_s():
    """The route-S deck of test_ladruno_mpm_twophase_routeS.py, loaded by gravity."""
    return [("wipe", []), ("model", ["basic", "-ndm", 2, "-ndf", 2]),
            ("nDMaterial", ["ElasticIsotropic", 1, 1.0e4, 0.2, 2.0]),
            ("mpm", ["grid", H.HOST, "-origin", 0.0, 0.0, "-h", 1.0, "-cells", 2, 2,
                     "-basis", "gimp"]),
            ("mpm", ["mode", "explicit"]),
            ("mpm", ["body", 1, "box", 0.0, 0.0, 2.0, 2.0, "-ppc", 2, "-mat", 1, "-rho", 2.0]),
            ("mpm", ["twoPhase", 1, "-Kf", 4444.0, "-poro", 0.4, "-rhoF", 1.0, "-perm", 0.01, 0.01]),
            ("mpm", ["fix", "ymin", "y"]), ("mpm", ["pfix", "ymax", 0.0]),
            ("mpm", ["gravity", 0.0, -10.0])]


def _any(pre, key, test):
    return any(test(v) for v in pre[key])


def _stage_one(pre):
    m = pre["materials"]                  # [tag, classTag, scheme, implex, stage, count] per tag
    return len(m) >= 6 and all(m[i + 4] == 1.0 for i in range(0, len(m), 6))


G3 = {
    "elastic": (lambda t: H.plan("g3_elastic_" + _ids(t), _column(["ElasticIsotropic", 1, 2.0e7, 0.3]),
                                 ("crit", 0.25), 16, 32, threads=t,
                                 pre=[("v", ["particleData", "v"])]),
                lambda pre: _any(pre, "v", lambda v: v != 0.0)),
    "j2": (lambda t: H.plan("g3_j2_" + _ids(t), _column(J2), ("crit", 0.25), 16, 32, threads=t,
                            pre=[("eqps", ["particleResponse", "equivalentPlasticStrain"])]),
           lambda pre: _any(pre, "eqps", lambda v: v > 0.0)),
    "dp": (lambda t: H.plan("g3_dp_" + _ids(t), _column(DP), ("crit", 0.25), 16, 32, threads=t,
                            pre=G1_PRE[:2]),
           lambda pre: _dp_norm_ep(pre) > 0.0),
    "hs": (lambda t: H.plan("g3_hs_" + _ids(t), _soil(HS)[0], ("crit", 0.25), 16, 24, threads=t,
                            staged=_soil(HS)[1], gridvels=["plate"],
                            pre=[("pss", ["particleResponse", "plasticShearStrain"])]),
           lambda pre: _any(pre, "pss", lambda v: v > 0.0)),
    "sanisand": (lambda t: H.plan("g3_sanisand_" + _ids(t), _soil(SAN)[0], ("crit", 0.25), 16, 24,
                                  threads=t, staged=_soil(SAN)[1], gridvels=["plate"],
                                  pre=[("materials", ["info", "materials"])]),
                 _stage_one),
    "routeS": (lambda t: H.plan("g3_routeS_" + _ids(t), _route_s(), ("pencil", 0.4), 10, 20,
                                threads=t, two_phase=[1], route_s=True,
                                pre=[("p", ["particleData", "p"])]),
               lambda pre: _any(pre, "p", lambda v: v != 0.0)),
}
G3_ROWS = [(m, t) for m in G3 for t in ((None,) if m == "routeS" else (None, 4))]


@pytest.mark.parametrize("shape", ["one", "two"])
@pytest.mark.parametrize("mat,threads", G3_ROWS, ids=["%s-%s" % (m, _ids(t)) for m, t in G3_ROWS])
def test_g3_python(mat, threads, shape):
    _ops()
    _need_threads(threads)
    make, precondition = G3[mat]
    p = make(threads)
    ref = _ref_py(p)
    assert precondition(ref["pre"]), f"G3 {mat}: precondition failed at the save: {ref['pre']}"
    got = H.python_shape(p, shape)
    assert precondition(got["pre"]), got["pre"]
    _check(ref, got)
    if mat == "sanisand":                  # the class-wide flag came back (Round-1 Q1)
        assert got["obs"]["restore"]["info materials"] == ref["obs"]["restore"]["info materials"]


def test_g3_tcl_j2_one_exe():
    """Q5: LadrunoJ2 also runs the same-process Tcl shape (its first Tcl restart coverage)."""
    exe = H.tcl_exe()
    if exe is None:
        pytest.skip("classic OpenSees exe not found (build it, or set LADRUNO_TCL_EXE)")
    make, precondition = G3["j2"]
    p = make(None)
    ref = _ref_tcl(p, exe)
    got = H.run_tcl(p, "one", exe)
    assert precondition(ref["pre"]) and precondition(got["pre"]), (ref["pre"], got["pre"])
    _check(ref, got)


_PRE301_CHILD = r"""
import json, os, sys, tempfile
sys.path.insert(0, {tests!r})
from _testbed import ops
import test_ladruno_mpm_modef_restart as T
setup, staged = T._soil(T.SAN)
st = dict(staged)
def run(cmds):
    for c, a in cmds:
        getattr(ops, c)(*a)
def lst(v):
    return list(v) if isinstance(v, (list, tuple)) else [v]
def snap():
    return dict(crit=float(ops.mpm("criticalTimeStep")),
                **{{t: lst(ops.mpm("particleResponse", t))
                   for t in ("elasticTangent", "stress", "state", "commitStats", "sasStats")}})
run(setup)
for k in range(16):
    ops.mpm("analyze", 1, 0.25 * float(ops.mpm("criticalTimeStep")))
    if k + 1 in st:
        run(st[k + 1])
live = snap()
db = os.path.join({td!r}, "db")
ops.database("File", db)
ops.save(16)
ops.wipe()
ops.model("basic", "-ndm", 2, "-ndf", 2)
ops.database("File", db)
ops.restore(16)
rest = snap()
print("PRE301 " + json.dumps(dict(live=live, rest=rest)), flush=True)
"""


@pytest.mark.parametrize("ext", ["0", "1"], ids=["pre301-record", "wp301-record"])
def test_g3_sanisand_record_without_the_wp301_extension_restores(ext, tmp_path, monkeypatch):
    """WP-301 (coordinator ruling): LadrunoSANISAND's pre-WP-301 wire block is unchanged (tag
    272.1), and mCe plus the two censuses travel in a SEPARATE extension Vector. A database
    written WITHOUT it (LADRUNO_SANISAND_WIRE_EXT=0 omits it on save, i.e. the pre-WP-301
    record) must still restore -- no refusal -- with the pre-WP-301 behaviour: committed state
    identical, mCe rebuilt from mK, mG (so it differs from the live one at this deck: the test
    is not vacuous), censuses as a pre-WP-301 restore leaves them; FileDatastore prints its
    miss. The `1` row is the control: the extension restores mCe, crit and both censuses."""
    _ops()
    import json
    from _testbed.subprocess_run import run_python_script
    monkeypatch.setenv("LADRUNO_SANISAND_WIRE_EXT", ext)
    rc, out = run_python_script(_PRE301_CHILD.format(tests=str(TESTS), td=str(tmp_path)),
                                cwd=str(tmp_path), timeout=600, merge_stderr=True)
    line = next((ln for ln in out.splitlines() if ln.startswith("PRE301 ")), None)
    log = "\n".join(ln for ln in out.splitlines() if not ln.startswith("PRE301 "))[-3000:]
    assert rc == 0 and line is not None, log
    r = json.loads(line[len("PRE301 "):])
    live, rest = r["live"], r["rest"]
    for key in ("stress", "state", "sasStats"):
        assert rest[key] == live[key], key
    if ext == "0":
        assert "FileDatastore::recvVector() - failed" in out, log
        assert rest["elasticTangent"] != live["elasticTangent"], \
            "VACUOUS: the rebuilt mCe equals the live one at this deck"
        assert rest["crit"] != live["crit"]
        assert all(v == 0.0 for v in rest["commitStats"]), rest["commitStats"][:6]
        assert any(v != 0.0 for v in live["commitStats"])
    else:
        assert "FileDatastore::recvVector() - failed" not in out, log
        assert rest["elasticTangent"] == live["elasticTangent"]
        assert rest["crit"] == live["crit"]
        assert rest["commitStats"] == live["commitStats"]


# --------------------------------------------------------------------------- #
#  G4: pack v6 beside v5 (mode A), D3's refusal and upgrades                   #
# --------------------------------------------------------------------------- #
ODD_X0 = -0.123456789012345            # a unique double: finds the pack in the .Vects. files


def _cap():
    import ladruno_mpm_harness as H1
    return H1._StderrCapture()


def _lst(v):
    return [float(x) for x in v] if isinstance(v, (list, tuple)) else [float(v)]


def _mode_a(ops, x0=0.0, two_bodies=False):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.nDMaterial("ElasticIsotropic", 1, 1.0e3, 0.3)
    ops.mpm("grid", 1, "-origin", x0, 0.0, "-h", 0.5, "-cells", 6, 4, "-basis", "gimp")
    ops.mpm("mode", "quasiStatic")
    ops.mpm("body", 1, "box", 0.0, 0.0, 1.0, 1.0, "-ppc", 2, "-mat", 1, "-rho", 1.0)
    if two_bodies:
        ops.mpm("body", 2, "box", 1.0, 0.0, 2.0, 1.0, "-ppc", 2, "-mat", 1, "-rho", 1.0)
    ops.mpm("fix", "ymin", "xy")
    ops.mpm("gravity", 0.0, -1.0)
    ops.timeSeries("Path", 7, "-time", 0.0, 1.0, 1.0e9, "-values", 0.0, 1.0, 1.0)
    ops.mpm("timeSeries", 7)
    _analysis(ops)


def _analysis(ops):
    ops.constraints("Plain"); ops.numberer("RCM"); ops.system("UmfPack")
    ops.test("NormDispIncr", 1.0e-10, 25); ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.25); ops.analysis("Static")


def _restore(ops, db, tag):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.database("File", db)
    ops.restore(tag)


def _state(ops):
    return {f: struct.pack("<%dd" % len(v), *v) for f in ("x", "v", "sig", "F")
            for v in [_lst(ops.mpm("particleData", f))]}


RESET_TALLY = [0.0, -1.0] + [0.0] * 14


def test_g4_v6_and_v5_restore_alike(tmp_path):
    """G4 (a), (b): a mode-A pack with no rows, saved as v6 and as v5 in one database (two commit
    tags): both restore to the same state, no rows and the reset tallies, and continue alike."""
    ops = _ops()
    db = str(tmp_path / "v56")
    _mode_a(ops)
    ops.mpm("analyze", 2, 0.25)
    ops.database("File", db)
    ops.save(1)                                      # v6, the current layout
    ops.mpm("debug", "packVersion", 5)
    ops.save(2)                                      # v5
    got = {}
    for tag in (1, 2):
        _restore(ops, db, tag)
        assert _lst(ops.mpm("debug", "contact")) == RESET_TALLY, tag
        assert _lst(ops.mpm("debug", "contact", "rows")) == [], tag
        _analysis(ops)
        s0 = _state(ops)
        ops.mpm("analyze", 2, 0.25)
        got[tag] = (s0, _state(ops))
    assert got[1] == got[2]


def _vects(db):
    d = Path(db)
    return [f for f in d.parent.glob(d.name + ".*") if f.is_file()]


def test_g4_v5_mode_f_pack_refused(tmp_path):
    """G4 (c), D3: no build before v6 could write a mode-F pack, so a v5 pack naming mode F is
    corrupt. A mode-A v5 save is patched to mode F (the payload's theMode double, 27 slots after
    x0[0] in unpackState's order) and `restore` must fail, naming the version and the mode."""
    ops = _ops()
    db = str(tmp_path / "patch")
    _mode_a(ops, x0=ODD_X0)
    ops.mpm("analyze", 1, 0.25)
    ops.mpm("debug", "packVersion", 5)
    ops.database("File", db)
    ops.save(1)
    ops.wipe()                                        # the datastore closes its files
    needle = struct.pack("<3d", 5.0, 2.0, ODD_X0)     # ver, ndm, x0[0]
    hits = []
    for f in _vects(db):
        b = f.read_bytes()
        at = b.find(needle)
        while at >= 0:
            hits.append((f, at))
            at = b.find(needle, at + 1)
    assert len(hits) == 1, f"the v5 payload must be found exactly once, found {hits}"
    f, at = hits[0]
    off = at + 29 * 8                                 # payload index 29: theMode
    b = bytearray(f.read_bytes())
    assert struct.unpack("<d", bytes(b[off:off + 8]))[0] == 2.0, "theMode is not quasiStatic (2)"
    b[off:off + 8] = struct.pack("<d", 0.0)           # mode F
    f.write_bytes(bytes(b))
    with _cap() as cap:
        try:
            ops.model("basic", "-ndm", 2, "-ndf", 2)
            ops.database("File", db)
            ops.restore(1)
            failed = False
        except Exception:
            failed = True
    text = cap.text
    assert "version 5" in text and "mode F" in text, text
    assert failed or "could not be restored" in text, text
    ops.wipe()


def test_g4_mode_f_v5_request_upgrades(tmp_path):
    """G4 (d), D3: `mpm debug packVersion 5` in mode F writes v6 with a WARNING; the rows and
    tallies come back."""
    ops = _ops()
    db = str(tmp_path / "up_f")
    for c, a in _g1_setup():
        getattr(ops, c)(*[x for y in a for x in (y if isinstance(y, list) else [y])])
    ops.mpm("analyze", 5, 1.0e-4)
    tally = _lst(ops.mpm("debug", "contact"))
    ops.mpm("debug", "packVersion", 5)
    ops.database("File", db)
    with _cap() as cap:
        ops.save(1)
    assert "WARNING mpm restart pack -- version 5" in cap.text and "mode F" in cap.text, cap.text
    _restore(ops, db, 1)
    assert _lst(ops.mpm("debug", "contact", "rows")) == [1.0, 2.0, 0.3]
    assert struct.pack("<16d", *_lst(ops.mpm("debug", "contact"))) == struct.pack("<16d", *tally)
    ops.wipe()


def test_g4_mode_a_row_v5_request_upgrades(tmp_path):
    """G4 (d), D3: in mode A a row given after its first step forces v6 too (WARNING); the row
    comes back. (Mode A still refuses the row at its next step, C9'.)"""
    ops = _ops()
    db = str(tmp_path / "up_a")
    _mode_a(ops, two_bodies=True)
    ops.mpm("analyze", 1, 0.25)
    ops.mpm("contact", 1, 2, "-mu", 0.2)
    ops.mpm("debug", "packVersion", 5)
    ops.database("File", db)
    with _cap() as cap:
        ops.save(1)
    assert "WARNING mpm restart pack -- version 5" in cap.text and "contact row" in cap.text, cap.text
    _restore(ops, db, 1)
    assert _lst(ops.mpm("debug", "contact", "rows")) == [1.0, 2.0, 0.2]
    ops.wipe()


# --------------------------------------------------------------------------- #
#  G5: D5 and mode A's pre-step refusal                                        #
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("shape", ["one", "two"])
def test_g5_mode_f_save_before_first_step(shape):
    """D5: a mode-F save before the first step (particles, rows and materials, nothing
    stepped) restores and runs bit for bit as the uninterrupted run."""
    _ops()
    p = H.plan("g5_d5", _g1_setup(), 1.0e-4, 0, 100)
    ref = _ref_py(p)
    got = H.python_shape(p, shape)
    _check(ref, got)


def test_g5_mode_a_pre_step_save_still_refused(tmp_path):
    """Mode A carries its materials in the particle elements, made at its first step: a save
    before it is still refused, loudly (interface section 6)."""
    ops = _ops()
    _mode_a(ops)
    ops.database("File", str(tmp_path / "a0"))
    with _cap() as cap:
        try:
            ops.save(1)
        except Exception:
            pass
    assert "database save in mode A needs the particle elements" in cap.text, cap.text
    ops.wipe()
