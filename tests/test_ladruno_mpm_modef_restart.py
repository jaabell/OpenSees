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
    # Round 4: the restore reached the LIVE host (one recvSelf on the object the deck built,
    # which released its own N materials first); a rebuilt host reports [1, 0].
    n = len(got["pre"]["stateSize"])          # one entry per particle
    assert got["probe"] == [1.0, float(n)], (got["probe"], n)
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


def _column3d(mat):
    """Round 4: a 3D column (gimp, a frictional floor) -- 128 particles of DruckerPrager3D."""
    return [("wipe", []), ("model", ["basic", "-ndm", 3, "-ndf", 3]), ("nDMaterial", mat),
            ("mpm", ["grid", H.HOST, "-origin", 0.0, 0.0, 0.0, "-h", 0.25, "-cells", 4, 4, 10,
                     "-basis", "gimp"]),
            ("mpm", ["body", 1, "box", 0.0, 0.0, 0.0, 0.5, 0.5, 1.0, "-ppc", 2, "-mat", 1,
                     "-rho", 2000.0]),
            ("mpm", ["fix", "xmin", "x"]), ("mpm", ["fix", "ymin", "y"]),
            ("mpm", ["wall", "zmin", 0.3]), ("mpm", ["gravity", 0.0, 0.0, -10.0])]


@pytest.mark.parametrize("shape", ["one", "two"])
def test_g3_python_dp_3d(shape):
    """Round 4: one `-ndm 3` mode-F row. The broker makes DruckerPrager3D (14006, the class
    tag 5b68e55d0's null constructor keeps), and the 3D continuation is bit for bit."""
    _ops()
    p = H.plan("g3_dp3d_serial", _column3d(DP), ("crit", 0.25), 16, 32, ndm=3,
               pre=G1_PRE[:2] + [("materials", ["info", "materials"])])
    ref = _ref_py(p)
    assert ref["pre"]["materials"][:2] == [1.0, 14006.0], ref["pre"]["materials"]
    assert _dp_norm_ep(ref["pre"]) > 0.0, "precondition: no particle has yielded at the save"
    got = H.python_shape(p, shape)
    assert got["pre"]["materials"] == ref["pre"]["materials"]
    _check(ref, got)
    assert got["obs"]["restore"]["info materials"] == ref["obs"]["restore"]["info materials"]


# Round 5: a staged soil deck switches its stage through the user's Parameter (`parameter 7001
# loadPattern 232 updateMaterialStage 3`, then `updateParameter 7001 1.0` after step 8).
_STAGE_CHILD = r"""
import json, os, sys
sys.path.insert(0, {tests!r})
from _testbed import ops
import test_ladruno_mpm_modef_restart as T
setup, _ = T._soil(T.{mat})
def run(cmds):
    for c, a in cmds:
        getattr(ops, c)(*a)
def lst(v):
    return [float(x) for x in v] if isinstance(v, (list, tuple)) else [float(v)]
def step(k):
    ops.mpm("analyze", 1, 0.25 * float(ops.mpm("criticalTimeStep")))
    if k + 1 == 8:                      # the stage switch, through the user's Parameter
        ops.updateParameter(7001, 1.0)
        ops.mpm("gridvel", "plate", "box", 0.001, 1.9, 1.249, 3.0, "v", "free", -0.05)
def snap():
    out = {{"materials": lst(ops.mpm("info", "materials")),
           "state": lst(ops.mpm("particleResponse", "state"))}}
    for f in ("x", "v", "sig"):
        out[f] = lst(ops.mpm("particleData", f))
    return out
def build(stray):
    run(setup)
    ops.parameter(7001, "loadPattern", 232, "updateMaterialStage", 3)
    if stray:                           # stamps a Domain change: the restore reaches the live host
        ops.node(232001, 1.0e3, 1.0e3)
        ops.fix(232001, 1, 1)
res = {{}}
build(False)
for k in range(16):
    step(k)
res["ref"] = snap()
ops.wipe()
build(True)
for k in range(6):
    step(k)
ops.database("File", os.path.join({td!r}, "db"))
ops.save(6)
for k in range(6, 12):                  # the live host switches stage, then is restored in place
    step(k)
ops.restore(6)
res["probe"] = lst(ops.mpm("debug", "restoreProbe"))
for k in range(6, 16):                  # ... and switches again through the same Parameter
    step(k)
res["got"] = snap()
print("STAGECHILD " + json.dumps(res), flush=True)
"""


@pytest.mark.parametrize("mat", ["HS", "SAN"], ids=["hs", "sanisand"])
def test_g3_restore_without_wipe_keeps_the_stage_parameter(mat, tmp_path):
    """Round 5: a restore without `wipe` replaces the particle materials but keeps the host, and
    with it the soil-stage registration of the user's Parameter (it points at the host). The
    live run switches stage past the save, is restored in place, and switches again through the
    same `updateParameter`: every particle number equals the uninterrupted run's."""
    _ops()
    import json
    from _testbed.subprocess_run import run_python_script
    rc, out = run_python_script(_STAGE_CHILD.format(tests=str(TESTS), td=str(tmp_path), mat=mat),
                                cwd=str(tmp_path), timeout=900, merge_stderr=True)
    line = next((ln for ln in out.splitlines() if ln.startswith("STAGECHILD ")), None)
    assert rc == 0 and line is not None, out[-3000:]
    r = json.loads(line[len("STAGECHILD "):])
    assert r["probe"][0] == 1.0 and r["probe"][1] > 0.0, r["probe"]    # the live host
    if mat == "SAN":
        assert r["ref"]["materials"][4] == 1.0, r["ref"]["materials"]  # the deck reached stage 1
    for key in r["ref"]:
        assert r["got"][key] == r["ref"][key], key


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


# The LadrunoSANISAND WP-301 extension Vector: LWX_SIZE = 69 doubles (LadrunoSANISAND.h), so
# FileDatastore files it as `<db>.VECs.69.<commitTag>` (FileDatastore.cpp: `.VECs.<size>.<tag>`).
SAN_EXT_SIZE = 69

_EXT_CHILD = r"""
import glob, json, os, shutil, sys
sys.path.insert(0, {tests!r})
from _testbed import ops
import test_ladruno_mpm_modef_restart as T
setup, staged = T._soil(T.SAN)
st = dict(staged)
td = {td!r}
EXT = ".VECs.%d.16" % T.SAN_EXT_SIZE
def run(cmds):
    for c, a in cmds:
        getattr(ops, c)(*a)
def lst(v):
    return list(v) if isinstance(v, (list, tuple)) else [v]
def snap():
    return dict(crit=float(ops.mpm("criticalTimeStep")),
                **{{t: lst(ops.mpm("particleResponse", t))
                   for t in ("elasticTangent", "stress", "state", "commitStats", "dualTangentStats",
                             "sasStats")}})
def step():
    ops.mpm("analyze", 1, 0.25 * float(ops.mpm("criticalTimeStep")))
def restore(db):
    ops.wipe()                                  # also deletes the datastore (closes its files)
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.database("File", db)
    ops.restore(16)
    s = snap()
    ops.wipe()
    return s
run(setup)
for k in range(16):
    step()
    if k + 1 in st:
        run(st[k + 1])
out = {{}}
dbA, dbB = os.path.join(td, "A"), os.path.join(td, "B")
ops.database("File", dbA)
ops.save(16)
out["liveA"] = snap()
if {stale!r}:
    step(); step()                              # another state, saved under the SAME tag
    ops.database("File", dbB)
    ops.save(16)
    out["liveB"] = snap()
    ops.wipe()
    assert os.path.exists(dbA + EXT) and os.path.exists(dbB + EXT), sorted(os.listdir(td))
    out["ext_differs"] = open(dbA + EXT, "rb").read() != open(dbB + EXT, "rb").read()
    shutil.copyfile(dbB + EXT, os.path.join(td, "Bext"))
    shutil.copyfile(dbA + EXT, dbB + EXT)       # B's record, A's (stale) extension
    out["mixed"] = restore(dbB)
    os.remove(dbB + EXT)                        # B's record, no extension (the pre-WP-301 form)
    out["noext"] = restore(dbB)
    shutil.copyfile(os.path.join(td, "Bext"), dbB + EXT)
    out["proper"] = restore(dbB)
else:
    ops.wipe()
    assert os.path.exists(dbA + EXT), sorted(os.listdir(td))
    out["proper"] = restore(dbA)
    os.remove(dbA + EXT)                        # the pre-WP-301 form of the same database
    out["noext"] = restore(dbA)
print("EXTCHILD " + json.dumps(out), flush=True)
"""


def _ext_child(tmp_path, stale):
    _ops()
    import json
    from _testbed.subprocess_run import run_python_script
    rc, out = run_python_script(_EXT_CHILD.format(tests=str(TESTS), td=str(tmp_path), stale=stale),
                                cwd=str(tmp_path), timeout=900, merge_stderr=True)
    line = next((ln for ln in out.splitlines() if ln.startswith("EXTCHILD ")), None)
    log = "\n".join(ln for ln in out.splitlines() if not ln.startswith("EXTCHILD "))[-3000:]
    assert rc == 0 and line is not None, log
    return json.loads(line[len("EXTCHILD "):]), out, log


def test_g3_sanisand_record_without_the_wp301_extension_restores(tmp_path):
    """WP-301 (coordinator rulings): LadrunoSANISAND's wire block is unchanged (tag 272.1), and
    mCe, the two censuses and the dual record flags travel in a SEPARATE extension Vector. A
    database WITHOUT it -- the pre-WP-301 form, made here by deleting the extension's
    FileDatastore file after the save -- must still restore, no refusal, with the pre-WP-301
    behaviour: committed state identical, mCe rebuilt from mK, mG (so it differs from the live
    one at this deck: not vacuous), censuses as a pre-WP-301 restore leaves them. FileDatastore
    prints its miss (vanilla). The same database WITH its extension restores mCe, crit and the
    censuses as the live run held them."""
    r, out, log = _ext_child(tmp_path, False)
    live, proper, noext = r["liveA"], r["proper"], r["noext"]
    for key in ("stress", "state", "sasStats"):
        assert proper[key] == live[key] and noext[key] == live[key], key
    for key in ("elasticTangent", "crit", "commitStats"):
        assert proper[key] == live[key], key
    assert "FileDatastore::recvVector() - failed" in out, log
    assert noext["elasticTangent"] != live["elasticTangent"], \
        "VACUOUS: the rebuilt mCe equals the live one at this deck"
    assert noext["crit"] != live["crit"]
    assert all(v == 0.0 for v in noext["commitStats"]), noext["commitStats"][:6]
    assert any(v != 0.0 for v in live["commitStats"])


def test_g3_sanisand_stale_extension_is_ignored(tmp_path):
    """Round 4: an older build re-saving the same tag into the same directory leaves this
    build's extension file behind. Its fingerprint (the base record's strain and stress, a hash
    of the LWIRE block) does not match the record it now sits beside, so it is ignored: the
    restore equals the no-extension restore of the same record in every number. Built here by
    copying the extension of a save at another state over the record's own."""
    r, out, log = _ext_child(tmp_path, True)
    assert r["ext_differs"], "VACUOUS: the two saves wrote the same extension"
    mixed, noext, proper, liveB = r["mixed"], r["noext"], r["proper"], r["liveB"]
    for key in mixed:
        assert mixed[key] == noext[key], key
    assert proper["elasticTangent"] == liveB["elasticTangent"]
    assert noext["elasticTangent"] != liveB["elasticTangent"], \
        "VACUOUS: the extension would change nothing at this state"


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


_MODEA_NOWIPE_CHILD = r"""
import json, os, sys
sys.path.insert(0, {tests!r})
import ladruno_mpm_implicit_harness as H
from _testbed import ops
c = H.case_by_name({name!r})
K, N, dt, L = c["restart"], H.num_steps(c), H.schedule_of(c)[0][0], H._as_list
def run(cmds):
    for n, a in cmds:
        getattr(ops, n)(*H._py_args(a))
def step(a, b):
    for _ in range(a, b):
        ops.mpm("analyze", 1, dt)
def obs():
    o = {{f: L(ops.mpm("particleData", f)) for f in H.FIELDS_END}}
    for w in ("g2p", "acceptedSteps", "retries", "domainChanges", "connectivityChanges"):
        o["info " + w] = int(ops.mpm("info", w))
    o["info dtHistory"] = L(ops.mpm("info", "dtHistory"))
    o["info materials"] = L(ops.mpm("info", "materials"))
    o["state"] = L(ops.mpm("particleResponse", "state"))
    o["patterns"] = list(ops.getPatterns())
    o["time"] = ops.getTime()
    o["loadFactor"] = [ops.getLoadFactor(t) for t in ops.getPatterns()]
    o["nodes"] = list(ops.getNodeTags())
    o["elements"] = list(ops.getEleTags())
    o["fixed"] = sorted(ops.getFixedNodes())
    return o
out = {{}}
for role in ("ref", "wipe", "nowipe"):
    ops.wipe()
    run(H.model_commands(c)); run(H.analysis_commands(c))
    if role == "ref":
        step(0, N)
    else:
        step(0, K)
        db = os.path.join({td!r}, role)
        ops.database("File", db)
        ops.save(K)
        if role == "wipe":
            ops.wipe(); ops.model("basic", "-ndm", c["ndm"], "-ndf", c["ndm"])
            ops.database("File", db); ops.restore(K); run(H.analysis_commands(c))
        else:
            step(K, K + {m})                 # mode-A steps re-seed the elements: a Domain change
            ops.restore(K)
            out["probe"] = L(ops.mpm("debug", "restoreProbe"))
        step(K, N)
    out[role] = obs()
print("MODEA " + json.dumps(out), flush=True)
"""


@pytest.mark.parametrize("name,m", [("restart_bar", 3), ("restart_footing", 5)])
def test_g4_mode_a_restore_without_wipe_after_steps(name, m, tmp_path):
    """Round 5: a mode-A host stepped on m steps past the save, then restored WITHOUT `wipe`.
    The steps re-seeded the particle elements (a Domain change), so Domain::recvSelf rebuilds the
    whole Domain (clearAll) instead of reaching the live host: restoreProbe [1, 0] (a fresh host
    object). The continuation equals `wipe` + restore and the uninterrupted run bit for bit --
    particles, particle-element material state, counters, the host's tag, time and load factor,
    nodes, elements and fixities. (clearAll also deletes the user's recorders and Parameters, as
    `wipe` does: re-issue them.)"""
    _ops()
    import json
    from _testbed.subprocess_run import run_python_script
    rc, out = run_python_script(_MODEA_NOWIPE_CHILD.format(tests=str(TESTS), td=str(tmp_path),
                                                           name=name, m=m),
                                cwd=str(tmp_path), timeout=900, merge_stderr=True)
    line = next((ln for ln in out.splitlines() if ln.startswith("MODEA ")), None)
    assert rc == 0 and line is not None, out[-3000:]
    r = json.loads(line[len("MODEA "):])
    assert r["probe"] == [1.0, 0.0], r["probe"]
    for key in r["ref"]:
        assert r["wipe"][key] == r["ref"][key], ("wipe", key)
        assert r["nowipe"][key] == r["ref"][key], ("nowipe", key)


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


# DruckerPrager::sendSelf sends a Vector(45) (DruckerPrager.cpp, sendSelf), filed by FileDatastore as
# `<db>.VECs.45.<commitTag>`: deleting that one file corrupts every particle material's record.
_CORRUPT_CHILD = r"""
import os, sys
sys.path.insert(0, {tests!r})
from _testbed import ops
import test_ladruno_mpm_modef_restart as T
def run(cmds):
    for c, a in cmds:
        getattr(ops, c)(*a)
def ok(f, *a):
    try:
        f(*a)
        return "OK"
    except Exception as exc:
        return "ERR"
run(T._column(T.DP))
if not {wipe!r}:                 # stamp a Domain change: the restore reaches the LIVE host
    ops.node(232001, 1.0e3, 1.0e3)
    ops.fix(232001, 1, 1)
for k in range(5):
    ops.mpm("analyze", 1, 1.0e-4)
db = os.path.join({td!r}, "db")
ops.database("File", db)
ops.save(5)
assert os.path.exists(db + ".VECs.45.5"), sorted(os.listdir({td!r}))
os.remove(db + ".VECs.45.5")
if {wipe!r}:
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.database("File", db)
print("CORRUPT restore", ok(ops.restore, 5), flush=True)
print("CORRUPT analyze", ok(ops.mpm, "analyze", 1, 1.0e-4), flush=True)
print("CORRUPT crit", ok(ops.mpm, "criticalTimeStep"), flush=True)
print("CORRUPT alive", flush=True)
"""


@pytest.mark.parametrize("wipe", [False, True], ids=["live-host", "wiped"])
def test_g5_corrupt_material_record_refuses_cleanly(wipe, tmp_path):
    """Round 4: a material record that fails to arrive (its FileDatastore file deleted between
    save and restore) makes `restore` return an error, and the host keeps NO partial material
    block: a following `mpm analyze` and `mpm criticalTimeStep` refuse instead of dereferencing
    a null material. `live-host` restores in place (a fixed stray node stamps a Domain change,
    so Domain::recvSelf takes its unchanged-geometry branch and the failed host STAYS in the
    Domain: the case that crashed); `wiped` rebuilds it (Domain::recvSelf does not add a host
    that failed, so the refusal there is "no MPM grid")."""
    _ops()
    from _testbed.subprocess_run import run_python_script
    rc, out = run_python_script(_CORRUPT_CHILD.format(tests=str(TESTS), td=str(tmp_path), wipe=wipe),
                                cwd=str(tmp_path), timeout=600, merge_stderr=True)
    marks = dict(ln.split()[1:3] for ln in out.splitlines()
                 if ln.startswith("CORRUPT ") and len(ln.split()) >= 3)
    assert rc == 0 and "CORRUPT alive" in out, out[-3000:]
    assert marks == {"restore": "ERR", "analyze": "ERR", "crit": "ERR"}, (marks, out[-3000:])
    if not wipe:
        assert "failed to receive itself" in out, out[-3000:]


# Round 5: a v6 mode-A pack whose one contact row is invalid (A > B), patched in the payload file
# of a save the live host made; the host then restores it without `wipe`.
_REFUSED_PACK_CHILD = r"""
import os, struct, sys
sys.path.insert(0, {tests!r})
from _testbed import ops
import test_ladruno_mpm_modef_restart as T
def ok(f, *a):
    try:
        f(*a)
        return "OK"
    except Exception:
        return "ERR"
td = {td!r}
T._mode_a(ops, two_bodies=True)
ops.mpm("analyze", 1, 0.25)
ops.mpm("contact", 1, 2, "-mu", 0.2345)
ops.database("File", os.path.join(td, "db"))
ops.save(1)
ops.mpm("contact", "-clear")            # mode A refuses a row at its next step (C9'): not the case here
# no step between the save and the restore: a mode-A step re-seeds the particle elements, a Domain
# change, and Domain::recvSelf would then rebuild the host instead of reaching the live one
needle = struct.pack("<3d", 1.0, 2.0, 0.2345)
hits = [f for f in os.listdir(td) if needle in open(os.path.join(td, f), "rb").read()]
assert len(hits) == 1, hits
with open(os.path.join(td, hits[0]), "r+b") as fh:
    b = fh.read()
    fh.seek(b.index(needle))
    fh.write(struct.pack("<3d", 2.0, 1.0, 0.2345))
print("REFUSED restore", ok(ops.restore, 1), flush=True)
print("REFUSED probe", ops.mpm("debug", "restoreProbe")[0], flush=True)
print("REFUSED analyze", ok(ops.mpm, "analyze", 1, 0.25), flush=True)
print("REFUSED reset", ok(ops.mpm, "reset"), flush=True)
print("REFUSED crit", ok(ops.mpm, "criticalTimeStep"), flush=True)
print("REFUSED alive", flush=True)
"""


def test_g5_refused_pack_leaves_a_live_mode_a_host_refusing(tmp_path):
    """Round 5: a pack refused part-way (its contact row is invalid; unpackState has already
    overwritten the particles when it reaches the rows) on a live mode-A host restored without
    `wipe`: `restore` errors, and `mpm analyze`, `mpm reset` and `criticalTimeStep` refuse
    cleanly until a restore succeeds. Before the fix the host stepped on a mixed state."""
    _ops()
    from _testbed.subprocess_run import run_python_script
    rc, out = run_python_script(_REFUSED_PACK_CHILD.format(tests=str(TESTS), td=str(tmp_path)),
                                cwd=str(tmp_path), timeout=600, merge_stderr=True)
    marks = dict(ln.split()[1:3] for ln in out.splitlines()
                 if ln.startswith("REFUSED ") and len(ln.split()) >= 3)
    assert rc == 0 and "REFUSED alive" in out, out[-3000:]
    assert marks == {"restore": "ERR", "probe": "1", "analyze": "ERR",
                     "reset": "ERR", "crit": "ERR"}, (marks, out[-3000:])
    assert "contact row 0 (2, 1, mu 0.2345) is not a valid row" in out, out[-3000:]
    assert "refused until a restore succeeds" in out, out[-3000:]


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
