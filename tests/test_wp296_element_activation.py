"""WP-296 (ADR-296): `ladrunoActivate` -- element activation that keeps the sparsity.

A small voxel "print" (a 2x2 column with a ledge growing over the side from
layer 4) is staged layer by layer two ways:

* STAGED: one model with every layer built, all but the first switched off
  with `ladrunoActivate`; per stage the next layer is switched on, the nozzle
  load moves to the new top, `reset` + analyse;
* FRESH: per stage a new model holding only the layers printed so far.

Gates (ADR-296 §6):
  G1  staged == fresh, max |du| <= 1e-10 max |u|, stdBrick and LadrunoBrick-eas;
  G6  inactive elements bring no body force (gravity is on in G1);
  G2  PARDISO's symbolic phase runs once for the staged run, once per stage fresh
      (profiler `soe.symbolic` call count);
  G3  orphan nodes: stamped and at rest with the stamp, singular without it;
  G4  staged eigen == fresh eigen per stage (1e-8 relative);
  G5  classic OpenSees.exe answers the same queries and the same tip displacement.
"""
import os
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import pytest

from _testbed import ops

pytestmark = [pytest.mark.zone_a]

REPO = Path(__file__).resolve().parents[1]

E, NU, RHO = 3500.0, 0.35, 1.24e-9      # PLA: MPa, -, t/mm^3
GRAV = -9810.0 * RHO                    # body force per volume, N/mm^3 (z down)
H = 1.0                                 # voxel size, mm
NX, NY, NZ = 3, 2, 6


def _solid():
    """Voxels (i, j, k): a 2x2 column, plus a ledge over i = 2 from layer k = 3."""
    return [(i, j, k) for k in range(NZ) for j in range(NY) for i in range(NX)
            if i < 2 or k >= 3]


def _nid(i, j, k):
    return 1 + i + (NX + 1) * (j + (NY + 1) * k)


def _conn(v):
    i, j, k = v
    return (_nid(i, j, k), _nid(i + 1, j, k), _nid(i + 1, j + 1, k), _nid(i, j + 1, k),
            _nid(i, j, k + 1), _nid(i + 1, j, k + 1), _nid(i + 1, j + 1, k + 1), _nid(i, j + 1, k + 1))


def _ele_tag(v):
    i, j, k = v
    return 1 + i + NX * (j + NY * k)


def _top_nodes(vox, k):
    """Nodes on the top face of layer k (the nozzle pushes here)."""
    return sorted({n for v in vox if v[2] == k for n in _conn(v)[4:]})


def _has_pardiso():
    ops.wipe()
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    try:
        ops.system("Pardiso", "-matrixType", 2)
        return True
    except Exception:
        return False
    finally:
        ops.wipe()


HAS_PARDISO = _has_pardiso()
SYSTEM = ("Pardiso", "-matrixType", 2) if HAS_PARDISO else ("ProfileSPD",)


def _build(vox, kind, analysis=True, system=SYSTEM):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    used = sorted({n for v in vox for n in _conn(v)})
    for n in used:
        q = n - 1
        i, j, k = q % (NX + 1), (q // (NX + 1)) % (NY + 1), q // ((NX + 1) * (NY + 1))
        ops.node(n, i * H, j * H, k * H)
        if k == 0:
            ops.fix(n, 1, 1, 1)
    ops.nDMaterial("ElasticIsotropic", 1, E, NU, RHO)
    for v in vox:
        if kind == "stdBrick":
            ops.element("stdBrick", _ele_tag(v), *_conn(v), 1, 0.0, 0.0, GRAV)
        else:
            ops.element("LadrunoBrick", _ele_tag(v), *_conn(v), 1, "-formulation", kind,
                        "-b", 0.0, 0.0, GRAV)
    if analysis:
        ops.constraints("Plain")
        ops.numberer("Plain")
        ops.system(*system)
        ops.test("NormDispIncr", 1e-12, 3)
        ops.algorithm("Linear")
        ops.integrator("LoadControl", 1.0)
        ops.analysis("Static")
    return used


def _load_stage(vox, k, pat):
    """Gravity is carried by the element body force; the nozzle load (1 N in x)
    is a plain nodal pattern, replaced per stage (no SPs: no domain change)."""
    ops.timeSeries("Constant", pat)
    ops.pattern("Plain", pat, pat)
    top = _top_nodes(vox, k)
    for n in top:
        ops.load(n, 1.0 / len(top), 0.0, 0.0)


def _disp(nodes):
    return np.array([ops.nodeDisp(n) for n in nodes])


def _staged_run(kind, stamp=True):
    vox = _solid()
    used = _build(vox, kind)
    if not stamp:
        ops.ladrunoActivate("stamp", "off")
    off = [_ele_tag(v) for v in vox if v[2] > 0]
    assert ops.ladrunoActivate("off", *off) == len(off)
    out = []
    for k in range(NZ):
        if k > 0:
            ops.ladrunoActivate("on", *[_ele_tag(v) for v in vox if v[2] == k])
        if k > 0:
            ops.remove("loadPattern", k)
        _load_stage(vox, k, k + 1)
        ops.reset()
        rc = ops.analyze(1)
        stage_vox = [v for v in vox if v[2] <= k]
        stage_nodes = sorted({n for v in stage_vox for n in _conn(v)})
        orphans = sorted(set(used) - set(stage_nodes))
        out.append(dict(rc=rc, u=_disp(stage_nodes) if rc == 0 else None,
                        u_orph=_disp(orphans) if (rc == 0 and orphans) else None,
                        n_orph=ops.ladrunoActivate("orphans"),
                        n_orph_expected=len(orphans),
                        inactive=ops.ladrunoActivate("inactive")))
    return out


def _fresh_run(kind):
    vox = _solid()
    out = []
    for k in range(NZ):
        stage_vox = [v for v in vox if v[2] <= k]
        nodes = _build(stage_vox, kind)
        _load_stage(stage_vox, k, 1)
        assert ops.analyze(1) == 0
        out.append(_disp(nodes))
    return out


@pytest.mark.parametrize("kind", ["stdBrick", "eas"])
def test_g1_staged_equals_fresh(kind):
    staged = _staged_run(kind)
    fresh = _fresh_run(kind)
    for k, (s, f) in enumerate(zip(staged, fresh)):
        assert s["rc"] == 0, f"stage {k}: analyze failed"
        scale = np.abs(f).max()
        assert scale > 0.0
        err = np.abs(s["u"] - f).max() / scale
        assert err <= 1e-10, f"{kind} stage {k}: rel diff {err:.3e}"
        # the counters the command reports
        assert s["n_orph"] == s["n_orph_expected"], (k, s["n_orph"], s["n_orph_expected"])
        assert s["inactive"] == sum(1 for v in _solid() if v[2] > k)
        # orphan DOFs carry no load and stay at rest (ADR-296 D3)
        if s["u_orph"] is not None:
            assert np.abs(s["u_orph"]).max() <= 1e-14 * scale


def test_g6_inactive_body_force_is_off():
    """Gravity only (no nozzle load). The upper layers AND one base voxel (it
    touches the fixed bed nodes) are switched off: the bed reaction must be the
    weight of the active voxels only, both in the solution and in
    `nodeReaction` (Domain::calculateNodalReactions skips inactive elements,
    WP-296)."""
    vox = _solid()
    _build(vox, "eas")
    off = [v for v in vox if v[2] >= 3 or v == (0, 0, 0)]
    ops.ladrunoActivate("off", *[_ele_tag(v) for v in off])
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    assert ops.analyze(1) == 0
    ops.reactions()
    bed = [n for n in ops.getNodeTags() if abs(ops.nodeCoord(n, 3)) < 1e-12]
    rz = sum(ops.nodeReaction(n, 3) for n in bed)
    weight = -GRAV * H ** 3 * (len(vox) - len(off))
    assert rz == pytest.approx(weight, rel=1e-10)


def _symbolic_calls(h5file):
    import h5py
    calls = []
    def visit(name, obj):
        if name.split("/")[-1] == "soe.symbolic" and "calls" in obj.attrs:
            calls.append(int(obj.attrs["calls"]))
    with h5py.File(h5file, "r") as f:
        f.visititems(visit)
    return sum(calls)


@pytest.mark.skipif(not HAS_PARDISO, reason="system Pardiso not in this build")
def test_g2_symbolic_factorisation_reused(tmp_path):
    pytest.importorskip("h5py")
    rep = str(tmp_path / "prof.h5")

    ops.profiler("reset")
    ops.profiler("start")
    _staged_run("eas")
    ops.profiler("stop")
    ops.profiler("report", rep, "-run", "staged")
    n_staged = _symbolic_calls(rep)

    rep2 = str(tmp_path / "prof_fresh.h5")
    ops.profiler("reset")
    ops.profiler("start")
    _fresh_run("eas")
    ops.profiler("stop")
    ops.profiler("report", rep2, "-run", "fresh")
    n_fresh = _symbolic_calls(rep2)
    ops.profiler("reset")

    assert n_staged == 1, f"staged run: {n_staged} symbolic phases over {NZ} stages"
    assert n_fresh == NZ, f"fresh runs: {n_fresh} symbolic phases over {NZ} stages"


def test_g3_orphans_need_the_stamp():
    with_stamp = _staged_run("eas", stamp=True)
    assert all(s["rc"] == 0 for s in with_stamp)
    assert with_stamp[0]["n_orph"] > 0
    # Without the stamp the orphan rows are empty: a direct solver must fail.
    # ProfileSPD refuses a zero pivot outright (no silent perturbation).
    vox = _solid()
    _build(vox, "eas", system=("ProfileSPD",))
    ops.ladrunoActivate("stamp", "off")
    ops.ladrunoActivate("off", *[_ele_tag(v) for v in vox if v[2] > 0])
    assert ops.ladrunoActivate("orphans") == 0
    _load_stage(vox, 0, 1)
    assert ops.analyze(1) != 0
    ops.ladrunoActivate("stamp", "on")
    assert ops.ladrunoActivate("orphans") == with_stamp[0]["n_orph"]
    ops.reset()
    assert ops.analyze(1) == 0


def test_status_and_range():
    vox = _solid()
    _build(vox, "eas", analysis=False)
    tags = sorted(_ele_tag(v) for v in vox)
    assert ops.ladrunoActivate("status", tags[0]) == 1
    assert ops.ladrunoActivate("status", 99999) == -1
    n = ops.ladrunoActivate("off", "-range", tags[0], tags[-1])
    assert n == len(tags)
    assert ops.ladrunoActivate("off", "-range", tags[0], tags[-1]) == 0   # already off
    assert ops.ladrunoActivate("status", tags[0]) == 0
    assert ops.ladrunoActivate("inactive") == len(tags)
    assert ops.ladrunoActivate("on", tags[0], "-range", tags[1], tags[2]) == 3


def _eigen_stage(nmodes=3):
    lam = ops.eigen(nmodes)
    return np.array(lam)


def test_g4_staged_eigen_equals_fresh():
    vox = _solid()
    _build(vox, "eas")
    ops.ladrunoActivate("off", *[_ele_tag(v) for v in vox if v[2] > 0])
    staged = []
    for k in range(NZ):
        if k > 0:
            ops.ladrunoActivate("on", *[_ele_tag(v) for v in vox if v[2] == k])
        staged.append(_eigen_stage())
    for k in range(NZ):
        _build([v for v in vox if v[2] <= k], "eas")
        f = _eigen_stage()
        assert np.allclose(staged[k], f, rtol=1e-8, atol=0.0), (k, staged[k], f)


# ---- G5: classic Tcl ---------------------------------------------------------

def _find_exe():
    exe = os.environ.get("LADRUNO_TCL_EXE")
    if exe:
        return exe if Path(exe).exists() else None
    cand = REPO / "dist" / "bin" / ("OpenSees.exe" if os.name == "nt" else "OpenSees")
    return str(cand) if cand.exists() else None


TCL_EXE = _find_exe()


def _tcl_deck():
    vox = _solid()
    lines = ["model basic -ndm 3 -ndf 3"]
    used = sorted({n for v in vox for n in _conn(v)})
    for n in used:
        q = n - 1
        i, j, k = q % (NX + 1), (q // (NX + 1)) % (NY + 1), q // ((NX + 1) * (NY + 1))
        lines.append(f"node {n} {i*H} {j*H} {k*H}")
        if k == 0:
            lines.append(f"fix {n} 1 1 1")
    lines.append(f"nDMaterial ElasticIsotropic 1 {E} {NU} {RHO}")
    for v in vox:
        lines.append(f"element LadrunoBrick {_ele_tag(v)} {' '.join(map(str, _conn(v)))} 1 "
                     f"-formulation eas -b 0.0 0.0 {GRAV}")
    off = [_ele_tag(v) for v in vox if v[2] >= 3]
    lines.append(f"puts \"OFF [ladrunoActivate off {' '.join(map(str, off))}]\"")
    lines.append("puts \"ORPHANS [ladrunoActivate orphans]\"")
    lines.append(f"puts \"STATUS [ladrunoActivate status {off[0]}]\"")
    lines.append("timeSeries Constant 1")
    lines.append("pattern Plain 1 1 {")
    top = _top_nodes(vox, 2)
    for n in top:
        lines.append(f"  load {n} {1.0/len(top)} 0.0 0.0")
    lines.append("}")
    lines += ["constraints Plain", "numberer Plain", "system ProfileSPD",
              "test NormDispIncr 1e-12 3", "algorithm Linear", "integrator LoadControl 1.0",
              "analysis Static", "puts \"RC [analyze 1]\"",
              f"puts \"UX [format %.15e [nodeDisp {top[-1]} 1]]\""]
    return "\n".join(lines) + "\n", off, top


@pytest.mark.skipif(TCL_EXE is None,
                    reason="classic OpenSees exe not found (build it, or set LADRUNO_TCL_EXE)")
def test_g5_classic_tcl_parity():
    deck, off, top = _tcl_deck()
    with tempfile.TemporaryDirectory() as d:
        f = Path(d) / "wp296.tcl"
        f.write_text(deck)
        env = dict(os.environ, LADRUNO_OPENSEES_QUIET="1")
        p = subprocess.run([TCL_EXE, str(f)], capture_output=True, text=True, env=env,
                           stdin=subprocess.DEVNULL, timeout=120)
    got = {}
    for line in (p.stdout + p.stderr).splitlines():
        parts = line.split()
        if len(parts) == 2 and parts[0] in ("OFF", "ORPHANS", "STATUS", "RC", "UX"):
            got[parts[0]] = parts[1]
    assert got.get("RC") == "0", p.stdout + p.stderr

    # the same stage in Python
    vox = _solid()
    _build(vox, "eas", system=("ProfileSPD",))
    n_off = ops.ladrunoActivate("off", *off)
    orph = ops.ladrunoActivate("orphans")
    _load_stage(vox, 2, 1)
    assert ops.analyze(1) == 0
    assert int(got["OFF"]) == n_off == len(off)
    assert int(got["ORPHANS"]) == orph > 0
    assert int(got["STATUS"]) == 0
    assert float(got["UX"]) == pytest.approx(ops.nodeDisp(top[-1], 1), rel=1e-10)
