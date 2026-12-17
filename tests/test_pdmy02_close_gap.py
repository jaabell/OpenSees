"""PressureDependMultiYield02 -closeGap: the volume opened at zero pressure must close
before pressure returns.

Without the option the mean stress is clamped at zero and the strain beyond it is
forgotten: soil opened from 20 kPa and brought back to the same strain returns at
144 kPa, and an element thrown upwards stays at the top of its flight.
"""
import json
import os
import subprocess
import sys

import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops

XYZ = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
E0 = -20.0 / 117720.0          # 20 kPa in the elastic stage
GAP = ["-closeGap"]


def material(ndm, opt, rho=0.0, friction=43.5, pt=43.5, contraction=(0.045, 0.15), dilation=(0.06, 0.15)):
    ops.nDMaterial("PressureDependMultiYield02", 1, ndm, rho, 70632.0, 117720.0, friction, 0.1, 101.0, 0.5,
                   pt, *contraction, *dilation, 20, 0.0, 0.0, 0.0, 0.0, 0.2, 0.9, 0.02, 0.7, 101.0, 0.1,
                   0.0, 1.0, *opt)


def path(legs, opt, n=1000, ndm=3, split=None, **kw):
    """Prescribed (volumetric strain, shear strain) at the end of each leg.
    Returns [p, shear stress, gap] after each step, the start included."""
    ops.wipe()
    ops.model("basic", "-ndm", ndm, "-ndf", ndm)
    pts = XYZ if ndm == 3 else [x[:2] for x in XYZ[:4]]
    for i, x in enumerate(pts, 1):
        ops.node(i, *map(float, x))
    material(ndm, opt, **kw)
    if ndm == 3:
        ops.element("stdBrick", 1, *range(1, 9), 1)
    else:
        ops.element("quad", 1, 1, 2, 3, 4, 1.0, "PlaneStrain", 1)
    ev = [0.0, E0] + [a for a, _ in legs]
    gx = [0.0, 0.0] + [b for _, b in legs]
    tag = 0
    for k, x in enumerate(pts, 1):
        for d in range(ndm):
            tag += 1
            v = [e / ndm * x[d] + (g * x[-1] if d == 0 else 0.0) for e, g in zip(ev, gx)]
            ops.timeSeries("Path", tag, "-time", *map(float, range(len(ev))), "-values", *v, "-useLast")
            ops.pattern("Plain", tag, tag)
            ops.sp(k, d + 1, 1.0)
    ops.node(100, *[0.0] * ndm)       # one free DOF, so that there is something to solve
    ops.node(101, *[0.0] * ndm)
    ops.fix(100, *[1] * ndm)
    ops.fix(101, 0, *[1] * (ndm - 1))
    ops.uniaxialMaterial("Elastic", 99, 1.0)
    ops.element("zeroLength", 99, 100, 101, "-mat", 99, "-dir", 1)

    def analysis(dt):
        ops.constraints("Transformation")
        ops.numberer("Plain")
        ops.system("FullGeneral")
        ops.algorithm("Linear")
        ops.integrator("LoadControl", dt)
        ops.analysis("Static")

    def state():
        s = ops.eleResponse(1, "material", 1, "stress")
        p = -sum(s[:3]) / 3 if ndm == 3 else -(s[0] + s[1]) / 2
        return [p, s[5] if ndm == 3 else s[2], ops.eleResponse(1, "material", 1, "gapStrain")[0]]

    if split and split[0] == "restart":
        ops.database("File", split[1])
        ops.restore(split[2])
        analysis(1.0 / n)
        first = split[2]
    else:
        analysis(0.1)
        ops.updateMaterialStage("-material", 1, "-stage", 0)
        assert ops.analyze(10) == 0
        ops.updateMaterialStage("-material", 1, "-stage", 1)
        ops.integrator("LoadControl", 1.0 / n)
        first = 0
    out = [state()]
    for s in range(first + 1, len(legs) * n + 1):
        assert ops.analyze(1) == 0
        out.append(state())
        if split and split[0] == "save" and s == split[2]:
            ops.database("File", split[1])
            ops.save(s)
    ops.wipe()
    return out


OPEN = [(E0 + 2.0e-3, 0.0), (E0, 0.0), (E0 + 2.0e-3, 0.0), (E0, 0.0)]


def test_pressure_returns_only_after_the_gap_has_closed():
    old, new = path(OPEN, []), path(OPEN, GAP)
    assert old[0][0] == pytest.approx(20.0)
    assert old[2000][0] > 140.0 and all(r[2] == 0.0 for r in old)
    assert new[1000][0] == pytest.approx(0.0, abs=1.0e-9)
    assert new[1000][2] == pytest.approx(1.29e-3, rel=0.02)
    for i in (2000, 4000):                       # same strain, same pressure, every cycle
        assert new[i][0] == pytest.approx(20.0, rel=0.03)
        assert new[i][2] == 0.0
    assert max(r[0] for r in new) < 20.0 + 1.0e-6
    for p, _, gap in new:                        # never both
        assert gap == 0.0 or abs(p) < 1.0e-9


def test_error_goes_down_with_the_step():
    err = [abs(path(OPEN, GAP, n=n)[-1][0] - 20.0) for n in (200, 2000)]
    assert err[1] < 0.2 * err[0]


def test_plane_strain():
    old, new = path(OPEN, [], ndm=2), path(OPEN, GAP, ndm=2)
    assert new[0][0] == old[0][0]
    assert new[2000][2] == 0.0 and new[1000][2] > 1.0e-3
    assert new[2000][0] == pytest.approx(new[0][0], rel=0.05)
    assert old[2000][0] > 3.0 * new[2000][0]


def test_constant_volume_shear_is_unchanged():
    a = 1.0e-2
    legs = [(E0, a), (E0, -a), (E0, a), (E0, -a)]
    old, new = path(legs, []), path(legs, GAP)
    assert old[-1][0] < 0.5 * old[0][0]           # it did contract
    assert new == old


def test_dilation_fills_the_gap():
    legs = [(E0 + 1.0e-3, 0.0), (E0 + 1.0e-3, 2.0e-2)]
    kw = dict(friction=36.0, pt=26.0, contraction=(0.013, 0.0), dilation=(0.3, 0.0))
    new = path(legs, GAP, **kw)
    gap = [r[2] for r in new[1000:]]
    assert gap[0] > 1.0e-4 and gap[-1] == 0.0
    assert all(b <= a + 1.0e-15 for a, b in zip(gap, gap[1:]))
    assert new[-1][0] > 100.0


def test_restart_with_an_open_gap(tmp_path):
    db = str(tmp_path / "db")
    ref = path(OPEN, GAP, split=("save", db, 1300))
    assert ref[1300][2] > 1.0e-4
    code = ("import sys, json; sys.path[:0] = %r; import test_pdmy02_close_gap as t; "
            "print('RESULT ' + json.dumps(t.path(t.OPEN, t.GAP, split=('restart', %r, 1300))))"
            % ([os.path.dirname(os.path.abspath(ops.__file__)), os.path.dirname(os.path.abspath(__file__))], db))
    p = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, timeout=120)
    lines = [l for l in p.stdout.splitlines() if l.startswith("RESULT ")]
    assert p.returncode == 0 and lines, p.stdout + p.stderr
    new = json.loads(lines[-1][7:])
    assert len(new) == 2701
    for a, b in zip(ref[1300:], new):
        assert b == pytest.approx(a, rel=1.0e-12, abs=1.0e-12)


def throw(opt, v0=2.0, dt=1.0e-4, T=0.8):
    """One element under gravity, its top thrown upwards: (time, height, speed) of the top."""
    rho = 2.25
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for i, x in enumerate(XYZ, 1):
        ops.node(i, *map(float, x))
        ops.fix(i, 1, 1, 1 if i < 5 else 0)
        if i > 4:
            ops.mass(i, *[rho / 8] * 3)
    material(3, opt)
    ops.element("stdBrick", 1, *range(1, 9), 1, 0.0, 0.0, -rho * 9.81)
    ops.constraints("Plain")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormDispIncr", 1.0e-9, 100)
    ops.algorithm("KrylovNewton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    ops.updateMaterialStage("-material", 1, "-stage", 0)
    assert ops.analyze(1) == 0
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    assert ops.analyze(2) == 0
    ops.setTime(0.0)
    ops.wipeAnalysis()
    for i in range(5, 9):
        ops.setNodeVel(i, 3, v0, "-commit")
    ops.constraints("Plain")
    ops.numberer("RCM")
    ops.system("Diagonal")
    ops.algorithm("Linear")
    ops.integrator("CentralDifferenceLadruno")
    ops.analysis("Transient")
    u0, out = ops.nodeDisp(5, 3), []
    for s in range(int(T / dt)):
        assert ops.analyze(1, dt) == 0
        out.append(((s + 1) * dt, ops.nodeDisp(5, 3) - u0, ops.nodeVel(5, 3)))
    ops.wipe()
    return out


def test_thrown_element_falls_back_and_gains_no_energy():
    g, v0 = 9.81, 2.0
    new = throw(GAP)
    landing = next(t for t, u, _ in new if t > 0.1 and u <= 0.0)
    assert landing == pytest.approx(2 * v0 / g, rel=0.03)
    assert max(u for _, u, _ in new) == pytest.approx(v0 ** 2 / (2 * g), rel=0.03)
    assert max(v for t, _, v in new if t > landing) < v0      # rebound
    old = throw([])                                           # without it, it hangs at the top
    assert old[-1][1] > 0.95 * v0 ** 2 / (2 * g)
