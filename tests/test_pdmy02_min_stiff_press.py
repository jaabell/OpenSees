"""PressureDependMultiYield02 -minStiffPress pMin: moduli no lower than at pMin.

The moduli scale as p^d (pressDependCoe d) and almost vanish near zero mean
pressure. A compression wave running into that zone steepens into a front narrower
than one element, and the crest acceleration of a soil column grows without bound
as the mesh is refined. With the option the moduli are computed at a pressure of at
least pMin; the strength is not changed. Without it results are unchanged.
"""
import json
import math
import os
import subprocess
import sys

import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops

XYZ = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
G, K = 70632.0, 117720.0


def material(opt):
    ops.nDMaterial("PressureDependMultiYield02", 1, 3, 0.0, G, K, 43.5, 0.1, 101.0, 0.5, 43.5,
                   0.045, 0.15, 0.06, 0.15, 20, 0.0, 0.0, 0.0, 0.0, 0.2, 0.9, 0.02, 0.7, 101.0, 0.1,
                   0.0, 1.0, *opt)


def brick(opt, ev, gx, n=200, set_after_stage=None):
    """One brick, prescribed volumetric strain ev[k] and shear gx[k] at time k.
    Returns [p, txz] after each step."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for i, x in enumerate(XYZ, 1):
        ops.node(i, *map(float, x))
    material(opt)
    ops.element("stdBrick", 1, *range(1, 9), 1)
    tag = 0
    for k, x in enumerate(XYZ, 1):
        for d in range(3):
            tag += 1
            v = [e / 3 * x[d] + (g * x[2] if d == 0 else 0.0) for e, g in zip(ev, gx)]
            ops.timeSeries("Path", tag, "-time", *map(float, range(len(ev))), "-values", *v, "-useLast")
            ops.pattern("Plain", tag, tag)
            ops.sp(k, d + 1, 1.0)
    ops.node(100, 0.0, 0.0, 0.0)
    ops.node(101, 0.0, 0.0, 0.0)
    ops.fix(100, 1, 1, 1)
    ops.fix(101, 0, 1, 1)
    ops.uniaxialMaterial("Elastic", 99, 1.0)
    ops.element("zeroLength", 99, 100, 101, "-mat", 99, "-dir", 1)
    ops.constraints("Transformation")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.algorithm("Linear")
    ops.integrator("LoadControl", 0.1)
    ops.analysis("Static")
    ops.updateMaterialStage("-material", 1, "-stage", 0)
    assert ops.analyze(10) == 0
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    if set_after_stage is not None:
        ops.setParameter("-val", set_after_stage, "-ele", 1, "minStiffPress", "1")  # tags after the name: strings
    ops.integrator("LoadControl", 1.0 / n)
    out = []
    for _ in range((len(ev) - 2) * n):
        assert ops.analyze(1) == 0
        s = ops.eleResponse(1, "material", 1, "stress")
        out.append((-sum(s[:3]) / 3, s[5]))
    ops.wipe()
    return out


E0 = -20.0 / K
EV = [0.0, E0, E0 + 2.0e-4, E0 - 1.0e-4, E0 + 1.0e-4]
GX = [0.0, 0.0, 1.0e-3, -1.0e-3, 2.0e-3]


def test_default_unchanged():
    assert brick([], EV, GX) == brick(["-minStiffPress", 0.0], EV, GX)
    assert brick(["-closeGap"], EV, GX) == brick(["-minStiffPress", 0.0, "-closeGap"], EV, GX)


def test_option_order_and_effect():
    a = brick(["-minStiffPress", 30.0, "-closeGap"], EV, GX)
    b = brick(["-closeGap", "-minStiffPress", 30.0], EV, GX)
    assert a == b
    assert max(abs(x[0] - y[0]) for x, y in zip(a, brick(["-closeGap"], EV, GX))) > 1.0


def test_set_parameter_during_the_run():
    """setParameter ... minStiffPress $matTag switches the option on (and off) mid-run."""
    assert brick([], EV, GX, set_after_stage=30.0) == brick(["-minStiffPress", 30.0], EV, GX)
    assert brick(["-minStiffPress", 30.0], EV, GX, set_after_stage=0.0) == brick([], EV, GX)


def test_bulk_modulus_at_low_pressure():
    """Compression from 20 kPa: the first increment sees the modulus at pMin."""
    de = -1.0e-7
    for pmin in (50.0, 80.0):
        out = brick(["-minStiffPress", pmin], [0.0, E0, E0 + de], [0.0, 0.0, 0.0], n=1)
        dp = out[0][0] - 20.0
        # residual pressure 2c/M is 0.11 kPa for c = 0.1 and 43.5 degrees
        assert dp == pytest.approx(-de * K * math.sqrt((pmin + 0.11) / (101.0 + 0.11)), rel=0.01)
    out = brick([], [0.0, E0, E0 + de], [0.0, 0.0, 0.0], n=1)
    assert out[0][0] - 20.0 == pytest.approx(-de * K * math.sqrt(20.11 / 101.11), rel=0.01)


def column_peak(opt, ne, T=0.8):
    """Largest vertical crest acceleration of a 10 m column under 1 g vertical shaking."""
    h, dt = 10.0 / ne, 1.0e-3 / ne
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for k in range(ne + 1):
        for j, (x, y) in enumerate(((0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0))):
            ops.node(4 * k + j + 1, x, y, k * h)
            ops.fix(4 * k + j + 1, *((1, 1, 1) if k == 0 else (0, 1, 0)))
    for k in range(1, ne + 1):
        for j in (2, 3, 4):
            ops.equalDOF(4 * k + 1, 4 * k + j, 1, 3)
    material(opt)
    for k in range(ne):
        ops.element("stdBrick", k + 1, *range(4 * k + 1, 4 * k + 9), 1, 0.0, 0.0, -22.0725)
    for k in range(1, ne + 1):
        m = 2.25 * h / 4 * (0.5 if k == ne else 1.0)
        for j in range(4):
            ops.mass(4 * k + j + 1, m, m, m)
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormUnbalance", 1e-6, 50)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    ops.updateMaterialStage("-material", 1, "-stage", 0)
    assert ops.analyze(2) == 0
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    ops.algorithm("KrylovNewton")
    ops.test("NormDispIncr", 1e-9, 100)
    ops.analyze(3)
    ops.setTime(0.0)
    ops.wipeAnalysis()
    n = int(T / dt) + 2
    base = {}
    for d, a, f in ((3, 1.0, 3.0), (1, 0.5, 2.1)):
        base[d] = [a * 9.81 * math.sin(2 * math.pi * f * i * dt) * min(1.0, i * dt / 0.5) for i in range(n)]
        ops.timeSeries("Path", d, "-dt", dt, "-values", *base[d])
        ops.pattern("UniformExcitation", 10 + d, d, "-accel", d)
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("Diagonal")
    ops.algorithm("Linear")
    ops.integrator("CentralDifferenceLadruno")
    ops.analysis("Transient")
    peak = 0.0
    for s in range(int(T / dt)):
        assert ops.analyze(1, dt) == 0
        peak = max(peak, abs(ops.nodeAccel(4 * ne + 1, 3) + base[3][s + 1]))
    ops.wipe()
    return peak


def test_crest_spike_does_not_grow_with_the_mesh():
    old = [column_peak([], ne) for ne in (10, 20)]
    new = [column_peak(["-minStiffPress", 40.0], ne) for ne in (10, 20)]
    assert old[1] > 1.4 * old[0]           # 129 -> 208 m/s2
    assert new[1] < 1.15 * new[0]          # about 32 m/s2 on both
    assert new[1] < 0.3 * old[1]


CHILD = r'''
import json, os, sys
sys.path[:0] = json.loads(os.environ["OPS_TEST_PATH"])
try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops
mode, root = sys.argv[1], sys.argv[2]
SAVE, END = 330, 600
XYZ = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
ops.model("basic", "-ndm", 3, "-ndf", 3)
for i, x in enumerate(XYZ, 1):
    ops.node(i, *map(float, x))
# the restored run defines the material without the option: it must come from the database
opt = ["-minStiffPress", 60.0] if mode == "full" else []
ops.nDMaterial("PressureDependMultiYield02", 1, 3, 0.0, 70632.0, 117720.0, 43.5, 0.1, 101.0, 0.5, 30.0,
               0.045, 0.15, 0.06, 0.15, 20, 0.0, 0.0, 0.0, 0.0, 0.2, 0.9, 0.02, 0.7, 101.0, 0.1, 0.0, 1.0, *opt)
ops.element("stdBrick", 1, *range(1, 9), 1)
times = [0., 1., 2., 3., 4., 5., 6.]
ev = [0.] + [-1.5e-4] * 6
gx = [0., 0., 1.0e-3, -1.0e-3, 2.0e-3, -2.0e-3, 2.0e-3]
tag = 0
for k, x in enumerate(XYZ, 1):
    for d in (1, 2, 3):
        tag += 1
        v = [e / 3 * x[d - 1] + (g * x[2] if d == 1 else 0.) for e, g in zip(ev, gx)]
        ops.timeSeries("Path", tag, "-time", *times, "-values", *v)
        ops.pattern("Plain", tag, tag)
        ops.sp(k, d, 1.0)
ops.node(100, 0., 0., 0.); ops.node(101, 0., 0., 0.)
ops.fix(100, 1, 1, 1); ops.fix(101, 0, 1, 1)
ops.uniaxialMaterial("Elastic", 99, 1.0)
ops.element("zeroLength", 99, 100, 101, "-mat", 99, "-dir", 1)

def analysis():
    ops.constraints("Transformation"); ops.numberer("Plain"); ops.system("FullGeneral")
    ops.algorithm("Linear"); ops.integrator("LoadControl", 0.01); ops.analysis("Static")

first = 100
if mode == "full":
    analysis()
    ops.updateMaterialStage("-material", 1, "-stage", 0)
    assert ops.analyze(100) == 0
    ops.updateMaterialStage("-material", 1, "-stage", 1)
else:
    first = SAVE
    ops.database("File", os.path.join(root, "db"))
    ops.restore(SAVE)
    analysis()
out = {}
for s in range(first + 1, END + 1):
    assert ops.analyze(1) == 0
    out[s] = ops.eleResponse(1, "stresses")[:6]
    if mode == "full" and s == SAVE:
        ops.database("File", os.path.join(root, "db"))
        ops.save(s)
print("RESULT " + json.dumps(out))
'''


def child(mode, root):
    env = dict(os.environ, OPS_TEST_PATH=json.dumps(sys.path))
    r = subprocess.run([sys.executable, "-c", CHILD, mode, str(root)], env=env,
                       capture_output=True, text=True, timeout=300)
    line = [l for l in r.stdout.splitlines() if l.startswith("RESULT ")]
    assert line, r.stdout + r.stderr
    return json.loads(line[0][7:])


def test_restart_keeps_the_option(tmp_path):
    full = child("full", tmp_path)
    rest = child("restore", tmp_path)
    assert rest.keys() == {k for k in full if int(k) > 330}
    for k in rest:
        assert rest[k] == pytest.approx(full[k], rel=1e-9, abs=1e-9)
