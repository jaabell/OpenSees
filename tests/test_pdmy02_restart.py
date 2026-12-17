"""PressureDependMultiYield02: save/restore keeps the whole material state.

The maximum pressure, the damage and the strain rate at the last pivot were not
saved, so a restart changed the results when the liquefaction rules are on
(liquefactionParam1 > 0), and slightly with dilationParam2 > 0.

One brick with prescribed strains (confinement, then cyclic shear). The restarted
run restores in a new process; the remaining stress history must be the same.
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

CHILD = r'''
import json, os, sys
sys.path[:0] = json.loads(os.environ["OPS_TEST_PATH"])
try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops
mode, root, liq, dil2 = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4])
SAVE, END = 330, 600
XYZ = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
ops.model("basic", "-ndm", 3, "-ndf", 3)
for i, x in enumerate(XYZ, 1):
    ops.node(i, *map(float, x))
ops.nDMaterial("PressureDependMultiYield02", 1, 3, 2.0, 1.0e5, 2.333e5, 33.5, 0.1, 101.0, 0.5, 15.0,
               0.045, 0.15, 0.06, 0.15, 20, 5.0, dil2, liq, 0.0, 0.6, 0.9, 0.02, 0.7, 101.0, 0.1)
ops.element("stdBrick", 1, *range(1, 9), 1)
times = [0., 1., 2., 3., 4., 5., 6.]
ev = [0.] + [-3.0e-4] * 6
gx = [0., 0., 4.0e-3, -4.0e-3, 5.0e-3, -5.0e-3, 5.0e-3]
tag = 0
for k, x in enumerate(XYZ, 1):
    for d in (1, 2, 3):
        tag += 1
        v = [e / 3 * x[d - 1] + (g * x[2] if d == 1 else 0.) for e, g in zip(ev, gx)]
        ops.timeSeries("Path", tag, "-time", *times, "-values", *v)
        ops.pattern("Plain", tag, tag)
        ops.sp(k, d, 1.0)
# one free DOF, so that there is something to solve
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


def _run(mode, root, *args):
    env = dict(os.environ, OPS_TEST_PATH=json.dumps([os.path.dirname(os.path.abspath(ops.__file__))]))
    p = subprocess.run([sys.executable, "-c", CHILD, mode, str(root), *map(str, args)], env=env,
                       capture_output=True, text=True, timeout=120)
    lines = [l for l in p.stdout.splitlines() if l.startswith("RESULT ")]
    assert p.returncode == 0 and lines, p.stdout + p.stderr
    return json.loads(lines[-1][7:])


@pytest.mark.parametrize("liq,dil2", [(0.0, 0.0), (0.0, 3.0), (1.0, 3.0), (1.0, 0.0)])
def test_restart_keeps_the_material_state(liq, dil2, tmp_path):
    ref = _run("full", tmp_path, liq, dil2)
    new = _run("restart", tmp_path, liq, dil2)
    smax = max(abs(x) for s in ref.values() for x in s)
    for s in new:
        assert new[s] == pytest.approx(ref[s], rel=0.0, abs=1.0e-9 * smax), s
