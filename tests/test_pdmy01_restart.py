"""PressureDependMultiYield: save/restore keeps the whole material state.

hv, pv and the maximum pressure were not saved: in a new process hv and pv were read
from memory that had not been set. The parameter arrays, shared by all the materials
of this type, could also be too short when many materials were restored.

One brick with prescribed strains (confinement, then cyclic shear), or 45 of them with
different materials. The restarted run restores in a new process, where no material
has been defined; the remaining stress history must be the same.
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
mode, root, liq, hv, nmat = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5])
SAVE, END = 330, 600
XYZ = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
ops.model("basic", "-ndm", 3, "-ndf", 3)
def build():
    # element e uses material nmat+1-e, so the last material is restored first
    for m in range(1, nmat + 1):
        ops.nDMaterial("PressureDependMultiYield", m, 3, 2.0, 1.0e5 + 500. * m, 2.333e5, 33.5, 0.1, 101.0, 0.5, 27.0,
                       0.07, 0.4, 2.0, 10.0 * liq, 0.01 * liq, 1.0 * liq, 20, 0.6, 0.9, 0.02, 0.7, 101.0, 0.1, hv, 1.0)
    for e in range(nmat):
        for i, x in enumerate(XYZ, 1):
            ops.node(8 * e + i, *map(float, x))
        ops.element("stdBrick", e + 1, *range(8 * e + 1, 8 * e + 9), nmat - e)
    times = [0., 1., 2., 3., 4., 5., 6.]
    ev = [0., -3.0e-4, -3.5e-4, -2.5e-4, -1.0e-3, -3.0e-4, -2.0e-3]
    gx = [0., 0., 4.0e-3, -4.0e-3, 5.0e-3, -5.0e-3, 5.0e-3]
    tag = 0
    for k, x in enumerate(XYZ, 1):
        for d in (1, 2, 3):
            tag += 1
            v = [e / 3 * x[d - 1] + (g * x[2] if d == 1 else 0.) for e, g in zip(ev, gx)]
            ops.timeSeries("Path", tag, "-time", *times, "-values", *v)
            ops.pattern("Plain", tag, tag)
            for e in range(nmat):
                ops.sp(8 * e + k, d, 1.0)
    # one free DOF, so that there is something to solve
    ops.node(1000, 0., 0., 0.); ops.node(1001, 0., 0., 0.)
    ops.fix(1000, 1, 1, 1); ops.fix(1001, 0, 1, 1)
    ops.uniaxialMaterial("Elastic", 999, 1.0)
    ops.element("zeroLength", 1000, 1000, 1001, "-mat", 999, "-dir", 1)

def analysis():
    ops.constraints("Transformation"); ops.numberer("Plain"); ops.system("FullGeneral")
    ops.algorithm("Linear"); ops.integrator("LoadControl", 0.01); ops.analysis("Static")

first = 100
if mode == "full":
    build()
    analysis()
    for m in range(1, nmat + 1):
        ops.updateMaterialStage("-material", m, "-stage", 0)
    assert ops.analyze(100) == 0
    for m in range(1, nmat + 1):
        ops.updateMaterialStage("-material", m, "-stage", 1)
else:
    first = SAVE
    ops.database("File", os.path.join(root, "db"))
    ops.restore(SAVE)
    analysis()
out = {}
for s in range(first + 1, END + 1):
    assert ops.analyze(1) == 0
    out[s] = [x for e in range(nmat) for x in ops.eleResponse(e + 1, "stresses")[:6]]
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


@pytest.mark.parametrize("liq,hv,nmat", [(0.0, 0.0, 1), (1.0, 0.0, 1), (0.0, 1000.0, 1), (0.0, 0.0, 45)])
def test_restart_keeps_the_material_state(liq, hv, nmat, tmp_path):
    ref = _run("full", tmp_path, liq, hv, nmat)
    new = _run("restart", tmp_path, liq, hv, nmat)
    smax = max(abs(x) for s in ref.values() for x in s)
    for s in new:
        assert new[s] == pytest.approx(ref[s], rel=0.0, abs=1.0e-9 * smax), s
