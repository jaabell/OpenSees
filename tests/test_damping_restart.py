"""LadrunoBrick -damp: save/restore keeps the damping state of every Gauss point.

The damping objects used to save their parameters but not their state, so the
filters restarted from zero; URD and URDbeta crashed in save or restore. The eight
objects of an element also shared one database tag.

A cantilever of two elastic bricks under a transient load. The reference run goes
straight through; the restarted run restores in a new process. The remaining
displacement history must be the same.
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
import json, math, os, sys
sys.path[:0] = json.loads(os.environ["OPS_TEST_PATH"])
try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops
mode, root, damp = sys.argv[1], sys.argv[2], json.loads(sys.argv[3])
N, SAVES, DT = 60, (20, 40), 0.01

def mesh():
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    ops.nDMaterial("ElasticIsotropic", 1, 2.0e4, 0.25, 2.0)
    for k in range(3):
        for i, (x, y) in enumerate([(0., 0.), (1., 0.), (1., 1.), (0., 1.)], 1):
            ops.node(4 * k + i, x, y, float(k))
            if k == 0:
                ops.fix(i, 1, 1, 1)
    opt = []
    if damp:
        ops.damping(*damp)
        opt = ["-damp", 1]
    for e in (1, 2):
        ops.element("LadrunoBrick", e, *range(4 * e - 3, 4 * e + 5), 1, *opt)
    ops.timeSeries("Trig", 1, 0.0, 100.0, 0.23)
    ops.pattern("Plain", 1, 1)
    ops.load(9, 10.0, 4.0, 0.0)
    ops.load(11, 3.0, 0.0, 6.0)

def analysis():
    ops.constraints("Plain")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormUnbalance", 1.0e-9, 20)
    ops.algorithm("Newton")
    ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis("Transient")

def state():
    return [ops.nodeDisp(i, k) for i in range(5, 13) for k in (1, 2, 3)]

out = {}
mesh()
first = 0
if mode != "full":
    first = int(mode)
    ops.database("File", os.path.join(root, "db%d" % first))
    ops.restore(first)
analysis()
for s in range(first + 1, N + 1):
    assert ops.analyze(1, DT) == 0, s
    out[s] = state()
    if mode == "full" and s in SAVES:
        ops.database("File", os.path.join(root, "db%d" % s))
        ops.save(s)
print("RESULT " + json.dumps(out))
'''

DAMPINGS = {
    "none": [],
    "Uniform": ["Uniform", 1, 0.05, 0.5, 50.0],
    "SecStif": ["SecStif", 1, 0.002],
    "URD": ["URD", 1, 3, 0.5, 0.03, 5.0, 0.05, 50.0, 0.08, "-iter", 100],
    "URDbeta": ["URDbeta", 1, 3, 0.5, 0.03, 5.0, 0.04, 50.0, 0.05],
}


def _run(mode, root, damp):
    env = dict(os.environ, OPS_TEST_PATH=json.dumps([os.path.dirname(os.path.abspath(ops.__file__))]))
    p = subprocess.run([sys.executable, "-c", CHILD, str(mode), str(root), json.dumps(damp)], env=env,
                       capture_output=True, text=True, timeout=120)
    lines = [l for l in p.stdout.splitlines() if l.startswith("RESULT ")]
    assert p.returncode == 0 and lines, "exit %d\n%s%s" % (p.returncode, p.stdout, p.stderr)
    return json.loads(lines[-1][7:])


@pytest.mark.parametrize("name", list(DAMPINGS))
def test_restart_keeps_damping_state(name, tmp_path):
    ref = _run("full", tmp_path, DAMPINGS[name])
    if name != "none":   # the damping does something
        (tmp_path / "free").mkdir()
        free = _run("full", tmp_path / "free", [])
        assert max(abs(a - b) for a, b in zip(ref["60"], free["60"])) > 1.0e-3 * max(map(abs, free["60"]))
    umax = max(abs(x) for u in ref.values() for x in u)
    for start in (20, 40):
        new = _run(start, tmp_path, DAMPINGS[name])
        err = max(abs(x - y) for s in new for x, y in zip(ref[s], new[s]))
        assert err < 1.0e-9 * umax, "start %d: relative error %g" % (start, err / umax)
