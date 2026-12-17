"""ASDAbsorbingBoundary2D/3D: save/restore keeps the input of each direction.

The 3D element restored its z series with the class and database tags of the y
series: the z input became the y input, and with a z input alone the restore failed.

One bottom boundary element with different input velocities per direction. The
reference run goes straight through; the restarted run restores in a new
process. The remaining velocities must be the same.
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
mode, root, ndm, axes = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
N, SAVE, DT = 40, 15, 0.01

ops.model("basic", "-ndm", ndm, "-ndf", ndm)
ops.timeSeries("Trig", 1, 0.0, 100.0, 0.20)
ops.timeSeries("Trig", 2, 0.0, 100.0, 0.11)
ops.timeSeries("Path", 3, "-dt", 0.05, "-values", 0., 1., -0.5, 0.7, -1., 0.3, 0., 0., 0., 0., 0.)
series = {"x": 1, "y": 2, "z": 3}
inp = [a for d in axes for a in ("-f" + d, series[d])]
if ndm == 3:
    pts = [(0., 0., 0.), (1., 0., 0.), (1., 1., 0.), (0., 1., 0.),
           (0., 0., 1.), (1., 0., 1.), (1., 1., 1.), (0., 1., 1.)]
    tail = [1000.0, 0.3, 2.0, "B"]
else:
    pts = [(0., 0.), (1., 0.), (1., 1.), (0., 1.)]
    tail = [1000.0, 0.3, 2.0, 1.0, "B"]
for i, p in enumerate(pts, 1):
    ops.node(i, *p)
ops.element("ASDAbsorbingBoundary%dD" % ndm, 1, *range(1, len(pts) + 1), *tail, *inp)
top = range(5, 9) if ndm == 3 else (3, 4)
for i in top:
    ops.mass(i, *[0.5] * ndm)
ops.setParameter("-val", 1, "-ele", 1, "stage")

first = 0
if mode == "restart":
    first = SAVE
    ops.database("File", os.path.join(root, "db"))
    ops.restore(first)
ops.constraints("Plain")
ops.numberer("RCM")
ops.system("FullGeneral")
ops.algorithm("Linear")
ops.integrator("Newmark", 0.5, 0.25)
ops.analysis("Transient")
out = {}
for s in range(first + 1, N + 1):
    assert ops.analyze(1, DT) == 0, s
    out[s] = [ops.nodeVel(i, k) for i in top for k in range(1, ndm + 1)]
    if mode == "full" and s == SAVE:
        ops.database("File", os.path.join(root, "db"))
        ops.save(s)
print("RESULT " + json.dumps(out))
'''


def _run(mode, root, ndm, axes):
    env = dict(os.environ, OPS_TEST_PATH=json.dumps([os.path.dirname(os.path.abspath(ops.__file__))]))
    p = subprocess.run([sys.executable, "-c", CHILD, mode, str(root), str(ndm), axes], env=env,
                       capture_output=True, text=True, timeout=120)
    lines = [l for l in p.stdout.splitlines() if l.startswith("RESULT ")]
    assert p.returncode == 0 and lines, "exit %d\n%s%s" % (p.returncode, p.stdout, p.stderr)
    return json.loads(lines[-1][7:])


@pytest.mark.parametrize("ndm,axes", [(2, "xy"), (2, "y"), (3, "x"), (3, "xyz"), (3, "z"), (3, "xz")])
def test_restart_keeps_the_input_of_each_direction(ndm, axes, tmp_path):
    ref = _run("full", tmp_path, ndm, axes)
    new = _run("restart", tmp_path, ndm, axes)
    for k, d in enumerate("xyz"[:ndm]):   # every input moves its direction
        if d in axes:
            assert max(abs(v) for s in new for v in ref[s][k::ndm]) > 1.0e-2
    vmax = max(abs(v) for s in ref for v in ref[s])
    for s in new:
        assert new[s] == pytest.approx(ref[s], rel=0.0, abs=1.0e-9 * vmax), s
