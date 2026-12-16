"""BezierTet10: save/restore keeps the state of every Gauss point.

The four materials of an element used to share one database tag, so each record
overwrote the previous one and all the points came back with the state of the last.

Two tets sharing a face, J2 plasticity with hardening, loaded non-uniformly past
yield. The reference run goes straight through; the restarted run restores in a
new process. Stresses at every Gauss point after the restore, and the remaining
history, must be the same. The second checkpoint goes to a new `database` path.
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
mode, root = sys.argv[1], sys.argv[2]
N, SAVES = 12, (4, 8)

V = [(0., 0., 0.), (2., 0., 0.), (0., 2., 0.), (0., 0., 2.), (2., 2., 2.)]
TETS = [(0, 1, 2, 3), (1, 4, 2, 3)]
EDGES = [(0, 1), (1, 2), (0, 2), (0, 3), (2, 3), (1, 3)]

def mesh():
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    ops.nDMaterial("J2Plasticity", 1, 1.2e5, 7.0e4, 30.0, 60.0, 50.0, 500.0)
    xyz, num = list(V), {}
    conn = []
    for t in TETS:
        c = list(t)
        for a, b in EDGES:
            k = tuple(sorted((t[a], t[b])))
            if k not in num:
                num[k] = len(xyz)
                xyz.append(tuple((p + q) / 2 for p, q in zip(V[k[0]], V[k[1]])))
            c.append(num[k])
        conn.append([i + 1 for i in c])
    for i, x in enumerate(xyz, 1):
        ops.node(i, *x)
        if x[2] == 0.0:
            ops.fix(i, 1, 1, 1)
    for e, c in enumerate(conn, 1):
        ops.element("BezierTet10", e, *c, 1)
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    for i in (4, 5):
        ops.load(i, 0.0, 0.0, -10.0)
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    ops.load(5, 6.0, 2.0, 0.0)
    return len(xyz)

def analysis(dt):
    ops.constraints("Plain")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormDispIncr", 1.0e-11, 200)
    ops.algorithm("KrylovNewton")
    ops.integrator("LoadControl", dt)
    ops.analysis("Static")

def state(n):
    return {"u": [ops.nodeDisp(i, k) for i in range(1, n + 1) for k in (1, 2, 3)],
            "s": [ops.eleResponse(e, "stresses") for e in (1, 2)]}

out = {}
if mode == "full":
    n = mesh()
    analysis(1.0)
    first = 0
else:
    n = mesh()
    first = int(mode)
    ops.database("File", os.path.join(root, "db%d" % first))
    ops.restore(first)
    out[first] = state(n)
    analysis(1.0)
for s in range(first + 1, N + 1):
    assert ops.analyze(1) == 0, s
    out[s] = state(n)
    if mode == "full" and s in SAVES:
        ops.database("File", os.path.join(root, "db%d" % s))
        ops.save(s)
print("RESULT " + json.dumps(out))
'''


def _run(mode, root):
    env = dict(os.environ, OPS_TEST_PATH=json.dumps([os.path.dirname(os.path.abspath(ops.__file__))]))
    p = subprocess.run([sys.executable, "-c", CHILD, str(mode), str(root)], env=env,
                       capture_output=True, text=True, timeout=120)
    lines = [l for l in p.stdout.splitlines() if l.startswith("RESULT ")]
    assert p.returncode == 0 and lines, p.stdout + p.stderr
    return json.loads(lines[-1][7:])


def test_restart_keeps_every_gauss_point(tmp_path):
    ref = _run("full", tmp_path)
    for start in (4, 8):
        new = _run(start, tmp_path)
        for e in (0, 1):   # the points of an element are in different states
            s = ref[str(start)]["s"][e]
            assert max(abs(s[i] - s[18 + i]) for i in range(6)) > 1.0
        for step in range(start, 13):
            a, b = ref[str(step)], new[str(step)]
            umax = max(map(abs, a["u"]))
            assert b["u"] == pytest.approx(a["u"], rel=0.0, abs=1.0e-6 * umax), step
            for x, y in zip(a["s"], b["s"]):
                assert y == pytest.approx(x, rel=0.0, abs=1.0e-4), step
