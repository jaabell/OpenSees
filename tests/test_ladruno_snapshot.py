"""ladrunoSnapshot with Ladruño concrete and steel: restore repeats the run bit for bit.

Model (N, mm): a 100 x 100 x 300 column of three LadrunoBrick -formulation ssp
elements in LadrunoConcrete3D (CDPM2, -autoRegularization, with and without
-implex) or ASDConcrete3D -implex, with a
LadrunoUniaxialJ2 bar (CorotTruss) on each vertical edge. Base fixed; the top
nodes carry an axial load and a cyclic lateral displacement path that cracks
the concrete and yields the bars (their yield stress is set low for that).

After n1 steps the state is saved, the run continues m steps (A), the state is
restored and the same m steps are run again (B). B must equal A exactly: the
material points (concrete IMPL-EX history and damage, bar back-stresses), the
bricks' hourglass shadow copies and their committed damage, the nodes and the
domain time are all in the snapshot. Also checked: the number of objects that
take part, named slots, the time restore without setTime, clear.

Runs in a child interpreter (the snapshot slots are process-wide).
"""
import json
import subprocess
import sys

import pytest

pytest.importorskip("opensees")

SCRIPT = r'''
import json, sys
import opensees as ops

mode = sys.argv[1]
implex = mode == "implex"
n1, m = 18, 18          # the path below has 36 steps

ops.wipe()
ops.model("basic", "-ndm", 3, "-ndf", 3)
B, H = 100.0, 100.0
tag = 0
for k in range(4):
    for j in range(2):
        for i in range(2):
            tag += 1
            ops.node(tag, i * B, j * B, k * H)
def nid(i, j, k): return 1 + i + 2 * j + 4 * k
for i in range(2):
    for j in range(2):
        ops.fix(nid(i, j, 0), 1, 1, 1)
if mode == "asd":
    ops.nDMaterial("ASDConcrete3D", 1, 31030.0, 0.2, "-fc", 42.8, "-ft", 2.03, "-implex")
else:
    args = ["LadrunoConcrete3D", 1, 31030.0, 0.2, 42.8, 2.03, 0.1, 20.0, "-autoRegularization"]
    if implex:
        args.append("-implex")
    ops.nDMaterial(*args)
# low yield stress so that the bars yield at these small drifts
ops.uniaxialMaterial("LadrunoUniaxialJ2", 2, 200000.0, "-iso", "voce", 25.0, 15.0, 15.0, 500.0,
                     "-kin", 1, 3000.0, 20.0)
for k in range(3):
    ops.element("LadrunoBrick", 1 + k,
                nid(0, 0, k), nid(1, 0, k), nid(1, 1, k), nid(0, 1, k),
                nid(0, 0, k + 1), nid(1, 0, k + 1), nid(1, 1, k + 1), nid(0, 1, k + 1),
                1, "-formulation", "ssp")
etag = 10
for i in range(2):
    for j in range(2):
        for k in range(3):
            etag += 1
            ops.element("CorotTruss", etag, nid(i, j, k), nid(i, j, k + 1), 200.0, 2)
top = [nid(i, j, 3) for i in range(2) for j in range(2)]

ops.timeSeries("Linear", 1)
ops.pattern("Plain", 1, 1)
for n in top:
    ops.load(n, 0.0, 0.0, -20000.0)
ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("UmfPack")
ops.test("NormDispIncr", 1e-6, 50, 0); ops.algorithm("Newton")
ops.integrator("LoadControl", 0.25); ops.analysis("Static")
assert ops.analyze(4) == 0
ops.loadConst("-time", 0.0)
ops.wipeAnalysis()

path = [0.0]
cur = 0.0
for p in [0.15, -0.15, 0.35, -0.35, 0.6, -0.6]:
    n = 6
    path += [cur + (p - cur) * i / n for i in range(1, n + 1)]
    cur = p
ops.timeSeries("Path", 100, "-dt", 1.0, "-values", *path)
ops.pattern("Plain", 100, 100)
for n in top:
    ops.sp(n, 1, 1.0)
ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("UmfPack")
ops.test("NormDispIncr", 1e-5, 50, 0); ops.algorithm("KrylovNewton")
ops.integrator("LoadControl", 1.0); ops.analysis("Static")

def step():
    if ops.analyze(1) != 0:
        ops.algorithm("ModifiedNewton", "-initial")
        ok = ops.analyze(1)
        ops.algorithm("KrylovNewton")
        assert ok == 0, "step failed at time %g" % ops.getTime()

def probe():
    ops.reactions()
    out = [sum(ops.nodeReaction(nid(i, j, 0), 1) for i in range(2) for j in range(2)),
           sum(ops.nodeReaction(nid(i, j, 0), 3) for i in range(2) for j in range(2))]
    for n in ops.getNodeTags():
        out += list(ops.nodeDisp(n))
    for e in range(11, 23):
        out.append(ops.eleResponse(e, "axialForce")[0])
    return [v.hex() for v in out]

res = {}
for i in range(n1):
    step()
res["t1"] = ops.getTime()
res["save"] = ops.ladrunoSnapshot("save")
res["saveNamed"] = ops.ladrunoSnapshot("save", "branch")
A = []
for i in range(m):
    step()
    A.append(probe())
res["tA"] = ops.getTime()
endA = probe()
res["saveEnd"] = ops.ladrunoSnapshot("save", "end")
res["restore"] = ops.ladrunoSnapshot("restore")
res["tRestored"] = ops.getTime()
B = []
for i in range(m):
    step()
    B.append(probe())
res["restoreNamed"] = ops.ladrunoSnapshot("restore", "branch")
res["tNamed"] = ops.getTime()
C = []
for i in range(m):
    step()
    C.append(probe())
ops.ladrunoSnapshot("restore", "end")
res["endEqual"] = probe() == endA
res["tEnd"] = ops.getTime()
res["clear"] = ops.ladrunoSnapshot("clear", "branch")
res["A"], res["B"], res["C"] = A, B, C
# A must actually be nonlinear: the bars yield
res["maxBarStress"] = max(abs(float.fromhex(v)) / 200.0 for r in A for v in r[-12:])
print("RESULT" + json.dumps(res))
'''


def run(mode):
    proc = subprocess.run([sys.executable, "-c", SCRIPT, mode], capture_output=True,
                          text=True, timeout=600)
    assert proc.returncode == 0, proc.stdout[-2000:] + proc.stderr[-3000:]
    line = [l for l in proc.stdout.splitlines() if l.startswith("RESULT")][-1]
    return json.loads(line[len("RESULT"):]), proc.stderr


# per brick: 8 material slots (ssp passes the names to all of them) + 8 hourglass
# shadow copies + the element's own record; per bar: its material
EXPECTED_COUNT = 3 * 17 + 12


@pytest.mark.parametrize("mode", ["implicit", "implex", "asd"])
def test_restore_repeats_the_run_bitwise(mode):
    r, err = run(mode)
    assert r["maxBarStress"] > 25.0, "the bars should yield (test not nonlinear enough)"
    for key in ("save", "saveNamed", "saveEnd", "restore", "restoreNamed"):
        assert r[key] == EXPECTED_COUNT, (key, r[key])
    assert r["A"] == r["B"], "restore of the default slot"
    assert r["A"] == r["C"], "restore of a named slot"
    # restore puts the domain time back (no setTime in the script)
    assert r["tRestored"] == r["t1"] and r["tNamed"] == r["t1"]
    assert r["endEqual"] and r["tEnd"] == r["tA"]
    assert r["clear"] == EXPECTED_COUNT
    assert "no objects were able" not in err


# ---------------------------------------------------------------------------
# Mixed control as the NE storey driver: the lateral force follows a
# ContinuationTimeSeries driven by DisplacementControl -dt (the load factor lives in
# the continuation channel, not in the domain time), B-bar bricks with
# ASDConcrete3D -implex -implexReport explicit -shearRetention. The snapshot must
# carry the channel's load factor and the shear-retention crack normal; the
# integrator is re-issued every step, as the driver does.
CONT_SCRIPT = SCRIPT.split("ops.timeSeries(\"Linear\", 1)")[0].replace(
    '"-fc", 42.8, "-ft", 2.03, "-implex")',
    '"-fc", 42.8, "-ft", 2.03, "-implex", "-implexReport", "explicit", "-shearRetention", 0.1, 0.005)').replace(
    '1, "-formulation", "ssp")', '1, "-formulation", "bbar")') + r"""
ops.timeSeries("Linear", 1)
ops.pattern("Plain", 1, 1)
for n in top:
    ops.load(n, 0.0, 0.0, -20000.0)
ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("UmfPack")
ops.test("NormDispIncr", 1e-6, 50, 0); ops.algorithm("Newton")
ops.integrator("LoadControl", 0.25); ops.analysis("Static")
assert ops.analyze(4) == 0
ops.loadConst("-time", 0.0)
ops.wipeAnalysis()
ops.timeSeries("Continuation", 500, "-channel", 0)
ops.pattern("Plain", 500, 500)
for n in top:
    ops.load(n, 0.25, 0.0, 0.0)
ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("UmfPack")
ops.test("NormDispIncr", 1e-5, 50, 0); ops.algorithm("KrylovNewton"); ops.analysis("Static")
ctrl = top[0]
du = []
cur = 0.0
for p in [0.15, -0.15, 0.3]:
    du += [(p - cur) / 8] * 8
    cur = p

def step(i):
    ops.integrator("DisplacementControl", ctrl, 1, du[i], "-dt", 1.0)
    if ops.analyze(1) != 0:
        ops.algorithm("ModifiedNewton", "-initial")
        ok = ops.analyze(1)
        ops.algorithm("KrylovNewton")
        assert ok == 0, "step failed at time %g" % ops.getTime()

def probe():
    ops.reactions()
    out = [ops.getLoadFactor(500), sum(ops.nodeReaction(nid(i, j, 0), 1) for i in range(2) for j in range(2))]
    for n in ops.getNodeTags():
        out += list(ops.nodeDisp(n))
    return [v.hex() for v in out]

n1, m = 12, 12
res = {}
for i in range(n1):
    step(i)
res["save"] = ops.ladrunoSnapshot("save", "cont")
lam1 = ops.getLoadFactor(500)
A = []
for i in range(n1, n1 + m):
    step(i)
    A.append(probe())
res["restore"] = ops.ladrunoSnapshot("restore", "cont")
res["lamRestored"] = ops.getLoadFactor(500) == lam1
B = []
for i in range(n1, n1 + m):
    step(i)
    B.append(probe())
res["A"], res["B"] = A, B
res["maxV"] = max(abs(float.fromhex(r[1])) for r in A)
print("RESULT" + json.dumps(res))
"""


def test_restore_continuation_load_factor_and_shear_retention_bitwise():
    proc = subprocess.run([sys.executable, "-c", CONT_SCRIPT, "asd"], capture_output=True, text=True, timeout=600)
    assert proc.returncode == 0, proc.stdout[-2000:] + proc.stderr[-3000:]
    r = json.loads([l for l in proc.stdout.splitlines() if l.startswith("RESULT")][-1][len("RESULT"):])
    assert r["maxV"] > 1.0e4, "the column should carry a lateral force"
    assert r["save"] > 0 and r["restore"] == r["save"]
    assert r["lamRestored"], "the continuation load factor is restored"
    assert r["A"] == r["B"]


# ---------------------------------------------------------------------------
# ASDConcrete3D -implexReport explicit: the reactions after each step balance the
# applied loads (the stress the solution is in equilibrium with is reported after
# commit, and LadrunoBrick keeps the hourglass damage of the converged iteration).
EQ_SCRIPT = SCRIPT.split("def probe():")[0] + r'''
def resultants():
    ops.reactions()
    base = [nid(i, j, 0) for i in range(2) for j in range(2)]
    vt = sum(ops.nodeReaction(n, 1) for n in top)
    vb = sum(ops.nodeReaction(n, 1) for n in base)
    nb = sum(ops.nodeReaction(n, 3) for n in base)
    return vt, vb, nb
vt, vb, nb0 = resultants()
worst = [0.0, 0.0, 0.0]
for i in range(36):
    step()
    vt, vb, nb = resultants()
    worst = [max(worst[0], abs(vt + vb)), max(worst[1], abs(nb - nb0)), max(worst[2], abs(vt))]
print("RESULT" + json.dumps(worst))
'''


def run_eq(report):
    script = EQ_SCRIPT.replace('"-fc", 42.8, "-ft", 2.03, "-implex")',
                               '"-fc", 42.8, "-ft", 2.03, "-implex", "-implexReport", "%s")' % report)
    script = script.replace('ops.test("NormDispIncr", 1e-5, 50, 0)', 'ops.test("NormUnbalance", 1e-3, 100, 0)')
    proc = subprocess.run([sys.executable, "-c", script, "asd"], capture_output=True, text=True, timeout=600)
    assert proc.returncode == 0, proc.stdout[-2000:] + proc.stderr[-3000:]
    line = [l for l in proc.stdout.splitlines() if l.startswith("RESULT")][-1]
    return json.loads(line[len("RESULT"):])


def test_asdconcrete_implex_report_explicit_balances_reactions():
    explicit = run_eq("explicit")
    assert explicit[2] > 1000.0                   # a real lateral force
    # unbalance tolerance 1e-3 N on the free dofs
    assert explicit[0] < 0.05 and explicit[1] < 0.05, explicit
    # (this small column balances with the default too; on the RW2 wall the default is
    # out of balance by tens of kN after cracking and -implexReport explicit by < 0.05 N)
