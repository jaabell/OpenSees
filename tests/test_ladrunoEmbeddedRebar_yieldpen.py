"""LadrunoEmbeddedRebar -yieldPen: bond reduction in yielded bars (J.A. Abell, ladruño).

fib MC2010 6.1.1.3: tau_b,y = Omega_y tau_b, Omega_y = 1 - 0.85 (1 - exp(-5 a^0.8)),
a = (eps - eps_y)/(eps_su - eps_y), eps = the largest tensile bar strain reached,
taken from the bar segments between the tie's rebar node and -barNodes.

A #3 bar (d 9.53 mm, A 71 mm2, Steel01 fy 434 MPa) anchored in a LadrunoBrick by
two ties and pulled at its free end until it yields.
- below yield the option changes nothing (bit for bit);
- Omega_y follows the MC2010 formula of the reported max bar strain, and is
  irreversible;
- after yield, the slip at the ties grows (strain penetration);
- the state is restored bit for bit by ladrunoSnapshot;
- the Tcl parser takes one or two -barNodes before another option.
"""
import json
import math
import os
import subprocess
import sys

import pytest

ops = pytest.importorskip("opensees")

FY, ES, A, D = 434.0, 200000.0, 71.0, 9.53
EPS_Y, EPS_SU = FY / ES, 0.12


def omega(eps):
    if eps <= EPS_Y:
        return 1.0
    a = (eps - EPS_Y) / (EPS_SU - EPS_Y)
    return 1.0 - 0.85 * (1.0 - math.exp(-5.0 * a ** 0.8))


def build(yp, steel=True, eps_y=EPS_Y, cyclic=True):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    L = 100.0
    coords = [(0, 0, 0), (L, 0, 0), (L, L, 0), (0, L, 0), (0, 0, L), (L, 0, L), (L, L, L), (0, L, L)]
    for k, c in enumerate(coords):
        ops.node(11 + k, *c)
    for n in (11, 14, 15, 18):
        ops.fix(n, 1, 1, 1)
    ops.nDMaterial("ElasticIsotropic", 1, 30000.0, 0.2)
    ops.element("LadrunoBrick", 100, 11, 12, 13, 14, 15, 16, 17, 18, 1)
    ops.node(21, 25.0, 50.0, 50.0); ops.node(22, 75.0, 50.0, 50.0); ops.node(23, 150.0, 50.0, 50.0)
    for n in (21, 22, 23):
        ops.fix(n, 0, 1, 1)
    if steel:
        ops.uniaxialMaterial("Steel01", 3, FY, ES, 0.01)
    else:                       # elastic bar (ladrunoSnapshot saves ladruño objects only)
        ops.uniaxialMaterial("Elastic", 3, ES)
    ops.element("Truss", 41, 21, 22, A, 3)
    ops.element("Truss", 42, 22, 23, A, 3)
    ops.uniaxialMaterial("LadrunoBondSlip", 2, 15.0, 1.0, 2.0, 6.0, 6.0, 0.4, *(["-cyclic"] if cyclic else []))
    scale = math.pi * D * 150.0
    for tag, node, xi, nb in ((31, 21, -0.5, [22]), (32, 22, 0.5, [21, 23])):
        extra = ["-yieldPen", eps_y, EPS_SU, "-barNodes", *nb] if yp else []
        ops.element("LadrunoEmbeddedRebar", tag, node, "-host", 100, "-xi", xi, 0.0, 0.0,
                    "-dir", 1.0, 0.0, 0.0, "-bond", 2, "-bondScale", scale, "-kt", 1.0e6, *extra)
    ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("UmfPack")
    ops.test("NormDispIncr", 1e-9, 50, 0); ops.algorithm("Newton")


def pull(path):
    ops.timeSeries("Path", 1, "-dt", 1.0, "-values", 0.0, *path)
    ops.pattern("Plain", 1, 1)
    ops.sp(23, 1, 1.0)
    ops.integrator("LoadControl", 1.0); ops.analysis("Static")
    out = []
    for _ in path:
        assert ops.analyze(1) == 0
        out.append({"slip": [ops.eleResponse(e, "slip")[0] for e in (31, 32)],
                    "tau": [ops.eleResponse(e, "bondStress")[0] for e in (31, 32)],
                    "yp": [list(ops.eleResponse(e, "yieldPenetration")) for e in (31, 32)]})
    return out


def ramp(top, n):
    return [top * (i + 1) / n for i in range(n)]


def test_below_yield_the_option_changes_nothing():
    path = ramp(0.04, 10)                     # bar stays elastic
    build(False); a = pull(path)
    build(True); b = pull(path)
    assert max(r["yp"][1][1] for r in b) < EPS_Y
    assert [r["slip"] for r in a] == [r["slip"] for r in b]
    assert [r["tau"] for r in a] == [r["tau"] for r in b]
    assert all(r["yp"][1][2] == 1.0 for r in b)


def test_omega_follows_mc2010_and_is_irreversible():
    path = ramp(2.0, 40) + [2.0 - 0.1 * (i + 1) for i in range(10)]   # pull, then unload
    build(True)
    out = pull(path)
    last_max = 0.0
    for r in out:
        for strain, emax, om in r["yp"]:
            assert om == pytest.approx(omega(emax), rel=1e-12, abs=1e-15)
        emax = r["yp"][1][1]
        assert emax >= last_max               # the max bar strain never decreases
        last_max = emax
    assert last_max > 5 * EPS_Y               # the bar did yield
    assert out[-1]["yp"][1][0] < last_max     # unloaded, but Omega_y stays reduced
    assert out[-1]["yp"][1][2] == pytest.approx(omega(last_max))
    assert out[-1]["yp"][1][2] < 0.6


def test_yielded_bar_slips_more():
    path = ramp(2.0, 40)
    build(False); a = pull(path)
    build(True); b = pull(path)
    s_a, s_b = abs(a[-1]["slip"][1]), abs(b[-1]["slip"][1])
    assert s_b > 1.5 * s_a, (s_a, s_b)


def pull_checked(path, tol=1e-9):
    """pull with a force test; per step: iterations, |residual| re-evaluated after the commit, slip, Omega_y"""
    ops.test("NormUnbalance", tol, 50, 0)
    ops.timeSeries("Path", 1, "-dt", 1.0, "-values", 0.0, *path, path[-1])   # (the series is 0 at its end time)
    ops.pattern("Plain", 1, 1)
    ops.sp(23, 1, 1.0)
    ops.integrator("LoadControl", 1.0); ops.analysis("Static")
    out = []
    for _ in path:
        assert ops.analyze(1) == 0
        it = ops.testIter()
        ops.reactions()             # element forces at the committed state (Omega_y as committed)
        r = [ops.nodeReaction(n, 1) for n in (21, 22)]
        r += [f for n in (12, 13, 16, 17) for f in ops.nodeReaction(n)]
        out.append({"iters": it, "res": math.sqrt(sum(f * f for f in r)),
                    "slip": ops.eleResponse(32, "slip")[0], "yp": list(ops.eleResponse(32, "yieldPenetration"))})
    return out


def test_converged_state_is_in_equilibrium_with_committed_omega():
    # Omega_y used to be updated in commitState only: each commit then dropped the bond force at an unchanged
    # slip and left an out-of-balance force no step size could remove (RW2 storey sb1220yp, step 539)
    build(True, cyclic=False)                 # no bond damage: Omega_y is the only history variable here
    out = pull_checked(ramp(2.0, 40))
    assert out[-1]["yp"][2] < 0.6             # the bar yielded well past eps_y
    fmax = A * FY
    assert max(r["res"] for r in out) < 1e-6 * fmax, max(r["res"] for r in out)


def test_omega_does_not_depend_on_the_step_size():
    build(True, cyclic=False); a = pull_checked(ramp(2.0, 10))
    build(True, cyclic=False); b = pull_checked(ramp(2.0, 80))
    assert a[-1]["yp"][2] == pytest.approx(b[-1]["yp"][2], rel=1e-3)
    assert a[-1]["slip"] == pytest.approx(b[-1]["slip"], rel=1e-3)


def test_newton_converges_with_the_omega_tangent():
    build(True, cyclic=False)
    out = pull_checked(ramp(2.0, 20), tol=1e-8)
    assert max(r["iters"] for r in out) <= 6, [r["iters"] for r in out]


SCRIPT = r'''
import json, math, sys
sys.path.insert(0, sys.argv[1])
import test_ladrunoEmbeddedRebar_yieldpen as T
import opensees as ops
T.build(True, steel=False, eps_y=2.0e-4)   # the elastic bar passes eps_y
path = T.ramp(1.0, 20) + [1.0 - 0.05 * (i + 1) for i in range(20)] + T.ramp(1.5, 20)
ops.timeSeries("Path", 1, "-dt", 1.0, "-values", 0.0, *path)
ops.pattern("Plain", 1, 1); ops.sp(23, 1, 1.0)
ops.integrator("LoadControl", 1.0); ops.analysis("Static")
def probe():
    v = []
    for n in ops.getNodeTags(): v += list(ops.nodeDisp(n))
    for e in (31, 32): v += list(ops.eleResponse(e, "yieldPenetration")) + [ops.eleResponse(e, "bondStress")[0]]
    return [x.hex() for x in v]
for i in range(15): assert ops.analyze(1) == 0
res = {"save": ops.ladrunoSnapshot("save")}
A = []
for i in range(30): assert ops.analyze(1) == 0; A.append(probe())
res["restore"] = ops.ladrunoSnapshot("restore")
B = []
for i in range(30): assert ops.analyze(1) == 0; B.append(probe())
res["same"] = A == B
res["omega"] = min(float.fromhex(r[-2]) for r in A)
print("RESULT" + json.dumps(res))
'''


def test_snapshot_restore_is_bitwise():
    here = os.path.dirname(os.path.abspath(__file__))
    proc = subprocess.run([sys.executable, "-c", SCRIPT, here], capture_output=True, text=True, timeout=600)
    assert proc.returncode == 0, proc.stdout[-2000:] + proc.stderr[-3000:]
    r = json.loads([l for l in proc.stdout.splitlines() if l.startswith("RESULT")][-1][6:])
    # brick + one bond law per tie + each tie (its own yield-penetration state)
    assert r["save"] == 1 + 2 + 2 and r["restore"] == 1 + 2 + 2
    assert r["omega"] < 0.95, "the bar strain should pass eps_y (test not exercising -yieldPen)"
    assert r["same"]


TCL = r'''
model basic -ndm 3 -ndf 3
foreach {n x y z} {11 0 0 0 12 100 0 0 13 100 100 0 14 0 100 0 15 0 0 100 16 100 0 100 17 100 100 100 18 0 100 100} { node $n $x $y $z }
nDMaterial ElasticIsotropic 1 30000.0 0.2
element LadrunoBrick 100 11 12 13 14 15 16 17 18 1
node 21 25 50 50; node 22 75 50 50; node 23 150 50 50
uniaxialMaterial LadrunoBondSlip 2 15.0 1.0 2.0 6.0 6.0 0.4
element LadrunoEmbeddedRebar 31 21 -host 100 -xi -0.5 0 0 -dir 1 0 0 -bond 2 -yieldPen 0.00217 0.12 -barNodes 22 -bondScale 4490.0
element LadrunoEmbeddedRebar 32 22 -host 100 -xi 0.5 0 0 -dir 1 0 0 -bond 2 -yieldPen 0.00217 0.12 -barNodes 21 23 -kt 1.0e6
puts "NODES31 [eleNodes 31]"
puts "NODES32 [eleNodes 32]"
if {[catch {element LadrunoEmbeddedRebar 33 22 -host 100 -xi 0.5 0 0 -dir 1 0 0 -perfect 1.0 -yieldPen 0.00217 0.12 -barNodes 21}]} { puts "REJECT_PERFECT" }
if {[catch {element LadrunoEmbeddedRebar 34 22 -host 100 -xi 0.5 0 0 -dir 1 0 0 -bond 2 -yieldPen 0.00217 0.12}]} { puts "REJECT_NO_NODES" }
'''


def test_tcl_parser(tmp_path):
    exe = os.environ.get("OPENSEES_TCL") or os.environ.get("OPENSEES_EXE")
    if not exe or not os.path.exists(exe):
        pytest.skip("no Tcl OpenSees (set OPENSEES_TCL)")
    f = tmp_path / "p.tcl"
    f.write_text(TCL)
    proc = subprocess.run([exe, str(f)], capture_output=True, text=True, timeout=120)
    out = proc.stdout + proc.stderr
    assert "NODES31 21 11 12 13 14 15 16 17 18 22" in out, out[-2000:]
    assert "NODES32 22 11 12 13 14 15 16 17 18 21 23" in out, out[-2000:]
    assert "REJECT_PERFECT" in out and "REJECT_NO_NODES" in out
