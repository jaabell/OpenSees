"""LadrunoBondSlip -cyclic / -implex and the bond snapshot (J.A. Abell, ladruño).

Material level (testUniaxialMaterial; each setStrain commits):
- -cyclic under reversals up to +-2 mm: bounded by tau_max, pinched (the bond
  stress near zero slip is the friction level, well below the peak), degrading
  (a repeated cycle peaks lower), mirror-symmetric, dissipative.
- -implex inside the hardening range is the default model bit for bit; in
  softening it never reports a negative tangent and approaches the implicit
  path as the step shrinks.
Domain level (child interpreter: snapshot slots are process-wide): a bar
anchored in a LadrunoBrick by two LadrunoEmbeddedRebar ties with the bond law,
pulled and pushed cyclically at its free end.
- ladrunoSnapshot restore repeats the run bit for bit (-cyclic -implex, with
  penalty and with -enforce al), and the object count is the expected one.
- the tie reports the bond law's damage / peakSlip / bondDissipation.

Units N, mm. Bond law: MC2010 confined, good bond: tau_max = 15, s1 = 1,
s2 = 2, s3 = 6, tau_f = 0.4 tau_max, alpha = 0.4.
"""
import json
import math
import subprocess
import sys

import pytest

ops = pytest.importorskip("opensees")

TAU_MAX, S1, S2, S3, TAU_F, ALPHA = 15.0, 1.0, 2.0, 6.0, 6.0, 0.4
BASE = [TAU_MAX, S1, S2, S3, TAU_F, ALPHA]


def drive(flags, path):
    ops.wipe()
    ops.uniaxialMaterial("LadrunoBondSlip", 1, *BASE, *flags)
    ops.testUniaxialMaterial(1)
    out = []
    for s in path:
        ops.setStrain(float(s))
        out.append((ops.getStress(), ops.getTangent()))
    return out


def ramp(targets, ds):
    path, cur = [], 0.0
    for t in targets:
        n = max(1, int(round(abs(t - cur) / ds)))
        path += [cur + (t - cur) * i / n for i in range(1, n + 1)]
        cur = t
    return path


CYCLES = [0.3, -0.3, 0.6, -0.6, 1.2, -1.2, 2.0, -2.0, 2.0, -2.0]


def test_cyclic_loop_is_bounded_pinched_and_degrading():
    path = ramp(CYCLES, 0.02)
    out = drive(["-cyclic"], path)
    tau = [t for t, _ in out]
    assert max(abs(t) for t in tau) <= TAU_MAX * (1 + 1e-12)
    # pinching: crossing zero slip after the 1.2 mm cycles, the bond stress is
    # the friction level (<= tau_f) and far below the peak reached
    i_after = [i for i, s in enumerate(path) if abs(s) < 1e-9 and i > 0]
    late = [abs(tau[i]) for i in i_after if max(abs(x) for x in path[:i]) >= 1.2]
    assert late and max(late) <= TAU_F + 1e-9
    assert max(late) < 0.5 * max(abs(t) for t in tau)
    # degradation: the second +2 mm peak is lower than the first
    peaks = [i for i, s in enumerate(path) if abs(s - 2.0) < 1e-12]
    assert len(peaks) == 2 and tau[peaks[1]] < tau[peaks[0]] - 0.1
    # dissipation: the loop work is positive
    W = sum(0.5 * (tau[i] + tau[i - 1]) * (path[i] - path[i - 1]) for i in range(1, len(path)))
    assert W > 0.0
    # mirror symmetry
    mirrored = drive(["-cyclic"], [-s for s in path])
    assert all(a[0] == -b[0] for a, b in zip(out, mirrored))


def test_cyclic_stress_is_continuous_at_small_slip_reversals():
    """|d tau| <= k0 |d s| (up to the damage of the last step): no jump when the
    slip changes sign after a tiny peak (Newton stalled on RW2 at step 2)."""
    k0 = TAU_MAX * 0.1 ** ALPHA / (0.1 * S1)
    for amp in (1e-3, 0.05, 0.5, 2.0):
        path = ramp([amp, -amp, amp, -2 * amp, 0.5 * amp], amp / 25)
        # -implex: only before softening; there its cap is moved between steps by
        # the extrapolation (by design), which this step-to-step check would count
        for flags in (["-cyclic"], ["-cyclic", "-implex"]) if amp < 0.5 * S2 else (["-cyclic"],):
            tau = [t for t, _ in drive(flags, path)]
            s = [0.0] + path
            tau = [0.0] + tau
            worst = max(abs(tau[i] - tau[i - 1]) / (k0 * abs(s[i] - s[i - 1]))
                        for i in range(1, len(s)))
            assert worst <= 1.0 + 0.05, (amp, flags, worst)


def test_default_model_unchanged_and_cyclic_differs():
    path = ramp(CYCLES, 0.02)
    default = drive([], path)
    # default: the friction slider sits at the peak envelope stress on reversal
    tau = [t for t, _ in default]
    i = path.index(next(s for s in path if abs(s + 1.2) < 1e-12))
    assert abs(tau[i]) == pytest.approx(TAU_MAX)   # -1.2 mm reached on the envelope plateau
    cyc = drive(["-cyclic"], path)
    assert any(abs(a[0] - b[0]) > 1.0 for a, b in zip(default, cyc))


def test_cyclic_monotonic_pull_is_the_backbone_at_any_step():
    # the damage grows only with energy dissipated off the virgin envelope: a monotonic pull with -cyclic
    # follows the MC2010 backbone (it used to be damaged by its own dissipation, step-size dependent)
    for ds in (0.5, 0.05):
        path = ramp([7.0], ds)
        ref, cyc = drive([], path), drive(["-cyclic"], path)
        assert max(abs(a[0] - b[0]) for a, b in zip(ref, cyc)) < 1e-12 * TAU_MAX
    assert max(t for t, _ in drive(["-cyclic"], ramp([7.0], 0.5))) == pytest.approx(TAU_MAX, rel=1e-12)


def test_cyclic_committed_state_is_in_equilibrium():
    # the damage is solved with the trial state: re-evaluating the committed slip gives the committed stress
    # (with the damage of the last committed step, the stress dropped at commit)
    ops.wipe()
    ops.uniaxialMaterial("LadrunoBondSlip", 1, *BASE, "-cyclic")
    ops.testUniaxialMaterial(1)
    worst = 0.0
    for s in ramp(CYCLES, 0.1):
        ops.setStrain(float(s))
        t = ops.getStress()
        ops.setTrialStrain(float(s))
        worst = max(worst, abs(ops.getStress() - t))
    assert worst < 1e-10 * TAU_MAX, worst


def test_cyclic_path_does_not_depend_on_the_step_size():
    targets = [1.0, -1.0, 2.0, -2.0, 4.0, -4.0, 1.0]
    a = drive(["-cyclic"], ramp(targets, 0.1))
    b = drive(["-cyclic"], ramp(targets, 0.01))
    assert a[-1][0] == pytest.approx(b[-1][0], rel=1e-2)


def test_cyclic_tangent_includes_the_damage_rate():
    # consistent tangent (finite differences at trial points off the committed state); -capTangent ~0 so the
    # flat-cap pivot does not mask the exact (zero) slope there
    ops.wipe()
    ops.uniaxialMaterial("LadrunoBondSlip", 1, *BASE, "-cyclic", "-capTangent", 1e-14)
    ops.testUniaxialMaterial(1)

    def at(s):
        ops.setTrialStrain(s)
        return ops.getStress(), ops.getTangent()

    worst, damaged = 0.0, 0
    for s in ramp([3.0, -3.0, 4.0], 0.25):
        for ds in (0.13, -0.07):
            t, h = s + ds, 1e-6
            fd = (at(t + h)[0] - at(t - h)[0]) / (2 * h)
            kt = at(t)[1]
            worst = max(worst, abs(fd - kt) / max(1.0, abs(fd)))
            damaged += (abs(kt) > 1e-9 and abs(kt) < 0.5)   # friction sliding while the damage grows
        ops.setStrain(float(s))
    assert worst < 1e-6, worst
    assert damaged > 0


def test_implex_in_hardening_range_is_the_default_model():
    path = ramp([0.5, -0.8, 1.5, -1.5, 1.9], 0.05)   # peaks stay below s2
    assert drive(["-implex"], path) == drive([], path)


def test_implex_softening_tangent_never_negative_and_converges():
    def path_of(ds):
        # steps alternating ds and 3 ds, so the extrapolated peak is not exact
        path, s, k = [], 0.0, 0
        while s < 5.0:
            s = min(5.0, s + (ds if k % 2 == 0 else 3 * ds))
            path.append(s)
            k += 1
        return path

    def max_error(ds):
        path = path_of(ds)
        imp = drive(["-implex"], path)
        ref = drive([], path)
        assert min(t for _, t in imp) >= 0.0
        assert min(t for _, t in ref) < 0.0          # the implicit model does soften
        return max(abs(a[0] - b[0]) for a, b in zip(imp, ref))
    e1, e2 = max_error(0.05), max_error(0.0125)
    assert 0.0 < e2 < 0.5 * e1 and e1 < 0.1 * TAU_MAX


def test_cyclic_implex_path_close_to_cyclic():
    path = ramp(CYCLES, 0.01)
    a = drive(["-cyclic"], path)
    b = drive(["-cyclic", "-implex"], path)
    assert min(t for _, t in b) >= 0.0
    assert max(abs(x[0] - y[0]) for x, y in zip(a, b)) < 0.1 * TAU_MAX


SCRIPT = r'''
import json, math, sys
import opensees as ops

flags = json.loads(sys.argv[1])
enforce = sys.argv[2]
n1, m = 60, 60

ops.wipe()
ops.model("basic", "-ndm", 3, "-ndf", 3)
L = 100.0
coords = [(0, 0, 0), (L, 0, 0), (L, L, 0), (0, L, 0), (0, 0, L), (L, 0, L), (L, L, L), (0, L, L)]
for k, c in enumerate(coords):
    ops.node(11 + k, *c)
for n in (11, 14, 15, 18):          # the x = 0 face
    ops.fix(n, 1, 1, 1)
ops.nDMaterial("ElasticIsotropic", 1, 30000.0, 0.2)
ops.element("LadrunoBrick", 100, 11, 12, 13, 14, 15, 16, 17, 18, 1)
# bar through the centre along x, free end outside the block
ops.node(21, 25.0, 50.0, 50.0); ops.node(22, 75.0, 50.0, 50.0); ops.node(23, 150.0, 50.0, 50.0)
ops.fix(23, 0, 1, 1)
ops.uniaxialMaterial("Elastic", 3, 200000.0)
ops.element("Truss", 41, 21, 22, 200.0, 3)
ops.element("Truss", 42, 22, 23, 200.0, 3)
ops.uniaxialMaterial("LadrunoBondSlip", 2, 15.0, 1.0, 2.0, 6.0, 6.0, 0.4, *flags)
scale = math.pi * 16.0 * 50.0
for tag, node, xi in ((31, 21, -0.5), (32, 22, 0.5)):
    ops.element("LadrunoEmbeddedRebar", tag, node, "-host", 100, "-xi", xi, 0.0, 0.0,
                "-dir", 1.0, 0.0, 0.0, "-bond", 2, "-bondScale", scale, "-kt", 1.0e6,
                "-enforce", enforce)

path = [0.0]
cur = 0.0
for p in [0.3, -0.3, 0.8, -0.8, 1.5, -1.5, 2.2, -2.2]:
    n = 15
    path += [cur + (p - cur) * i / n for i in range(1, n + 1)]
    cur = p
ops.timeSeries("Path", 1, "-dt", 1.0, "-values", *path)
ops.pattern("Plain", 1, 1)
ops.sp(23, 1, 1.0)
ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("UmfPack")
ops.test("NormDispIncr", 1e-9, 100, 0); ops.algorithm("Newton")
ops.integrator("LoadControl", 1.0); ops.analysis("Static")

def step():
    if ops.analyze(1) != 0:
        ops.algorithm("ModifiedNewton", "-initial")
        ok = ops.analyze(1)
        ops.algorithm("Newton")
        assert ok == 0, "step failed at time %g" % ops.getTime()

def probe():
    out = []
    for n in ops.getNodeTags():
        out += list(ops.nodeDisp(n))
    for e in (31, 32):
        out += [ops.eleResponse(e, "slip")[0], ops.eleResponse(e, "bondStress")[0]]
        out += list(ops.eleResponse(e, "lambda"))
    return [v.hex() for v in out]

res = {}
for i in range(n1):
    step()
res["save"] = ops.ladrunoSnapshot("save")
A = []
for i in range(m):
    step(); A.append(probe())
res["restore"] = ops.ladrunoSnapshot("restore")
B = []
for i in range(m):
    step(); B.append(probe())
res["same"] = A == B
res["damage"] = [ops.eleResponse(e, "damage")[0] for e in (31, 32)]
res["peakSlip"] = [list(ops.eleResponse(e, "peakSlip")) for e in (31, 32)]
res["diss"] = [ops.eleResponse(e, "bondDissipation")[0] for e in (31, 32)]
res["maxSlip"] = max(max(abs(float.fromhex(r[-10])), abs(float.fromhex(r[-5]))) for r in A)
print("RESULT" + json.dumps(res))
'''


def run(flags, enforce):
    proc = subprocess.run([sys.executable, "-c", SCRIPT, json.dumps(flags), enforce],
                          capture_output=True, text=True, timeout=600)
    assert proc.returncode == 0, proc.stdout[-2000:] + proc.stderr[-3000:]
    line = [l for l in proc.stdout.splitlines() if l.startswith("RESULT")][-1]
    return json.loads(line[len("RESULT"):])


@pytest.mark.parametrize("flags,enforce", [
    (["-cyclic"], "penalty"),
    (["-cyclic", "-implex"], "penalty"),
    (["-cyclic", "-implex"], "al"),
    ([], "penalty"),
])
def test_embedded_bond_snapshot_restore_is_bitwise(flags, enforce):
    r = run(flags, enforce)
    # the brick's own record + one bond law per tie (+ the tie itself under AL)
    expected = 1 + 2 + (2 if enforce == "al" else 0)
    assert r["save"] == expected and r["restore"] == expected
    assert r["maxSlip"] > 0.5, "the bar should slip (test not nonlinear enough)"
    assert r["same"], "restore must repeat the run bit for bit"
    if "-cyclic" in flags:
        assert all(0.0 < d < 1.0 for d in r["damage"])
        assert all(x > 0.0 for x in r["diss"])
        assert all(min(p) > 0.5 for p in r["peakSlip"])
    else:
        assert r["damage"] == [0.0, 0.0]
