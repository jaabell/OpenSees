"""WP-269 (D-COROT) / WP-276 -- Newton iterations and convergence RATE of the
corot tangents (``v2``, ``lever`` = v2 + the rotational lever (WP-276),
``consistent`` (WP-269)), on -geom corot decks; a byte-exact digest of one
tangent's paths; and the issue #1186 forced-iteration probe.

TANGENTS (--tangent / --pair names)
    default     no -corotTangent flag: the ELEMENT's default (WP-276 option B):
                v2 on LadrunoBrick and BezierTet10, lever on LadrunoUP
    v2          -corotTangent v2 (the pre-WP-276 tangent, bit for bit)
    legacy      -corotTangent legacy (an alias of v2)
    lever       -corotTangent lever (v2 + Gamma^T W Gamma)
    consistent  -corotTangent consistent (WP-269, the exact tangent)

WHAT IT RUNS
    brick_elastic   a 1 x 1 x 6 column of LadrunoBrick (std, -geom corot), base
                    fixed, driven by DisplacementControl of the tip x-displacement
                    to --tip (default 4.0, i.e. 2/3 of the length: large rotation),
                    ElasticIsotropic E = 200, nu = 0.3.
    brick_plastic   the same with J2Plasticity (sigY = --sigy, H = --hiso).
    tet10_elastic   a 1 x 1 x 4 column of BezierTet10 (6 tets per cube cell), the
                    same drive to --tip * 4/6.
    up_bending      a 1 x 1 x 6 LadrunoUP column (-geom corot, -stab off), base
                    fixed, top drained, lateral tip load 400 (linear series),
                    Newmark(0.6, 0.6) (gamma = beta: matched c2), dt = 0.05,
                    6 steps: a u-p case WITH rotation (the review's p3_up.py).
    up_column_battery / up_column_matched
                    the issue #1186 deck: tests/_testbed/up_hypo_consolidation_newton.py's
                    oedometric column with -geom corot and no -kozenyCarman, q/E = 0.2,
                    dt = 0.2, 40 steps, under Newmark(0.6, 0.3025) (the battery) and
                    Newmark(0.6, 0.6).

    The solid cases converge on NormUnbalance --tol (default 1e-8: the default
    tangent's residual stagnates near 1e-9 on these columns, so a tighter
    tolerance makes it fail on round-off, not on its tangent).

    Each case runs twice, the two tangents of --pair (default
    "default,consistent"; "v2,lever" compares the two non-consistent tangents).
    Per case the harness prints, in this order:
      1. the per-step iteration counts of both runs, and which run FAILED at which
         step, if any;
      2. THE CURVES FIRST (the WP-263 lesson): the per-step trajectory (load factor
         and tip / settlement values) of the two runs on their COMMON converged
         prefix, compared to --curve-tol relative (default 1e-6). With fewer than
         --min-common common steps (default 5) it prints TOO FEW COMMON STEPS and
         makes no claim; when the curves differ it prints CURVES DIFFER and the
         step, and makes no claim;
      3. only when the curves agree: the iterations summed over the common prefix.
         The ratio of iterations and the wall times are printed ONLY when both
         runs converged every step (a failed run's iteration and time totals are
         not like-for-like);
      4. the RATE (the plan's gate is quadratic convergence on the corot
         battery): per step the asymptotic observed order
         p = ln(r_{k+1}/r_k) / ln(r_k/r_{k-1}) on the LAST residual triple with
         r_{k-1}, r_k > 10 * tol and r_{k+1} >= 100 x the run's round-off floor
         (a triple ending on the floor measures the floor), and its median over
         steps: "quadratic" when p >= 1.6, else "linear", with the median
         contraction r_{k+1}/r_k. A run that reaches its floor too fast to leave
         such a triple is reported as faster than measurable. The last step's
         residual sequence is printed for both runs (RESID).

#1186 PROBE (--probe1186)
    After step 1 of up_column (Newmark 0.6, 0.6), step 2 is run with the test
    forced to keep iterating (NormUnbalance 1e-30, --probe-iters iterations) and
    prints the residual norms (ops.testNorm()) and the per-iteration ratio, for
    default (lever on the UP), v2 and consistent. The issue's symptom is a ratio
    of 1.5-1.7 once the residual reaches round-off; a consistent tangent should
    stagnate at round-off. v2 (the pre-WP-276 UP default): steady phase x1.506
    per iteration (d63dab7b1); the harness prints the endpoint-to-endpoint growth
    from the smallest residual to the largest after it (x1.46 on d63dab7b1,
    x1.449 on ae06bb6c0, up to 6.8e2). lever and consistent: NO GROWTH
    (ae06bb6c0: lever stays in 2.6e-12 ... 1.5e-11).
    Default --probe-iters 100: a 30-iteration window is noisy.

DIGEST MODE (--digest [--tangent NAME])
    Prints ONLY the physics of the --tangent tangent (default: the default) for
    every case, one value per line as float.hex() plus the iteration counts. The
    format is unchanged since WP-269. Identity checks for WP-276 (option B), AS
    BYTES, against `--digest` on a pre-WP-276 build (the reference, after
    WP-275's deck rows: sha256 AC29490F..., 406 lines, build 87a50e2db):
      `--digest --tangent v2` on the WP-276 build: EVERY case identical;
      `--digest` (the default) on the WP-276 build: the brick_* and tet10_*
      cases identical (Brick / Tet10 default = v2); the up_* cases differ (the UP
      default is lever). Build stamps go to stderr.

USAGE (the orchestrator, after building; from tests/)
    py -3.12 -S _testbed/corot_consistent_newton.py
    py -3.12 -S _testbed/corot_consistent_newton.py --probe1186 --probe-iters 100
    py -3.12 -S _testbed/corot_consistent_newton.py --pair v2,lever
    py -3.12 -S _testbed/corot_consistent_newton.py --digest --tangent v2 > wp276.v2.digest.txt
    py -3.12 -S _testbed/corot_consistent_newton.py --digest --dist <pre-WP dist/bin> > pre.digest.txt
    fc /b wp276.v2.digest.txt pre.digest.txt

    (--digest with the default --tangent never passes -corotTangent, so it runs on
    a pre-WP-269 engine too.)

    exit 0: every case ran (failed steps are results); exit 2: no engine.
"""
import argparse
import math
import os
import sys
import time
from pathlib import Path

_HERE = Path(__file__).resolve()
_TESTS = _HERE.parents[1]
_ROOT = _HERE.parents[2]

os.environ.setdefault("LADRUNO_OPENSEES_QUIET", "1")


def _bind(dist):
    dist = Path(dist)
    if not ((dist / "opensees.pyd").is_file() or (dist / "opensees.so").is_file()):
        sys.stderr.write("corot_consistent_newton: FATAL - no engine at %s\n" % dist)
        raise SystemExit(2)
    if str(_TESTS) not in sys.path:
        sys.path.insert(0, str(_TESTS))
    from _engine import bind_worktree_engine
    return bind_worktree_engine(str(dist))


CONS = ["-corotTangent", "consistent"]
# WP-276: every corot tangent by name (the --tangent / --pair vocabulary)
TANGENTS = {
    "default": [],
    "v2": ["-corotTangent", "v2"],
    "legacy": ["-corotTangent", "legacy"],
    "lever": ["-corotTangent", "lever"],
    "consistent": CONS,
}


# --------------------------------------------------------------------------
# solid columns
# --------------------------------------------------------------------------
def _material(ops, kind, a):
    E, nu = 200.0, 0.3
    if kind == "elastic":
        ops.nDMaterial("ElasticIsotropic", 1, E, nu)
    else:
        K = E / (3.0 * (1.0 - 2.0 * nu))
        G = E / (2.0 * (1.0 + nu))
        ops.nDMaterial("J2Plasticity", 1, K, G, a.sigy, a.sigy, 0.0, a.hiso)


def _grid_nodes(ops, nz, lz):
    tags, t = {}, 1
    for k in range(nz + 1):
        for (x, y) in ((0, 0), (1, 0), (1, 1), (0, 1)):
            ops.node(t, float(x), float(y), lz * k / nz)
            tags[(k, (x, y))] = t
            t += 1
    return tags


def _brick_column(ops, kind, extra, a):
    nz = 6
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    tags = _grid_nodes(ops, nz, float(nz))
    _material(ops, kind, a)
    for k in range(nz):
        c = [tags[(k, (0, 0))], tags[(k, (1, 0))], tags[(k, (1, 1))], tags[(k, (0, 1))],
             tags[(k + 1, (0, 0))], tags[(k + 1, (1, 0))], tags[(k + 1, (1, 1))], tags[(k + 1, (0, 1))]]
        ops.element("LadrunoBrick", k + 1, *c, 1, "-geom", "corot", *extra)
    return tags, nz, a.tip


def _tet10_column(ops, kind, extra, a):
    """1 x 1 x nz cube cells, 6 Bezier tets each (straight edges: control point =
    edge midpoint, shared through a midpoint registry)."""
    nz = 4
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    tags = _grid_nodes(ops, nz, float(nz))
    _material(ops, kind, a)
    xyz = {}
    for (k, (x, y)), t in tags.items():
        xyz[t] = (float(x), float(y), float(k))
    nxt = [max(tags.values()) + 1]
    mids = {}

    def mid(i, j):
        key = (min(i, j), max(i, j))
        if key not in mids:
            p = tuple(0.5 * (xyz[i][d] + xyz[j][d]) for d in range(3))
            ops.node(nxt[0], *p)
            xyz[nxt[0]] = p
            mids[key] = nxt[0]
            nxt[0] += 1
        return mids[key]

    def vol(v):
        a0, a1, a2, a3 = (xyz[t] for t in v)
        u = [a1[d] - a0[d] for d in range(3)]
        w = [a2[d] - a0[d] for d in range(3)]
        z = [a3[d] - a0[d] for d in range(3)]
        return (u[0] * (w[1] * z[2] - w[2] * z[1]) - u[1] * (w[0] * z[2] - w[2] * z[0])
                + u[2] * (w[0] * z[1] - w[1] * z[0]))

    e = 1
    for k in range(nz):
        c = [tags[(k, (0, 0))], tags[(k, (1, 0))], tags[(k, (1, 1))], tags[(k, (0, 1))],
             tags[(k + 1, (0, 0))], tags[(k + 1, (1, 0))], tags[(k + 1, (1, 1))], tags[(k + 1, (0, 1))]]
        # the 6-tet Kuhn split of a cube along the 0-6 diagonal
        for (p, q, r) in ((1, 2, 6), (2, 3, 6), (3, 7, 6), (7, 4, 6), (4, 5, 6), (5, 1, 6)):
            v = [c[0], c[p], c[q], c[r]]
            if vol(v) < 0.0:
                v[2], v[3] = v[3], v[2]
            edges = [(0, 1), (1, 2), (0, 2), (0, 3), (2, 3), (1, 3)]   # BezierTet10 order
            m = [mid(v[i], v[j]) for (i, j) in edges]
            ops.element("BezierTet10", e, *v, *m, 1, "-geom", "corot", *extra)
            e += 1
    return tags, nz, a.tip * nz / 6.0


def _solid_run(ops, builder, kind, extra, a):
    tags, nz, tip = builder(ops, kind, extra, a)
    for xy in ((0, 0), (1, 0), (1, 1), (0, 1)):
        ops.fix(tags[(0, xy)], 1, 1, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for xy in ((0, 0), (1, 0), (1, 1), (0, 1)):
        ops.load(tags[(nz, xy)], 0.25, 0.0, 0.0)
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormUnbalance", a.tol, a.maxit, 0)
    ops.algorithm("Newton")
    ctrl = tags[(nz, (0, 0))]
    ops.integrator("DisplacementControl", ctrl, 1, tip / a.nsteps)
    ops.analysis("Static")
    its, traj, norms, failed = [], [], [], 0
    t0 = time.perf_counter()
    for step in range(1, a.nsteps + 1):
        rc = ops.analyze(1)
        its.append(ops.testIter() if rc == 0 else -ops.testIter())
        if rc != 0:
            failed = step
            break
        norms.append(list(ops.testNorm())[:ops.testIter()])
        traj.append(ops.getLoadFactor(1))
        traj.append(ops.nodeDisp(ctrl, 3))
    return its, traj, failed, time.perf_counter() - t0, norms


# --------------------------------------------------------------------------
# the #1186 column (up_hypo_consolidation_newton.py with -geom corot)
# --------------------------------------------------------------------------
E_UP, NU_UP, RHO_SAT, KF, PORO, PERM = 1.0e4, 0.3, 2.0, 2.2e6, 0.4, 1.0e-4


def _up_build(ops, extra, qfrac, nz=8, lz=4.0):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 4)
    tags = _grid_nodes(ops, nz, lz)
    ops.nDMaterial("ElasticIsotropic", 1, E_UP, NU_UP, RHO_SAT)
    for k in range(nz):
        c = [tags[(k, (0, 0))], tags[(k, (1, 0))], tags[(k, (1, 1))], tags[(k, (0, 1))],
             tags[(k + 1, (0, 0))], tags[(k + 1, (1, 0))], tags[(k + 1, (1, 1))], tags[(k + 1, (0, 1))]]
        ops.element("LadrunoUP", k + 1, *c, 1, "-Kf", KF, "-poro", PORO, "-rhoF", 1.0,
                    "-perm", PERM, PERM, PERM, "-geom", "corot", *extra)
    for (k, xy), t in tags.items():
        ops.fix(t, 1, 1, 1 if k == 0 else 0, 1 if k == nz else 0)
    q = qfrac * E_UP
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    for xy in ((0, 0), (1, 0), (1, 1), (0, 1)):
        ops.load(tags[(nz, xy)], 0.0, 0.0, -q / 4.0, 0.0)
    return tags, nz


def _up_run(ops, extra, gamma, beta, a):
    tags, nz = _up_build(ops, extra, a.qfrac)
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormUnbalance", 1.0e-8, 100, 0)
    ops.algorithm("Newton")
    ops.integrator("Newmark", gamma, beta)
    ops.analysis("Transient")
    its, traj, norms, failed = [], [], [], 0
    t0 = time.perf_counter()
    for step in range(1, 41):
        rc = ops.analyze(1, 0.2)
        its.append(ops.testIter() if rc == 0 else -ops.testIter())
        if rc != 0:
            failed = step
            break
        norms.append(list(ops.testNorm())[:ops.testIter()])
        traj.append(ops.nodeDisp(tags[(nz, (0, 0))], 3))
        traj.append(ops.nodeDisp(tags[(0, (0, 0))], 4))
    return its, traj, failed, time.perf_counter() - t0, norms


def _up_bending_run(ops, extra, a, nz=6, nsteps=6, dt=0.05, P=400.0):
    """The review's p3_up.py column: u-p with rotation, matched c2."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 4)
    tags = _grid_nodes(ops, nz, float(nz))
    ops.nDMaterial("ElasticIsotropic", 1, E_UP, NU_UP, RHO_SAT)
    for k in range(nz):
        c = [tags[(k, (0, 0))], tags[(k, (1, 0))], tags[(k, (1, 1))], tags[(k, (0, 1))],
             tags[(k + 1, (0, 0))], tags[(k + 1, (1, 0))], tags[(k + 1, (1, 1))], tags[(k + 1, (0, 1))]]
        ops.element("LadrunoUP", k + 1, *c, 1, "-Kf", KF, "-poro", PORO, "-rhoF", 1.0,
                    "-perm", PERM, PERM, PERM, "-stab", "off", "-geom", "corot", *extra)
    for (k, xy), t in tags.items():
        b = 1 if k == 0 else 0
        ops.fix(t, b, b, b, 1 if k == nz else 0)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for xy in ((0, 0), (1, 0), (1, 1), (0, 1)):
        ops.load(tags[(nz, xy)], P / 4.0, 0.0, 0.0, 0.0)
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormUnbalance", 1.0e-9, 40, 0)
    ops.algorithm("Newton")
    ops.integrator("Newmark", 0.6, 0.6)
    ops.analysis("Transient")
    its, traj, norms, failed = [], [], [], 0
    t0 = time.perf_counter()
    for step in range(1, nsteps + 1):
        rc = ops.analyze(1, dt)
        its.append(ops.testIter() if rc == 0 else -ops.testIter())
        if rc != 0:
            failed = step
            break
        norms.append(list(ops.testNorm())[:ops.testIter()])
        traj.append(ops.nodeDisp(tags[(nz, (0, 0))], 1))
        traj.append(ops.nodeDisp(tags[(nz, (0, 0))], 3))
    return its, traj, failed, time.perf_counter() - t0, norms


def _probe(ops, extra, a):
    tags, nz = _up_build(ops, extra, 0.2)
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormUnbalance", 1.0e-8, 100, 0)
    ops.algorithm("Newton")
    ops.integrator("Newmark", 0.6, 0.6)
    ops.analysis("Transient")
    if ops.analyze(1, 0.2) != 0:
        return None
    ops.test("NormUnbalance", 1.0e-30, a.probe_iters, 0)
    ops.analyze(1, 0.2)
    return list(ops.testNorm())


# --------------------------------------------------------------------------
def _cases(a):
    return [
        ("brick_elastic", "solid", _brick_column, "elastic", 1e-8),
        ("brick_plastic", "solid", _brick_column, "plastic", 1e-8),
        ("tet10_elastic", "solid", _tet10_column, "elastic", 1e-8),
        ("up_bending", "upbend", None, None, 1e-9),
        ("up_column_battery", "up", (0.6, 0.3025), None, 1e-8),
        ("up_column_matched", "up", (0.6, 0.6), None, 1e-8),
    ]


def _run(ops, case, extra, a):
    name, kind, b, mat, _ = case
    if kind == "solid":
        return _solid_run(ops, b, mat, extra, a)
    if kind == "upbend":
        return _up_bending_run(ops, extra, a)
    return _up_run(ops, extra, b[0], b[1], a)


def _compare(t0, t1, tol):
    n = min(len(t0), len(t1))
    for i in range(n):
        sc = max(abs(t0[i]), abs(t1[i]), 1e-12)
        if abs(t0[i] - t1[i]) > tol * sc:
            return i // 2 + 1, abs(t0[i] - t1[i]) / sc
    return 0, 0.0


def _rate(norms, tol):
    """Median over steps of the ASYMPTOTIC observed order: per converged step, the
    last residual triple (r_{k-1}, r_k, r_{k+1}) with r_{k-1}, r_k > 10 * tol and
    r_{k+1} >= 100 * floor (floor = the run's smallest residual, its round-off
    level: a triple ending ON the floor measures the floor, not the tangent),
    p = ln(r_{k+1}/r_k) / ln(r_k/r_{k-1}); and the median contraction r_{k+1}/r_k.
    Returns (None, (max iterations, floor)) when no step has such a triple."""
    allr = [x for n in norms for x in n if x > 0.0]
    floor = min(allr) if allr else 0.0
    ps, cs = [], []
    for n in norms:
        last = None
        for k in range(1, len(n) - 1):
            if n[k - 1] > 10 * tol and n[k] > 10 * tol and n[k + 1] >= 100.0 * floor:
                a1, a2 = n[k] / n[k - 1], n[k + 1] / n[k]
                if 0.0 < a1 < 1.0:
                    last = (math.log(a2) / math.log(a1), a2)
        if last is not None:
            ps.append(last[0])
            cs.append(last[1])
    if not ps:
        return None, (max((len(n) for n in norms), default=0), floor)
    ps.sort(); cs.sort()
    return ps[len(ps) // 2], cs[len(cs) // 2]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--dist", default=str(_ROOT / "dist" / "bin"))
    ap.add_argument("--nsteps", type=int, default=40)
    ap.add_argument("--tip", type=float, default=4.0)
    ap.add_argument("--sigy", type=float, default=3.0)
    ap.add_argument("--hiso", type=float, default=10.0)
    ap.add_argument("--tol", type=float, default=1.0e-8)
    ap.add_argument("--maxit", type=int, default=100)
    ap.add_argument("--qfrac", type=float, default=0.2)
    ap.add_argument("--curve-tol", type=float, default=1.0e-6)
    ap.add_argument("--min-common", type=int, default=5,
                    help="minimum common converged steps before any curve/iteration claim")
    ap.add_argument("--only", default="", help="comma list of case names")
    ap.add_argument("--digest", action="store_true")
    ap.add_argument("--probe1186", action="store_true")
    ap.add_argument("--probe-iters", type=int, default=100)
    ap.add_argument("--tangent", default="default", choices=sorted(TANGENTS),
                    help="the tangent --digest runs (WP-276)")
    ap.add_argument("--pair", default="default,consistent",
                    help="the two tangents the comparison runs, e.g. v2,lever (WP-276)")
    a = ap.parse_args(argv)
    pair = a.pair.split(",")
    if len(pair) != 2 or any(t not in TANGENTS for t in pair):
        ap.error("--pair wants two of %s" % ",".join(sorted(TANGENTS)))

    ops = _bind(a.dist)
    build = str(ops.ladrunoBuild()) if hasattr(ops, "ladrunoBuild") else "unknown"
    cases = _cases(a)
    if a.only:
        keep = set(a.only.split(","))
        cases = [c for c in cases if c[0] in keep]

    if a.digest:
        sys.stderr.write("ladrunoBuild %s  engine %s\n" % (build, a.dist))
        for case in cases:
            its, traj, failed, _, _ = _run(ops, case, TANGENTS[a.tangent], a)
            print("case %s" % case[0])
            print("iters %s" % " ".join(str(i) for i in its))
            for v in traj:
                print(float(v).hex())
            print("failed %d" % failed)
        return 0

    print("ladrunoBuild %s" % build)
    print("engine %s" % a.dist)
    if not a.probe1186:
        print("pair %s vs %s" % (pair[0], pair[1]))

    if a.probe1186:
        for label in ("default", "v2", "consistent"):
            norms = _probe(ops, TANGENTS[label], a)
            if norms is None:
                print("PROBE %s: step 1 failed" % label)
                continue
            # the growth phase: from the smallest residual to the largest one AFTER it
            imin = min(range(len(norms)), key=lambda i: norms[i])
            imax = max(range(imin, len(norms)), key=lambda i: norms[i])
            print("PROBE %s: norms %s" % (label, " ".join("%.2e" % x for x in norms)))
            if imax > imin and norms[imax] > 1e3 * norms[imin]:
                g = (norms[imax] / norms[imin]) ** (1.0 / (imax - imin))
                print("PROBE %s: GROWS x%.3f per iteration from %.2e (iteration %d) to %.2e (iteration %d)"
                      % (label, g, norms[imin], imin + 1, norms[imax], imax + 1))
            else:
                print("PROBE %s: NO GROWTH: stays in [%.2e, %.2e] over %d iterations (round-off)"
                      % (label, min(norms), max(norms), len(norms)))
        return 0

    for case in cases:
        tol = case[4] if case[1] == "upbend" or case[1] == "up" else a.tol
        r0 = _run(ops, case, TANGENTS[pair[0]], a)
        r1 = _run(ops, case, TANGENTS[pair[1]], a)
        (i0, t0, f0, w0, n0), (i1, t1, f1, w1, n1) = r0, r1
        A, B = pair
        print("CASE %s" % case[0])
        print("  %-10s iters/step %s  %s" % (A, " ".join(str(i) for i in i0),
                                             "FAILED at step %d" % f0 if f0 else "all steps converged"))
        print("  %-10s iters/step %s  %s" % (B, " ".join(str(i) for i in i1),
                                             "FAILED at step %d" % f1 if f1 else "all steps converged"))
        common = min(len(t0), len(t1)) // 2
        if common < a.min_common:
            print("  TOO FEW COMMON STEPS (%d < %d): no curve or iteration claim" % (common, a.min_common))
        else:
            step, rel = _compare(t0, t1, a.curve_tol)
            if step:
                print("  CURVES DIFFER at step %d (rel %.2e > %.0e): no iteration claim" % (step, rel, a.curve_tol))
            else:
                print("  CURVES AGREE on the %d-step common converged prefix (rel <= %.0e)" % (common, a.curve_tol))
                s0 = sum(abs(i) for i in i0[:common])
                s1 = sum(abs(i) for i in i1[:common])
                if f0 or f1:
                    print("  iterations over the common prefix: %s %d  %s %d "
                          "(no ratio and no wall time: %s failed)"
                          % (A, s0, B, s1, "both" if (f0 and f1) else (A if f0 else B)))
                else:
                    print("  total iterations %s %d  %s %d  (x%.2f)" % (A, s0, B, s1, s0 / max(s1, 1)))
                    print("  wall %s %.3f s  %s %.3f s  (x%.2f)" % (A, w0, B, w1, w0 / max(w1, 1e-9)))
        for lab, nn in ((A, n0), (B, n1)):
            p, c = _rate(nn, tol)
            if p is None:
                print("  RATE %-10s reaches its round-off floor (%.1e) within %d iterations every step: "
                      "faster than measurable" % (lab, c[1], c[0]))
            else:
                print("  RATE %-10s order p = %.2f (%s), median contraction %.2e"
                      % (lab, p, "quadratic" if p >= 1.6 else "linear", c))
            if nn:
                print("  RESID %-10s last step: %s" % (lab, " ".join("%.1e" % x for x in nn[-1][:16])))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
