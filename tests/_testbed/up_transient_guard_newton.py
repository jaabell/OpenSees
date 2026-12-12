"""WP-275 (issue #1180) -- the LadrunoUP transient guard: Newton iterations per
lane and integrator on the large-strain consolidation column, before / after.

WHAT IT RUNS
    The WP-266 oedometric column (tests/_testbed/up_hypo_consolidation_newton.py:
    8 H8 LadrunoUP, drained top, sudden surcharge q = --qfrac * E, ElasticIsotropic
    skeleton, constraints Transformation, UmfPack, NormUnbalance --tol) on each
    LANE:
        hypo        -geom hypo -kozenyCarman
        corot       -geom corot                       (the v2.0 tangent)
        corot_cons  -geom corot -corotTangent consistent
        linear      -geom linear                      (the control: untouched)
    under each INTEGRATOR:
        battery     Newmark(0.6, 0.3025)   c2*dt = 1.98 (the -geom hypo battery)
        matched     Newmark(0.6, 0.6)      c2*dt = 1    (the #1180 workaround)
        avgacc      Newmark(0.5, 0.25)     c2*dt = 2
        hht         LadrunoHHT 0.9
        genalpha    LadrunoGeneralizedAlpha 1.0 0.8
    Before WP-275 the integrator scaled the incremental p-row's rate block by c2;
    the guard scales it by c1 (exact). So after WP-275 battery / avgacc / hht /
    genalpha should need about as many iterations as matched on every lane.

    Per run it prints: iterations per step, total, failed steps, the final top
    settlement and base pore pressure. A failed step is a RESULT (the run stops
    there), not an error.

USAGE (from tests/, after building)
    py -3.12 -S _testbed/up_transient_guard_newton.py
    py -3.12 -S _testbed/up_transient_guard_newton.py --dist <pre-WP dist/bin>
    py -3.12 -S _testbed/up_transient_guard_newton.py --lanes hypo --integ battery,matched
    exit 0: every run ran; exit 2: no engine.
"""
import argparse
import os
import sys
from pathlib import Path

_HERE = Path(__file__).resolve()
_TESTS = _HERE.parents[1]
_ROOT = _HERE.parents[2]

os.environ.setdefault("LADRUNO_OPENSEES_QUIET", "1")

E = 1.0e4
NU = 0.3
RHO_SAT = 2.0
KF = 2.2e6
PORO = 0.4
PERM = 1.0e-4

LANES = {
    "hypo": ["-geom", "hypo", "-kozenyCarman"],
    "corot": ["-geom", "corot"],
    "corot_cons": ["-geom", "corot", "-corotTangent", "consistent"],
    "linear": ["-geom", "linear"],
}
INTEGRATORS = {
    "battery": ("Newmark", 0.6, 0.3025),
    "matched": ("Newmark", 0.6, 0.6),
    "avgacc": ("Newmark", 0.5, 0.25),
    "hht": ("LadrunoHHT", 0.9),
    "genalpha": ("LadrunoGeneralizedAlpha", 1.0, 0.8),
}


def _bind(dist):
    dist = Path(dist)
    if not ((dist / "opensees.pyd").is_file() or (dist / "opensees.so").is_file()):
        sys.stderr.write("up_transient_guard_newton: FATAL - no engine at %s\n" % dist)
        raise SystemExit(2)
    if str(_TESTS) not in sys.path:
        sys.path.insert(0, str(_TESTS))
    from _engine import bind_worktree_engine
    return bind_worktree_engine(str(dist))


def _column(ops, nz, lz):
    tags, t = {}, 1
    for k in range(nz + 1):
        z = lz * k / nz
        for (x, y) in ((0, 0), (1, 0), (1, 1), (0, 1)):
            ops.node(t, float(x), float(y), z)
            tags[(k, (x, y))] = t
            t += 1
    conns = []
    for k in range(nz):
        conns.append([tags[(k, (0, 0))], tags[(k, (1, 0))], tags[(k, (1, 1))],
                      tags[(k, (0, 1))], tags[(k + 1, (0, 0))], tags[(k + 1, (1, 0))],
                      tags[(k + 1, (1, 1))], tags[(k + 1, (0, 1))]])
    return tags, conns


def run(ops, lane, integ, nz=8, lz=4.0, nsteps=40, dt=0.2, qfrac=0.2, tol=1.0e-8, maxit=100,
        algo=("Newton",)):
    """One run. lane: a LANES key (or an element-argument list); integ: an
    INTEGRATORS key (or a tuple); algo: the ops.algorithm arguments. Returns (iters, settlement, base_p, failed);
    a failed step's iteration count is stored negative and ends the run."""
    extra = LANES[lane] if isinstance(lane, str) else list(lane)
    spec = INTEGRATORS[integ] if isinstance(integ, str) else tuple(integ)
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 4)
    tags, conns = _column(ops, nz, lz)
    ops.nDMaterial("ElasticIsotropic", 1, E, NU, RHO_SAT)
    for e, conn in enumerate(conns, start=1):
        ops.element("LadrunoUP", e, *conn, 1, "-Kf", KF, "-poro", PORO, "-rhoF", 1.0,
                    "-perm", PERM, PERM, PERM, *extra)
    top = nz
    for (k, xy), t in tags.items():
        ops.fix(t, 1, 1, 1 if k == 0 else 0, 1 if k == top else 0)
    q = qfrac * E
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    for xy in ((0, 0), (1, 0), (1, 1), (0, 1)):
        ops.load(tags[(top, xy)], 0.0, 0.0, -q / 4.0, 0.0)
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormUnbalance", tol, maxit, 0)
    ops.algorithm(*algo)
    ops.integrator(*spec)
    ops.analysis("Transient")
    its, failed = [], 0
    for _ in range(nsteps):
        rc = ops.analyze(1, dt)
        its.append(ops.testIter() if rc == 0 else -ops.testIter())
        if rc != 0:
            failed = 1
            break
    settle = ops.nodeDisp(tags[(top, (0, 0))], 3)
    pbase = ops.nodeDisp(tags[(0, (0, 0))], 4)
    ops.wipe()
    return its, settle, pbase, failed


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--dist", default=str(_ROOT / "dist" / "bin"))
    ap.add_argument("--lanes", default=",".join(LANES))
    ap.add_argument("--integ", default=",".join(INTEGRATORS))
    ap.add_argument("--nsteps", type=int, default=40)
    ap.add_argument("--dt", type=float, default=0.2)
    ap.add_argument("--qfrac", type=float, default=0.2)
    ap.add_argument("--tol", type=float, default=1.0e-8)
    a = ap.parse_args(argv)
    ops = _bind(a.dist)
    build = str(ops.ladrunoBuild()) if hasattr(ops, "ladrunoBuild") else "unknown"
    print("ladrunoBuild %s" % build)
    print("engine %s" % a.dist)
    print("deck nz=8 lz=4 nsteps=%d dt=%g q/E=%g tol=%g" % (a.nsteps, a.dt, a.qfrac, a.tol))
    for lane in a.lanes.split(","):
        for integ in a.integ.split(","):
            its, settle, pbase, failed = run(ops, lane, integ, nsteps=a.nsteps, dt=a.dt,
                                             qfrac=a.qfrac, tol=a.tol)
            tot = sum(abs(i) for i in its)
            print("RUN lane=%-10s integ=%-8s total %5d  steps %2d  failed %d  mean %6.2f  "
                  "settlement %.6e  base p %.6e" % (lane, integ, tot, len(its), failed,
                                                   tot / max(len(its), 1), settle, pbase))
            print("    iters/step %s" % " ".join(str(i) for i in its))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
