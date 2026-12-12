"""WP-273 (D-PERF) -- wall time of the opt-in dual tangents on LARGER models, where the
factorization is a real share of an iteration, default vs dual, on one engine.

WHAT IT RUNS
    corot_large   an NX x NY x NZ column of LadrunoBrick (-geom corot; default 6 x 6 x 60 =
                  2160 elements, 8967 dofs), base fixed, J2Plasticity (sigY 3, H 10) or
                  ElasticIsotropic (--material), DisplacementControl of a tip node to
                  --tip-frac x length in x (large rotation), UmfPack, NormUnbalance --tol.
                  Variants: default (v2.0 tangent) and -corotTangent consistent.
    mortar_large  tests/_testbed/mortar_geomtan_newton.py's deck (a soft block pressed onto a
                  faceted rigid cylinder and dragged across the crest, frictionless penalty),
                  REFINED: block --mortar-block (default 24 x 12 x 4 = 1152 bricks), master
                  --mortar-master (default 56 x 12 facets), UmfPack instead of FullGeneral.
                  Variants: default (penalty Gram) and -geomtan.

    Per case and variant: Newton iterations per step and in total, failed steps, the wall time
    of the analysis (the model build excluded), wall per iteration, and the ladrunoBuild()
    stamp. The two variants' curves are compared first (max abs difference of the per-step
    curve); the wall-time ratio is printed only when both variants converged every step.
    --reps N runs each variant N times and keeps the best wall time (iterations must repeat
    exactly; the harness says so if they do not).

USAGE (after building; run from a COPY of dist/bin so build.bat can still overwrite the .pyd)
    py -3.12 -S tests/_testbed/dual_perf_large.py --dist <copy of dist/bin> [--cases corot_large]
    exit 0: every variant ran (a failed step is a RESULT); exit 2: no engine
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
        sys.stderr.write("dual_perf_large: FATAL - no engine at %s\n" % dist)
        raise SystemExit(2)
    if str(_TESTS) not in sys.path:
        sys.path.insert(0, str(_TESTS))
    from _engine import bind_worktree_engine
    return bind_worktree_engine(str(dist))


# --------------------------------------------------------------------------
# corot_large
# --------------------------------------------------------------------------
def corot_large(ops, variant, a):
    nx, ny, nz = a.corot_grid
    lx, ly, lz = float(nx) / 6.0, float(ny) / 6.0, float(nz) / 6.0
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    tag = {}
    t = 1
    for k in range(nz + 1):
        for j in range(ny + 1):
            for i in range(nx + 1):
                ops.node(t, lx * i / nx, ly * j / ny, lz * k / nz)
                tag[(i, j, k)] = t
                t += 1
    E, nu = 200.0, 0.3
    if a.material == "elastic":
        ops.nDMaterial("ElasticIsotropic", 1, E, nu)
    else:
        K = E / (3.0 * (1.0 - 2.0 * nu))
        G = E / (2.0 * (1.0 + nu))
        ops.nDMaterial("J2Plasticity", 1, K, G, 3.0, 3.0, 0.0, 10.0)
    extra = ["-corotTangent", "consistent"] if variant == "consistent" else []
    e = 1
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                c = [tag[(i, j, k)], tag[(i + 1, j, k)], tag[(i + 1, j + 1, k)], tag[(i, j + 1, k)],
                     tag[(i, j, k + 1)], tag[(i + 1, j, k + 1)], tag[(i + 1, j + 1, k + 1)],
                     tag[(i, j + 1, k + 1)]]
                ops.element("LadrunoBrick", e, *c, 1, "-geom", "corot", *extra)
                e += 1
    for j in range(ny + 1):
        for i in range(nx + 1):
            ops.fix(tag[(i, j, 0)], 1, 1, 1)
    top = [tag[(i, j, nz)] for j in range(ny + 1) for i in range(nx + 1)]
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for n in top:
        ops.load(n, 1.0 / len(top), 0.0, 0.0)
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormUnbalance", a.tol, a.maxit, 0)
    ops.algorithm("Newton")
    ctrl = tag[(0, 0, nz)]
    ops.integrator("DisplacementControl", ctrl, 1, a.tip_frac * lz / a.nsteps)
    ops.analysis("Static")
    its, curve, failed = [], [], 0
    t0 = time.perf_counter()
    for step in range(a.nsteps):
        rc = ops.analyze(1)
        its.append(ops.testIter())
        if rc != 0:
            failed = step + 1
            break
        curve.append((ops.getLoadFactor(1), ops.nodeDisp(ctrl, 3)))
    return its, curve, failed, time.perf_counter() - t0, len(ops.getEleTags())


# --------------------------------------------------------------------------
# mortar_large
# --------------------------------------------------------------------------
def mortar_large(ops, variant, a):
    if str(_HERE.parent) not in sys.path:
        sys.path.insert(0, str(_HERE.parent))
    import mortar_geomtan_newton as M
    M.NX, M.NY, M.NZ = a.mortar_block
    M.NTH, M.NYM = a.mortar_master
    top, bottom = M.build(ops, variant == "geomtan")
    ops.system("UmfPack")                        # replaces the deck's FullGeneral (dense)
    ops.test("NormDispIncr", a.mortar_tol, a.maxit, 0)
    ops.algorithm("Newton")
    its, curve, failed = [], [], 0
    t0 = time.perf_counter()
    for phase, nst in ((1, M.NPRESS), (2, M.NSLIDE)):
        ops.integrator("LoadControl", 1.0 / nst)
        ops.analysis("Static")
        for _ in range(nst):
            rc = ops.analyze(1)
            its.append(ops.testIter())
            if rc != 0:
                failed = len(its)
                return its, curve, failed, time.perf_counter() - t0, len(ops.getEleTags())
            ux = sum(ops.nodeDisp(n, 1) for n in top) / len(top)
            uz = sum(ops.nodeDisp(n, 3) for n in top) / len(top)
            curve.append((ux, uz))
    return its, curve, failed, time.perf_counter() - t0, len(ops.getEleTags())


CASES = {"corot_large": (corot_large, ("default", "consistent")),
         "mortar_large": (mortar_large, ("default", "geomtan"))}


def _triple(s):
    v = tuple(int(x) for x in s.split("x"))
    if len(v) not in (2, 3):
        raise argparse.ArgumentTypeError("want AxB or AxBxC")
    return v


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--dist", default=str(_ROOT / "dist" / "bin"))
    ap.add_argument("--cases", default=",".join(CASES))
    ap.add_argument("--reps", type=int, default=1)
    ap.add_argument("--corot-grid", type=_triple, default=(6, 6, 60))
    ap.add_argument("--material", choices=("j2", "elastic"), default="j2")
    ap.add_argument("--tip-frac", type=float, default=0.5)
    ap.add_argument("--nsteps", type=int, default=10)
    ap.add_argument("--tol", type=float, default=1.0e-7)
    ap.add_argument("--maxit", type=int, default=60)
    ap.add_argument("--mortar-block", type=_triple, default=(24, 12, 4))
    ap.add_argument("--mortar-master", type=_triple, default=(56, 12))
    ap.add_argument("--mortar-tol", type=float, default=1.0e-10)
    a = ap.parse_args(argv)
    ops = _bind(a.dist)
    print("ladrunoBuild %s  engine %s" % (ops.ladrunoBuild(), getattr(ops, "__file__", "?")))
    for name in [c for c in a.cases.split(",") if c]:
        fn, variants = CASES[name]
        res = {}
        for v in variants:
            best = None
            for r in range(a.reps):
                its, curve, failed, wall, nele = fn(ops, v, a)
                if best is None:
                    best = [its, curve, failed, wall, nele, True]
                else:
                    if its != best[0]:
                        best[5] = False
                    best[3] = min(best[3], wall)
            res[v] = best
            its, curve, failed, wall, nele, rep_ok = best
            tot = sum(its)
            print("%s %-10s elements %d  steps %d  failed %s  iterations %d  wall %.3f s  "
                  "(%.2f ms/iteration)%s  iters/step %s" % (
                      name, v, nele, len(its), failed or "-", tot, wall, 1e3 * wall / max(tot, 1),
                      "" if rep_ok else "  [ITERATIONS DIFFER BETWEEN REPS]", " ".join(map(str, its))))
        v0, v1 = variants
        c0, c1 = res[v0][1], res[v1][1]
        n = min(len(c0), len(c1))
        dmax = max((abs(x - y) for p, q in zip(c0[:n], c1[:n]) for x, y in zip(p, q)), default=float("nan"))
        print("%s curves: %d common steps, max |difference| %.3e" % (name, n, dmax))
        if not res[v0][2] and not res[v1][2]:
            i0, i1 = sum(res[v0][0]), sum(res[v1][0])
            print("%s %s/%s: iterations %d/%d (x%.2f), wall %.3f/%.3f s (x%.2f)" % (
                name, v1, v0, i1, i0, i0 / max(i1, 1), res[v1][3], res[v0][3], res[v0][3] / res[v1][3]))
        else:
            print("%s: a variant failed a step -- no ratio" % name)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
