"""WP-270 (D-MORTAR) -- Newton iterations on a curved, sliding mortar lane: the shipped
penalty-Gram tangent vs the consistent mortar tangent (`contact ... -mortar -geomtan`).

WHAT IT RUNS
    A soft elastic block (stdBrick, NX x NY x NZ) is pressed onto a FACETED CYLINDER (radius R,
    axis y, fixed quad facets, non-matching the block's bottom facets) and then dragged across the
    crest, frictionless, pure penalty (-augment never, so the converged state is unique and the
    tangent only changes the path to it). Every top node hangs on soft (x, y, z) springs from a
    fixed driver node; the vertical load and then the lateral drag are nodal forces on the top
    nodes (the contact handler does not enforce a non-homogeneous SP, so the drag is a force the
    springs turn into a controlled slide of about FX / (ntop * KD)). Phase 1: press (NPRESS steps,
    then held). Phase 2: drag (NSLIDE steps).

    Variants (same deck, one contact flag apart):
      default   the shipped mortar tangent: epsN * Bt diag(act/a) B (x) n n (the penalty Gram)
      geomtan   -geomtan: LadrunoMortarKernel::pairNormalTangent (dual numbers; p.dD, p.dM, p.dn,
                the exact d(g~/a)); non-symmetric, so the system is FullGeneral for both

    Per variant, on stdout: Newton iterations per step (ops.testIter), total iterations, failed
    steps, wall time, and the converged curve (the mean top-node x / z displacement and the mean
    bottom-node z displacement after every step). Then the IDENTICAL-CURVES check: the max ABSOLUTE difference
    of the two curves (length units; NaN if a variant produced one) (it must sit at the convergence tolerance before the iteration counts mean
    anything). The ladrunoBuild() stamp and the engine path go first.

DIGEST MODE (--digest)
    Prints ONLY the default variant's physics as float.hex() lines (every step's curve point, then
    every node's final displacement). WP-270 leaves the default tangent untouched, so the digest of
    the pre-WP build and of the WP-270 build must be IDENTICAL AS BYTES.

USAGE (the orchestrator, after building; from tests/)
    py -3.12 -S _testbed/mortar_geomtan_newton.py
    py -3.12 -S _testbed/mortar_geomtan_newton.py --digest > wp270.digest.txt
    py -3.12 -S _testbed/mortar_geomtan_newton.py --digest --dist <pre-WP dist/bin> > pre.digest.txt
    fc /b wp270.digest.txt pre.digest.txt
    --variants default      runs one variant only (a pre-WP engine refuses -mortar -geomtan)

    exit 0: every variant ran (a failed step is a RESULT, recorded, not an error)
    exit 2: no engine to bind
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
        sys.stderr.write("mortar_geomtan_newton: FATAL - no engine at %s\n" % dist)
        raise SystemExit(2)
    if str(_TESTS) not in sys.path:
        sys.path.insert(0, str(_TESTS))
    from _engine import bind_worktree_engine
    return bind_worktree_engine(str(dist))


# --------------------------------------------------------------------------
# the deck
# --------------------------------------------------------------------------
R = 2.0             # cylinder radius (axis y)
THETA = 0.7         # master facets cover theta in [-THETA, THETA]
NTH, NYM = 14, 3    # master facets (theta, y)
LX, LY, LZ = 1.2, 1.0, 0.3     # block
NX, NY, NZ = 6, 3, 2           # block elements
E_BLOCK, NU = 200.0, 0.3
EPSN = 2.0e3        # mortar normal penalty (per length)
KD = 2.0            # top-node springs to the drivers (each direction)
FZ = 12.0           # total vertical load on the top face
X0 = -0.9           # block left edge (the crest is at x = 0)
FX = 50.0           # total phase-2 lateral drag (about 0.9 of slide on the 28 top springs)
NPRESS, NSLIDE = 5, 24


def build(ops, geomtan):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    # master: the faceted cylinder (fixed)
    mtag = {}
    t = 1
    for j in range(NYM + 1):
        y = -0.25 + (LY + 0.5) * j / NYM
        for i in range(NTH + 1):
            th = -THETA + 2.0 * THETA * i / NTH
            ops.node(t, R * math.sin(th), y, R * math.cos(th))
            ops.fix(t, 1, 1, 1)
            mtag[(i, j)] = t
            t += 1
    mfac = []
    for j in range(NYM):
        for i in range(NTH):
            mfac += [mtag[(i, j)], mtag[(i + 1, j)], mtag[(i + 1, j + 1)], mtag[(i, j + 1)]]
    # block: bottom face at z = R - 1e-3 (touching the crest), soft brick mesh
    btag = {}
    t = 1001
    z0 = R - 1.0e-3
    for k in range(NZ + 1):
        for j in range(NY + 1):
            for i in range(NX + 1):
                ops.node(t, X0 + LX * i / NX, LY * j / NY, z0 + LZ * k / NZ)
                btag[(i, j, k)] = t
                t += 1
    ops.nDMaterial("ElasticIsotropic", 1, E_BLOCK, NU)
    e = 1
    for k in range(NZ):
        for j in range(NY):
            for i in range(NX):
                n = [btag[(i, j, k)], btag[(i + 1, j, k)], btag[(i + 1, j + 1, k)], btag[(i, j + 1, k)],
                     btag[(i, j, k + 1)], btag[(i + 1, j, k + 1)], btag[(i + 1, j + 1, k + 1)],
                     btag[(i, j + 1, k + 1)]]
                ops.element("stdBrick", e, *n, 1)
                e += 1
    sfac = []
    for j in range(NY):
        for i in range(NX):
            sfac += [btag[(i, j, 0)], btag[(i + 1, j, 0)], btag[(i + 1, j + 1, 0)], btag[(i, j + 1, 0)]]
    ops.contactSurface(1, "-master", 4, *mfac)
    ops.contactSurface(2, "-slave-segments", 4, *sfac)
    opts = ["-mortar", "-epsN", EPSN, "-outward", 0.0, 0.0, 1.0, "-augment", "never"]
    if geomtan:
        opts.append("-geomtan")
    ops.contact(1, 1, 2, *opts)
    # top nodes on (x, y, z) springs from fixed drivers
    top = [btag[(i, j, NZ)] for j in range(NY + 1) for i in range(NX + 1)]
    ops.uniaxialMaterial("Elastic", 1, KD)
    for n in top:
        d = 50000 + n
        ops.node(d, *ops.nodeCoord(n))
        ops.fix(d, 1, 1, 1)
        ops.element("zeroLength", 60000 + n, d, n, "-mat", 1, 1, 1, "-dir", 1, 2, 3)
    ops.timeSeries("Path", 1, "-time", 0.0, 1.0, 1.0e3, "-values", 0.0, 1.0, 1.0)
    ops.pattern("Plain", 1, 1)
    for n in top:
        ops.load(n, 0.0, 0.0, -FZ / len(top))
    ops.timeSeries("Path", 2, "-time", 0.0, 1.0, 2.0, 1.0e3, "-values", 0.0, 0.0, 1.0, 1.0)
    ops.pattern("Plain", 2, 2)
    for n in top:
        ops.load(n, FX / len(top), 0.0, 0.0)
    ops.constraints("LadrunoContact")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    bottom = [btag[(i, j, 0)] for j in range(NY + 1) for i in range(NX + 1)]
    return top, bottom


def run(ops, geomtan, tol, maxit):
    top, bottom = build(ops, geomtan)
    ops.test("NormDispIncr", tol, maxit, 0)
    ops.algorithm("Newton")
    its, curve, failed = [], [], 0
    t0 = time.perf_counter()
    for phase, nst in ((1, NPRESS), (2, NSLIDE)):
        ops.integrator("LoadControl", 1.0 / nst)
        ops.analysis("Static")
        for _ in range(nst):
            rc = ops.analyze(1)
            its.append(ops.testIter())
            if rc != 0:
                failed += 1
                curve.append((float("nan"),) * 3)
                return its, curve, failed, time.perf_counter() - t0, {}
            ux = sum(ops.nodeDisp(n, 1) for n in top) / len(top)
            uz = sum(ops.nodeDisp(n, 3) for n in top) / len(top)
            wz = sum(ops.nodeDisp(n, 3) for n in bottom) / len(bottom)
            curve.append((ux, uz, wz))
    wall = time.perf_counter() - t0
    final = {n: tuple(ops.nodeDisp(n)) for n in sorted(ops.getNodeTags())}
    return its, curve, failed, wall, final


def digest_lines(ops, tol=1.0e-10, maxit=60):
    """The default variant's physics as float.hex() lines (the --digest output, one str per line)."""
    _, curve, _, _, final = run(ops, False, tol, maxit)
    lines = [" ".join(float(v).hex() for v in c) for c in curve]
    lines += ["%d %s" % (n, " ".join(float(v).hex() for v in final[n])) for n in sorted(final)]
    return lines


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--dist", default=str(_ROOT / "dist" / "bin"),
                    help="engine directory (default: THIS worktree's dist/bin)")
    ap.add_argument("--variants", default="default,geomtan")
    ap.add_argument("--tol", type=float, default=1.0e-10)
    ap.add_argument("--maxit", type=int, default=60)
    ap.add_argument("--digest", action="store_true")
    a = ap.parse_args(argv)
    ops = _bind(a.dist)
    build_id = str(ops.ladrunoBuild()) if hasattr(ops, "ladrunoBuild") else "unknown"
    if a.digest:
        sys.stderr.write("ladrunoBuild %s  engine %s\n" % (build_id, a.dist))
        for line in digest_lines(ops, a.tol, a.maxit):
            print(line)
        return 0
    print("ladrunoBuild %s  engine %s" % (build_id, a.dist))
    print("deck: R %g, %dx%d master facets; block %gx%gx%g (%dx%dx%d), E %g; epsN %g; FZ %g; "
          "FX %g; steps %d+%d; NormDispIncr %g, maxit %d"
          % (R, NTH, NYM, LX, LY, LZ, NX, NY, NZ, E_BLOCK, EPSN, FZ, FX, NPRESS, NSLIDE,
             a.tol, a.maxit))
    res = {}
    for v in a.variants.split(","):
        its, curve, failed, wall, _ = run(ops, v == "geomtan", a.tol, a.maxit)
        res[v] = (its, curve)
        print("%-8s iterations/step %s" % (v, its))
        print("%-8s total %d  failed %d  wall %.3f s" % (v, sum(its), failed, wall))
    if "default" in res and "geomtan" in res:
        ca, cb = res["default"][1], res["geomtan"][1]
        n = min(len(ca), len(cb))
        worst = 0.0
        for k in range(n):
            for q in range(3):
                sa, sb = ca[k][q], cb[k][q]
                d = abs(sa - sb)
                worst = d if d != d else max(worst, d)     # a NaN stays visible (max() drops it)
            if worst != worst:
                break
        print("identical-curves: %d common steps, max |difference| %.3e (length units)%s"
              % (n, worst, "" if len(ca) == len(cb) else "  (a variant stopped early)"))
    for v, (_, curve) in res.items():
        print("%-8s curve (ux, uz top; uz bottom) per step:" % v)
        for k, c in enumerate(curve):
            print("   %2d  %+.10e  %+.10e  %+.10e" % (k + 1, *c))
    return 0


if __name__ == "__main__":
    sys.exit(main())
