"""WP-274 under OpenSeesMP (openseesmp.pyd): the runtime tangent switch, rank by rank.

Every rank runs this script on its OWN Domain (MP = parallel interpreters). The model is a
6-element LadrunoBrick -geom corot column split in two: rank 0 owns elements 1-3, rank 1
owns 4-6; the 4 nodes at z = 3 are shared; Mumps solves the global system.

    <fork>\\dist\\openseesmp\\mpiexec.exe -n 2 py -3.12 -S tests\\_testbed\\wp274_mp_check.py ^
        <fork>\\dist\\openseesmp <fork>\\Ladruno_scripts <outdir>

Each rank writes <outdir>/wp274_mp_rank<pid>.txt with RES- lines (and prints them). Expected,
on BOTH ranks unless said otherwise (tests/test_wp274_mp.py asserts them):
  RES-np 2
  RES-switch-all 0                 setParameter -val 1 corotTangent: accepted on every rank
  RES-mode-local 1.0               ... and the rank's own elements switched
  RES-umbrella 0                   setParameter -val 1 exactTangent: accepted on every rank
  RES-refusal-ele2 0 (rank 0) / 1 (rank 1)
                                   the SAME command `-ele 2 corotTangent`: element 2 lives on rank
                                   0, so rank 1 refuses -- refusals are PER RANK (the command fails
                                   only where it is refused; nothing is reduced by the engine)
  RES-rc <list>, RES-iters <list>  6 static steps, 3 robust then 3 exact: identical on both ranks
                                   (Mumps hands every rank the same summed B and solution X, so the
                                   convergence test decides identically), robust > exact iterations
  RES-recipe-fallbacks n           robust-first recipe at maxit 4: n >= 1, equal on both ranks
  RES-recipe-u13 x                 the shared node's displacement: equal on both ranks
  RES-recipe-rank-refusal raised   rank 1's target has no switch (refused there only): the
                                   recipe's reduction raises on EVERY rank (no rank continues alone)
  RES-ddm-robust 1                 under sensitivityAlgorithm a switch to robust is refused on
                                   every rank (D-B)
  RES-done 1
"""
import os
import sys

MODDIR, HELPER, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
_IMPI = r"C:\Program Files (x86)\Intel\oneAPI\mpi\latest\bin"
_LIBFABRIC = r"C:\Program Files (x86)\Intel\oneAPI\mpi\latest\opt\mpi\libfabric\bin"
_MKL = r"C:\Program Files (x86)\Intel\oneAPI\mkl\latest\bin"
_ICOMP = r"C:\Program Files (x86)\Intel\oneAPI\compiler\latest\bin"
for d in (MODDIR, _IMPI, _LIBFABRIC, _MKL, _ICOMP):
    if d and os.path.isdir(d):
        os.add_dll_directory(d)
os.environ["PATH"] = os.pathsep.join(
    [p for p in (_IMPI, _LIBFABRIC, MODDIR, os.environ.get("PATH", "")) if p])
sys.path.insert(0, MODDIR)
sys.path.insert(0, HELPER)
import openseesmp as ops  # noqa: E402
from tangent_fallback import TangentFallbackError, analyze_with_tangent_fallback  # noqa: E402

pid, nproc = ops.getPID(), ops.getNP()
ops.start()
LOCAL = [1, 2, 3] if pid == 0 else [4, 5, 6]
lines = []


def R(key, val):
    lines.append(f"RES-{key} {val}")


def caught(fn):
    try:
        fn()
        return 0
    except Exception:
        return 1


def build(maxit=50):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    ks = range(0, 4) if pid == 0 else range(3, 7)
    for k in ks:
        for i, (x, y) in enumerate(((0, 0), (1, 0), (1, 1), (0, 1))):
            ops.node(4 * k + i + 1, float(x), float(y), float(k))
    ops.nDMaterial("ElasticIsotropic", 1, 200.0, 0.3)
    for e in LOCAL:
        b = 4 * (e - 1) + 1
        ops.element("LadrunoBrick", e, *range(b, b + 8), 1, "-geom", "corot")
    if pid == 0:
        for n in (1, 2, 3, 4):
            ops.fix(n, 1, 1, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    if pid == 1:
        for n in (25, 26, 27, 28):
            ops.load(n, 0.25, 0.0, 0.0)
    ops.constraints("Transformation")
    ops.numberer("ParallelPlain")
    ops.system("Mumps", "-ICNTL14", 200)
    ops.test("NormUnbalance", 1.0e-8, maxit, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.1)
    ops.analysis("Static")


R("np", nproc)
build()
R("switch-all", caught(lambda: ops.setParameter("-val", 1, "corotTangent")))
R("mode-local", ops.eleResponse(LOCAL[0], "tangentMode")[0])
R("umbrella", caught(lambda: ops.setParameter("-val", 1, "exactTangent")))
R("refusal-ele2", caught(lambda: ops.setParameter("-val", 1, "-ele", 2, "corotTangent")))

ops.setParameter("-val", 0, "-ele", *LOCAL, "corotTangent")
rcs, its = [], []
for s in range(6):
    if s == 3:
        ops.setParameter("-val", 1, "-ele", *LOCAL, "corotTangent")
    rcs.append(ops.analyze(1))
    its.append(ops.testIter())
R("rc", " ".join(map(str, rcs)))
R("iters", " ".join(map(str, its)))

build(maxit=4)
try:
    n = analyze_with_tangent_fallback(4, None, [("ele", LOCAL, "corotTangent")], robust=1, exact=0,
                                      ops=ops)
except TangentFallbackError as e:
    n = f"ERROR {e}"
R("recipe-fallbacks", n)
R("recipe-u13", repr(ops.nodeDisp(13, 1)))

build(maxit=4)
targets = [("ele", LOCAL, "corotTangent")] if pid == 0 else [("ele", LOCAL, "dualTangent")]
try:
    analyze_with_tangent_fallback(2, None, targets, ops=ops)
    R("recipe-rank-refusal", "not-raised")
except TangentFallbackError:
    R("recipe-rank-refusal", "raised")

build()
ops.sensitivityAlgorithm("-computeAtEachStep")
R("ddm-robust", caught(lambda: ops.setParameter("-val", 0, "-ele", *LOCAL, "corotTangent")))
R("done", 1)

with open(os.path.join(OUT, f"wp274_mp_rank{pid}.txt"), "w", encoding="utf-8") as fh:
    fh.write("\n".join(lines) + "\n")
for ln in lines:
    print(f"[rank {pid}] {ln}", flush=True)
ops.barrier()
ops.wipe()
