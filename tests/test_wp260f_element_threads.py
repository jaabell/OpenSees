"""WP-260f -- LadrunoBrick, LadrunoMPMPoint and the Model-C fibre path on the threaded loops.

LadrunoBrick (33002), LadrunoMPMPoint (33026), LadrunoNDFiberSection3d, LadrunoMCFTStrip,
LadrunoUniaxialFiber and LadrunoMCFTSteel answer `ladrunoThreadSafeUpdate()` /
`ladrunoThreadSafeForm()` from the audit in
Ladruno_implementation/260f_ladruno_element_threading.md. This file is the determinism gate:
the threaded result must be BIT-IDENTICAL to one thread at 2, 4 and 8 threads, and the
elements must really run on the threads (the WP-192 announce lines are asserted).

DECKS. Smoke-size versions of the WP-260 D1 profile decks
(Ladruno_scripts/wp260_profiles/decks.py on wp/260w0-phase0-profiles), each with
`system BandGeneral` instead of PARDISO: threaded PARDISO is not reproducible across MKL
thread counts, and this gate isolates the ELEMENT loops.

  * `d1a`:   LadrunoBrick bbar + LadrunoSANISAND IntScheme 129 (SAS-ME), stage-0
             overburden then a stage-1 Newmark base shake, KrylovNewton;
  * `d1b`:   LadrunoBrick bbar + LadrunoConcrete3D, axial preload then a
             DisplacementControl push;
  * `d3c`:   LadrunoBrick bbar + ElasticIsotropic, CentralDifferenceSMSConsistent;
  * `d4`:    mode-A implicit MPM (LadrunoMPMPoint) cantilever under gravity, Newmark,
             2D ElasticIsotropic as profiled: its PlaneStrain copy answers Update but not
             Form, so the point REFUSES and the loop must say so; `d4_3d` the same in 3D
             (ElasticIsotropicThreeDimensional answers both: threaded); `d4dp` 2D with
             DruckerPrager (threaded); `d4fail` = `d4_3d` with `mpm debug failAttempt`
             (the update loop fails, the step is cut and retried);
  * `d5`:    LadrunoForceBeamColumn -monolithic + LadrunoNDFiber (parabolic, modelC) +
             LadrunoMCFTStrip / LadrunoUniaxialFiber(LadrunoMCFTSteel), axial load then a
             DisplacementControl push;
  * `brick_<f>`: a LadrunoBrick cantilever pushed by DisplacementControl, one per
             formulation (std, bbar, uri viscous / stiffness / physical, ssp, eas) on
             ElasticIsotropic, and `brick_sas` (std + SANISAND 129, static);
  * `crush`: LadrunoBrick std + LadrunoConcrete3D crushed axially past the cliff: the
             material refuses trial strains, LadrunoBrick reports them (an atomic budget
             of 10 lines), steps fail;
  * `corot`: LadrunoBrick -geom corot, which REFUSES the opt-in: the loop must say so
             and run serial (the refusal is truthful, not silent).

MKL runs on ONE thread in every child (`MKL_NUM_THREADS=1`). Without it the serial run's small
dense solves (`Matrix::Solve` -> MKL `dgesv`, e.g. LadrunoForceBeamColumn3d `-monolithic`'s
~36-unknown block system) take MKL's multithreaded path at top level, while the same call
inside a threaded element loop runs MKL's sequential path: the two differ in the last bit,
whoever the element is (reproduced with stock FiberSection3d + Hysteretic, none of this WP's
classes). That is an MKL / Matrix property, not an element race; it is recorded as a quirk
(WP-260f) and this gate holds MKL fixed so it tests the element loops.

Elements are created in a SHUFFLED tag order where the deck allows it. The digest is
every node's displacement (or every particle's x, v, sig) after every step, the load
factor / time and the step's return code (`float.hex`), and every element's own output at
the end (LadrunoBrick stresses, beam forces). Counted prints (the trial-strain refusals)
are compared by number of lines.

Each configuration runs in a child process per thread count.
"""
import json
import os
import sys

import pytest

_DIST_BIN = os.environ.get("LADRUNO_DIST_BIN") or os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "dist", "bin")
if os.path.isdir(_DIST_BIN) and _DIST_BIN not in sys.path:
    sys.path.insert(0, _DIST_BIN)

from _testbed.subprocess_run import run_python_script     # noqa: E402

_TESTS = os.path.dirname(os.path.abspath(__file__))

_OPENMP_PROBE = (
    "import sys; sys.path.insert(0, %r)\n"
    "import opensees as ops\n"
    "print('LADRUNO_PROBE_HW', ops.ladrunoThreads(1 << 20))\n"
)
_OPENMP_ABSENT_MARKER = "built WITHOUT LADRUNO_OPENMP"


def _probe():
    try:
        code, out = run_python_script(_OPENMP_PROBE % _DIST_BIN)
    except Exception:
        return True, 0
    if code != 0 or "LADRUNO_PROBE_HW" not in out:
        return True, 0
    if _OPENMP_ABSENT_MARKER in out:
        return False, 0
    for line in out.splitlines():
        if line.startswith("LADRUNO_PROBE_HW"):
            try:
                return True, int(line.split()[1])
            except (IndexError, ValueError):
                return True, 0
    return True, 0


_OPENMP_IN, _HW = _probe()

pytestmark = [
    pytest.mark.zone_a,
    pytest.mark.skipif(not _OPENMP_IN, reason="binary built with LADRUNO_OPENMP=OFF"),
]

_THREADS = [n for n in (1, 2, 4, 8) if _HW == 0 or n <= max(_HW, 1)]

_CHILD = r'''
import json, math, os, random, sys
os.environ["MKL_NUM_THREADS"] = "1"   # isolate the element loops (module docstring, MKL)
sys.path.insert(0, sys.argv[1])
sys.path.insert(0, sys.argv[2])
from _testbed import ops
cfg = json.loads(sys.argv[3])
deck, nthreads = cfg["deck"], cfg["threads"]

SAN = [264.32, 0.3129, 0.6944, 1.33090, 0.71, 0.027, 0.83, 0.45, 101.0,
       0.005, 1.3, 0.968, 3.5, 0.05, 5.75, 12.5, 1100.0, 2.0]

def nid(ix, iy, iz, nx, ny):
    return 1 + ix + (nx + 1) * (iy + (ny + 1) * iz)

def hex_nodes(xs, ys, zs):
    nx, ny = len(xs) - 1, len(ys) - 1
    for iz, z in enumerate(zs):
        for iy, y in enumerate(ys):
            for ix, x in enumerate(xs):
                ops.node(nid(ix, iy, iz, nx, ny), float(x), float(y), float(z))

def conn(ix, iy, iz, nx, ny):
    return (nid(ix, iy, iz, nx, ny), nid(ix + 1, iy, iz, nx, ny), nid(ix + 1, iy + 1, iz, nx, ny),
            nid(ix, iy + 1, iz, nx, ny), nid(ix, iy, iz + 1, nx, ny), nid(ix + 1, iy, iz + 1, nx, ny),
            nid(ix + 1, iy + 1, iz + 1, nx, ny), nid(ix, iy + 1, iz + 1, nx, ny))

def bricks(nx, ny, nz, mat, opts, seed=2606):
    cells = [(ix, iy, iz) for iz in range(nz) for iy in range(ny) for ix in range(nx)]
    order = list(range(len(cells)))
    random.Random(seed).shuffle(order)
    for t0, c in enumerate(order):
        ops.element("LadrunoBrick", t0 + 1, *conn(*cells[c], nx, ny), mat, *opts)
    return len(cells)

def disp_digest():
    return [x.hex() for n in sorted(ops.getNodeTags()) for x in ops.nodeDisp(n)]

def ele_out(tags, what):
    out = []
    for e in tags:
        try:
            out.append([float(v).hex() for v in ops.eleResponse(e, *what)])
        except Exception:
            out.append(None)
    return out

steps, eout, nele = [], None, 0
ops.wipe()

if deck == "d1a":
    nx, ny, nz = 3, 3, 6
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    hex_nodes([4.0 * i / nx for i in range(nx + 1)], [4.0 * j / ny for j in range(ny + 1)],
              [8.0 * k / nz for k in range(nz + 1)])
    for iz in range(nz + 1):
        for iy in range(ny + 1):
            for ix in range(nx + 1):
                n = nid(ix, iy, iz, nx, ny)
                if iz == 0:
                    ops.fix(n, 1, 1, 1)
                elif iy in (0, ny):
                    ops.fix(n, 0, 1, 0)
    for iz in range(1, nz + 1):
        m = nid(0, 0, iz, nx, ny)
        for iy in range(ny + 1):
            for ix in range(nx + 1):
                n = nid(ix, iy, iz, nx, ny)
                if n != m:
                    ops.equalDOF(m, n, 1, 3)
    ops.nDMaterial("LadrunoSANISAND", 1, *SAN, 129, 0, 1, 1e-7, 1e-4)
    nele = bricks(nx, ny, nz, 1, ["-formulation", "bbar", "-b", 0.0, 0.0, -2.0 * 9.81])
    ops.ladrunoThreads(nthreads)
    ops.updateMaterialStage("-material", 1, "-stage", 0)
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    a = (4.0 / nx) * (4.0 / ny)
    for iy in range(ny):
        for ix in range(nx):
            for n in (nid(ix, iy, nz, nx, ny), nid(ix + 1, iy, nz, nx, ny),
                      nid(ix + 1, iy + 1, nz, nx, ny), nid(ix, iy + 1, nz, nx, ny)):
                ops.load(n, 0.0, 0.0, -100.0 * a / 4.0)
    ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("BandGeneral")
    ops.test("NormDispIncr", 1e-8, 25); ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0); ops.analysis("Static")
    r = ops.analyze(1)
    steps.append([r, ops.getTime().hex(), disp_digest()])
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    ops.loadConst("-time", 0.0)
    ops.wipeAnalysis()
    ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("BandGeneral")
    ops.test("NormDispIncr", 1e-6, 45); ops.algorithm("KrylovNewton", "-maxDim", 20)
    ops.integrator("Newmark", 0.5, 0.25); ops.analysis("Transient")
    dt = 0.01
    ts_t = [i * dt for i in range(cfg["nsteps"] + 4)]
    ops.timeSeries("Path", 2, "-time", *ts_t, "-values",
                   *[3.5 * math.sin(2.0 * math.pi * 2.0 * t) for t in ts_t])
    ops.pattern("UniformExcitation", 2, 1, "-accel", 2)
    for s in range(cfg["nsteps"]):
        r = ops.analyze(1, dt)
        steps.append([r, ops.getTime().hex(), disp_digest()])
    eout = ele_out(range(1, nele + 1), ("stresses",))

elif deck == "crush":
    # WP-259's `3dcr` prism (known to refuse past the crush) on LadrunoBrick std
    L, Bw, Hd, NX, NY, NZ = 400.0, 100.0, 100.0, 12, 2, 4
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    hex_nodes([L * i / NX for i in range(NX + 1)], [Bw * j / NY for j in range(NY + 1)],
              [Hd * k / NZ for k in range(NZ + 1)])
    ops.nDMaterial("LadrunoConcrete3D", 1, 30000.0, 0.2, 30.0, 3.0, 0.1, 5.0, "-lch", 50.0)
    nele = bricks(NX, NY, NZ, 1, ["-formulation", "std"])
    for k in range(NZ + 1):
        for j in range(NY + 1):
            ops.fix(nid(0, j, k, NX, NY), 1, 1, 1)
    m = nid(NX, 0, 0, NX, NY)
    ops.ladrunoThreads(nthreads)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for k in range(NZ + 1):
        for j in range(NY + 1):
            n = nid(NX, j, k, NX, NY)
            if n != m:
                ops.equalDOF(m, n, 1)
    ops.load(m, -1.0, 0.0, 0.0)
    ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("BandGeneral")
    ops.test("FixedNumIter", 8, 0); ops.algorithm("Newton")
    ops.integrator("DisplacementControl", m, 1, -0.12); ops.analysis("Static")
    for s in range(cfg["nsteps"]):
        r = ops.analyze(1)
        steps.append([r, ops.getLoadFactor(1).hex(), disp_digest()])
    eout = ele_out(range(1, nele + 1), ("stresses",))

elif deck == "d1b":
    nx, ny, nz = 3, 3, 6
    B, D, H = 300.0, 300.0, 900.0
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    hex_nodes([B * i / nx for i in range(nx + 1)], [D * j / ny for j in range(ny + 1)],
              [H * k / nz for k in range(nz + 1)])
    for iy in range(ny + 1):
        for ix in range(nx + 1):
            ops.fix(nid(ix, iy, 0, nx, ny), 1, 1, 1)
    top = nid(0, 0, nz, nx, ny)
    for iy in range(ny + 1):
        for ix in range(nx + 1):
            n = nid(ix, iy, nz, nx, ny)
            if n != top:
                ops.equalDOF(top, n, 1, 2, 3)
    ops.nDMaterial("LadrunoConcrete3D", 1, 30000.0, 0.2, 35.0, 3.0, 0.14, 35.0,
                   "-lch", H / nz, "-rho", 2.4e-9)
    nele = bricks(nx, ny, nz, 1, ["-formulation", "bbar"])
    ops.ladrunoThreads(nthreads)
    ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("BandGeneral")
    if True:
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(top, 0.0, 0.0, -0.05 * 35.0 * B * D)
        ops.test("NormDispIncr", 1e-7, 25); ops.algorithm("Newton")
        ops.integrator("LoadControl", 1.0); ops.analysis("Static")
        r = ops.analyze(1)
        steps.append([r, ops.getLoadFactor(1).hex(), disp_digest()])
        ops.loadConst("-time", 0.0)
        ops.wipeAnalysis()
        ops.timeSeries("Linear", 2)
        ops.pattern("Plain", 2, 2)
        ops.load(top, 1.0e5, 0.0, 0.0)
        ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("BandGeneral")
        ops.test("NormDispIncr", 1e-6, 60); ops.algorithm("KrylovNewton", "-maxDim", 20)
        ops.integrator("DisplacementControl", top, 1, 0.08); ops.analysis("Static")
        pat = 2
    for s in range(cfg["nsteps"]):
        r = ops.analyze(1)
        steps.append([r, ops.getLoadFactor(pat).hex(), disp_digest()])
    eout = ele_out(range(1, nele + 1), ("stresses",))

elif deck == "d3c":
    nx, ny, nzb = 4, 4, 3
    dzs = [1.0] * nzb + [0.05] + [1.0] * nzb
    nz = len(dzs)
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    zs = [0.0]
    for dz in dzs:
        zs.append(zs[-1] + dz)
    hex_nodes([float(i) for i in range(nx + 1)], [float(j) for j in range(ny + 1)], zs)
    for iy in range(ny + 1):
        for ix in range(nx + 1):
            ops.fix(nid(ix, iy, 0, nx, ny), 1, 1, 1)
    ops.nDMaterial("ElasticIsotropic", 1, 1.0e8, 0.25, 2000.0)
    nele = bricks(nx, ny, nz, 1, ["-formulation", "bbar"])
    for iy in range(ny + 1):
        for ix in range(nx + 1):
            ops.setNodeVel(nid(ix, iy, nz, nx, ny), 3, -0.1, "-commit")
    ops.ladrunoThreads(nthreads)
    ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("BandGeneral")
    ops.test("NormDispIncr", 1e-10, 1); ops.algorithm("Linear")
    ops.integrator("CentralDifferenceSMSConsistent", 0.003); ops.analysis("Transient")
    for s in range(cfg["nsteps"]):
        r = ops.analyze(1, 0.0008)
        steps.append([r, ops.getTime().hex(), disp_digest()])
    eout = ele_out(range(1, nele + 1), ("stresses",))

elif deck.startswith("brick_"):
    var = deck[len("brick_"):]
    opts = {"std": ["-formulation", "std"], "bbar": ["-formulation", "bbar"],
            "uri": ["-formulation", "uri", "-hourglass", "viscous", "-lumped"],
            "urik": ["-formulation", "uri", "-hourglass", "stiffness"],
            "urip": ["-formulation", "uri", "-hourglass", "physical"],
            "ssp": ["-formulation", "ssp"], "eas": ["-formulation", "eas"],
            "sas": ["-formulation", "std"], "corot": ["-formulation", "std", "-geom", "corot"]}[var]
    nx, ny, nz = 8, 2, 3
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    hex_nodes([400.0 * i / nx for i in range(nx + 1)], [100.0 * j / ny for j in range(ny + 1)],
              [100.0 * k / nz for k in range(nz + 1)])
    for iz in range(nz + 1):
        for iy in range(ny + 1):
            ops.fix(nid(0, iy, iz, nx, ny), 1, 1, 1)
    if var == "sas":
        ops.nDMaterial("LadrunoSANISAND", 1, *SAN, 129, 0, 1, 1e-7, 1e-4)
    else:
        ops.nDMaterial("ElasticIsotropic", 1, 30000.0, 0.2, 2.4e-9)
    nele = bricks(nx, ny, nz, 1, opts)
    ops.ladrunoThreads(nthreads)
    tip = [nid(nx, iy, iz, nx, ny) for iz in range(nz + 1) for iy in range(ny + 1)]
    m = nid(nx, 0, nz, nx, ny)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for n in tip:
        if n != m:
            ops.equalDOF(m, n, 3)
    ops.load(m, 0.0, 0.0, -1.0e9 if var == "uri" else -1.0)
    ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("BandGeneral")
    ops.test("NormDispIncr", 1e-9, 30); ops.algorithm("Newton")
    if var == "uri":   # viscous hourglass control is the explicit form: central difference
        ops.algorithm("Linear")
        ops.integrator("CentralDifference"); ops.analysis("Transient")
    else:
        ops.integrator("DisplacementControl", m, 3, -0.01 if var == "sas" else -0.2)
        ops.analysis("Static")
    for s in range(cfg["nsteps"]):
        r = ops.analyze(1, 5.0e-6) if var == "uri" else ops.analyze(1)
        steps.append([r, ops.getLoadFactor(1).hex(), disp_digest()])
    eout = ele_out(range(1, nele + 1), ("stresses",))

elif deck.startswith("d4"):
    three = deck in ("d4_3d", "d4fail")
    ops.model("basic", "-ndm", 3 if three else 2, "-ndf", 3 if three else 2)
    if deck == "d4dp":
        ops.nDMaterial("DruckerPrager", 1, 6.7e7, 5.0e7, 2.0e4, 0.2, 0.2, 0.0, 0.0, 0.0, 0.0,
                       0.0, 0.0, 1000.0)
    else:
        ops.nDMaterial("ElasticIsotropic", 1, 1.2e8, 0.2, 1000.0)
    if three:
        ops.mpm("grid", 232, "-origin", 0.0, -2.0, -1.0, "-h", 0.25, "-cells", 16, 12, 10,
                "-basis", "gimp")
        ops.mpm("mode", "implicit")
        ops.mpm("body", 1, "box", 0.0, 0.0, 0.0, 2.5, 0.5, 0.5, "-ppc", 2, "-mat", 1,
                "-rho", 1000.0)
        ops.mpm("fix", "xmin", "xyz")
        ops.mpm("gravity", 0.0, -10.0, 0.0)
    else:
        ops.mpm("grid", 232, "-origin", 0.0, -4.0, "-h", 0.25, "-cells", 44, 22, "-basis", "gimp")
        ops.mpm("mode", "implicit")
        ops.mpm("body", 1, "box", 0.0, 0.0, 10.0, 1.0, "-ppc", 2, "-mat", 1, "-rho", 1000.0)
        ops.mpm("fix", "xmin", "xy")
        ops.mpm("gravity", 0.0, -10.0)
    if deck == "d4fail":
        ops.mpm("debug", "failAttempt", 2, 1)
    ops.ladrunoThreads(nthreads)
    ops.constraints("Plain"); ops.numberer("RCM"); ops.system("BandGeneral")
    ops.test("NormDispIncr", 1e-9, 25); ops.algorithm("Newton")
    ops.integrator("Newmark", 0.5, 0.25); ops.analysis("Transient")
    for s in range(cfg["nsteps"]):
        r = ops.mpm("analyze", 1, 0.01)
        r = r if isinstance(r, int) else (r[0] if isinstance(r, (list, tuple)) and r else 0)
        steps.append([r, float(ops.getTime()).hex(),
                      [float(v).hex() for f in ("x", "v", "sig")
                       for v in ops.mpm("particleData", f)]])
    nele = len(list(ops.mpm("particleData", "id")))

elif deck == "d5":
    nstrips, nel = 12, 16
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    b, h, H = 457.2, 457.2, 2946.4
    for i in range(nel + 1):
        ops.node(i + 1, 0.0, 0.0, H * i / nel)
    ops.fix(1, 1, 1, 1, 1, 1, 1)
    fc = 21.1
    ops.nDMaterial("LadrunoMCFTStrip", 1, fc, fc * 1.15, 0.0024, 0.018,
                   "-crackSpacing", 200.0, 200.0, "-ties", 0.0017, 476.0, 710.0,
                   "-cyclicDegradation", 300.0)
    ops.nDMaterial("LadrunoMCFTStrip", 2, fc, fc, 0.0020, 0.005,
                   "-crackSpacing", 200.0, 200.0, "-cyclicDegradation", 300.0)
    ops.uniaxialMaterial("LadrunoMCFTSteel", 10, 441.0, 645.0)
    ops.nDMaterial("LadrunoUniaxialFiber", 3, 10)
    dy = h / nstrips
    ops.section("LadrunoNDFiber", 1, "-shearProfile", "parabolic", "-shearDepth", h, b,
                "-shearResultant", "modelC", "-noCentroid")
    for s in range(nstrips):
        yc = -0.5 * h + (s + 0.5) * dy
        mc = 1 if abs(yc) <= (0.5 * h - 38.0) else 2
        for zf in (-0.25 * b, 0.25 * b):
            ops.fiber(yc, zf, 0.5 * b * dy, mc)
    for yb, zb in ((-175.0, -175.0), (-175.0, 0.0), (-175.0, 175.0), (0.0, -175.0),
                   (0.0, 175.0), (175.0, -175.0), (175.0, 0.0), (175.0, 175.0)):
        ops.fiber(yb, zb, 645.0, 3)
    ops.geomTransf("Linear", 1, 0.0, 1.0, 0.0)
    ops.beamIntegration("Lobatto", 1, 1, 5)
    order = list(range(nel))
    random.Random(2605).shuffle(order)
    for t0, e in enumerate(order):
        ops.element("LadrunoForceBeamColumn", t0 + 1, e + 1, e + 2, 1, 1,
                    "-iter", 30, 1e-12, "-monolithic", "-monoAccept", 10e3, 10e6, 1e-2)
    nele = nel
    ops.ladrunoThreads(nthreads)
    top = nel + 1
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(top, 0.0, 0.0, -0.15 * fc * b * h, 0.0, 0.0, 0.0)
    ops.constraints("Plain"); ops.numberer("Plain"); ops.system("BandGeneral")
    ops.test("NormDispIncr", 1e-7, 25); ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0); ops.analysis("Static")
    r = ops.analyze(1)
    steps.append([r, ops.getLoadFactor(1).hex(), disp_digest()])
    ops.loadConst("-time", 0.0)
    ops.wipeAnalysis()
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    ops.load(top, 1.0e5, 0.0, 0.0, 0.0, 0.0, 0.0)
    ops.constraints("Plain"); ops.numberer("Plain"); ops.system("BandGeneral")
    ops.test("NormDispIncr", 1e-6, 40); ops.algorithm("KrylovNewton")
    ops.integrator("DisplacementControl", top, 1, 0.5); ops.analysis("Static")
    for s in range(cfg["nsteps"]):
        r = ops.analyze(1)
        steps.append([r, ops.getLoadFactor(2).hex(), disp_digest()])
    eout = [ele_out(range(1, nele + 1), ("force",)),
            ele_out(range(1, nele + 1), ("section", 1, "force"))]

ops.ladrunoThreads(1)
print("RESULT " + json.dumps({"build": ops.ladrunoBuild(), "steps": steps, "eout": eout,
                              "nele": nele}))
'''

# deck -> (steps, loops that must announce THREADED besides update, expected outcome)
#   outcome "ok": every step converges; "fail": at least one step refused
DECKS = {
    "d1a": (5, ("tangent", "residual"), "ok"),
    "d1b": (5, ("tangent", "residual"), "ok"),
    "d3c": (12, ("residual",), "ok"),
    # the profiled d4 (2D ElasticIsotropic): the PlaneStrain copy (ElasticIsotropicPlaneStrain2D)
    # answers Update but not Form (class-wide D / sigma), so the point truthfully refuses
    "d4": (4, (), "serial"),
    "d4_3d": (4, ("tangent", "residual"), "ok"),
    "d4dp": (4, ("tangent", "residual"), "ok"),
    "d4fail": (4, ("tangent", "residual"), "retry"),
    "d5": (5, ("tangent", "residual"), "ok"),
    "brick_std": (4, ("tangent", "residual"), "ok"),
    "brick_bbar": (4, ("tangent", "residual"), "ok"),
    "brick_uri": (20, ("residual",), "ok"),
    "brick_urik": (4, ("tangent", "residual"), "ok"),
    "brick_urip": (4, ("tangent", "residual"), "ok"),
    "brick_ssp": (4, ("tangent", "residual"), "ok"),
    "brick_eas": (4, ("tangent", "residual"), "ok"),
    "brick_sas": (4, ("tangent", "residual"), "ok"),
    "crush": (9, ("tangent", "residual"), "fail"),
    "corot": (3, (), "serial"),
}

BRICK_WARN = "the material REFUSED the trial strain"
BRICK_SUPPRESSED = "further trial-strain refusal reports suppressed"
_COUNTED = (BRICK_WARN, BRICK_SUPPRESSED, "trial refused:", "a particle material refused")


def run_deck(deck, nthreads):
    cfg = {"deck": "brick_corot" if deck == "corot" else deck, "threads": nthreads,
           "nsteps": DECKS[deck][0]}
    code, out = run_python_script(_CHILD, argv=[_DIST_BIN, _TESTS, json.dumps(cfg)],
                                  timeout=1200)
    assert code == 0, out[-3000:]
    res = [ln for ln in out.splitlines() if ln.startswith("RESULT ")]
    assert res, out[-3000:]
    return json.loads(res[-1][len("RESULT "):]), out


def digest_of(res, text):
    """What must be identical at every thread count."""
    return [res["steps"], res["eout"], [text.count(w) for w in _COUNTED]]


def threaded_lines(deck, n, nele):
    want = ["element update loop THREADED on %d threads (%d elements)" % (n, nele)]
    for loop in DECKS[deck][1]:
        want.append("element %s loop threaded on %d threads: %d of %d FE_Elements computed "
                    "in parallel" % (loop, n, nele, nele))
    return want


@pytest.mark.parametrize("deck", sorted(DECKS))
def test_threaded_equal_serial(deck):
    if len(_THREADS) < 2:
        pytest.skip("single hardware thread")
    base, text1 = run_deck(deck, 1)
    rcs = [st[0] for st in base["steps"]]
    outcome = DECKS[deck][2]
    if outcome in ("ok", "serial"):
        assert all(r == 0 for r in rcs), (deck, rcs, text1[-3000:])
    elif outcome == "retry":
        assert all(r == 0 for r in rcs), (deck, rcs)
        assert "is made to fail before commit" in text1, (deck, "failAttempt never fired")
    else:
        assert any(r < 0 for r in rcs), (deck, rcs)
        assert text1.count(BRICK_WARN) == 10 and text1.count(BRICK_SUPPRESSED) == 1, \
            (deck, text1.count(BRICK_WARN), text1[-3000:])
    # the push moved: the last step's digest differs from the first
    assert base["steps"][0][2] != base["steps"][-1][2], deck
    ref = digest_of(base, text1)
    for n in _THREADS[1:]:
        got, text = run_deck(deck, n)
        assert got["build"] == base["build"]
        for s, (a, b) in enumerate(zip(base["steps"], got["steps"])):
            assert a[0] == b[0] and a[1] == b[1], (deck, n, s, a[:2], b[:2])
            assert a[2] == b[2], (deck, n, "state differs at step %d" % s)
        assert got["eout"] == base["eout"], (deck, n, "element output differs")
        assert digest_of(got, text) == ref, (deck, n, "counted prints differ")
        if outcome == "serial":
            # a refused opt-in (LadrunoBrick -geom corot; the 2D elastic MPM point): the loop
            # says so and runs serial
            assert "is not on the thread-safe allowlist" in text, (deck, n, text[-3000:])
            assert "update loop THREADED" not in text, (deck, n)
            continue
        for w in threaded_lines(deck, n, got["nele"]):
            assert w in text, (deck, n, w, text[-4000:])
        assert "PARTLY threaded" not in text, (deck, n, text[-4000:])
