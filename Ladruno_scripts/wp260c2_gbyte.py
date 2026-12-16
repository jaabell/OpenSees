"""WP-260c2 G-BYTE battery: LadrunoConcrete3D's lazy tangent vs a reference build.

Every case is one small finite-element run in a fresh child process (``python -S``, the given dist's
opensees.pyd). The digest is exact (``float.hex``): every step's return code and load factor, every node's
displacement after every step, and at the end every Gauss point's stress, strain, tangent, damage,
kappa_p, sub-incremented returns and final return failures, plus the number of return-map warnings the run
printed. ``tangentForms`` ([kernel trials, tangents formed], WP-260c2) is collected as a COUNT, outside the
digest (a reference build has no such response).

Hosts (N, mm, MPa; plain concrete):
  brick3d   stdBrick 400x100x100 cantilever, 12x2x4, pushed down at the tip (cracking)
  lbrick3d  the same mesh of LadrunoBrick -formulation bbar
  lbrickstd the same mesh of LadrunoBrick -formulation std
  brick3dc  the prism crushed axially (compressive hardening / damage)
  brick3dcr the prism pushed past the crush (return-map failures, refused steps)
  apex      a 2x2x2 stdBrick cube in equal triaxial extension (the tension apex/vertex return)
  pe        LadrunoQuad PlaneStrain cantilever (the 2D lazy view)
  ps        LadrunoQuad PlaneStress cantilever (the condensed view: stays eager)
  shell     ASDShellQ4 + LayeredShell wall (the PlateFiber view: condensed, stays eager)
  d1b       the WP-260 d1b deck at smoke size (LadrunoBrick bbar, Pardiso, axial preload, then KrylovNewton
            -maxDim 20 -reuseFactor 3 -reuseIter 8 under DisplacementControl)
Algorithms: Newton, ModifiedNewton, KrylovNewton -maxDim 20 -reuseFactor 3 -reuseIter 8 (factor reuse).

Usage (Python 3.12, the pyd's ABI):
  py -3.12 Ladruno_scripts/wp260c2_gbyte.py run <dist/bin> <out.json> [--flags "-eagerTangent"] [--only k1,k2]
  py -3.12 Ladruno_scripts/wp260c2_gbyte.py compare <ref.json> <new.json>
  py -3.12 Ladruno_scripts/wp260c2_gbyte.py counts <out.json>
``--flags`` appends nDMaterial options to every case (the lazy-vs-eager A/B inside one build).
tests/test_wp260c2_lazy_tangent.py imports this module.
"""
import json
import os
import subprocess
import sys
import tempfile

C3D = ["LadrunoConcrete3D", 30000.0, 0.2, 30.0, 3.0, 0.1, 5.0, "-lch", 50.0]

MATS = {
    "default": [],
    "implex": ["-implex"],
    "eta": ["-eta", 0.05],
    "refuse": ["-subIncr", "refuse"],
    "adaptive": ["-subIncr", "adaptive"],
}

KRYLOV = ["KrylovNewton", "-maxDim", 20, "-reuseFactor", 3, "-reuseIter", 8]
ALGS = {"newton": ["Newton"], "modnewton": ["ModifiedNewton"], "krylov": KRYLOV}

# host -> (push steps, displacement increment)
HOSTS = {
    "brick3d": (8, 0.03), "lbrick3d": (8, 0.03), "lbrickstd": (8, 0.03),
    "brick3dc": (8, 0.085), "brick3dcr": (9, 0.12), "apex": (10, 0.004),
    "pe": (8, 0.03), "ps": (8, 0.03), "shell": (8, 0.05), "d1b": (6, 0.08),
}


def _cases():
    out = []
    for host in HOSTS:
        for alg in ALGS:
            if host == "d1b" and alg != "krylov":
                continue
            out.append((host, alg, "default"))
    for host in ("brick3d", "lbrick3d", "ps", "shell"):
        for alg in ALGS:
            out.append((host, alg, "implex"))
    out += [("brick3d", "newton", "eta"), ("brick3d", "krylov", "eta"), ("pe", "newton", "eta"),
            ("brick3d", "newton", "refuse"), ("brick3dcr", "newton", "refuse"), ("brick3dcr", "krylov", "refuse"),
            ("brick3dc", "newton", "adaptive"), ("brick3dcr", "newton", "adaptive")]
    return ["%s/%s/%s" % c for c in out]


CASES = _cases()

CHILD = r'''
import json, os, sys
dist = sys.argv[1]
os.environ["PATH"] = dist + os.pathsep + os.environ.get("PATH", "")
os.add_dll_directory(dist)
sys.path.insert(0, dist)
import opensees as ops
cfg = json.loads(sys.argv[2])
host, alg, mat = cfg["host"], cfg["alg"], cfg["mat"]
n_push, ds = cfg["n_push"], cfg["ds"]
NL = 4
ops.wipe()
if host in ("brick3d", "lbrick3d", "lbrickstd", "brick3dc", "brick3dcr", "d1b"):
    if host == "d1b":
        NX, NY, NZ = 4, 4, 8
        L, Bw, Hd = 300.0, 300.0, 900.0
    else:
        NX, NY, NZ = 12, 2, 4
        L, Bw, Hd = 400.0, 100.0, 100.0
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    nid = lambda i, j, k: 1 + i + (NX + 1) * (j + (NY + 1) * k)
    for k in range(NZ + 1):
        for j in range(NY + 1):
            for i in range(NX + 1):
                ops.node(nid(i, j, k), i * L / NX, j * Bw / NY, k * Hd / NZ)
    if host == "d1b":
        ops.nDMaterial("LadrunoConcrete3D", 1, 30000.0, 0.2, 35.0, 3.0, 0.14, 35.0, "-lch", Hd / NZ, "-rho", 2.4e-9,
                       *mat[9:])
    else:
        ops.nDMaterial(mat[0], 1, *mat[1:])
    tag = 0
    for k in range(NZ):
        for j in range(NY):
            for i in range(NX):
                tag += 1
                conn = (nid(i, j, k), nid(i + 1, j, k), nid(i + 1, j + 1, k), nid(i, j + 1, k),
                        nid(i, j, k + 1), nid(i + 1, j, k + 1), nid(i + 1, j + 1, k + 1), nid(i, j + 1, k + 1))
                if host in ("lbrick3d", "d1b"):
                    ops.element("LadrunoBrick", tag, *conn, 1, "-formulation", "bbar")
                elif host == "lbrickstd":
                    ops.element("LadrunoBrick", tag, *conn, 1, "-formulation", "std")
                else:
                    ops.element("stdBrick", tag, *conn, 1)
    nele = tag
    gps = [(e, ("material", gp)) for e in range(1, nele + 1) for gp in range(1, 9)]
    nodes = [nid(i, j, k) for k in range(NZ + 1) for j in range(NY + 1) for i in range(NX + 1)]
    if host == "d1b":
        for j in range(NY + 1):
            for i in range(NX + 1):
                ops.fix(nid(i, j, 0), 1, 1, 1)
        master = nid(0, 0, NZ)
        for j in range(NY + 1):
            for i in range(NX + 1):
                if nid(i, j, NZ) != master:
                    ops.equalDOF(master, nid(i, j, NZ), 1, 2, 3)
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(master, 0.0, 0.0, -0.05 * 35.0 * L * Bw)
        ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("Pardiso")
        ops.test("NormDispIncr", 1e-7, 25); ops.algorithm("Newton"); ops.integrator("LoadControl", 1.0)
        ops.analysis("Static")
        pre = ops.analyze(1)
        ops.loadConst("-time", 0.0)
        ops.wipeAnalysis()
        ops.timeSeries("Linear", 2)
        ops.pattern("Plain", 2, 2)
        ops.load(master, 1.0e5, 0.0, 0.0)
        ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("Pardiso")
        ops.test("NormDispIncr", 1e-6, 60)
        ops.algorithm(*cfg["alg_args"])
        ops.integrator("DisplacementControl", master, 1, ds)
        ops.analysis("Static")
    else:
        for k in range(NZ + 1):
            for j in range(NY + 1):
                ops.fix(nid(0, j, k), 1, 1, 1)
        tip = [nid(NX, j, k) for k in range(NZ + 1) for j in range(NY + 1)]
        master, vdof = (nid(NX, 0, NZ), 3) if host not in ("brick3dc", "brick3dcr") else (nid(NX, 0, 0), 1)
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        for n in tip:
            if n != master:
                ops.equalDOF(master, n, vdof)
        ld = [0.0, 0.0, 0.0]
        ld[vdof - 1] = -1.0
        ops.load(master, *ld)
        pre = 0
elif host == "apex":
    N, Lc = 2, 100.0
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    nid = lambda i, j, k: 1 + i + (N + 1) * (j + (N + 1) * k)
    for k in range(N + 1):
        for j in range(N + 1):
            for i in range(N + 1):
                ops.node(nid(i, j, k), i * Lc / N, j * Lc / N, k * Lc / N)
    ops.nDMaterial(mat[0], 1, *mat[1:])
    tag = 0
    for k in range(N):
        for j in range(N):
            for i in range(N):
                tag += 1
                ops.element("stdBrick", tag, nid(i, j, k), nid(i + 1, j, k), nid(i + 1, j + 1, k), nid(i, j + 1, k),
                            nid(i, j, k + 1), nid(i + 1, j, k + 1), nid(i + 1, j + 1, k + 1), nid(i, j + 1, k + 1), 1)
    nele = tag
    gps = [(e, ("material", gp)) for e in range(1, nele + 1) for gp in range(1, 9)]
    nodes = [nid(i, j, k) for k in range(N + 1) for j in range(N + 1) for i in range(N + 1)]
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    # equal triaxial extension: the x/y/z = 0 faces on rollers, the x/y/z = L faces pulled by sp (strain driven)
    for n in nodes:
        x, y, z = ops.nodeCoord(n)
        fx = [1 if abs(x) < 1e-9 else 0, 1 if abs(y) < 1e-9 else 0, 1 if abs(z) < 1e-9 else 0]
        for d, c in enumerate((x, y, z)):
            if abs(c - Lc) < 1e-9:
                ops.sp(n, d + 1, ds * n_push)
        if any(fx):
            ops.fix(n, *fx)
    master, vdof, pre = None, None, 0
elif host in ("pe", "ps"):
    L, Hd, NX, NZ = 400.0, 100.0, 12, 6
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    nid = lambda i, k: 1 + i + (NX + 1) * k
    for k in range(NZ + 1):
        for i in range(NX + 1):
            ops.node(nid(i, k), i * L / NX, k * Hd / NZ)
    ops.nDMaterial(mat[0], 1, *mat[1:])
    tag = 0
    for k in range(NZ):
        for i in range(NX):
            tag += 1
            ops.element("LadrunoQuad", tag, nid(i, k), nid(i + 1, k), nid(i + 1, k + 1), nid(i, k + 1), 1,
                        "-thick", 100.0, "-type", "PlaneStrain" if host == "pe" else "PlaneStress")
    nele = tag
    for k in range(NZ + 1):
        ops.fix(nid(0, k), 1, 1)
    tip = [nid(NX, k) for k in range(NZ + 1)]
    master, vdof, pre = nid(NX, NZ), 2, 0
    gps = [(e, ("material", gp)) for e in range(1, nele + 1) for gp in range(1, 5)]
    nodes = [nid(i, k) for k in range(NZ + 1) for i in range(NX + 1)]
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for n in tip:
        if n != master:
            ops.equalDOF(master, n, vdof)
    ops.load(master, 0.0, -1.0)
else:                                                       # shell wall, PlateFiber view
    Lw, Hw, T, NX, NY = 1000.0, 1000.0, 150.0, 6, 6
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    nid = lambda i, k: 1 + i + (NX + 1) * k
    for k in range(NY + 1):
        for i in range(NX + 1):
            ops.node(nid(i, k), i * Lw / NX, k * Hw / NY, 0.0)
    ops.nDMaterial(mat[0], 1, *mat[1:])
    layers = []
    for _ in range(NL):
        layers += [1, T / NL]
    ops.section("LayeredShell", 1, NL, *layers)
    tag = 0
    for k in range(NY):
        for i in range(NX):
            tag += 1
            ops.element("ASDShellQ4", tag, nid(i, k), nid(i + 1, k), nid(i + 1, k + 1), nid(i, k + 1), 1)
    nele = tag
    for k in range(NY + 1):
        for i in range(NX + 1):
            ops.fix(nid(i, k), *((1, 1, 1, 1, 1, 1) if k == 0 else (0, 0, 1, 1, 1, 1)))
    tip = [nid(i, NY) for i in range(NX + 1)]
    master, vdof, pre = nid(0, NY), 1, 0
    gps = [(e, ("material", gp, "fiber", ly)) for e in range(1, nele + 1) for gp in range(1, 5)
           for ly in range(1, NL + 1)]
    nodes = [nid(i, k) for k in range(NY + 1) for i in range(NX + 1)]
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for n in tip:
        if n != master:
            ops.equalDOF(master, n, vdof)
    ops.load(master, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0)

if cfg.get("threads", 1) > 1:
    ops.ladrunoThreads(cfg["threads"])          # WP-107 / WP-192 threaded element loops (update, tangent, commit)
if host != "d1b":
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("BandGeneral")
    ops.test("NormDispIncr", 1.0e-8, 30)
    ops.algorithm(*cfg["alg_args"])
    if host == "apex":
        ops.integrator("LoadControl", 1.0 / n_push)
    else:
        ops.integrator("DisplacementControl", master, vdof, ds if host == "shell" else -ds)
    ops.analysis("Static")
steps = []
for s in range(n_push):
    r = ops.analyze(1)
    q = ops.getLoadFactor(1 if host != "d1b" else 2)
    steps.append([r, q.hex(), [x.hex() for n in nodes for x in ops.nodeDisp(n)]])
pts = {}
for what in ("stress", "strain", "tangent", "damage", "kappaP", "substeps", "returnFailures"):
    pts[what] = [[float(v).hex() for v in ops.eleResponse(e, *path, what)] for e, path in gps]
forms = [0.0, 0.0]
for e, path in gps:
    v = ops.eleResponse(e, *path, "tangentForms")
    if len(v) == 2:
        forms[0] += v[0]
        forms[1] += v[1]
print("RESULT " + json.dumps({"build": ops.ladrunoBuild(), "pre": pre, "steps": steps, "pts": pts,
                              "forms": forms, "ngp": len(gps)}))
'''


def case_cfg(key, extra_flags=(), threads=1):
    host, alg, mat = key.split("/")
    n_push, ds = HOSTS[host]
    return {"host": host, "alg": alg, "matkey": mat, "mat": C3D + MATS[mat] + list(extra_flags),
            "alg_args": ALGS[alg], "n_push": n_push, "ds": ds, "threads": threads}


def run_case(dist, key, extra_flags=(), timeout=1800, threads=1):
    """Run one case on `dist` (a dist/bin directory); return the child's RESULT dict (+ 'warnings')."""
    cfg = case_cfg(key, extra_flags, threads)
    fd, path = tempfile.mkstemp(suffix="_wp260c2_child.py")
    with os.fdopen(fd, "w") as f:
        f.write(CHILD)
    try:
        env = os.environ.copy()
        env.pop("PYTHONPATH", None)
        p = subprocess.run([sys.executable, "-S", path, os.path.abspath(dist), json.dumps(cfg)],
                           stdin=subprocess.DEVNULL, capture_output=True, text=True, timeout=timeout, env=env)
    finally:
        os.remove(path)
    out = p.stdout + p.stderr
    res = [ln for ln in p.stdout.splitlines() if ln.startswith("RESULT ")]
    if p.returncode != 0 or not res:
        raise RuntimeError("case %s failed (rc %s):\n%s" % (key, p.returncode, out[-4000:]))
    r = json.loads(res[-1][len("RESULT "):])
    r["warnings"] = sum(1 for ln in out.splitlines() if "return map did not converge" in ln)
    return r


def digest(r):
    """The compared part of a result: everything except the build stamp and the tangent counts."""
    return {k: r[k] for k in ("pre", "steps", "pts", "warnings")}


def diff(a, b):
    """'' when the two digests are bit-identical, else a short description of the first difference."""
    da, db = digest(a), digest(b)
    if da == db:
        return ""
    if da["pre"] != db["pre"]:
        return "preload return code %s vs %s" % (da["pre"], db["pre"])
    for i, (sa, sb) in enumerate(zip(da["steps"], db["steps"])):
        if sa != sb:
            what = "rc" if sa[0] != sb[0] else ("load factor" if sa[1] != sb[1] else "displacements")
            return "step %d: %s differ (rc %s vs %s)" % (i, what, sa[0], sb[0])
    for k in da["pts"]:
        if da["pts"][k] != db["pts"][k]:
            n = sum(1 for x, y in zip(da["pts"][k], db["pts"][k]) if x != y)
            return "Gauss-point %s differs at %d points" % (k, n)
    if da["warnings"] != db["warnings"]:
        return "warning count %d vs %d" % (da["warnings"], db["warnings"])
    return "digests differ"


def branches(r):
    """Which material branches a run crossed (from its end-of-run Gauss-point diagnostics and return codes)."""
    dmg = [[float.fromhex(v) for v in p] for p in r["pts"]["damage"]]
    sub = sum(float.fromhex(p[0]) for p in r["pts"]["substeps"] if p)
    fail = sum(float.fromhex(p[0]) for p in r["pts"]["returnFailures"] if p)
    wt = max((p[0] for p in dmg if p), default=0.0)
    wc = max((p[1] for p in dmg if len(p) > 1), default=0.0)
    return {"cracked": wt > 0.5, "dead": wt >= 0.998, "crushed": wc >= 0.998, "compDamage": wc > 0.05,
            "substeps": sub > 0, "returnFailures": fail > 0, "stepFailed": any(s[0] != 0 for s in r["steps"])}


def _main(argv):
    if len(argv) >= 3 and argv[0] == "run":
        dist, out = argv[1], argv[2]
        flags, only = [], CASES
        i = 3
        while i < len(argv):
            if argv[i] == "--flags":
                flags = argv[i + 1].split(); i += 2
            elif argv[i] == "--only":
                only = argv[i + 1].split(","); i += 2
            else:
                raise SystemExit("unknown option " + argv[i])
        res = {}
        if os.path.exists(out):
            with open(out) as f:
                res = json.load(f)
        for key in only:
            if key in res:
                continue
            res[key] = run_case(dist, key, flags)
            print("%-36s steps %s  forms %s" % (key, [s[0] for s in res[key]["steps"]], res[key]["forms"]),
                  flush=True)
            with open(out, "w") as f:
                json.dump(res, f)
        return 0
    if len(argv) >= 3 and argv[0] == "compare":
        with open(argv[1]) as f:
            ref = json.load(f)
        with open(argv[2]) as f:
            new = json.load(f)
        bad = 0
        n = 0
        seen = {}
        for key in sorted(new):
            rkey = key
            if rkey not in ref:
                continue
            n += 1
            d = diff(ref[rkey], new[key])
            br = branches(new[key])
            for k, v in br.items():
                seen[k] = seen.get(k, False) or v
            tag = ",".join(k for k, v in br.items() if v) or "elastic"
            print("%-6s %-36s vs %-30s [%s] %s" % ("OK" if not d else "DIFF", key, rkey, tag, d))
            bad += bool(d)
        print("compared %d cases, %d differ; branches crossed: %s" % (n, bad, seen))
        return 1 if bad else 0
    if len(argv) >= 2 and argv[0] == "counts":
        with open(argv[1]) as f:
            res = json.load(f)
        for key in sorted(res):
            print("%-36s trials %10.0f  tangents formed %10.0f" % (key, res[key]["forms"][0], res[key]["forms"][1]))
        return 0
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(_main(sys.argv[1:]))
