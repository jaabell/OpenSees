"""M1-style harness (WP-272, D-SAN): does the dual SANISAND tangent cut global Newton iterations?

Runs LadrunoSANISAND boundary-value decks with FREE equations under the same solver and the
tangent as the only difference:

  default   IntScheme 1, TanType 2, no -dualTangent: the LadrunoSANISAND parser default since
            WP-278, the dual with a safe first step: in each point's first real plastic step
            after the stage flip it hands out what `off` does. On these decks the step after
            the flip is a hold (||deps|| ~1e-19), so push step 1 must run bit for bit as `off`,
            and the rest is the dual from there
  dual      the same + `-dualTangent on`: the Dual<6> algorithmic tangent of the executed chain
  off       the same + `-dualTangent off`: the substep-chained mCep_Consistent, the parser
            default before WP-278 (quirk WP-272-tantype2-chain-reset-by-drift-correction:
            ~(1+T) Cep)
  tan1      IntScheme 1, TanType 1: the continuum tangent at the end state (context only)

Decks (LoadControl only -- no DisplacementControl pseudo-time clock to confound the tangent):
  cube_mono   one stdBrick (8 GPs) drained "triaxial": symmetry planes x=0, y=0, z=0; confining
              pressure by nodal loads on the x=1, y=1 and top faces (elastic stage 0), stage flip,
              then the top face's u_z prescribed by sp under LoadControl (monotonic compression);
              the lateral faces stay free under constant pressure, so every step has free DOFs.
  cube_cyc    the same cube, cyclic u_z (three reversals).
  footing     a plane-strain strip footing: 12 x 6 `quad` (PlaneStrain) mesh, 6 m x 3 m, half-model
              (symmetry at x = 0), self-weight by element body force under elastic stage 0 plus a
              20 kPa surcharge, stage flip, then a strip load (B/2 = 0.5 m) by nodal forces ramped
              to 250 kPa under LoadControl.
A comparison is LIKE-FOR-LIKE only when both runs completed every step and their load-response
curves agree to --curve-tol (per case: 1e-3 of max |response| for the cube, 1e-2 for the footing,
whose loosest reachable residual tolerance already moves the settlement ~0.3 %): different equilibrium paths
make iteration counts incomparable (the WP-263 rule).

Solver (identical for every mode): constraints Transformation, numberer RCM, system UmfPack (the
SANISAND tangents are unsymmetric), test NormUnbalance <tol-rel * F_case> <maxit> (default 1e-4 (cube)
or 1e-3 (footing) of the deck's own force scale -- p0 x 1 m2 for the cube, the self-weight gamma V for the footing --
and 60). Tighter is UNREACHABLE at the default substep tolerance: the substepped return is only
piecewise smooth, with jumps of ~TolE |sigma| (1e-2 kPa at p ~ 100) where the substep record
changes, so the residual stalls there (quirk LEGACY-newton-cannot-reach-a-tight-normdispincr-on;
measured on the cube: 2.2e-3 kN at every tangent). `--honor-tolr 1e-8` shrinks the jumps (every
mode, -honorTolR 1) for a tighter like-for-like test. Algorithm Newton (full Newton: the tangent is re-formed every iteration, which is what measures
tangent quality). A failed step is retried with NewtonLineSearch / KrylovNewton / ModifiedNewton
and counted as failed (its entry in iters/step is maxit + 1); a step no fallback rescues ends the run.

Run after building, against the freshly built engine (the orchestrator; WP-272 does not build):

    py -3.12 -S tests/_testbed/sanisand_newton_count.py --dist dist/bin [--out m_san.json]
    py -3.12 -S tests/_testbed/sanisand_newton_count.py --dry-run          # no engine needed

`-S` keeps a site-packages .pth from importing another build's opensees (WP-175/176).
"""
import argparse
import json
import math
import os
import sys
import time

ALGOS_FALLBACK = ("NewtonLineSearch", "KrylovNewton", "ModifiedNewton")
MODES = ("default", "dual", "off", "tan1")
CURVE_TOL = 1.0e-3

# Gorini's calibrated set (tests/test_ladruno_sanisand.py::_PARAMS, kPa, P_atm = 101)
PARAMS = [264.32, 0.3129, 0.6944, 1.33090, 0.71, 0.027, 0.83, 0.45, 101.0, 0.005, 1.3, 0.968,
          3.5, 0.05, 5.75, 12.5, 1100.0, 1.7]

CASES = {
    # cube protocols: (target axial compression u_c = -(u_z - u_z0) in m, steps)
    # tol: the case's default NormUnbalance tolerance relative to fscale (override: --tol)
    "cube_mono": dict(kind="cube", p0=100.0, fscale=100.0, tol=1e-4, curve_tol=1e-3, protocol=[(0.02, 100)]),
    "cube_cyc":  dict(kind="cube", p0=100.0, fscale=100.0, tol=1e-4, curve_tol=1e-3,
                      protocol=[(0.004, 40), (0.001, 30), (0.006, 50), (0.003, 30)]),
    # the footing's residual chatters at ~0.2 kN (5e-4 gamma V) under EVERY tangent and even
    # with -honorTolR 1e-7 (Gauss points near the footing edge flip the alpha_in reversal test
    # between iterates): 1e-3 gamma V is the tightest tolerance every mode reaches
    # and at that tolerance the converged settlement itself moves ~0.2-0.3 % between
    # tangents (TanType 2 vs 1 at 250 kPa: 5.149 vs 5.160 mm, f0b9a1df), so its curve
    # tolerance is 1e-2. 250 kPa: TanType 2 already climbs to 61 iterations (step 48)
    # and takes 27 s against TanType 1's 3 s; past ~300 kPa it no longer finishes.
    "footing":   dict(kind="footing", q0=20.0, fscale=1.7 * 9.81 * 6.0 * 3.0, tol=1e-3, curve_tol=1e-2,
                      protocol=[(250.0, 50)]),
}


HONOR_TOLR = [None]   # --honor-tolr X: every mode runs `-honorTolR 1` with TolR = X


def material_args(mode, tag=1):
    tolr = HONOR_TOLR[0] if HONOR_TOLR[0] is not None else 1e-7
    a = ["LadrunoSANISAND", tag, *PARAMS, 1, 1 if mode == "tan1" else 2, 1, 1e-7, tolr]
    if HONOR_TOLR[0] is not None:
        a += ["-honorTolR", 1]
    if mode == "dual":
        a += ["-dualTangent", "on"]
    elif mode == "off":                    # WP-278: the pre-WP-278 default, named explicitly
        a += ["-dualTangent", "off"]
    return a


TEST = ["NormUnbalance"]


def _solver(ops, tol, maxit, algorithm):
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test(TEST[0], tol, maxit, 0)
    ops.algorithm(algorithm)
    ops.analysis("Static")


def _step(ops, algorithm, log):
    ok = ops.analyze(1)
    it = ops.testIter()
    if ok == 0:
        return True, it, None
    for alg in ALGOS_FALLBACK:
        ops.algorithm(alg)
        ok = ops.analyze(1)
        ops.algorithm(algorithm)
        if ok == 0:
            return True, it, (alg, ops.testIter())
    return False, it, None


# ---------------------------------------------------------------------- cube
_CUBE = {1: (0, 0, 0), 2: (1, 0, 0), 3: (1, 1, 0), 4: (0, 1, 0),
         5: (0, 0, 1), 6: (1, 0, 1), 7: (1, 1, 1), 8: (0, 1, 1)}


def run_cube(ops, case, mode, tol, maxit, algorithm):
    c = CASES[case]
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for n, (x, y, z) in _CUBE.items():
        ops.node(n, float(x), float(y), float(z))
        ops.fix(n, 1 if x == 0 else 0, 1 if y == 0 else 0, 1 if z == 0 else 0)
    ops.nDMaterial(*material_args(mode))
    ops.element("stdBrick", 1, 1, 2, 3, 4, 5, 6, 7, 8, 1)
    # confinement: p0 on the x=1, y=1, z=1 faces (each face 1 m2, 4 nodes)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    f = c["p0"] / 4.0
    for n, (x, y, z) in _CUBE.items():
        ops.load(n, -f if x == 1 else 0.0, -f if y == 1 else 0.0, -f if z == 1 else 0.0)
    _solver(ops, tol, maxit, algorithm)
    ops.integrator("LoadControl", 0.1)
    ops.updateMaterialStage("-material", 1, "-stage", 0)
    for _ in range(10):
        assert ops.analyze(1) == 0, "confinement failed"
    ops.loadConst("-time", 0.0)
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    ops.analyze(1)          # the flip settles at constant load
    ops.loadConst("-time", 0.0)
    # axial: top u_z = u_z0 - lambda (sp values are ABSOLUTE: a Path series carries the
    # offset), the lateral faces stay under p0
    uz0 = ops.nodeDisp(5, 3)
    ops.timeSeries("Path", 2, "-time", 0.0, 1.0e3, "-values", uz0, uz0 - 1.0e3)
    ops.pattern("Plain", 2, 2)
    for n in (5, 6, 7, 8):
        ops.sp(n, 3, 1.0)
    iters, failed, rescued, curve = [], [], [], []
    cur, step, stopped = 0.0, 0, None
    t0 = time.perf_counter()
    for target, n in c["protocol"]:
        ops.integrator("LoadControl", (target - cur) / n)
        for _ in range(n):
            step += 1
            ok, it, resc = _step(ops, algorithm, None)
            if not ok:
                stopped = (step, target, cur)
                break
            if resc is not None:
                failed.append(step)
                rescued.append((step,) + resc)
                it = maxit + 1
            iters.append(it)
            ops.reactions()
            q = -sum(ops.nodeReaction(k, 3) for k in (5, 6, 7, 8))
            curve.append((uz0 - ops.nodeDisp(5, 3), q, ops.nodeDisp(2, 1)))
        if stopped:
            break
        cur = target
    return iters, failed, rescued, curve, stopped, time.perf_counter() - t0


# ------------------------------------------------------------------- footing
def run_footing(ops, case, mode, tol, maxit, algorithm, nx=12, ny=6, W=6.0, H=3.0, Bh=0.5):
    c = CASES[case]
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    nid, k = {}, 1
    for j in range(ny + 1):
        for i in range(nx + 1):
            nid[(i, j)] = k
            ops.node(k, i * W / nx, j * H / ny)
            k += 1
    ops.nDMaterial(*material_args(mode))
    rho, g = PARAMS[-1], 9.81
    eid = 1
    for j in range(ny):
        for i in range(nx):
            ops.element("quad", eid, nid[(i, j)], nid[(i + 1, j)], nid[(i + 1, j + 1)], nid[(i, j + 1)],
                        1.0, "PlaneStrain", 1, 0.0, 0.0, 0.0, -rho * g)
            eid += 1
    for (i, j), n in nid.items():
        if j == 0:
            ops.fix(n, 1, 1)
        elif i == 0 or i == nx:
            ops.fix(n, 1, 0)
    top = [nid[(i, ny)] for i in range(nx + 1)]
    dx = W / nx
    # stage 0: self-weight (element body force) + the surcharge
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for i, n in enumerate(top):
        trib = dx * (0.5 if i in (0, nx) else 1.0)
        ops.load(n, 0.0, -c["q0"] * trib)
    _solver(ops, tol, maxit, algorithm)
    ops.integrator("LoadControl", 0.1)
    ops.updateMaterialStage("-material", 1, "-stage", 0)
    for _ in range(10):
        assert ops.analyze(1) == 0, "gravity failed"
    ops.loadConst("-time", 0.0)
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    ops.analyze(1)
    ops.loadConst("-time", 0.0)
    # the strip: nodes with x <= Bh carry the footing pressure (tributary)
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    loaded = []
    for i, n in enumerate(top):
        x = i * dx
        if x <= Bh + 1e-9:
            trib = dx * (0.5 if (i == 0 or abs(x - Bh) < 1e-9) else 1.0)
            ops.load(n, 0.0, -trib)
            loaded.append(n)
    u0 = ops.nodeDisp(top[0], 2)
    iters, failed, rescued, curve = [], [], [], []
    cur, step, stopped = 0.0, 0, None
    t0 = time.perf_counter()
    for target, n in c["protocol"]:
        ops.integrator("LoadControl", (target - cur) / n)
        for _ in range(n):
            step += 1
            ok, it, resc = _step(ops, algorithm, None)
            if not ok:
                stopped = (step, target, cur)
                break
            if resc is not None:
                failed.append(step)
                rescued.append((step,) + resc)
                it = maxit + 1
            iters.append(it)
            curve.append((ops.getTime(), -(ops.nodeDisp(top[0], 2) - u0)))
        if stopped:
            break
        cur = target
    return iters, failed, rescued, curve, stopped, time.perf_counter() - t0


def run_one(ops, case, mode, tol_rel, maxit, algorithm):
    fn = run_cube if CASES[case]["kind"] == "cube" else run_footing
    if tol_rel is None:
        tol_rel = CASES[case]["tol"]
    tol = tol_rel * (CASES[case]["fscale"] if TEST[0] == "NormUnbalance" else 1.0)
    iters, failed, rescued, curve, stopped, wall = fn(ops, case, mode, tol, maxit, algorithm)
    return dict(case=case, mode=mode, steps=len(iters), iters=iters, total=sum(iters),
                mean=(sum(iters) / len(iters)) if iters else float("nan"),
                max=max(iters) if iters else 0, failed=failed, rescued=rescued,
                stopped=stopped, wall_s=wall, curve=curve)


def compare(a, b, curve_tol):
    """(common steps, iters a, iters b, curve diff, like-for-like, why)."""
    n = min(a["steps"], b["steps"])
    col = 1
    vmax = max((abs(p[col]) for p in a["curve"][:n]), default=0.0) or 1.0
    dv = max((abs(p[col] - q[col]) for p, q in zip(a["curve"][:n], b["curve"][:n])), default=0.0) / vmax
    full = a["stopped"] is None and b["stopped"] is None
    like = full and dv <= curve_tol
    why = [] if like else ([] if full else ["stopped"]) + (["curves differ"] if dv > curve_tol else [])
    return n, sum(a["iters"][:n]), sum(b["iters"][:n]), dv, like, why


def import_engine(dist):
    if dist:
        dist = os.path.abspath(dist)
        if hasattr(os, "add_dll_directory"):
            os.add_dll_directory(dist)
        sys.path.insert(0, dist)
    import opensees as ops   # the engine under test (no openseespy fallback: a wrong engine must fail)
    return ops


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--dist", default=None, help="directory holding opensees.pyd (e.g. dist/bin)")
    ap.add_argument("--cases", default=",".join(CASES), help="comma list of " + ", ".join(CASES))
    ap.add_argument("--modes", default=",".join(MODES), help="comma list of " + ", ".join(MODES))
    ap.add_argument("--test", default="NormUnbalance", help="NormUnbalance (default) or NormDispIncr")
    ap.add_argument("--honor-tolr", type=float, default=None,
                    help="run every mode with -honorTolR 1 and this TolR (a smoother substep map)")
    ap.add_argument("--tol", type=float, default=None,
                    help="NormUnbalance: relative to the case's force scale (default: the case's own, "
                         "cube 1e-4, footing 1e-3); NormDispIncr: absolute (m)")
    ap.add_argument("--maxit", type=int, default=60)
    ap.add_argument("--algorithm", default="Newton")
    ap.add_argument("--curve-tol", type=float, default=None,
                    help="max |response diff| / max |response| for like-for-like (default per case: cube 1e-3, footing 1e-2)")
    ap.add_argument("--strict", action="store_true",
                    help="exit 1 when dual/off is not like-for-like, or (WP-278) the default's push "
                         "step 1 is not off's bit for bit, or the default does not leave off's path after it")
    ap.add_argument("--out", default=None, help="write the full result (per-step iterations) as JSON")
    ap.add_argument("--dry-run", action="store_true", help="print the plan; import no engine")
    args = ap.parse_args(argv)
    TEST[0] = args.test
    HONOR_TOLR[0] = args.honor_tolr
    cases = [c.strip() for c in args.cases.split(",") if c.strip()]
    modes = [m.strip() for m in args.modes.split(",") if m.strip()]
    for m in modes:
        if m not in MODES:
            ap.error(f"unknown mode {m!r}")
    for c in cases:
        if c not in CASES:
            ap.error(f"unknown case {c!r}")

    if args.dry_run:
        print(f"sanisand_newton_count dry run: test {args.test} {args.tol} {args.maxit}, "
              f"algorithm {args.algorithm}, system UmfPack, LoadControl")
        for c in cases:
            cc = CASES[c]
            print(f"  {c}: {cc['kind']}, protocol {cc['protocol']}, "
                  f"{sum(n for _, n in cc['protocol'])} steps")
        for m in modes:
            print(f"    {m:7s}: nDMaterial " + " ".join(str(x) for x in material_args(m)))
        return 0

    try:
        sys.stdout.reconfigure(line_buffering=True)   # progress is visible when redirected
    except Exception:
        pass
    ops = import_engine(args.dist)
    build_sha = ops.ladrunoBuild() if hasattr(ops, "ladrunoBuild") else "unknown"
    print(f"sanisand_newton_count: engine {getattr(ops, '__file__', '?')}  ladrunoBuild {build_sha}")
    print(f"solver: test {args.test} {args.tol if args.tol is not None else 'per-case'} {args.maxit}, algorithm {args.algorithm}")
    results = []
    for c in cases:
        for m in modes:
            r = run_one(ops, c, m, args.tol, args.maxit, args.algorithm)
            results.append(r)
            print(f"{c:10s} {m:7s} steps {r['steps']:4d}  iters {r['total']:6d}  mean {r['mean']:6.2f}  "
                  f"max {r['max']:4d}  failed {len(r['failed']):3d}  wall {r['wall_s']:8.2f} s"
                  + (f"  STOPPED at step {r['stopped'][0]}" if r["stopped"] else ""))
            print(f"    iters/step: {' '.join(str(i) for i in r['iters'])}")
            if r["rescued"]:
                print(f"    rescued: {r['rescued']}")
    print("\nsummary (dual vs off: the tangent is the only difference). LIKE-FOR-LIKE: both ran every step and")
    print("their load-response curves agree to the case's curve tolerance of max |response|; only then are")
    print("iterations and wall time compared:")
    summary, unlike = [], []
    for c in cases:
        d0 = next((r for r in results if r["case"] == c and r["mode"] == "off"), None)
        d1 = next((r for r in results if r["case"] == c and r["mode"] == "dual"), None)
        if d0 is None or d1 is None:
            continue
        ctol = args.curve_tol if args.curve_tol is not None else CASES[c]["curve_tol"]
        n, i0, i1, dv, like, why = compare(d0, d1, ctol)
        tag = "LIKE-FOR-LIKE" if like else "NOT like-for-like (" + ", ".join(why) + ")"
        if like:
            print(f"  {c:10s} iterations {i1}/{i0} = {(i1 / i0) if i0 else float('nan'):.3f} over {n} steps; "
                  f"wall {d1['wall_s']:.2f}/{d0['wall_s']:.2f} s; curve diff {dv:.2e}; failed "
                  f"{len(d1['failed'])}/{len(d0['failed'])}  {tag}")
        else:
            print(f"  {c:10s} curve diff {dv:.2e}; steps {d1['steps']}/{d0['steps']}; failed "
                  f"{len(d1['failed'])}/{len(d0['failed'])}  {tag} -- iterations NOT compared")
        summary.append(dict(case=c, iters_dual=i1, iters_off=i0, common_steps=n, curve_diff=dv,
                            wall_dual=d1["wall_s"], wall_off=d0["wall_s"], like_for_like=like, why=why))
        if not like:
            unlike.append(c)
    # WP-278: the parser default's push step 1 is the safe step (off's, bit for bit), and after
    # it the default runs the dual (so it leaves off's path)
    print("\nWP-278 default check (push step 1 == off bit for bit, then != off):")
    for c in cases:
        dd = next((r for r in results if r["case"] == c and r["mode"] == "default"), None)
        d1 = next((r for r in results if r["case"] == c and r["mode"] == "dual"), None)
        d0 = next((r for r in results if r["case"] == c and r["mode"] == "off"), None)
        if dd is None or d1 is None or d0 is None:
            continue
        same = (dd["iters"][:1] == d0["iters"][:1] and dd["curve"][:1] == d0["curve"][:1])
        differs = dd["iters"][1:] != d0["iters"][1:] or dd["curve"][1:] != d0["curve"][1:]
        print(f"  {c:10s} step 1 == off: {same}; then != off: {differs} "
              f"(iterations default {dd['total']}, dual {d1['total']}, off {d0['total']})")
        summary.append(dict(case=c, check="wp278_default", first_step_equals_off=same,
                            default_differs_from_off=differs))
        if not (same and differs):
            unlike.append(c + " (WP-278 default)")
    if args.out:
        with open(args.out, "w", encoding="utf-8") as fh:
            json.dump(dict(build=build_sha, tol=args.tol, maxit=args.maxit, algorithm=args.algorithm,
                           curve_tol=args.curve_tol, date=time.strftime("%Y-%m-%d"), summary=summary,
                           results=results), fh, indent=1)
        print(f"wrote {args.out}")
    if args.strict and unlike:
        print(f"--strict: not like-for-like: {', '.join(unlike)}")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
