"""M1 harness (WP-263, decision D2): does the exact RC tangent cut global Newton iterations?

Runs existing LadrunoRCConcrete decks twice -- the default tangent (mode 0) and `-dualTangent`
(mode 3, one Dual<6> pass of the return map) -- with the SAME solver settings, and prints, per
case and tangent: Newton iterations per step, total iterations, failed steps (and the fallback
that rescued them), wall time, and `ladrunoBuild()`.

Decks (geometry, backbones and steel are tests/_testbed/rc_wall_harness.py's, imported, not
copied):
  panel_implicit  a 2x2 ASDShellQ4 / LayeredShell RC panel (4 concrete + 2 smeared Steel02 web
                  layers), base fixed, top edge tied to one control node, monotonic in-plane shear
                  by DisplacementControl to 1.5 mm. Implicit material: the consistent-vs-secant
                  question in its plain form.
  panel_implex    the same panel with -implex (the wall harness's robustness mode).
  wall_implex     the 4x4 squat-wall deck of rc_wall_harness.py (-beta -lublinerReduced -interlock
                  -cyclic -implex), its first cycles: amplitudes 0.3, 0.3, 0.6 mm.
Variants (review M2, 2026-11-29): `_noeas` (ASDShellQ4 -noeas), `_a0` (-implexAlpha 0) and `_sp`
(the top edge prescribed by sp, LoadControl). A comparison is LIKE-FOR-LIKE only when both runs
completed, their force-displacement curves agree to --curve-tol (1e-3 of max|V|), and the case has
no known confound:
  eas    ASDShellQ4's EAS state depends on the material tangent (quirk WP-196 follow-up), so the
         two runs solve different problems (panel_implicit: 191.09 vs 167.12 kN at 1.5 mm);
  clock  IMPL-EX under DisplacementControl reads the iterate's dlambda as its time step (quirk
         WP-217 follow-up), so no tangent captures the map executed.
The summary labels every case; --strict exits 1 when any is not like-for-like. The D2 numbers
(owner decision 2026-11-29: -dualTangent recommended, not the default) are the like-for-like
cases: panel_implicit_noeas 144 vs 1166, panel_implex_a0_noeas 166 vs 586, panel_implex_sp_noeas
174 vs 655 (dual vs default, total Newton iterations, 60 steps).
The wall stalls past first crack for a STRUCTURAL reason (quirk
LEGACY-cyclic-softening-rc-shell-wall-asdshellq4.md): a stall there is a finding to report, not
something the tangent is expected to fix.

Solver: `test NormDispIncr <tol> <maxIter>` (default 1e-8 mm, 200), `algorithm Newton` (full
Newton, the tangent re-formed every iteration -- what measures tangent quality; pass
--algorithm KrylovNewton for the wall harness's own setting). A step that fails is retried with
the wall harness's fallbacks (NewtonLineSearch, ModifiedNewton, Broyden) and counted as failed:
its entry in iters/step is the failed attempt's count (maxIter + 1), the rescue's own count is
listed under "rescued"; a step no fallback rescues ends that run.

Run after building, against the freshly built engine (the orchestrator; WP-263 does not build):

    py -3.12 -S tests/_testbed/rc_newton_count.py --dist dist/bin [--out m1.json]
    py -3.12 -S tests/_testbed/rc_newton_count.py --dry-run          # no engine needed

`-S` keeps a site-packages .pth from importing another build's opensees (WP-175/176); the harness
needs only the standard library and the engine.
"""
import argparse
import json
import os
import sys
import time

_HERE = os.path.dirname(os.path.abspath(__file__))
_TESTS = os.path.dirname(_HERE)
_REPO = os.path.dirname(_TESTS)

ALGOS_FALLBACK = ("NewtonLineSearch", "ModifiedNewton", "Broyden")


def _wall_constants():
    """The deck constants of rc_wall_harness.py, read without importing an engine."""
    import ast
    import operator
    ops_ = {ast.Add: operator.add, ast.Sub: operator.sub, ast.Mult: operator.mul, ast.Div: operator.truediv}

    def ev(n, env):   # numeric literals, + - * /, unary -, lists/tuples, names already read
        if isinstance(n, ast.Constant) and isinstance(n.value, (int, float)):
            return n.value
        if isinstance(n, ast.UnaryOp) and isinstance(n.op, ast.USub):
            return -ev(n.operand, env)
        if isinstance(n, ast.BinOp) and type(n.op) in ops_:
            return ops_[type(n.op)](ev(n.left, env), ev(n.right, env))
        if isinstance(n, (ast.List, ast.Tuple)):
            return [ev(e, env) for e in n.elts]
        if isinstance(n, ast.Name) and n.id in env:
            return env[n.id]
        raise ValueError(ast.dump(n))

    src = open(os.path.join(_HERE, "rc_wall_harness.py"), encoding="utf-8").read()
    out = {}
    for node in ast.parse(src).body:
        if isinstance(node, ast.Assign):
            try:
                val = ev(node.value, out)
            except ValueError:
                continue
            targets = node.targets[0].elts if isinstance(node.targets[0], ast.Tuple) else node.targets
            vals = val if isinstance(node.targets[0], ast.Tuple) else (val,)
            for t, v in zip(targets, vals):
                if isinstance(t, ast.Name):
                    out[t.id] = v
    return out


W = _wall_constants()

_PANEL = dict(nx=2, ny=2, flags=("-beta", "-lublinerReduced"), protocol=("mono", 1.5, 60))
_WALL = dict(nx=W["NX"], ny=W["NY"],
             flags=("-beta", "-lublinerReduced", "-interlock", "-cyclic", "-crackSpacing", 80.0, "-agg", 16.0),
             protocol=("cyclic", (0.3, 0.3, 0.6), 80))


def _case(base, implex, eas=True, control="disp", alpha=None):
    c = dict(base, implex=implex, eas=eas, control=control, alpha=alpha)
    # what makes a default-vs-dual comparison NOT like-for-like (review M2, 2026-11-29):
    #   eas   ASDShellQ4's AGQI/EAS condensation state depends on the material tangent (quirk
    #         WP-196): the two runs follow different equilibrium paths (panel_implicit ended at
    #         191.09 vs 167.12 kN), so their iteration counts compare two different problems;
    #   clock IMPL-EX under DisplacementControl: ops_Dt is the trial dlambda (Domain.cpp), so
    #         implexTimeFactor() moves with every Newton iterate and no tangent captures the map
    #         executed (quirk WP-217). LoadControl (sp) or -implexAlpha 0 removes it.
    c["confounds"] = tuple(x for x, on in (("eas", eas),
                                           ("clock", implex and control == "disp" and alpha != 0.0)) if on)
    return c


CASES = {
    "panel_implicit":         _case(_PANEL, False),
    "panel_implicit_noeas":   _case(_PANEL, False, eas=False),
    "panel_implex":           _case(_PANEL, True),
    "panel_implex_noeas":     _case(_PANEL, True, eas=False),
    "panel_implex_a0":        _case(_PANEL, True, alpha=0.0),
    "panel_implex_a0_noeas":  _case(_PANEL, True, eas=False, alpha=0.0),
    "panel_implex_sp":        _case(_PANEL, True, control="sp"),
    "panel_implex_sp_noeas":  _case(_PANEL, True, eas=False, control="sp"),
    "wall_implex":            _case(_WALL, True),
    "wall_implex_noeas":      _case(_WALL, True, eas=False),
}
MODES = ("default", "dual")
CURVE_TOL = 1.0e-3   # max |V_dual - V_default| / max |V_default|: above it the runs solved different problems


def material_args(case, mode):
    c = CASES[case]
    a = ["LadrunoRCConcrete", 1, W["E"], W["NU"],
         "-Ce", *W["CE"], "-Cs", *W["CS"], "-Cd", *W["CD"],
         "-Te", *W["TE"], "-Ts", *W["TS"], "-Td", *W["TD"], *c["flags"]]
    if c["implex"]:
        a.append("-implex")
        if c["alpha"] is not None:
            a += ["-implexAlpha", c["alpha"]]
    if mode == "dual":
        a.append("-dualTangent")
    return a


def targets(case):
    kind, a, n = CASES[case]["protocol"]
    if kind == "mono":
        return [(a, n)]
    return [(t, n) for amp in a for t in (amp, -amp)]


def build(ops, case, mode):
    c = CASES[case]
    nx, ny = c["nx"], c["ny"]
    L, H, TH = W["L"], W["H"], W["TH"]
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    nid, k = {}, 1
    for j in range(ny + 1):
        for i in range(nx + 1):
            nid[(i, j)] = k
            ops.node(k, i * L / nx, j * H / ny, 0.0)
            k += 1
    ops.nDMaterial(*material_args(case, mode))
    ops.uniaxialMaterial("Steel02", 11, W["Fy"], W["Es"], W["BSTEEL"], 18.0, 0.925, 0.15)
    ops.nDMaterial("PlateRebar", 21, 11, 90.0)
    ops.nDMaterial("PlateRebar", 22, 11, 0.0)
    tc = TH * 0.94
    ops.section("LayeredShell", 1, 6, 1, tc / 4, 1, tc / 4, 1, tc / 4, 1, tc / 4,
                21, W["RHO_V"] * TH, 22, W["RHO_H"] * TH)
    eid = 1
    for j in range(ny):
        for i in range(nx):
            enodes = (nid[(i, j)], nid[(i + 1, j)], nid[(i + 1, j + 1)], nid[(i, j + 1)])
            ops.element("ASDShellQ4", eid, *enodes, 1, *(() if c["eas"] else ("-noeas",)))
            eid += 1
    base = [nid[(i, 0)] for i in range(nx + 1)]
    top = [nid[(i, ny)] for i in range(nx + 1)]
    for n in base:
        ops.fix(n, 1, 1, 1, 1, 1, 1)
    for (i, j), n in nid.items():
        if j > 0:
            ops.fix(n, 0, 0, 1, 1, 1, 0)
    ctrl = top[nx // 2]
    if c["control"] == "disp":
        for n in top:
            if n != ctrl:
                ops.equalDOF(ctrl, n, 1)
    return ctrl, base, top


def run_one(ops, case, mode, tol, maxit, algorithm):
    c = CASES[case]
    ctrl, base, top = build(ops, case, mode)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    if c["control"] == "disp":
        ops.load(ctrl, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    else:   # sp + LoadControl: the top edge's u_x = lambda (mm); the clock is the load factor
        for n in top:
            ops.sp(n, 1, 1.0)
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormDispIncr", tol, maxit, 0)
    ops.algorithm(algorithm)
    ops.analysis("Static")
    iters, failed, rescued, curve = [], [], [], []
    cur, step, stopped = 0.0, 0, None
    t0 = time.perf_counter()
    for target, n in targets(case):
        if c["control"] == "disp":
            ops.integrator("DisplacementControl", ctrl, 1, (target - cur) / n)
        else:
            ops.integrator("LoadControl", (target - cur) / n)
        for _ in range(n):
            step += 1
            ok = ops.analyze(1)
            it = ops.testIter()
            if ok != 0:
                failed.append(step)
                for alg in ALGOS_FALLBACK:
                    ops.algorithm(alg)
                    ok = ops.analyze(1)
                    ops.algorithm(algorithm)
                    if ok == 0:
                        rescued.append((step, alg, ops.testIter()))
                        break
                if ok != 0:
                    stopped = (step, target, cur)
                    break
            iters.append(it)
            ops.reactions()
            curve.append((ops.nodeDisp(ctrl, 1), -sum(ops.nodeReaction(b, 1) for b in base)))
        if stopped:
            break
        cur = target
    wall = time.perf_counter() - t0
    return dict(case=case, mode=mode, steps=len(iters), iters=iters, total=sum(iters),
                mean=(sum(iters) / len(iters)) if iters else float("nan"),
                max=max(iters) if iters else 0, failed=failed, rescued=rescued,
                stopped=stopped, wall_s=wall, curve=curve)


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
    ap.add_argument("--tol", type=float, default=1.0e-8)
    ap.add_argument("--maxit", type=int, default=200)
    ap.add_argument("--algorithm", default="Newton")
    ap.add_argument("--modes", default=",".join(MODES), help="comma list of default, dual")
    ap.add_argument("--curve-tol", type=float, default=CURVE_TOL,
                    help="max |V_dual - V_default| / max |V| for a like-for-like comparison")
    ap.add_argument("--strict", action="store_true", help="exit 1 when a case is not like-for-like")
    ap.add_argument("--out", default=None, help="write the full result (per-step iterations) as JSON")
    ap.add_argument("--dry-run", action="store_true", help="print the plan; import no engine")
    args = ap.parse_args(argv)
    cases = [c.strip() for c in args.cases.split(",") if c.strip()]
    modes = [m.strip() for m in args.modes.split(",") if m.strip()]
    for m in modes:
        if m not in MODES:
            ap.error(f"unknown mode {m!r}")
    for c in cases:
        if c not in CASES:
            ap.error(f"unknown case {c!r}")

    if args.dry_run:
        print(f"rc_newton_count dry run: test NormDispIncr {args.tol:g} {args.maxit}, algorithm {args.algorithm}")
        for c in cases:
            steps = sum(n for _, n in targets(c))
            cc = CASES[c]
            print(f"  {c}: {cc['nx']}x{cc['ny']} ASDShellQ4{'' if cc['eas'] else ' -noeas'}, "
                  f"{'DisplacementControl' if cc['control'] == 'disp' else 'sp + LoadControl'}, {steps} steps, "
                  f"targets {[t for t, _ in targets(c)]} mm; confounds: {', '.join(cc['confounds']) or 'none'}")
            for m in modes:
                print(f"    {m:7s}: nDMaterial " + " ".join(str(x) for x in material_args(c, m)))
        return 0

    ops = import_engine(args.dist)
    build_sha = ops.ladrunoBuild() if hasattr(ops, "ladrunoBuild") else "unknown"
    print(f"rc_newton_count: engine {getattr(ops, '__file__', '?')}  ladrunoBuild {build_sha}")
    print(f"solver: test NormDispIncr {args.tol:g} {args.maxit}, algorithm {args.algorithm}")
    results = []
    for c in cases:
        for m in modes:
            r = run_one(ops, c, m, args.tol, args.maxit, args.algorithm)
            results.append(r)
            print(f"{c:15s} {m:7s} steps {r['steps']:4d}  iters {r['total']:6d}  mean {r['mean']:6.2f}  "
                  f"max {r['max']:4d}  failed {len(r['failed']):3d}  wall {r['wall_s']:8.2f} s"
                  + (f"  STOPPED at step {r['stopped'][0]} (target {r['stopped'][1]} mm)" if r["stopped"] else ""))
            print(f"    iters/step: {' '.join(str(i) for i in r['iters'])}")
            if r["rescued"]:
                print(f"    rescued: {r['rescued']}")
    print("\nsummary (dual / default). LIKE-FOR-LIKE: both ran every step, the force-displacement curves")
    print(f"agree to {args.curve_tol:g} of max|V|, and the case has no known confound (eas, clock):")
    summary, unlike = [], []
    for c in cases:
        d0 = next((r for r in results if r["case"] == c and r["mode"] == "default"), None)
        d3 = next((r for r in results if r["case"] == c and r["mode"] == "dual"), None)
        if d0 is None or d3 is None:
            continue
        n = min(d0["steps"], d3["steps"])
        same0, same3 = sum(d0["iters"][:n]), sum(d3["iters"][:n])
        vmax = max((abs(v) for _, v in d0["curve"][:n]), default=0.0) or 1.0
        dv = max((abs(a[1] - b[1]) for a, b in zip(d0["curve"][:n], d3["curve"][:n])), default=0.0) / vmax
        full = (d0["stopped"] is None and d3["stopped"] is None)
        conf = CASES[c]["confounds"]
        like = full and dv <= args.curve_tol and not conf
        why = [] if like else ([] if full else ["stopped"]) + (["curves differ"] if dv > args.curve_tol else []) + list(conf)
        tag = "LIKE-FOR-LIKE" if like else "NOT like-for-like (" + ", ".join(why) + ")"
        print(f"  {c:22s} iterations over the {n} common steps: {same3}/{same0} = "
              f"{(same3 / same0) if same0 else float('nan'):.3f}; curve diff {dv:.2e}; "
              f"end V {d3['curve'][n - 1][1] / 1e3 if n else float('nan'):.2f}/"
              f"{d0['curve'][n - 1][1] / 1e3 if n else float('nan'):.2f} kN; wall {d3['wall_s']:.2f}/{d0['wall_s']:.2f} s; "
              f"failed {len(d3['failed'])}/{len(d0['failed'])}; steps {d3['steps']}/{d0['steps']}  {tag}")
        summary.append(dict(case=c, iters_dual=same3, iters_default=same0, common_steps=n, curve_diff=dv,
                            like_for_like=like, why=why))
        if not like:
            unlike.append(c)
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
