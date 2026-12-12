"""WP-274 gate 4 harness: the exact-first / robust-fallback recipe against the pure runs.

Per deck it runs four variants on the same engine and prints, for each: steps completed (of
the deck's total), fallbacks, total Newton iterations INCLUDING the failed attempts (a counting
proxy wraps ``ops.analyze``), and wall time:

  exact         every step on the exact tangent (no fallback; stops at the first failure)
  robust        every step on the robust tangent (idem)
  exact-first   analyze_with_tangent_fallback(...)            (the recommended recipe)
  robust-first  analyze_with_tangent_fallback(..., robust=1, exact=0)

Decks (tests/test_wp274_runtime_tangent_switch.py builders):
  up_bending_m5   the WP-269 LadrunoUP bending column, Newmark(0.6, 0.6), maxit 5: v2.0 needs
                  5-9 iterations per step, consistent <= 4, so the robust run fails (the reverse
                  demo: robust-first falls back to exact)
  brick_corot     the LadrunoBrick -geom corot column (no failure expected: the no-op case)
  sanisand_cyc    the M1 cube, cyclic, -honorTolR 1 with TolR 1e-8 and a strict NormUnbalance
                  (research 07: candidates for an exact-tangent failure)
  mortar          the WP-270 pair, 8 load steps

Usage (the orchestrator, after building; from tests/):
    py -3.12 -S _testbed/tangent_fallback_demo.py [--decks up_bending_m5,sanisand_cyc] [--out f.json]
"""
import argparse
import json
import os
import sys
import time

_HERE = os.path.dirname(os.path.abspath(__file__))
_TESTS = os.path.dirname(_HERE)
_ROOT = os.path.dirname(_TESTS)
for p in (_TESTS, os.path.join(_ROOT, "Ladruno_scripts")):
    if p not in sys.path:
        sys.path.insert(0, p)


class CountingOps:
    """Forwards everything to ops; analyze() also accumulates testIter() of every attempt."""

    def __init__(self, ops):
        self._ops = ops
        self.iters = 0
        self.attempts = 0

    def analyze(self, *a):
        rc = self._ops.analyze(*a)
        self.iters += self._ops.testIter()
        self.attempts += 1
        return rc

    def __getattr__(self, name):
        return getattr(self._ops, name)


def _sanisand_strict(exact, tol_rel=1.0e-6, tolr=1.0e-8):
    from _testbed import ops
    from _testbed import sanisand_newton_count as snc
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for n, (x, y, z) in snc._CUBE.items():
        ops.node(n, float(x), float(y), float(z))
        ops.fix(n, 1 if x == 0 else 0, 1 if y == 0 else 0, 1 if z == 0 else 0)
    mat = ["LadrunoSANISAND", 1, *snc.PARAMS, 1, 2, 1, 1e-7, tolr, "-honorTolR", 1]
    mat += ["-dualTangent", "on" if exact else "off"]     # WP-278: no flag is now on
    ops.nDMaterial(*mat)
    ops.element("stdBrick", 1, 1, 2, 3, 4, 5, 6, 7, 8, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for n, (x, y, z) in snc._CUBE.items():
        ops.load(n, -25.0 if x == 1 else 0.0, -25.0 if y == 1 else 0.0, -25.0 if z == 1 else 0.0)
    snc._solver(ops, tol_rel * 100.0, 60, "Newton")
    ops.integrator("LoadControl", 0.1)
    ops.updateMaterialStage("-material", 1, "-stage", 0)
    for _ in range(10):
        if ops.analyze(1) != 0:
            raise RuntimeError("confinement failed")
    ops.loadConst("-time", 0.0)
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    ops.analyze(1)
    ops.loadConst("-time", 0.0)
    uz0 = ops.nodeDisp(5, 3)
    ops.timeSeries("Path", 2, "-time", 0.0, 1.0e3, "-values", uz0, uz0 - 1.0e3)
    ops.pattern("Plain", 2, 2)
    for n in (5, 6, 7, 8):
        ops.sp(n, 3, 1.0)


# the cyclic protocol as (increment, steps) blocks: cube_cyc of the M1 harness
SAN_CYC = [(0.004 / 40, 40), (-0.003 / 30, 30), (0.005 / 50, 50), (-0.003 / 30, 30)]


def decks():
    import test_wp274_runtime_tangent_switch as t
    return {
        "up_bending_m5": dict(build=lambda ex: t._up_build(ex, maxit=5), blocks=[(None, 6)], dt=0.05,
                              targets=[("ele", list(range(1, 7)), "corotTangent")]),
        "brick_corot": dict(build=t._brick_build, blocks=[(None, 8)], dt=None,
                            targets=[("all", "corotTangent")]),
        "sanisand_cyc": dict(build=_sanisand_strict, blocks=SAN_CYC, dt=None,
                             targets=[("ele", [1], "dualTangent")]),
        "mortar": dict(build=t._mortar_build, blocks=[(None, 8)], dt=None, targets=[("contact", 1)]),
    }


def run_variant(deck, variant):
    """-> dict(steps, total, fallbacks, iters, attempts, wall, stopped)."""
    from _testbed import ops
    from tangent_fallback import analyze_with_tangent_fallback, TangentFallbackError
    exact_build = variant in ("exact", "exact-first")
    deck["build"](exact_build)
    cops = CountingOps(ops)
    total = sum(n for _, n in deck["blocks"])
    done, fb, stopped = 0, 0, None
    t0 = time.perf_counter()
    for inc, n in deck["blocks"]:
        if inc is not None:
            ops.integrator("LoadControl", inc)
        if variant in ("exact", "robust"):
            for _ in range(n):
                rc = cops.analyze(1) if deck["dt"] is None else cops.analyze(1, deck["dt"])
                if rc != 0:
                    stopped = done
                    break
                done += 1
        else:
            kw = dict(robust=1, exact=0) if variant == "robust-first" else {}
            try:
                fb += analyze_with_tangent_fallback(n, deck["dt"], deck["targets"], ops=cops, **kw)
                done += n
            except TangentFallbackError as e:
                fb += e.fallbacks
                done += e.step
                stopped = done
        if stopped is not None:
            break
    return dict(steps=done, total=total, fallbacks=fb, iters=cops.iters, attempts=cops.attempts,
                wall=time.perf_counter() - t0, stopped=stopped)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--decks", default="up_bending_m5,brick_corot,sanisand_cyc,mortar")
    ap.add_argument("--out", default=None)
    a = ap.parse_args(argv)
    from _testbed import ops
    build = ops.ladrunoBuild() if hasattr(ops, "ladrunoBuild") else "unknown"
    print(f"tangent_fallback_demo: engine {getattr(ops, '__file__', '?')}  ladrunoBuild {build}")
    D = decks()
    res = {}
    for name in [d.strip() for d in a.decks.split(",") if d.strip()]:
        for variant in ("exact", "robust", "exact-first", "robust-first"):
            r = run_variant(D[name], variant)
            res[f"{name}/{variant}"] = r
            print(f"{name:14s} {variant:12s} steps {r['steps']:4d}/{r['total']:<4d} fallbacks "
                  f"{r['fallbacks']:3d}  iterations {r['iters']:5d} ({r['attempts']} analyze calls)  "
                  f"wall {r['wall']:7.2f} s" + (f"  STOPPED after step {r['stopped']}"
                                                 if r["stopped"] is not None else ""))
    if a.out:
        with open(a.out, "w", encoding="utf-8") as fh:
            json.dump(dict(build=build, date=time.strftime("%Y-%m-%d"), results=res), fh, indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
