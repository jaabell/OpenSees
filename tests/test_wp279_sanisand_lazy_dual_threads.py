"""WP-279: LadrunoSANISAND's lazy dual tangent on the threaded FE loops (the 4-thread hang of #1223).

The WP-258 footing (tests/test_wp258_soil_threads.py, the 3D `stdBrick` deck, whose update,
tangent, residual and commit loops all thread), LadrunoSANISAND IntScheme 1 with the default
tangent (mode 2), forced to each strategy with `setParameter dualTangentStrategy` right after the
model is built:
  * eager    (1): the WP-272 Dual<6> pass inside every update -- what the merged engine runs;
  * lazy     (2): every update records, every read REPLAYS in Dual<6>, so the replay runs inside
                  the threaded tangent loop (getTangent on OpenMP workers);
  * adaptive (0): eager after a read (the default until WP-280; lazy is the default now).
Each strategy at 1 and at 4 threads must give the same rows bit for bit, and the three strategies
the same rows as each other (the tangent is the same bits under all three). A child that runs past
CHILD_TIMEOUT fails at once, naming the strategy and the thread count: on the review build the
4-thread child hung (900 s) where the 1-thread one took 16 s.
"""
import json

import pytest

import test_wp258_soil_threads as w258
from _testbed.subprocess_run import run_python_script

pytestmark = [
    pytest.mark.zone_a,
    pytest.mark.skipif(not w258._OPENMP_IN, reason="binary built with LADRUNO_OPENMP=OFF"),
]

CHILD_TIMEOUT = 150          # s; one serial child takes ~16 s on the review machine
STRATEGIES = {"eager": 1, "lazy": 2, "adaptive": 0}

_A1 = 'ops.ladrunoThreads(nthreads)\nops.constraints("Transformation")'
_A2 = 'ops.ladrunoThreads(1)\nprint("RESULT "'
assert w258._CHILD.count(_A1) == 1 and w258._CHILD.count(_A2) == 1, "the WP-258 child changed"
_CHILD = (w258._CHILD
          .replace(_A1, "ops.setParameter('-val', float(cfg['strategy']), '-eleRange', 1, 10 ** 6, "
                        "'dualTangentStrategy')\n" + _A1)
          .replace(_A2, "stt = [list(ops.eleResponse(e, 'material', 1, 'dualTangentStats'))"
                        " for e in range(1, len(cells) + 1)]\n"
                        "print('CENSUS ' + json.dumps({k: sum(r[i] for r in stt) for k, i in"
                        " (('eager', 11), ('replay', 12), ('mismatch', 14), ('strategy', 17))}))\n"
                        + _A2))


def _run(strategy, nthreads, n_push=6, iters=12):
    args, stage1 = w258.MATERIALS["sanisand_is1"]
    cfg = {"mat": args, "stage1": stage1, "dim": 3, "threads": nthreads, "n_push": n_push,
           "iters": iters, "strategy": STRATEGIES[strategy]}
    try:
        code, out = run_python_script(_CHILD, timeout=CHILD_TIMEOUT,
                                      argv=[w258._DIST_BIN, w258._TESTS, json.dumps(cfg)])
    except Exception as exc:   # subprocess.TimeoutExpired: the child was killed
        pytest.fail(f"{strategy} at {nthreads} thread(s): the child did not finish in "
                    f"{CHILD_TIMEOUT} s ({type(exc).__name__}) -- the WP-279 threads hang")
    assert code == 0, (strategy, nthreads, out[-3000:])
    res = [ln for ln in out.splitlines() if ln.startswith("RESULT ")]
    cen = [ln for ln in out.splitlines() if ln.startswith("CENSUS ")]
    assert res and cen, out[-3000:]
    return json.loads(res[-1][7:]), json.loads(cen[-1][7:]), out


_N = max(n for n in w258._THREADS if n <= 4)


@pytest.mark.parametrize("strategy", list(STRATEGIES))
def test_strategy_threaded_equals_serial(strategy):
    if _N < 2:
        pytest.skip("single hardware thread")
    base, cen1, _ = _run(strategy, 1)
    assert all(st[0] == 0 for st in base["steps"]), (strategy, [st[0] for st in base["steps"]])
    got, cenN, text = _run(strategy, _N)
    assert "element update loop THREADED on %d threads" % _N in text, text[-3000:]
    assert "96 of 96 FE_Elements computed in parallel" in text, text[-3000:]
    for s, (a, b) in enumerate(zip(base["steps"], got["steps"])):
        assert a == b, (strategy, _N, "push step %d differs from 1 thread" % s)
    for cen in (cen1, cenN):
        assert cen["strategy"] == float(STRATEGIES[strategy]) * 96, cen
        assert cen["mismatch"] == 0.0, cen
    if strategy == "lazy":
        assert cenN["replay"] > 0 and cenN["eager"] == 0, f"VACUOUS: no replay on the threads: {cenN}"
    print(f"\n{strategy}: 1 thread {cen1}, {_N} threads {cenN}")


def test_strategies_agree_on_the_threads():
    if _N < 2:
        pytest.skip("single hardware thread")
    rows = {s: _run(s, _N)[0]["steps"] for s in STRATEGIES}
    assert rows["lazy"] == rows["eager"] and rows["adaptive"] == rows["eager"], \
        "the strategies hand out different tangents on the threads"
