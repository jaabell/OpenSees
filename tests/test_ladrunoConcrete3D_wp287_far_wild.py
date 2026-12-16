"""LadrunoConcrete3D: a material call returns at any strain magnitude (WP-287, issue #1248).

Before WP-287, one setTrialStrain from the virgin state at eps22 in [1e15, 1e18] never returned: the tension return's
bracket widening (returnMapNested / solveInnerXi) stepped b += 20 fc until b reached xi_tr + 200 fc, and once 20 fc fell
below half an ulp of xi_tr the step left b unchanged, forever. A call that never returns defeats every refusal path and
every step cut. The widening is now count-capped with a no-progress stop.

The sweep runs in a CHILD process with a wall-clock limit, so a regression fails this test instead of hanging the suite.
Each call must return; its stress must be finite (an elastic-trial fallback or a refusal is fine: the inputs are
unphysical). Measured on the WP-287 build (Windows): the whole sweep (66 calls, one material per mode) takes ~1 s.
LADRUNO_FARWILD_TIMEOUT overrides the child limit (seconds), e.g. to show the test failing on a pre-WP-287 build.
"""
import json
import os
import subprocess
import sys
import textwrap

import pytest

from _testbed import ops

pytestmark = [pytest.mark.zone_a]

_MODES = ("deterministic", "adaptive", "refuse")
_STRAINS = ([(0.0, 10.0 ** k, 0.0, 0.0, 0.0, 0.0) for k in range(3, 21)]          # eps22 1e3 .. 1e20
            + [(0.0, -1.0e15, 0.0, 0.0, 0.0, 0.0), (0.0, -1.0e18, 0.0, 0.0, 0.0, 0.0),   # compression
               (1.0e15, -1.0e15, 0.0, 0.0, 0.0, 0.0), (0.0, 0.0, 0.0, 1.0e16, 0.0, 0.0)])  # mixed sign, shear
_PER_CALL_S = 5.0          # a hang is unbounded; this only has to separate "returns" from "never returns"
_CHILD_TIMEOUT_S = float(os.environ.get("LADRUNO_FARWILD_TIMEOUT", "600"))

_CHILD = textwrap.dedent(r"""
    import json, math, os, sys, time
    dist = sys.argv[1]
    os.environ["PATH"] = dist + os.pathsep + os.environ.get("PATH", "")
    if hasattr(os, "add_dll_directory"):
        os.add_dll_directory(dist)
    sys.path.insert(0, dist)
    import opensees as ops
    assert os.path.normcase(os.path.dirname(os.path.abspath(ops.__file__))) == os.path.normcase(os.path.abspath(dist)), ops.__file__
    modes, strains = json.loads(sys.argv[2]), json.loads(sys.argv[3])
    for mode in modes:
        ops.wipe(); ops.model("basic", "-ndm", 3, "-ndf", 3)
        ops.nDMaterial("LadrunoConcrete3D", 1, 30000.0, 0.2, 30.0, 3.0, 0.1, 5.0, "-lch", 50.0, "-subIncr", mode)
        for e in strains:                          # trials only, never committed: every call starts from the virgin state
            t0 = time.perf_counter()
            ops.NDTest("SetStrain", 1, *e)
            dt = time.perf_counter() - t0
            s = ops.NDTest("GetStress", 1)
            print(json.dumps({"mode": mode, "strain": e, "sec": dt, "finite": all(math.isfinite(v) for v in s)}), flush=True)
""")


def test_far_wild_trials_return_in_every_mode():
    dist = os.path.dirname(os.path.abspath(ops.__file__))
    env = dict(os.environ, PMI_RANK="0")
    try:
        p = subprocess.run([sys.executable, "-c", _CHILD, dist, json.dumps(_MODES), json.dumps(_STRAINS)],
                           capture_output=True, text=True, timeout=_CHILD_TIMEOUT_S, env=env)
        out, err, rc = p.stdout, p.stderr, p.returncode
    except subprocess.TimeoutExpired as ex:
        out = ex.stdout.decode() if isinstance(ex.stdout, bytes) else (ex.stdout or "")
        done = [json.loads(l) for l in out.splitlines() if l.startswith("{")]
        last = done[-1] if done else None
        pytest.fail(f"the sweep did not finish in {_CHILD_TIMEOUT_S:.0f} s (a call never returned); "
                    f"{len(done)} calls returned, the last {last}")
    rows = [json.loads(l) for l in out.splitlines() if l.startswith("{")]
    assert rc == 0 and len(rows) == len(_MODES) * len(_STRAINS), (rc, len(rows), err[-2000:])
    slow = [r for r in rows if r["sec"] > _PER_CALL_S]
    assert not slow, f"calls slower than {_PER_CALL_S} s: {slow}"
    nonfinite = [r for r in rows if not r["finite"]]
    assert not nonfinite, f"non-finite stress returned: {nonfinite}"
