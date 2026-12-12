"""WP-274 under OpenSeesMP: the runtime tangent switch is per rank and consistent across ranks.

Runs tests/_testbed/wp274_mp_check.py (openseesmp.pyd) and tests/_testbed/wp274_mp_deck.tcl
(OpenSeesMP.exe) with `mpiexec -n 2` and asserts their RES- lines (the expectations are listed in
wp274_mp_check.py's docstring):
  * the tokens and the umbrella switch the local objects on every rank;
  * a refusal is PER RANK: the same command is refused only on the rank whose selection fails
    (the engine reduces nothing; tangent_fallback's recipe does);
  * analyze's return code and iteration counts are identical on both ranks (Mumps hands every
    rank the same summed B and X, so the convergence test decides identically);
  * the robust-first recipe falls back identically on both ranks and lands on the same state;
  * a switch refused on one rank only makes the recipe raise on EVERY rank;
  * under sensitivityAlgorithm a switch to robust is refused on every rank (D-B).
Skipped when the MP build (dist/openseesmp/{mpiexec.exe,openseesmp.pyd}, dist/bin/OpenSeesMP.exe)
is absent or the MPI launcher produces no rank output (infrastructure, not WP-274).
"""
import os
import subprocess
import sys

import pytest

pytestmark = [pytest.mark.zone_a]

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
DIST_MP = os.path.join(_ROOT, "dist", "openseesmp")
MPIEXEC = os.path.join(DIST_MP, "mpiexec.exe")
MP_EXE = os.path.join(_ROOT, "dist", "bin", "OpenSeesMP.exe")
HELPER = os.path.join(_ROOT, "Ladruno_scripts")


def _run(cmd, out, prefix):
    env = dict(os.environ)
    env["PATH"] = DIST_MP + os.pathsep + env.get("PATH", "")
    try:
        p = subprocess.run(cmd, stdin=subprocess.DEVNULL, capture_output=True, text=True,
                           timeout=300, env=env, encoding="utf-8", errors="replace")
    except (subprocess.TimeoutExpired, OSError) as exc:
        pytest.fail(f"MP run did not finish (a deadlock is a WP-274 failure here): {exc}")
    ranks = {}
    for r in (0, 1):
        f = os.path.join(out, f"{prefix}{r}.txt")
        if not os.path.exists(f):
            pytest.skip(f"no rank {r} output (MPI infra?):\n{p.stdout[-1500:]}\n{p.stderr[-1500:]}")
        d = {}
        for ln in open(f, encoding="utf-8").read().splitlines():
            if ln.startswith("RES-"):
                k, _, v = ln.partition(" ")
                d[k[4:]] = v.strip()
        ranks[r] = d
    return ranks


def _check(ranks):
    r0, r1 = ranks[0], ranks[1]
    for d in (r0, r1):
        assert d["np"] == "2" and d["done"] == "1", d
        assert d["switch-all"] == "0" and float(d["mode-local"]) == 1.0, d
        assert d["umbrella"] == "0", d
        assert d["rc"].split() == ["0"] * 6, d
        assert d["recipe-rank-refusal"] == "raised", d
        assert d["ddm-robust"] == "1", d
    assert r0["refusal-ele2"] == "0" and r1["refusal-ele2"] == "1", (r0, r1)   # per rank
    assert r0["iters"] == r1["iters"], (r0["iters"], r1["iters"])               # same decisions
    its = [int(x) for x in r0["iters"].split()]
    assert sum(its[:3]) > sum(its[3:]), its                                     # the switch is live
    assert r0["recipe-fallbacks"] == r1["recipe-fallbacks"], (r0, r1)
    assert not r0["recipe-fallbacks"].startswith("ERROR") and int(r0["recipe-fallbacks"]) >= 1, r0
    assert float(r0["recipe-u13"]) == float(r1["recipe-u13"]), (r0, r1)


def _mp_python():
    return os.path.isfile(MPIEXEC) and os.path.isfile(os.path.join(DIST_MP, "openseesmp.pyd"))


@pytest.mark.skipif(not _mp_python(), reason="openseesmp build absent")
def test_mp_python(tmp_path):
    cmd = [MPIEXEC, "-n", "2", sys.executable, "-S",
           os.path.join(_HERE, "_testbed", "wp274_mp_check.py"), DIST_MP, HELPER, str(tmp_path)]
    _check(_run(cmd, str(tmp_path), "wp274_mp_rank"))


@pytest.mark.skipif(not (os.path.isfile(MPIEXEC) and os.path.isfile(MP_EXE)),
                    reason="OpenSeesMP.exe / mpiexec absent")
def test_mp_tcl(tmp_path):
    cmd = [MPIEXEC, "-n", "2", MP_EXE, os.path.join(_HERE, "_testbed", "wp274_mp_deck.tcl"),
           HELPER, str(tmp_path)]
    _check(_run(cmd, str(tmp_path), "wp274_mp_tcl_rank"))
