"""WP-266 (D-UP1): smoke test of the large-strain consolidation Newton deck.

tests/_testbed/up_hypo_consolidation_newton.py is the deck the orchestrator runs
to measure Newton iterations under LadrunoUP -geom hypo (and, in wave 2, with a
full-Jacobian option). This test runs a short version of it on THIS worktree's
engine and pins two facts the WP-266 oracle predicts:

  * the deck converges every step with the shipped tangent, under both the
    hypo battery's Newmark(0.6, 0.3025) and Newmark(0.6, 0.6);
  * since WP-275 (issue #1180) the two integrators need about the SAME number
    of Newton iterations. Before it, Newmark(0.6, 0.3025) scaled the incremental
    p-row's rate block by c2 = gamma/(beta dt) = 1.98/dt against the residual's
    1/dt and needed ~2.8x the iterations of Newmark(0.6, 0.6) (1045 vs 368 over
    40 steps; quirk WP-266-newmark-c2-vs-incremental-p-row). The WP-275
    transient guard puts that block in getTangentStiff, scaled by c1 = 1.

Run:  py -3.12 -S Ladruno_scripts/ci_run_pytest.py -- tests/test_ladruno_up_hypo_newton_deck.py
"""
import importlib.util
import os
from pathlib import Path

import pytest

_DIST = str(Path(__file__).resolve().parents[1] / "dist" / "bin")
if not os.path.isfile(os.path.join(_DIST, "opensees.pyd")):
    pytest.skip(f"worktree engine not built: {_DIST}", allow_module_level=True)

from _engine import bind_worktree_engine  # noqa: E402
ops = bind_worktree_engine(_DIST)

pytestmark = [pytest.mark.zone_b]

_DECK = Path(__file__).resolve().parent / "_testbed" / "up_hypo_consolidation_newton.py"


def _deck():
    # loaded by path: importing the _testbed package would run its __init__
    spec = importlib.util.spec_from_file_location("up_hypo_consolidation_newton", _DECK)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_consolidation_deck_converges_and_c2_no_longer_matters():
    deck = _deck()
    args = dict(nz=8, lz=4.0, nsteps=6, dt=0.2, qfrac=0.2, tol=1.0e-8, maxit=100)
    its_b, traj_b, _, failed_b, _ = deck.run(ops, 0.6, 0.3025, [], **args)
    its_m, traj_m, _, failed_m, _ = deck.run(ops, 0.6, 0.6, [], **args)
    assert failed_b == 0 and failed_m == 0, (its_b, its_m)
    assert len(its_b) == 6 and len(its_m) == 6
    settle_b, settle_m = traj_b[-2], traj_m[-2]
    assert settle_b < -0.05 and settle_m < -0.05, (settle_b, settle_m)   # a real large-strain push
    assert abs(settle_b - settle_m) <= 1e-2 * abs(settle_m), (settle_b, settle_m)
    # WP-275: the battery integrator is no longer penalised (pre-WP: 26-27
    # iterations per step vs 10-14 matched on this deck). A regression to the
    # c2-scaled rate block brings back the ~2x gap.
    assert sum(its_b) <= 1.2 * sum(its_m) + len(its_m), (
        f"Newmark(0.6,0.3025) should need about as many iterations as Newmark(0.6,0.6) "
        f"since WP-275 (#1180): {its_b} vs {its_m}")
