"""WP-274 gate 4: the exact-first / robust-fallback recipe (Ladruno_scripts/tangent_fallback.{py,tcl}).

  * no failure: the recipe is the plain exact run, bit for bit (its switches are no-ops);
  * the reverse demo (robust fails, exact passes): the WP-269 LadrunoUP bending column at
    maxit 5 -- v2.0 needs 5-9 iterations per step, consistent <= 4 -- the pure robust run
    fails, a robust-first recipe completes by falling back to exact, on the exact curve;
  * exact fails, robust passes: searched on the M1 SANISAND cyclic cube at strict tolerances
    (research 07's candidate). Skipped, with the reason, when no setting on this build makes the
    exact run fail where the robust one passes;
  * every retry failing raises TangentFallbackError, and the targets end on exact;
  * the Tcl twin, on OpenSees.exe (skipped without it): the proc, the classic-Tcl setParameter
    refusal, and contactTangent registered.

tests/_testbed/tangent_fallback_demo.py prints the fallbacks, iterations and wall time of each
variant (the design's report); run it on the WP-274 build.
"""
import os
import subprocess
import sys
from pathlib import Path

import pytest

from _testbed import ops
import test_wp274_runtime_tangent_switch as t

pytestmark = [pytest.mark.zone_a]

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parent
sys.path.insert(0, str(_ROOT / "Ladruno_scripts"))
sys.path.insert(0, str(_HERE / "_testbed"))
from tangent_fallback import TangentFallbackError, analyze_with_tangent_fallback  # noqa: E402
import tangent_fallback_demo as demo  # noqa: E402

UP_TARGETS = [("ele", list(range(1, 7)), "corotTangent")]


def test_recipe_without_failure_is_the_exact_run():
    ref = t._run("brick_corot", True)
    t._brick_build(True)
    got = []
    for _ in range(8):
        assert analyze_with_tangent_fallback(1, None, [("all", "corotTangent")], ops=ops) == 0
        got.append(t._col_snap())
    assert got == ref


def _tip(n_steps, build):
    build()
    for _ in range(n_steps):
        if ops.analyze(1, 0.05) != 0:
            return None
    return ops.nodeDisp(t._COL["tip"], 1)


def test_reverse_demo_robust_first_falls_back_to_exact():
    assert _tip(6, lambda: t._up_build(False, maxit=5)) is None, \
        "VACUOUS: the robust (v2.0) column passes at maxit 5"
    ref = _tip(6, lambda: t._up_build(True, maxit=5))
    assert ref is not None, "the exact column must pass at maxit 5"
    t._up_build(False, maxit=5)
    log = []
    n = analyze_with_tangent_fallback(6, 0.05, UP_TARGETS, robust=1, exact=0, ops=ops, log=log)
    assert n >= 1 and len(log) == n, (n, log)
    assert list(ops.eleResponse(1, "tangentMode")) == [0.0], "robust-first must end on its 'exact' (0)"
    tip = ops.nodeDisp(t._COL["tip"], 1)
    assert abs(tip - ref) <= 1.0e-6 * abs(ref), (tip, ref)
    # the recommended direction never falls back on this deck
    t._up_build(False, maxit=5)
    assert analyze_with_tangent_fallback(6, 0.05, UP_TARGETS, ops=ops) == 0


def test_every_retry_failing_raises_and_ends_on_exact():
    t._up_build(False, maxit=1)
    with pytest.raises(TangentFallbackError) as ei:
        analyze_with_tangent_fallback(6, 0.05, UP_TARGETS, maxRetry=2, ops=ops)
    assert ei.value.fallbacks == 2 and ei.value.step == 0
    assert list(ops.eleResponse(1, "tangentMode")) == [1.0]


def test_under_ddm_the_recipe_fails_the_step_without_falling_back(capfd):
    """D-B (refuse): under DDM sensitivities the switch to robust is refused, so a failed step
    raises at once, refused=True, no retry, the exact tangent left on."""
    t._up_build(True, maxit=1)                       # every step fails at maxit 1
    ops.sensitivityAlgorithm("-computeAtEachStep")
    with pytest.raises(TangentFallbackError) as ei:
        analyze_with_tangent_fallback(3, 0.05, UP_TARGETS, maxRetry=2, ops=ops)
    e = ei.value
    assert e.refused and e.fallbacks == 0 and e.step == 0, (e.refused, e.fallbacks, e.step)
    assert "REFUSED" in str(e) and "D-B" in str(e)
    assert "refused -- DDM sensitivities are on" in capfd.readouterr().err
    assert list(ops.eleResponse(1, "tangentMode")) == [1.0]
    # robust-first cannot even start under DDM: its first switch is to 0
    with pytest.raises(TangentFallbackError) as ei:
        analyze_with_tangent_fallback(1, 0.05, UP_TARGETS, robust=1, exact=0, ops=ops)
    assert ei.value.refused and ei.value.step == -1


def test_cutback_retries_in_substeps():
    """maxRetry 2 with cutback 2: the second retry runs 4 sub-steps of dt/4."""
    t._up_build(False, maxit=1)
    with pytest.raises(TangentFallbackError):
        analyze_with_tangent_fallback(1, 0.05, UP_TARGETS, maxRetry=2, cutback=2, ops=ops)
    with pytest.raises(ValueError):
        analyze_with_tangent_fallback(1, None, UP_TARGETS, cutback=2, ops=ops)   # static: needs set_increment


# ---- the cut-back arithmetic (review of #1207, M1/M2): scripted engines, so every mutant of
# the sub-step bookkeeping changes the outcome deterministically
class _Mock:
    """`script` says, sub-step by sub-step, whether analyze converges. Transient: time advances
    by the dt each converged sub-step was given. Static: the load factor by the scaled increment
    `inc` (set_increment's scale). Tracks the mode of every target separately."""

    def __init__(self, script, refuse=()):
        self.t, self.lam, self.inc = 0.0, 0.0, 1.0
        self.script, self.calls, self.modes, self.refuse = list(script), [], {}, set(refuse)

    def setParameter(self, *a):
        key = a[-1] if a[2] != "-ele" else ("ele", tuple(a[3:-1]), a[-1])
        if (key, a[1]) in self.refuse:
            raise RuntimeError("See stderr output")
        self.modes[key] = a[1]

    def contactTangent(self, tag, mode):
        v = 1 if mode == "exact" else 0
        if (("contact", tag), v) in self.refuse:
            raise RuntimeError("See stderr output")
        self.modes[("contact", tag)] = v

    def analyze(self, n, dt=None):
        assert n == 1, "the recipe must run sub-steps one analyze at a time"
        ok = self.script.pop(0)
        self.calls.append((dict(self.modes), dt, ok))
        if not ok:
            return -3
        if dt is None:
            self.lam += self.inc
        else:
            self.t += dt
        return 0


_ALL = [("all", "exactTangent")]


def test_cutback_transient_lands_on_the_step_grid():
    # step 0: exact fails; retry 1 (2 x dt/2): sub-step 1 converges, 2 fails; retry 2 covers the
    # REMAINING half in 4 x dt/8, all converge; steps 1-3 plain
    m = _Mock([False, True, False, True, True, True, True, True, True, True])
    n = analyze_with_tangent_fallback(4, 0.0625, _ALL, maxRetry=2, cutback=2, ops=m)
    assert n == 2
    assert m.t == 4 * 0.0625, m.t                       # exactly on the grid (binary dt)
    assert [c[1] for c in m.calls[1:3]] == [0.03125, 0.03125]
    assert [c[1] for c in m.calls[3:7]] == [0.0078125] * 4, "retry 2 must cover only the remainder"
    assert all(c[0][("exactTangent")] == 0 for c in m.calls[1:7]), "retries run robust"
    assert m.modes["exactTangent"] == 1 and m.calls[7][0]["exactTangent"] == 1


def test_cutback_static_restores_the_increment_and_lands_on_the_grid():
    m = _Mock([False, True, False, True, True, True, True, True, True, True])
    analyze_with_tangent_fallback(4, None, _ALL, maxRetry=2, cutback=2, ops=m,
                                  set_increment=lambda s: setattr(m, "inc", s))
    assert m.lam == 4.0 and m.inc == 1.0, (m.lam, m.inc)


def test_a_failed_cutback_reports_the_committed_fraction():
    m = _Mock([False, True, False])
    with pytest.raises(TangentFallbackError) as ei:
        analyze_with_tangent_fallback(1, 0.0625, _ALL, maxRetry=1, cutback=2, ops=m)
    assert ei.value.committed == 0.5 and m.t == 0.03125
    assert "COMMITTED" in str(ei.value)


def test_a_refused_fallback_undoes_the_partial_switch():
    """targets [ele 1, contact 7]: contact 7 refuses the switch to robust; element 1, switched
    before it, must be back on exact, and the error is a refusal (no retry ran)."""
    targets = [("ele", [1], "corotTangent"), ("contact", 7)]
    m = _Mock([False], refuse={(("contact", 7), 0)})
    with pytest.raises(TangentFallbackError) as ei:
        analyze_with_tangent_fallback(1, 0.0625, targets, ops=m)
    assert ei.value.refused and ei.value.fallbacks == 0
    assert m.modes[("ele", (1,), "corotTangent")] == 1, "the partial switch was not undone"
    assert len(m.calls) == 1


def test_an_empty_element_target_is_refused():
    with pytest.raises(ValueError):
        analyze_with_tangent_fallback(1, 0.0625, [("ele", [], "corotTangent")], ops=_Mock([True]))


def test_cutback_on_the_engine_lands_on_the_grid():
    """The UP column, dt = 2^-4, maxit 5, robust first: v2.0 fails from step 1, the retry runs
    on exact in 2 sub-steps; the time ends exactly on 6 dt."""
    t._up_build(False, maxit=5)
    log = []
    n = analyze_with_tangent_fallback(6, 0.0625, UP_TARGETS, robust=1, exact=0, maxRetry=1,
                                      cutback=2, ops=ops, log=log)
    assert n >= 1, log
    assert ops.getTime() == 6 * 0.0625, ops.getTime()


@pytest.mark.parametrize("tol_rel,tolr", [(1.0e-6, 1.0e-8), (1.0e-7, 1.0e-10)])
def test_exact_fails_robust_passes_demo(tol_rel, tolr):
    deck = dict(build=lambda ex: demo._sanisand_strict(ex, tol_rel, tolr), blocks=demo.SAN_CYC,
                dt=None, targets=[("ele", [1], "dualTangent")])
    ex = demo.run_variant(deck, "exact")
    rb = demo.run_variant(deck, "robust")
    print(f"\nsanisand_cyc tol {tol_rel:g} TolR {tolr:g}: exact {ex}, robust {rb}")
    if ex["stopped"] is None:
        pytest.skip("the exact run completes every step at this setting (no exact failure)")
    if rb["steps"] <= ex["steps"]:
        pytest.skip(f"the robust run fails no later than the exact one (step {rb['steps']} vs "
                    f"{ex['steps']}): not an exact-fails / robust-passes setting")
    rec = demo.run_variant(deck, "exact-first")
    print(f"recipe exact-first: {rec}")
    assert rec["fallbacks"] >= 1
    assert rec["steps"] > ex["steps"], "the recipe did not get past the exact run's failure"


# ------------------------------------------------------------------ the Tcl twin
def _find_exe():
    exe = os.environ.get("LADRUNO_TCL_EXE")
    if exe:
        return exe if Path(exe).exists() else None
    name = "OpenSees.exe" if os.name == "nt" else "OpenSees"
    for cand in (_ROOT / "dist" / "bin" / name, _ROOT / "build" / "Release" / name):
        if cand.exists():
            return str(cand)
    return None


TCL_EXE = _find_exe()

_TCL_DECK = r"""
source {helper}
model basic -ndm 3 -ndf 3
set t 1
for {{set k 0}} {{$k <= 6}} {{incr k}} {{
  foreach xy {{{{0 0}} {{1 0}} {{1 1}} {{0 1}}}} {{
    node $t [lindex $xy 0] [lindex $xy 1] $k
    incr t
  }}
}}
nDMaterial ElasticIsotropic 1 200.0 0.3
for {{set k 0}} {{$k < 6}} {{incr k}} {{
  set b [expr {{4*$k + 1}}]
  element LadrunoBrick [expr {{$k+1}}] $b [expr {{$b+1}}] [expr {{$b+2}}] [expr {{$b+3}}] \
      [expr {{$b+4}}] [expr {{$b+5}}] [expr {{$b+6}}] [expr {{$b+7}}] 1 -geom corot
}}
foreach n {{1 2 3 4}} {{ fix $n 1 1 1 }}
timeSeries Linear 1
pattern Plain 1 1 {{ foreach n {{25 26 27 28}} {{ load $n 0.25 0.0 0.0 }} }}
constraints Transformation
numberer RCM
system UmfPack
test NormUnbalance 1.0e-8 50 0
algorithm Newton
integrator DisplacementControl 25 1 0.375
analysis Static
puts "RES-refused [catch {{setParameter -val 2 -ele 1 corotTangent}}]"
puts "RES-mode [eleResponse 1 tangentMode]"
puts "RES-fallbacks [analyze_with_tangent_fallback 8 {{}} {{{{all corotTangent}}}}]"
puts "RES-after [eleResponse 1 tangentMode]"
puts "RES-contactTangent [llength [info commands contactTangent]]"
puts "RES-tip [nodeDisp 25 1]"
"""


@pytest.mark.skipif(TCL_EXE is None, reason="classic OpenSees exe not found (build it, or set LADRUNO_TCL_EXE)")
def test_tcl_helper_on_classic_tcl(tmp_path):
    deck = tmp_path / "wp274.tcl"
    helper = (_ROOT / "Ladruno_scripts" / "tangent_fallback.tcl").as_posix()
    deck.write_text(_TCL_DECK.format(helper=helper), encoding="utf-8")
    p = subprocess.run([TCL_EXE, str(deck)], capture_output=True, text=True, timeout=300,
                       stdin=subprocess.DEVNULL, encoding="utf-8", errors="replace")
    out = p.stdout + p.stderr
    res = {ln.split()[0]: ln.split()[1:] for ln in out.splitlines() if ln.startswith("RES-")}
    assert res.get("RES-refused") == ["1"], out[-3000:]          # classic setParameter surfaces it
    assert float(res["RES-mode"][0]) == 0.0
    assert res["RES-fallbacks"] == ["0"], out[-3000:]
    assert float(res["RES-after"][0]) == 1.0
    assert res["RES-contactTangent"] == ["1"]
    assert abs(float(res["RES-tip"][0]) - 3.0) < 1e-9


# ------------------------------------------------------- rollback across a failed step
# Review 08 §5 (2026-11-30): the retry on the other tangent must start from the clean committed
# state. Each deck runs to step k, then step k is taken two ways:
#   A  fail -> switch -> retry: step k is forced to fail (the deck's test at 1e-30, 1 iteration),
#      OpenSees reverts (Domain::revertToLastCommit: nodes, elements, the contact domain, then
#      Domain::update() at the committed displacement), the targets switch, step k is retried
#      with the deck's own test;
#   B  switch -> run: the targets switch, step k runs.
# The committed state after step k must be bit-identical (both take the same tangent from the
# same committed state; trial state leaked from A's failed attempt would show), and so must the
# per-object probes below. Counters that DEFINE themselves as "every attempt" are excluded and
# checked to have grown instead: the SANISAND substep census and dual-tangent attempt counters
# ("NOT reset by revertToLastCommit -- a failed step's cost must survive for the post-mortem").
_TESTS = {
    "sanisand": ("NormUnbalance", 1.0e-2, 100, 0), "rc": ("NormUnbalance", 1.0e-7, 200, 0),
    "hs": ("NormUnbalance", 1.0e-8, 200, 0), "brick_corot": ("NormUnbalance", 1.0e-8, 50, 0),
    "tet10_corot": ("NormUnbalance", 1.0e-8, 50, 0), "up_corot": ("NormUnbalance", 1.0e-9, 40, 0),
    "mortar": ("NormDispIncr", 1.0e-13, 60, 0), "nts": ("NormDispIncr", 1.0e-11, 60, 0),
}


def _probe(case):
    """(state that a leaked trial could corrupt, attempt counters) beyond the nodal displacements."""
    if case == "sanisand":
        g = lambda n: list(ops.eleResponse(1, "material", 1, n))
        st = g("dualTangentStats")
        return [*g("stress"), *g("state"), st[0], st[6], st[7]], g("substepStats") + st[1:6]
    if case == "rc":
        out = []
        for gp in range(1, 9):
            out += list(ops.eleResponse(1, "material", gp, "crackState"))
            out += list(ops.eleResponse(1, "material", gp, "damage"))
            out += list(ops.eleResponse(1, "material", gp, "stress"))
        return out, []
    if case == "hs":
        return (list(ops.eleResponse(1, "material", 1, "stress"))
                + list(ops.eleResponse(1, "material", 1, "regime")), [])
    if case == "mortar":
        return [ops.ladrunoMortarPenetration()], []
    if case == "nts":
        return [ops.ladrunoContactForce(1)], []
    return list(ops.eleResponse(1, "stiff")), []


def _step_k(case, exact, k, fail_first):
    c = t.CASES[case]
    c["build"](exact)
    for j in range(k):
        assert c["step"](j) == 0
    if fail_first:
        ops.test(_TESTS[case][0], 1.0e-30, 1, 0)
        assert c["step"](k) != 0, f"{case}: the forced failure did not fail"
    ops.test(*_TESTS[case])
    c["switch"](0 if exact else 1)
    assert c["step"](k) == 0, f"{case}: step {k} failed after the switch (fail_first={fail_first})"
    probe, census = _probe(case)
    return c["snap"](), [float(v).hex() for v in probe], census


@pytest.mark.parametrize("case", sorted(t.CASES))
@pytest.mark.parametrize("exact", [True, False], ids=["exact_to_robust", "robust_to_exact"])
def test_failed_step_rollback_leaks_no_trial_state(case, exact):
    k = t.CASES[case]["n"] // 2
    snap_b, probe_b, census_b = _step_k(case, exact, k, fail_first=False)
    snap_a, probe_a, census_a = _step_k(case, exact, k, fail_first=True)
    assert snap_a == snap_b, f"{case}: the retried step differs from the switched-first step"
    assert probe_a == probe_b, f"{case}: object state leaked across the failed step"
    assert len(census_a) == len(census_b)
    assert all(a >= b for a, b in zip(census_a, census_b)), (census_a, census_b)
    if case == "sanisand":
        assert sum(census_a) > sum(census_b), "the failed attempt left no trace in the census"


_TCL_DDM = r"""
model basic -ndm 3 -ndf 3
set t 1
for {set k 0} {$k <= 2} {incr k} {
  foreach xy {{0 0} {1 0} {1 1} {0 1}} {
    node $t [lindex $xy 0] [lindex $xy 1] $k
    incr t
  }
}
nDMaterial ElasticIsotropic 1 200.0 0.3 1.0
for {set k 0} {$k < 2} {incr k} {
  set b [expr {4*$k + 1}]
  element LadrunoBrick [expr {$k+1}] $b [expr {$b+1}] [expr {$b+2}] [expr {$b+3}] \
      [expr {$b+4}] [expr {$b+5}] [expr {$b+6}] [expr {$b+7}] 1 -geom corot
}
foreach n {1 2 3 4} { fix $n 1 1 1 }
timeSeries Linear 1
pattern Plain 1 1 { foreach n {9 10 11 12} { load $n 0.25 0.0 0.0 } }
constraints Transformation
numberer RCM
system UmfPack
test NormUnbalance 1.0e-8 50 0
algorithm Newton
integrator Newmark 0.5 0.25
analysis Transient
puts "RES-robust-before [catch {setParameter -val 0 -ele 1 corotTangent}]"
reliability
sensitivityAlgorithm -computeAtEachStep
puts "RES-exact-under-ddm [catch {setParameter -val 1 -ele 1 2 corotTangent}]"
puts "RES-robust-under-ddm [catch {setParameter -val 0 -ele 1 corotTangent}]"
puts "RES-mode [eleResponse 1 tangentMode]"
puts "RES-param-route [catch {parameter 5 element 1 corotTangent}]"
puts "RES-analyze [analyze 2 0.01]"
"""


@pytest.mark.skipif(TCL_EXE is None, reason="classic OpenSees exe not found (build it, or set LADRUNO_TCL_EXE)")
def test_tcl_classic_ddm_refusal_transient(tmp_path):
    """Review m6: classic Tcl, a transient analysis: under sensitivityAlgorithm a switch to robust
    is refused (mode unchanged), exact is allowed, the parameter route is refused, and the
    analysis still runs."""
    deck = tmp_path / "wp274_ddm.tcl"
    deck.write_text(_TCL_DDM, encoding="utf-8")
    p = subprocess.run([TCL_EXE, str(deck)], capture_output=True, text=True, timeout=300,
                       stdin=subprocess.DEVNULL, encoding="utf-8", errors="replace")
    out = p.stdout + p.stderr
    res = {ln.split()[0]: ln.split()[1:] for ln in out.splitlines() if ln.startswith("RES-")}
    assert res.get("RES-robust-before") == ["0"], out[-3000:]
    assert res.get("RES-exact-under-ddm") == ["0"], out[-3000:]
    assert res.get("RES-robust-under-ddm") == ["1"], out[-3000:]
    assert "refused -- DDM sensitivities are on" in out
    assert float(res["RES-mode"][0]) == 1.0
    assert res.get("RES-param-route") == ["1"], out[-3000:]
    assert res.get("RES-analyze") == ["0"], out[-3000:]
