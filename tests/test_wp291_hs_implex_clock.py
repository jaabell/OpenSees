"""WP-291 -- LadrunoHS / LadrunoHSSmall `-implexClock step|pseudo`: the IMPL-EX step ratio (gap G16).

Under `-implex` LadrunoHS reports sigma = sigma_tr - dsig_p_n, the previous step's plastic correction with no
step ratio, so a cut-back or any change of step injects a wrong correction (validation repo
`validation/gap-assessment/GAPS.md`, G16: 2-4 % of q_max for a few steps). `-implexClock pseudo` scales it by
f = dt/dt_n from the shared WP-217 clock (`LadrunoImplexClock.h`): latched at the first trial of the step,
f = 1 with no ratio, and NO cap for LadrunoHS (owner decision 2026-12-11, "Lift it for HS, measured": the clock's
cap is per instance, 2 by default, so the four WP-217 users keep it). `step` (the default) keeps the old expression
bit for bit.

THE PROBE DECK (S). One stdBrick unit cube, drained triaxial compression from -sig0 100 (the GAPS dense-sand
style, q_f = 269 kPa): symmetry fixities, 100 kPa lateral confinement as nodal forces, an sp on the top nodes
driven by LoadControl (eps_a = lambda), so ops_Dt is the step's load increment. Base step h = 1.25e-4 (400 steps
to 5 %); the reference is the implicit material on 1600 steps; e = |q - q_ref(eps)| / q_max in %.
Criteria (declared before any run, WP-291 declarations): E_C = the constant run's max e over eps 1.85-3 %;
B = max(3 E_C, 0.1 %). Mode step must show the GAPS jump (> 1 %, the control that the deck exercises the
defect); mode pseudo must stay within B after every change. The step that restores a 1/10 cut has a ratio of
10 (declared S3: no worse than step there; the steps after it held to B). With the WP-217 cap of 2 (the first
WP-291 commit) those two items FAILED, 3.24 % then 2.04 % for about ten steps (the error rides the lateral strain),
and were a strict xfail. With no cap (the owner's decision, declared before the run: S2/S3 unchanged, plus a 1/100
cut restored with a ratio of 100, every window held to B) they pass: test_probe_gate_restore_after_tenth_cut and
test_probe_gate_restore_after_hundredth_cut. test_wp217_users_keep_the_cap_of_2 guards the four WP-217 users.

Measured on the build before the change (e3a18da6c, mode step = the only one): E_C 0.0122 %, halved 2.084 %,
restored 2.050 %, 1/10 cut 3.860 %, restored after it 3.140 % then 2.838 %, half-size final step 2.084 % (q_end
263.41 vs 269.02), implicit halving 0.0023 %; dynamic (Newmark, HSsmall) E_DC 0.0103 %, halved 2.455 %.
With pseudo (WP-291): halved 0.0104 %, restored 0.0147 %, 1/10 cut 0.0100 %, restored after it 3.236 % then
2.036 % with the cap of 2 and 0.017 % then 0.015 % with none; 1/100 cut 0.010 %, restored after it 0.091 % then
0.012 % with no cap (3.971 % then 2.503 % with the cap; step mode 1.832 % then 3.333 %); half-size final step 0.0051 %
(q_end 269.031); forced cut-back 0.0104 %, bit for bit the planned halving; dynamic halved 0.0076 %, restored
0.0103 %. Mode step and no option: the before build's bits.

THE REVERT TRAP (declared D-5, from the source): Domain::revertToLastCommit calls the materials' revert (which
reopens the clock) and THEN applyLoad + update with dT = 0. A plain reopen latches ops_Dt = 0 there and the
retried step runs with f = 1. LadrunoHS does not latch on a trial with ops_Dt == 0; test_cutback_relatches
forces a failed step and retries it at dt/2 (static and Newmark).
"""
import functools
import hashlib
import itertools
import json
import os
import subprocess
import sys
import tempfile

import pytest
from _testbed import ops
from _testbed.subprocess_run import run_python_script

pytestmark = [pytest.mark.zone_a]

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, os.pardir))
_DIST_BIN = os.environ.get("LADRUNO_DIST_BIN") or os.path.join(REPO, "dist", "bin")
_EXE = os.environ.get("LADRUNO_TCL_EXE") or os.path.join(_DIST_BIN, "OpenSees.exe" if os.name == "nt" else "OpenSees")
_HAVE_EXE = os.path.exists(_EXE)

CUBE = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
BASE = [30000.0, 30000.0, 90000.0, 0.5, 0.0, 35.0, 5.0]
TAIL = ["-nu", 0.2, "-pref", 100.0, "-Rf", 0.9, "-sig0", 100.0]
HS = ["LadrunoHS", 1, *BASE, *TAIL]
HSS = ["LadrunoHSSmall", 1, *BASE, 112500.0, 2.0e-4, *TAIL]
H = 1.25e-4          # static base step (eps_a)
DT = 2.5e-3          # dynamic base step (s); eps_a = 0.05 t


def _mat(base, mode):
    """mode: implicit (no -implex), none (-implex, no clock option), step, pseudo."""
    if mode == "implicit":
        return list(base)
    a = list(base) + ["-implex"]
    if mode in ("step", "pseudo"):
        a += ["-implexClock", mode]
    return a


def _build(mat, dynamic=False):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for i, (x, y, z) in enumerate(CUBE, 1):
        ops.node(i, float(x), float(y), float(z))
        ops.fix(i, int(x == 0), int(y == 0), int(z == 0))
        if dynamic:
            ops.mass(i, 0.05, 0.05, 0.05)
    ops.nDMaterial(*mat)
    ops.element("stdBrick", 1, *range(1, 9), 1)
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    for i, (x, y, z) in enumerate(CUBE, 1):
        fx, fy = (-25.0 if x == 1 else 0.0), (-25.0 if y == 1 else 0.0)
        if fx or fy:
            ops.load(i, fx, fy, 0.0)
    if dynamic:
        ops.timeSeries("Linear", 2, "-factor", 0.05)
    else:
        ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    for i, (x, y, z) in enumerate(CUBE, 1):
        if z == 1:
            ops.sp(i, 3, -1.0)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Transformation")      # Plain would drop the non-homogeneous sp
    ops.test("NormDispIncr", 1.0e-12, 50, 0)
    ops.algorithm("Newton")
    if dynamic:
        ops.rayleigh(134.0, 0.0, 0.0, 0.0)  # 5 % at the lateral mode (~1342 rad/s); dt-independent
        ops.integrator("Newmark", 0.5, 0.25)
        ops.analysis("Transient")
    else:
        ops.integrator("LoadControl", H)
        ops.analysis("Static")


def _q():
    s = ops.eleResponse(1, "material", 1, "stress")
    return float(s[0]) - float(s[2])


def _sched(name):
    """(size factor, forced failure) per attempted step, in units of the base step."""
    one, fail = (1.0, False), (1.0, True)
    return {
        "R": [(0.25, False)] * 1600,
        "C": [one] * 400,
        "H": [one] * 160 + [(0.5, False)] * 20 + [one] * 230,
        "T": [one] * 160 + [(0.1, False)] * 5 + [one] * 239,
        "U": [one] * 160 + [(0.01, False)] * 5 + [one] * 239,      # WP-291 cap lift: restored with a ratio of 100
        "F": [one] * 399 + [(0.5, False)],
        "K": [one] * 160 + [fail] + [(0.5, False)] * 2 + [one] * 239,
        "Kp": [one] * 160 + [(0.5, False)] * 2 + [one] * 239,
    }[name]


def _run(mat, sched, dynamic=False, clock=False):
    _build(mat, dynamic)
    base = DT if dynamic else H
    out = {"x": [], "q": [], "forced": [], "clock": []}
    for fac, fail in sched:
        d = fac * base
        if fail:                                         # a real cut-back: this attempt must fail
            ops.test("NormDispIncr", 1.0e-30, 1, 0)
            if not dynamic:
                ops.integrator("LoadControl", d)
            out["forced"].append(ops.analyze(1, d) if dynamic else ops.analyze(1))
            ops.test("NormDispIncr", 1.0e-12, 50, 0)
            continue
        if not dynamic:
            ops.integrator("LoadControl", d)
        rc = ops.analyze(1, d) if dynamic else ops.analyze(1)
        assert rc == 0, (mat, len(out["q"]) + 1, rc)
        out["x"].append(ops.getTime())
        out["q"].append(_q())
        if clock:
            out["clock"].append([float(v) for v in ops.eleResponse(1, "material", 1, "implexClock")])
    ops.wipe()
    return out


def _interp(xr, qr, x):
    lo, hi = 0, len(xr)
    while lo < hi:
        mid = (lo + hi) // 2
        if xr[mid] < x:
            lo = mid + 1
        else:
            hi = mid
    j = lo
    if j >= len(xr):
        return qr[-1]
    x0, q0 = (0.0, 0.0) if j == 0 else (xr[j - 1], qr[j - 1])
    return q0 + (qr[j] - q0) * (x - x0) / (xr[j] - x0)


def _err(ref, leg):
    qmax = max(ref["q"])
    return [abs(q - _interp(ref["x"], ref["q"], x)) / qmax * 100.0 for x, q in zip(leg["x"], leg["q"])]


def _w(e, a, b):
    """max e over the committed steps a..b (1-based, inclusive)."""
    return max(e[a - 1:b])


@functools.cache
def _baseline(dynamic):
    """The reference, q_max, E_C and the bound B (declared)."""
    base = HSS if dynamic else HS
    ref = _run(_mat(base, "implicit"), _sched("R"), dynamic)
    con = _run(_mat(base, "none"), _sched("C"), dynamic)
    e = _err(ref, con)
    lo, hi = (0.37, 0.60) if dynamic else (0.0185, 0.03)
    ec = max(v for x, v in zip(con["x"], e) if lo <= x + 1e-15 and x <= hi + 1e-15)
    return ref, max(ref["q"]), ec, max(3.0 * ec, 0.1)


# ------------------------------------------------------------------------------------------------ 1. probe gate
@functools.cache
def _static_errors():
    ref = _baseline(False)[0]
    e = {}
    for m in ("step", "pseudo"):
        for s in ("H", "T", "F"):
            e[s, m] = _err(ref, _run(_mat(HS, m), _sched(s)))
    e["H", "implicit"] = _err(ref, _run(_mat(HS, "implicit"), _sched("H")))
    return e


def test_probe_gate_static():
    """S1 (step shows the GAPS jump > 1 %), S2 (pseudo <= B after the halving, its restore, the 1/10 cut and the
    half-size final step), S5 (implicit with the same halving <= B). The declared S2 item on the restore after the
    1/10 cut and S3 are test_probe_gate_restore_after_tenth_cut (they failed with the WP-217 cap of 2)."""
    _, qmax, ec, B = _baseline(False)
    assert abs(qmax - 269.0) < 1.0, qmax                     # the deck is the GAPS one (q_f = 269 kPa)
    e = _static_errors()
    imp = e["H", "implicit"]
    st = {"H cut": _w(e["H", "step"], 161, 165), "T cut": _w(e["T", "step"], 161, 165), "F": e["F", "step"][399]}
    assert min(st.values()) > 1.0, ("S1: the deck does not show the step-ratio jump", st)
    ps = {"H cut": _w(e["H", "pseudo"], 161, 165), "H restore": _w(e["H", "pseudo"], 181, 185),
          "T cut": _w(e["T", "pseudo"], 161, 165), "F": e["F", "pseudo"][399]}
    bad = {k: v for k, v in ps.items() if v > B}
    assert not bad, (f"S2: pseudo error above B = {B:.4f} % (E_C {ec:.5f} %)", ps)
    assert max(_w(imp, 161, 165), _w(imp, 181, 185)) <= B, "S5"


def test_probe_gate_restore_after_tenth_cut():
    """Declared S2 on the restore window after the 1/10 cut (k 167..170 <= B) and S3 (pseudo no worse than step at the
    restore step k 166, ratio 10), unchanged since the first declaration. With the WP-217 cap of 2 (commit 7c2900d21)
    both failed (k 166 3.236 % vs step 3.140 %, k 167-170 2.036 %; a strict xfail); with no cap for HS (owner decision
    2026-12-11, declared before the run) they are the gate."""
    B = _baseline(False)[3]
    e = _static_errors()
    assert _w(e["T", "pseudo"], 167, 170) <= B, ("S2 T restore", _w(e["T", "pseudo"], 167, 170), B)
    assert e["T", "pseudo"][165] <= e["T", "step"][165], ("S3", e["T", "pseudo"][165], e["T", "step"][165])


@functools.cache
def _hundredth_cut():
    ref = _baseline(False)[0]
    st = _err(ref, _run(_mat(HS, "step"), _sched("U")))
    run = _run(_mat(HS, "pseudo"), _sched("U"), clock=True)
    return st, _err(ref, run), run["clock"]


def test_probe_gate_restore_after_hundredth_cut():
    """The 1/100 cut (160 h, 5 x h/100, 239 h), declared with the cap lift: U1 control (step shows the jump > 1 % over
    the cut and at the restore step k 166, ratio 100), U2 gate (pseudo <= B over the cut k 161-165, the restore step
    k 166 and k 167-170: no cap, so k 166 is held to B too), U3 (the response implexClock reads the true ratio: 0.01 at
    k 161 and 100 at k 166, within 1e-9 relative; 2 there with a cap)."""
    B = _baseline(False)[3]
    st, ps, clock = _hundredth_cut()
    assert _w(st, 161, 165) > 1.0 and st[165] > 1.0, ("U1", _w(st, 161, 165), st[165])
    u2 = {"cut": _w(ps, 161, 165), "restore-1": ps[165], "restore": _w(ps, 167, 170)}
    assert max(u2.values()) <= B, ("U2", u2, B)
    f161, f166 = clock[160][1], clock[165][1]
    assert abs(f161 / 0.01 - 1.0) <= 1.0e-9 and abs(f166 / 100.0 - 1.0) <= 1.0e-9, ("U3", f161, f166)


# ------------------------------------------------------------------------------------------------ 2. cut-back
@pytest.mark.parametrize("dynamic", [False, True], ids=["LoadControl", "Newmark"])
def test_cutback_relatches(dynamic):
    """A step forced to fail (the analysis reverts the domain, which re-evaluates the committed state with dT = 0)
    and retried as two half steps equals the same halving planned without a failure (S4 / D3), in both modes; the
    retried step runs with f = 0.5; pseudo stays within the bound there and step shows the jump."""
    ref, qmax, _, B = _baseline(dynamic)
    base = HSS if dynamic else HS
    for m in ("step", "pseudo"):
        k = _run(_mat(base, m), _sched("K"), dynamic, clock=True)
        kp = _run(_mat(base, m), _sched("Kp"), dynamic, clock=True)
        assert k["forced"] and all(r < 0 for r in k["forced"]), k["forced"]
        assert len(k["q"]) == len(kp["q"]) == 401
        diff = max(abs(a - b) for a, b in zip(k["q"], kp["q"]))
        assert diff <= 1.0e-9 * qmax, (m, "the retried step differs from the planned halving", diff)
        f161 = k["clock"][160][1]
        e = _err(ref, k)
        if m == "pseudo":
            assert k["clock"][160][0] == 1.0 and abs(f161 - 0.5) <= 1.0e-9, k["clock"][158:163]
            assert _w(e, 161, 165) <= B, (m, _w(e, 161, 165), B)
        else:
            assert k["clock"][160][0] == 0.0 and f161 == 1.0, k["clock"][158:163]
            assert _w(e, 161, 165) > 1.0, (m, _w(e, 161, 165))


# ------------------------------------------------------------------------------------------------ 3. dynamic leg
def test_dynamic_leg():
    """HSsmall cube under Newmark (mass, 5 % mass-proportional damping), eps_a = 0.05 t, dt = 2.5e-3 halved for 20
    steps and restored: D1 (step jump > 1 %), D2 (pseudo <= B_D over the cut and restore windows), D4 (implicit with
    the same halving <= B_D). D3 (the Newmark cut-back) is test_cutback_relatches[Newmark]."""
    ref, _, ec, B = _baseline(True)
    st = _err(ref, _run(_mat(HSS, "step"), _sched("H"), True))
    ps = _err(ref, _run(_mat(HSS, "pseudo"), _sched("H"), True))
    imp = _err(ref, _run(_mat(HSS, "implicit"), _sched("H"), True))
    assert _w(st, 161, 165) > 1.0, ("D1", _w(st, 161, 165))
    assert max(_w(ps, 161, 165), _w(ps, 181, 185)) <= B, ("D2", _w(ps, 161, 165), _w(ps, 181, 185), B, ec)
    assert max(_w(imp, 161, 165), _w(imp, 181, 185)) <= B, ("D4", _w(imp, 161, 165), _w(imp, 181, 185), B)


# ------------------------------------------------------------------------------------------------ 4. default
# Pinned on the build BEFORE WP-291 (e3a18da6c, win32 / MSVC): sha256 over float.hex of [q, stress(6),
# tangent(36), implexError] at every step of the short deck below, and q at its last step.
_PIN = {
    "hs": ("ac664ca07fef1da156e130eccc1afbaa82adb780508fccc189b97a3e55b9d587", 252.84345506551136),
    "hss": ("1ea0b9a49a2af8eac15cc822034a61643b6f29908b52c5aec7c3bb0250d8ff85", 253.0197615203157),
    "hss_frozen": ("e899dbd47795f58207f198a2474b8bdd2cf0e4fb5eeff16fd2e578fccd12692c", 253.0197615203337),
}
_SHORT = [1.0] * 12 + [0.5] * 4 + [0.1] * 3 + [1.0] * 11      # h = 1e-3
_PIN_MATS = {"hs": HS + ["-implex"], "hss": HSS + ["-implex"],
             "hss_frozen": HSS + ["-implex", "-implexGe", "frozen"]}


def _short_digest(mat):
    _build(mat)
    h = hashlib.sha256()
    q = None
    for fac in _SHORT:
        ops.integrator("LoadControl", fac * 1.0e-3)
        assert ops.analyze(1) == 0
        s = [float(v) for v in ops.eleResponse(1, "material", 1, "stress")]
        K = [float(v) for v in ops.eleResponse(1, "material", 1, "tangent")]
        e = [float(v) for v in ops.eleResponse(1, "material", 1, "implexError")]
        q = s[0] - s[2]
        for v in [q] + s + K + e:
            h.update(v.hex().encode())
    ops.wipe()
    return h.hexdigest(), q


@pytest.mark.parametrize("key", sorted(_PIN))
def test_default_bit_identity(key):
    """-implex with no clock option and with `-implexClock step` run the old expression: the same bits as each other
    and, on win32, as the build before WP-291 (stress, tangent and implexError at every step, through a halving and a
    1/10 cut). Elsewhere the pinned last q holds to 1e-9 relative."""
    d0, q0 = _short_digest(_PIN_MATS[key])
    d1, q1 = _short_digest(_PIN_MATS[key] + ["-implexClock", "step"])
    assert d0 == d1 and q0 == q1, key
    pin, qpin = _PIN[key]
    assert abs(q0 - qpin) <= 1.0e-9 * abs(qpin), (key, q0, qpin)
    # ci-coverage: partial -- the sha256 pin is the win32 / MSVC build's bits; every platform runs the band and the no-option == step identity (WP-291)
    if sys.platform == "win32":
        assert d0 == pin, (key, d0)


# ------------------------------------------------------------------------------------------------ strain-driven cube
_SD = [1.0e-3] * 6 + [5.0e-4] * 3 + [1.0e-4] * 2 + [1.0e-3] * 4


def _strain_cube(mat, sched, ezz_rate=-1.0, ex_rate=0.25, clock=False):
    """Every node fixed, the strain imposed by setNodeDisp -commit (eps_zz = -lambda, eps_xx = eps_yy = 0.25 lambda),
    LoadControl d-lambda per step: the committed state does not depend on the clock, only the reported stress."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for i, xyz in enumerate(CUBE, 1):
        ops.node(i, *map(float, xyz))
        ops.fix(i, 1, 1, 1)
    ops.nDMaterial(*mat)
    ops.element("stdBrick", 1, *range(1, 9), 1)
    ops.system("FullGeneral"); ops.numberer("Plain"); ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-10, 20, 0); ops.algorithm("Newton"); ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    lam, rows = 0.0, []
    for d in sched:
        lam += d
        for i, (x, y, z) in enumerate(CUBE, 1):
            ops.setNodeDisp(i, 1, ex_rate * lam * x, "-commit")
            ops.setNodeDisp(i, 2, ex_rate * lam * y, "-commit")
            ops.setNodeDisp(i, 3, ezz_rate * lam * z, "-commit")
        ops.integrator("LoadControl", d)
        assert ops.analyze(1) == 0
        r = {w: [float(v) for v in ops.eleResponse(1, "material", 1, w)] for w in ("stress", "tangent")}
        if "-implex" in mat:
            r["implexError"] = [float(v) for v in ops.eleResponse(1, "material", 1, "implexError")]
        if clock:
            r["implexClock"] = [float(v) for v in ops.eleResponse(1, "material", 1, "implexClock")]
        rows.append(r)
    ops.wipe()
    return rows


_SD_MATS = {"hs": HS + ["-implex"], "hss": HSS + ["-implex"], "hss_frozen": HSS + ["-implex", "-implexGe", "frozen"]}


@pytest.mark.parametrize("key", sorted(_SD_MATS))
def test_tangent_unchanged_under_pseudo(key):
    """Under pseudo the IMPL-EX tangent is still the derivative of the extrapolated map (dsig_p_n and f are constant
    in the step): on a strain-driven path (the committed states are the same in both modes) the tangent bits equal
    step's at every step, while the reported stress moves by more than 1 kPa after a change of step."""
    st = _strain_cube(_SD_MATS[key] + ["-implexClock", "step"], _SD)
    ps = _strain_cube(_SD_MATS[key] + ["-implexClock", "pseudo"], _SD)
    for k, (a, b) in enumerate(zip(st, ps)):
        assert [v.hex() for v in a["tangent"]] == [v.hex() for v in b["tangent"]], (key, k)
    dmax = max(max(abs(x - y) for x, y in zip(a["stress"], b["stress"])) for a, b in zip(st, ps))
    assert dmax > 1.0, (key, dmax)


@pytest.mark.parametrize("mode", ["step", "pseudo"])
@pytest.mark.parametrize("key", ["hs", "hss"])
def test_implex_error_is_the_correction_used(key, mode):
    """implexError (response 14) measures the correction the step ran on: |dsig_p_trial - f dsig_p_n| / |sig_impl|
    = |sigma_reported - sigma_implicit| / max(|sigma_implicit|, 1e-6 p_ref), with sigma_implicit the implicit
    material on the same strain path (declared D-6)."""
    imp = _strain_cube(_SD_MATS[key][:-1], _SD)
    run = _strain_cube(_SD_MATS[key] + ["-implexClock", mode], _SD)
    for k, (a, b) in enumerate(zip(imp, run)):
        num = sum((x - y) ** 2 for x, y in zip(a["stress"], b["stress"])) ** 0.5
        den = max(sum(x * x for x in a["stress"]) ** 0.5, 1.0e-6 * 100.0)
        want, got = num / den, b["implexError"][0]
        assert abs(got - want) <= 1.0e-12 + 1.0e-9 * want, (key, mode, k, got, want)


# ------------------------------------------------------------------------------------------------ 7. getCopy
def _quad_strain(mat, view, sched):
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    sq = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]
    for i, xy in enumerate(sq, 1):
        ops.node(i, *xy)
        ops.fix(i, 1, 1)
    ops.nDMaterial(*mat)
    ops.element("quad", 1, 1, 2, 3, 4, 1.0, view, 1)
    ops.system("FullGeneral"); ops.numberer("Plain"); ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-10, 20, 0); ops.algorithm("Newton"); ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    lam, rows = 0.0, []
    for d in sched:
        lam += d
        for i, (x, y) in enumerate(sq, 1):
            ops.setNodeDisp(i, 1, 0.25 * lam * x, "-commit")
            ops.setNodeDisp(i, 2, -lam * y, "-commit")
        ops.integrator("LoadControl", d)
        assert ops.analyze(1) == 0
        rows.append([float(v) for v in ops.eleResponse(1, "material", 1, "implexClock")])
    ops.wipe()
    return rows


@pytest.mark.parametrize("view", ["ThreeDimensional", "PlaneStrain", "PlaneStress"])
def test_getcopy_views(view):
    """The mode reaches the element's copy: getCopy() on stdBrick, getCopy(type) on quad PlaneStrain and PlaneStress
    (the condensed-from-3D path). implexClock = [mode, f, dt]: pseudo reads mode 1 and f = 0.5 at the first halved
    step, step reads mode 0 and f = 1."""
    for mode, want_mode in (("step", 0.0), ("pseudo", 1.0)):
        mat = HS + ["-implex", "-implexClock", mode]
        rows = (_strain_cube(mat, _SD, clock=True) if view == "ThreeDimensional" else _quad_strain(mat, view, _SD))
        rows = [r["implexClock"] for r in rows] if view == "ThreeDimensional" else rows
        assert all(r[0] == want_mode for r in rows), (view, mode, rows)
        f6 = rows[6][1]                                       # step 7: the first 5e-4 step after 1e-3
        if mode == "pseudo":
            assert abs(f6 - 0.5) <= 1.0e-9, (view, rows[5:8])
            assert abs(rows[6][2] - 5.0e-4) <= 1.0e-15, (view, rows[6])   # dt recorded at that commit
        else:
            assert f6 == 1.0, (view, rows[5:8])


def _open_cube(mat):
    """_strain_cube's model, kept open (for a database save / restore)."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for i, xyz in enumerate(CUBE, 1):
        ops.node(i, *map(float, xyz))
        ops.fix(i, 1, 1, 1)
    ops.nDMaterial(*mat)
    ops.element("stdBrick", 1, *range(1, 9), 1)
    ops.system("FullGeneral"); ops.numberer("Plain"); ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-10, 20, 0); ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0); ops.analysis("Static")


def _cube_step(lam, d):
    """One step of _strain_cube's path on the open cube, at the total lambda `lam` with dlambda `d`."""
    for i, (x, y, z) in enumerate(CUBE, 1):
        ops.setNodeDisp(i, 1, 0.25 * lam * x, "-commit")
        ops.setNodeDisp(i, 2, 0.25 * lam * y, "-commit")
        ops.setNodeDisp(i, 3, -lam * z, "-commit")
    ops.integrator("LoadControl", d)
    assert ops.analyze(1) == 0
    return {w: [float(v) for v in ops.eleResponse(1, "material", 1, w)]
            for w in ("stress", "tangent", "implexError", "implexClock")}


def _save_restore_run(mat, sched, n_save, skeleton):
    """Run `mat` on the open cube for sched[:n_save], save to a File database, restore into a model built with
    `skeleton`, run sched[n_save:]; returns the restored steps' responses (skips where the build has no database)."""
    with tempfile.TemporaryDirectory(prefix="ladruno_wp291_", ignore_cleanup_errors=True) as td:
        db = os.path.join(td, "wp291")
        _open_cube(mat)
        lam = 0.0
        for d in sched[:n_save]:
            lam += d
            _cube_step(lam, d)
        try:
            ops.database("File", db)
        except Exception as exc:  # noqa: BLE001 - build without FE_Datastore
            ops.wipe()
            pytest.skip(f"database() unsupported in this build: {exc}")
        ops.save(1)
        _open_cube(skeleton)
        ops.database("File", db)
        ops.restore(1)
        mode = float(ops.eleResponse(1, "material", 1, "implexClock")[0])
        back = []
        for d in sched[n_save:]:
            lam += d
            back.append(_cube_step(lam, d))
        ops.wipe()
    return mode, back


@pytest.mark.parametrize("view", ["ThreeDimensional", "PlaneStrain", "PlaneStress", "database"])
def test_no_cap_reaches_every_copy(view):
    """LadrunoHS sets no cap on its clock (WP-291 cap lift, owner decision 2026-12-11). The cap is a property of the
    class, not on the wire, so it must hold in every copy: getCopy() (stdBrick), getCopy(type) (quad PlaneStrain /
    PlaneStress) and the clock recvSelf rebuilds after a database restore into a `-implexClock step` skeleton. Step 12
    of the strain-driven schedule restores 1e-4 to 1e-3: f = 10 within 1e-9 relative (2 with the WP-217 cap)."""
    mat = HS + ["-implex", "-implexClock", "pseudo"]
    if view == "ThreeDimensional":
        rows = [r["implexClock"] for r in _strain_cube(mat, _SD, clock=True)]
    elif view == "database":
        mode, back = _save_restore_run(mat, _SD, 11, HS + ["-implex", "-implexClock", "step"])
        assert mode == 1.0, mode
        rows = [None] * 11 + [r["implexClock"] for r in back]
    else:
        rows = _quad_strain(mat, view, _SD)
    assert _SD[10] == 1.0e-4 and _SD[11] == 1.0e-3
    assert abs(rows[11][1] / 10.0 - 1.0) <= 1.0e-9, (view, rows[11])


# ------------------------------------------------------------------------------------------------ 8. the wire
def test_wire_roundtrip_pseudo():
    """Save a pseudo run after its last halved step, restore it into a skeleton built with `-implexClock step`, run
    on: every later step is bit for bit the uninterrupted run (stress, tangent, implexError, implexClock). The mode
    rides slot 30 bit 2 and the committed dt the 84th double: the first restored step forms f = 2 from it."""
    sched = [1.0e-3] * 5 + [5.0e-4] * 3 + [1.0e-3] * 6
    pseudo = HSS + ["-implex", "-implexClock", "pseudo"]
    full = _strain_cube(pseudo, sched, clock=True)
    # the skeleton is built with step: the mode must come from the wire
    mode, back = _save_restore_run(pseudo, sched, 8, HSS + ["-implex", "-implexClock", "step"])
    assert mode == 1.0, mode
    assert abs(back[0]["implexClock"][1] - 2.0) <= 1.0e-9, back[0]["implexClock"]
    for k, (a, b) in enumerate(zip(full[8:], back)):
        for w in ("stress", "tangent", "implexError", "implexClock"):
            assert [v.hex() for v in a[w]] == [v.hex() for v in b[w]], (k + 9, w, a[w], b[w])


# ------------------------------------------------------------------------------------------------ 9. guards
def _accepts(mat):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    try:
        ops.nDMaterial(*mat)
    except Exception:  # noqa: BLE001 - OpenSeesError: the parser refused
        ops.wipe()
        return False
    ops.wipe()
    return True


def test_option_guards():
    """Declared D-2: a missing or unknown value and `pseudo` without -implex are refused; `step` without -implex is
    accepted (the default, as -implexGe secant); pseudo combines with -implexGe frozen; -substep stays exclusive."""
    assert not _accepts(HS + ["-implex", "-implexClock", "foo"])
    assert not _accepts(HS + ["-implex", "-implexClock"])
    assert not _accepts(HS + ["-implexClock", "pseudo"])
    assert not _accepts(HSS + ["-implex", "-implexClock", "pseudo", "-substep", 1.0e-4])
    assert _accepts(HS + ["-implexClock", "step"])
    assert _accepts(HS + ["-implex", "-implexClock", "pseudo"])
    assert _accepts(HSS + ["-implex", "-implexClock", "pseudo", "-implexGe", "frozen"])
    assert _accepts(HSS + ["-implexClock", "pseudo", "-implex"])     # either order


_REFUSAL_CHILD = r'''
import sys
sys.path.insert(0, sys.argv[1]); sys.path.insert(0, sys.argv[2])
from _testbed import ops
CASES = {"both": ["-implexGe", "frozen", "-implexClock", "pseudo"], "ge": ["-implexGe", "frozen"],
         "clock": ["-implexClock", "pseudo"]}
extra = CASES[sys.argv[3]]
ops.wipe(); ops.model("basic", "-ndm", 3, "-ndf", 3)
try:
    ops.nDMaterial("LadrunoHS", 1, 30000.0, 30000.0, 90000.0, 0.5, 0.0, 35.0, 5.0, "-sig0", 100.0, *extra)
    print("ACCEPTED")
except Exception:  # noqa: BLE001 - OpenSeesError: the parser refused
    print("REFUSED")
'''


def _refusal_line(case):
    code, out = run_python_script(_REFUSAL_CHILD, argv=[_DIST_BIN, HERE, case])
    assert code == 0, out[-3000:]
    assert "REFUSED" in out and "ACCEPTED" not in out, out[-3000:]
    lines = [ln for ln in out.splitlines() if "LadrunoHS (tag 1)" in ln and "-implex" in ln and " need" in ln]
    assert len(lines) == 1, out[-3000:]
    return lines[0]


def test_refusal_names_both_options():
    """Review round 1 (nit): `-implexGe frozen` and `-implexClock pseudo` without -implex are refused with a line that
    names both; either option alone keeps its line (declared T-MSG)."""
    both = _refusal_line("both")
    assert "-implexGe" in both and "-implexClock pseudo" in both and "need -implex" in both, both
    ge = _refusal_line("ge")
    assert "-implexGe needs -implex" in ge and "-implexClock" not in ge, ge
    clock = _refusal_line("clock")
    assert "-implexClock pseudo needs -implex" in clock and "-implexGe" not in clock, clock


# ------------------------------------------------------------------------------------------------ 10. Tcl
_TCL = r'''
wipe
model basic -ndm 3 -ndf 3
set cube {{0 0 0} {1 0 0} {1 1 0} {0 1 0} {0 0 1} {1 0 1} {1 1 1} {0 1 1}}
set i 0
foreach c $cube {
  incr i
  node $i {*}$c
  fix $i [expr {[lindex $c 0] == 0}] [expr {[lindex $c 1] == 0}] [expr {[lindex $c 2] == 0}]
}
if {[catch {nDMaterial LadrunoHS 9 30000.0 30000.0 90000.0 0.5 0.0 35.0 5.0 -sig0 100.0 -implex -implexClock foo}]} {
  puts "REFUSED"
} else { puts "ACCEPTED" }
nDMaterial LadrunoHS 1 30000.0 30000.0 90000.0 0.5 0.0 35.0 5.0 -nu 0.2 -pref 100.0 -Rf 0.9 -sig0 100.0 -implex -implexClock pseudo
element stdBrick 1 1 2 3 4 5 6 7 8 1
timeSeries Constant 1
pattern Plain 1 1 {
  set i 0
  foreach c $cube {
    incr i
    set fx [expr {[lindex $c 0] == 1 ? -25.0 : 0.0}]
    set fy [expr {[lindex $c 1] == 1 ? -25.0 : 0.0}]
    if {$fx != 0.0 || $fy != 0.0} { load $i $fx $fy 0.0 }
  }
}
timeSeries Linear 2
pattern Plain 2 2 {
  foreach n {5 6 7 8} { sp $n 3 -1.0 }
}
system FullGeneral
numberer Plain
constraints Transformation
test NormDispIncr 1.0e-12 50 0
algorithm Newton
integrator LoadControl 1.0e-3
analysis Static
foreach fac {SCHED} {
  integrator LoadControl [expr {$fac * 1.0e-3}]
  if {[analyze 1] != 0} { puts "FAILED"; break }
  set s [eleResponse 1 material 1 stress]
  puts "Q [format %.17g [expr {[lindex $s 0] - [lindex $s 2]}]]"
}
puts DONE
'''


@pytest.mark.skipif(not _HAVE_EXE, reason="classic OpenSees exe not built")
def test_tcl_parity(tmp_path):
    """The Tcl nDMaterial path (the same OPS_ parser) takes `-implexClock pseudo` and refuses a bad value; the q
    sequence of the short deck equals the Python one within 1e-12 of q (bit equality expected, reported)."""
    path = os.path.join(tmp_path, "wp291.tcl")
    with open(path, "w") as f:
        f.write(_TCL.replace("SCHED", " ".join(repr(x) for x in _SHORT)))
    p = subprocess.run([_EXE, path], capture_output=True, text=True, timeout=600, cwd=str(tmp_path), check=False,
                       env=dict(os.environ, LADRUNO_OPENSEES_QUIET="1"), stdin=subprocess.DEVNULL)
    out = (p.stdout + p.stderr).splitlines()                 # classic OpenSees.exe writes puts to stderr
    assert "DONE" in [ln.strip() for ln in out] and "REFUSED" in [ln.strip() for ln in out], out[-30:]
    tcl = [float(ln.split()[1]) for ln in out if ln.startswith("Q ")]
    _build(HS + ["-implex", "-implexClock", "pseudo"])
    py = []
    for fac in _SHORT:
        ops.integrator("LoadControl", fac * 1.0e-3)
        assert ops.analyze(1) == 0
        py.append(_q())
    ops.wipe()
    assert len(tcl) == len(py) == len(_SHORT)
    for k, (a, b) in enumerate(zip(tcl, py)):
        assert abs(a - b) <= 1.0e-12 * abs(b), (k, a, b)


# ------------------------------------------------------------------------------------------------ 11. threads
_THREAD_CHILD = r'''
import json, sys
sys.path.insert(0, sys.argv[1]); sys.path.insert(0, sys.argv[2])
from _testbed import ops
n = int(sys.argv[3]); N = 3; a = 1.0 / N
ops.wipe(); ops.model("basic", "-ndm", 3, "-ndf", 3)
nid = lambda i, j, k: 1 + i + (N + 1) * (j + (N + 1) * k)
for k in range(N + 1):
    for j in range(N + 1):
        for i in range(N + 1):
            ops.node(nid(i, j, k), i * a, j * a, k * a)
            ops.fix(nid(i, j, k), int(i == 0), int(j == 0), int(k == 0))
ops.nDMaterial("LadrunoHS", 1, 30000.0, 30000.0, 90000.0, 0.5, 0.0, 35.0, 5.0, "-nu", 0.2, "-pref", 100.0,
               "-Rf", 0.9, "-sig0", 100.0, "-implex", "-implexClock", "pseudo")
t = 0
for k in range(N):
    for j in range(N):
        for i in range(N):
            t += 1
            ops.element("stdBrick", t, nid(i, j, k), nid(i + 1, j, k), nid(i + 1, j + 1, k), nid(i, j + 1, k),
                        nid(i, j, k + 1), nid(i + 1, j, k + 1), nid(i + 1, j + 1, k + 1), nid(i, j + 1, k + 1), 1)
w = lambda m: a if 0 < m < N else 0.5 * a
ops.timeSeries("Constant", 1); ops.pattern("Plain", 1, 1)
for k in range(N + 1):
    for j in range(N + 1):
        for i in range(N + 1):
            fx = -100.0 * w(j) * w(k) if i == N else 0.0
            fy = -100.0 * w(i) * w(k) if j == N else 0.0
            if fx or fy:
                ops.load(nid(i, j, k), fx, fy, 0.0)
ops.timeSeries("Linear", 2); ops.pattern("Plain", 2, 2)
for j in range(N + 1):
    for i in range(N + 1):
        ops.sp(nid(i, j, N), 3, -1.0)
ops.ladrunoThreads(n)
ops.system("BandGeneral"); ops.numberer("Plain"); ops.constraints("Transformation")
ops.test("NormDispIncr", 1.0e-12, 50, 0); ops.algorithm("Newton"); ops.integrator("LoadControl", 1.0e-3)
ops.analysis("Static")
steps = []
for fac in [1.0] * 8 + [0.5] * 4 + [1.0] * 6:
    ops.integrator("LoadControl", fac * 1.0e-3)
    rc = ops.analyze(1)
    s = ops.eleResponse(14, "material", 1, "stress")
    steps.append([rc, float(s[0] - s[2]).hex(), [float(x).hex() for nn in ops.getNodeTags() for x in ops.nodeDisp(nn)]])
ops.ladrunoThreads(1)
print("RESULT " + json.dumps(steps))
'''


def _thread_run(n):
    code, out = run_python_script(_THREAD_CHILD, argv=[_DIST_BIN, HERE, str(n)])
    assert code == 0, out[-3000:]
    res = [ln for ln in out.splitlines() if ln.startswith("RESULT ")]
    assert res, out[-3000:]
    return json.loads(res[-1][len("RESULT "):]), out


def test_threaded_pseudo_equals_serial():
    """WP-258: the pseudo latch is per instance and ops_Dt is written on the main thread before the threaded loops:
    a 27-element mesh with a halving gives the same bits on 4 threads as on 1 (where the binary has OpenMP)."""
    one, _ = _thread_run(1)
    assert all(s[0] == 0 for s in one), [s[0] for s in one]
    four, text = _thread_run(4)
    if "built WITHOUT LADRUNO_OPENMP" in text:
        pytest.skip("binary built with LADRUNO_OPENMP=OFF")
    assert "element update loop THREADED on 4 threads" in text, text[-3000:]
    assert one == four


# ------------------------------------------------------------------------------------------------ 11b. DC latch
# Review round 1: under LoadControl and Newmark ops_Dt is the same on every trial of a step, so no test above tells a
# first-trial latch from a clock that re-reads ops_Dt on every trial. Under DisplacementControl it differs: the first
# trial of a step is the predictor, whose dlambda comes from the paraelastic IMPL-EX tangent with no plastic offset,
# while the converged dlambda carries -f dsig_p_n. ONE integrator, created once (declared T-DC). Built once without the
# latch, test_dc_latch_takes_the_first_trial fails.
N_DC = 300


@functools.cache
def _dc_rows():
    """The T-DC deck: the probe cube, top z tied to node 5, lambda = q (100 kPa vertical confinement as a constant load,
    -1 reference load at node 5), DisplacementControl dU = -1e-4 for N_DC steps under -implexClock pseudo.
    Returns (rc per step, [(k, f, dt, converged dlambda)])."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for i, (x, y, z) in enumerate(CUBE, 1):
        ops.node(i, float(x), float(y), float(z))
        ops.fix(i, int(x == 0), int(y == 0), int(z == 0))
    for n in (6, 7, 8):
        ops.equalDOF(5, n, 3)
    ops.nDMaterial(*_mat(HS, "pseudo"))
    ops.element("stdBrick", 1, *range(1, 9), 1)
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    for i, (x, y, z) in enumerate(CUBE, 1):
        fx, fy = (-25.0 if x == 1 else 0.0), (-25.0 if y == 1 else 0.0)
        if fx or fy:
            ops.load(i, fx, fy, 0.0)
    ops.load(5, 0.0, 0.0, -100.0)                   # the vertical confinement: lambda = q
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    ops.load(5, 0.0, 0.0, -1.0)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Transformation")
    ops.test("NormDispIncr", 1.0e-12, 50, 0)
    ops.algorithm("Newton")
    ops.integrator("DisplacementControl", 5, 3, -1.0e-4)
    ops.analysis("Static")
    t0, rcs, rows = ops.getTime(), [], []
    for k in range(1, N_DC + 1):
        rcs.append(ops.analyze(1))
        if rcs[-1] != 0:
            break
        t = ops.getTime()
        c = [float(v) for v in ops.eleResponse(1, "material", 1, "implexClock")]
        rows.append((k, c[1], c[2], t - t0))
        t0 = t
    ops.wipe()
    return rcs, rows


def test_dc_latch_takes_the_first_trial():
    """Declared T-DC: L0 every step converges; L1 the recorded dt differs from the converged dlambda by more than 10 %
    at every step after the first (the latch takes the first trial, not the last); L2 f = dt_k / dt_{k-1}, 1 at step 1
    (no dt committed yet)."""
    rcs, rows = _dc_rows()
    assert rcs == [0] * N_DC, rcs[-5:]                                                     # L0
    assert rows[0][1] == 1.0, rows[0]                                                       # L2, no ratio
    close = [(k, dt, dlam) for k, _, dt, dlam in rows[1:] if abs(dt - dlam) <= 0.10 * abs(dlam)]
    assert not close, ("the recorded dt is the converged dlambda", len(close), close[:5])  # L1
    for (_, _, dt_prev, _), (k, f, dt, _) in itertools.pairwise(rows):
        assert abs(f - dt / dt_prev) <= 1.0e-9 * abs(dt / dt_prev), (k, f, dt, dt_prev)     # L2


@pytest.mark.xfail(strict=True, reason=(
    "declared T-DC L3, failed on the build it was declared on (review round 1): DisplacementControl::domainChanged "
    "applies the load at lambda + 1 to find the reference load (Domain::applyLoad sets ops_Dt = 1.0; it does not "
    "follow dU), and the Transformation handler's applyLoad then updates the element inside that probe, so step 1 "
    "latches 1.0 and step 2 gets f = 9.0, the predictor's dlambda over 1.0, and q = -23.6 kPa there against 9.7 in "
    "step mode (review round 2: Penalty and Lagrange do not update elements in the probe, step 1 latches the "
    "predictor and f = 1 at step 2). Keep `step` under DisplacementControl (210 plan, Known Differences 'IMPL-EX'; "
    "quirk WP-291-implex-clock-latches-the-dc-probe; follow-up #1277)"))
def test_dc_pseudo_ratio_is_about_one():
    """Declared T-DC L3: under DisplacementControl f stays within 1e-2 of 1 at every step after the first."""
    rcs, rows = _dc_rows()
    assert rcs == [0] * N_DC, rcs[-5:]
    bad = [(k, f) for k, f, _, _ in rows[1:] if abs(f - 1.0) > 1.0e-2]
    assert not bad, bad[:5]


# ------------------------------------------------------------------------------------------------ 12. the cap
# WP-291 cap lift (owner decision 2026-12-11, "Lift it for HS, measured"): LadrunoImplexClock's cap is per instance,
# 2 by default, and only LadrunoHS sets none. The four WP-217 users must keep f = min(ratio, 2). Each is driven along
# a fixed strain path on a dyadic grid (an sp on a Path series under LoadControl) with three dlambda schedules that
# share the path. At each event step the step is cut to 1/4 and the next one restored: A by 4 (ratio 4, f = 2 with the
# cap), B by 2 (ratio 2, f = 2: the same f history as A if and only if the cap is 2), D by 1.5 (f = 1.5). Every time
# and ratio is exact in binary. A == B bit for bit shows the cap; A != D shows the restore steps depend on f.
_BILIN_ARGS = (2.0e7, 0.05, 0.05, 100.0e3, -100.0e3,
               1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
               0.01, 0.01, 0.02, 0.02, 0.3, 0.3, 0.4, 0.4, 1.0, 1.0)   # as test_ladruno_cohesive_hinge_implex_bk


def _int_path(vertices):
    """Integer polyline through `vertices`, unit steps (the strain is m * h)."""
    out = [vertices[0]]
    for a, b in itertools.pairwise(vertices):
        s = 1 if b > a else -1
        out += list(range(a + s, b + s, s))
    return out


_CAP_CASES = {
    "LadrunoCohesiveHinge": ("uni", ("LadrunoCohesiveHinge", 1, 120.0, 1.5, "-exp", "-penalty", 48000.0, "-implex",
                                     "-implexDt", "pseudo"), 2.0 ** -13, _int_path([0, 80]), (24, 30, 36, 42, 48, 54)),
    "LadrunoCohesiveHingeBiaxial": ("bi", ("LadrunoCohesiveHingeBiaxial", 1, 120.0, 1.5, 80.0, 1.0, "-exp", "-implex",
                                           "-implexDt", "pseudo"), 2.0 ** -19, _int_path([0, 70]),
                                    (16, 22, 28, 34, 40, 46)),
    "ModIMKPeakOriented": ("uni", ("ModIMKPeakOriented", 1, *_BILIN_ARGS, "-implex", "-implexDt", "pseudo"),
                           2.0 ** -12, _int_path([0, 64, -16, 82, -82]), (30, 56, 100, 160, 230, 330)),
    "Bilin": ("uni", ("Bilin", 1, *_BILIN_ARGS, "-implex", "-implexDt", "pseudo"),
              2.0 ** -12, _int_path([0, 64, -16, 82, -82]), (30, 56, 100, 160, 230, 330)),
}


def _cap_dts(n, events, restore):
    """dlambda per step: 1, cut to 1/4 at each event step, multiplied by `restore` on the step after it."""
    dts, d = [], 1.0
    for k in range(1, n + 1):
        if k in events:
            d *= 0.25
        elif k - 1 in events:
            d *= restore
        dts.append(d)
    return dts


def _cap_drive(name, restore):
    kind, args, h, path, events = _CAP_CASES[name]
    dts = _cap_dts(len(path) - 1, events, restore)
    times = [0.0]
    for d in dts:
        times.append(times[-1] + d)
    ops.wipe()
    if kind == "uni":
        ops.model("basic", "-ndm", 1, "-ndf", 1)
        ops.node(1, 0.0)
        ops.node(2, 0.0)
        ops.fix(1, 1)
        ops.uniaxialMaterial(*args)
        ops.element("zeroLength", 1, 1, 2, "-mat", 1, "-dir", 1)
        series = [[m * h for m in path]]
    else:
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(1, 0.0, 0.0)
        ops.node(2, 0.0, 0.0)
        ops.fix(1, 1, 1, 1)
        ops.fix(2, 0, 0, 1)
        ops.nDMaterial(*args)
        ops.element("zeroLengthND", 1, 1, 2, 1)
        series = [[m * h for m in path], [m * h * 0.5 for m in path]]   # alpha_y = alpha_z / 2: radial, off-axis
    for j, vals in enumerate(series):
        ops.timeSeries("Path", j + 1, "-time", *times, "-values", *vals)
        ops.pattern("Plain", j + 1, j + 1)
        ops.sp(2, j + 1, 1.0)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Transformation")
    ops.test("NormDispIncr", 1.0e-12, 25, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", dts[0])
    ops.analysis("Static")
    out = []
    for k, d in enumerate(dts, 1):
        ops.integrator("LoadControl", d)
        assert ops.analyze(1) == 0, (name, restore, k)
        if kind == "uni":
            out.append(float(ops.eleResponse(1, "basicForce")[0]))
        else:
            out += [float(ops.eleResponse(1, "material", "momentZ")[0]),
                    float(ops.eleResponse(1, "material", "momentY")[0])]
    ops.wipe()
    return out


@pytest.mark.parametrize("name", sorted(_CAP_CASES))
def test_wp217_users_keep_the_cap_of_2(name):
    """The four WP-217 users keep f = min(dt/dt_n, 2) under -implexDt pseudo (LadrunoHS alone has no cap): a restore by
    4 equals a restore by 2 bit for bit (both f = 2), and a restore by 1.5 differs (the restore steps depend on f)."""
    a, b, d = _cap_drive(name, 4.0), _cap_drive(name, 2.0), _cap_drive(name, 1.5)
    assert [v.hex() for v in a] == [v.hex() for v in b], (name, "a restore by 4 is not capped at 2")
    scale = max(abs(v) for v in a)
    assert max(abs(x - y) for x, y in zip(a, d)) > 1.0e-9 * scale, (name, "the restore steps do not depend on f")
