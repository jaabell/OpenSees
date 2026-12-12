"""LadrunoConcrete3D: strict-xfail pins of the open defects the 2026-12-09 state assessment found (WP-284).

The assessment of LadrunoConcrete3D on ladruno 32851315c (study repo ladruno-concrete-validation,
reports/assessment/ladruno_concrete3d_state_2026-12-09.md; repro scripts under runs/assessment_2026-12-09/challenge/)
found four defects that no test pinned. Each case below states the CORRECT physics, so it fails on today's build and
is marked ``xfail(strict=True, raises=AssertionError)``: the fix makes the case pass, strict turns that XPASS into a
failure, and the fixing PR must remove the marker (the pin becomes a plain regression gate). A broken PRECONDITION
raises RuntimeError instead, which ``raises=AssertionError`` does not absorb: if the deck stops reproducing the
setting the defect needs, the case FAILS loudly rather than xfailing for the wrong reason.

- V1, units-dependent fine-step softening. Uniaxial strain (NDTest, committed each step), the same physical material in
  SI (Pa, m) and in MPa-mm. At d_eps = 5e-6/256 and 5e-6/512 the SI softening branch was far too ductile (sigma_xx at
  3e-4: 2.639 MPa against 0.891); MPa-mm is step-converged and SI agrees with it at d_eps 5e-6/128 (challenge
  c2_finestep_nd.py). The pin: SI equals MPa-mm to 1e-6 relative at every probe (the assessment's done-when).
  FIXED by WP-287 (the elastic check compared the dimensionless f with tol * fc): now a plain regression gate.
- V2, the Tier-1 global Newton fails at the dead-point crossing. One unit cube (lch 0.1 m, SI), uniaxial stress,
  path 0 -> 1e-3 -> -3e-3 at d_eps 5e-6, NormDispIncr 1e-9: the step after omega_t passes 0.998 under compression
  does not converge (step 928, eps -2.64e-3), on stdBrick and LadrunoBrick alike; ``-noDead`` completes the same deck
  (challenge c3_dead_reversal.py). The pin: the path completes with the default dead threshold.
- #1231 / R3 / CR-01, -implex refuses whenever the implicit companion return refuses, although the stress it reports
  is the explicit one. One LadrunoBrick under homogeneous strain: R3's deck (tension ray to omega_t 0.9976, then one
  0.01 step, ``-subIncr refuse``; robustness/implex_element.py) and the checker's (preload to 40 eps_cr at lateral
  -0.2, then one 0.8 step along x, both sub-increment modes; challenge c4_implex_refusal.py used 0.6, see below). The precondition is
  that Tier-1 refuses the same step (the companion return fails); the pin: the -implex step is not refused and its
  stress is finite. FIXED by WP-289 (ADR-288: the companion runs at commit and falls back to an explicit commit
  instead of refusing): now plain regression gates.
- T-05, the direct tension return refuses at extreme single steps from the virgin state. One LadrunoBrick, lateral
  +0.3, eps_xx 0.14 and 0.17 in one ``algorithm Linear`` step, ``-subIncr refuse``: every trial refuses (10/10 in the
  checker's run; challenge c1_window.py), while 0.10 integrates (the precondition). The pin: the trial integrates.
  The ``deterministic`` mode refuses these steps only intermittently (5/10 at 0.14), so it is not pinned here.

Every case gave the same outcome, and bit-identical failure messages (stresses to full repr), in three runs.
Measured wall time on a 32851315c build (ladrunoBuild c3cc9d85f), Windows: 11-17 s for the file's 9 cases, the slowest
case ~3 s (V2 stdBrick: two 1000-step reversal paths).
"""
import itertools
import math

import pytest

from _testbed import ops

pytestmark = [pytest.mark.zone_a]

_CUBE = {1: (0, 0, 0), 2: (1, 0, 0), 3: (1, 1, 0), 4: (0, 1, 0),
         5: (0, 0, 1), 6: (1, 0, 1), 7: (1, 1, 1), 8: (0, 1, 1)}


def _require(cond, msg):
    """A precondition, not the defect: RuntimeError is not absorbed by xfail(raises=AssertionError)."""
    if not cond:
        raise RuntimeError("precondition: " + msg)


# ---------------------------------------------------------------------------------------------------------------
# V1: units-dependent fine-step softening (uniaxial strain, NDTest)
# ---------------------------------------------------------------------------------------------------------------
_SI = {"E": 30e9, "fc": 30e6, "ft": 3e6, "gf": 120.0, "gc": 30e3, "lch": 0.1, "to_mpa": 1e-6}
_MM = {"E": 30000.0, "fc": 30.0, "ft": 3.0, "gf": 0.12, "gc": 30.0, "lch": 100.0, "to_mpa": 1.0}
_PROBES = (1.5e-4, 2.0e-4, 3.0e-4, 4.0e-4)
_V1_CACHE = {}


def _uniaxial_strain_curve(units, de):
    """sigma_xx (MPa) at the probe strains of a uniaxial-strain tension ramp in steps of `de`, committed each step."""
    key = (units["E"], de)
    if key in _V1_CACHE:
        return _V1_CACHE[key]
    u = units
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    ops.nDMaterial("LadrunoConcrete3D", 1, u["E"], 0.2, u["fc"], u["ft"], u["gf"], u["gc"],
                   "-kupfer", 1.16, "-lch", u["lch"])
    n = round(_PROBES[-1] / de)
    want = {round(p / de): p for p in _PROBES}
    out = {}
    for k in range(1, n + 1):
        ops.NDTest("SetStrain", 1, k * de, 0.0, 0.0, 0.0, 0.0, 0.0)
        ops.NDTest("CommitState", 1)
        if k in want:
            out[want[k]] = ops.NDTest("GetStress", 1)[0] * u["to_mpa"]
    _V1_CACHE[key] = out
    return out


_V1_REF_DE = 5.0e-6 / 128          # SI is still right here (challenge c2: 0.89137 at 3e-4, as MPa-mm)


@pytest.mark.parametrize("refine", [256, 512])                       # WP-287 fixed V1: no longer xfail
def test_v1_si_equals_mpa_mm_at_fine_steps(refine):
    de = 5.0e-6 / refine
    mm_ref = _uniaxial_strain_curve(_MM, _V1_REF_DE)
    si_ref = _uniaxial_strain_curve(_SI, _V1_REF_DE)
    mm = _uniaxial_strain_curve(_MM, de)
    for p in _PROBES:
        _require(math.isclose(si_ref[p], mm_ref[p], rel_tol=1e-5),
                 f"SI and MPa-mm agree at the reference step d_eps {_V1_REF_DE:.4g} (eps {p:g}: "
                 f"{si_ref[p]!r} vs {mm_ref[p]!r} MPa)")
        _require(math.isclose(mm[p], mm_ref[p], rel_tol=1e-6),
                 f"MPa-mm is step-converged (eps {p:g}: {mm[p]!r} at d_eps {de:.4g} vs {mm_ref[p]!r})")
    si = _uniaxial_strain_curve(_SI, de)
    bad = {p: (si[p], mm[p]) for p in _PROBES if not math.isclose(si[p], mm[p], rel_tol=1e-6)}
    assert not bad, (f"d_eps {de:.4g}: SI sigma_xx differs from MPa-mm (MPa) at "
                     + ", ".join(f"eps {p:g}: {a:.6g} vs {b:.6g}" for p, (a, b) in bad.items()))


# ---------------------------------------------------------------------------------------------------------------
# V2: Tier-1 Newton at the dead-point crossing under compression after tension cracking
# ---------------------------------------------------------------------------------------------------------------
_V2 = {"E": 30.0e9, "nu": 0.2, "fc": 30.0e6, "ft": 3.0e6, "gf": 120.0, "gc": 30.0e3, "lch": 0.1}


def _v2_reversal(ele, extra=()):
    """Uniaxial stress on a unit-scaled cube (side lch), top-face z displacement prescribed by sp along the Path
    0 -> 1e-3 -> -3e-3 (strain), d_eps 5e-6, Newton + NormDispIncr 1e-9. Returns (completed, steps done, steps,
    last converged (eps_zz, mean omega_t))."""
    m = _V2
    lch, de, path = m["lch"], 5.0e-6, (0.0, 1.0e-3, -3.0e-3)
    times, t = [0.0], 0
    for a, b in itertools.pairwise(path):
        t += round(abs(b - a) / de)
        times.append(float(t))
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for i, (x, y, z) in _CUBE.items():
        ops.node(i, lch * x, lch * y, lch * z)
    ops.nDMaterial("LadrunoConcrete3D", 1, m["E"], m["nu"], m["fc"], m["ft"], m["gf"], m["gc"],
                   "-kupfer", 1.16, "-lch", lch, *extra)
    ops.element(ele, 1, *range(1, 9), 1)
    for i, (x, y, z) in _CUBE.items():
        ops.fix(i, int(x == 0), int(y == 0), int(z == 0))
    ops.timeSeries("Path", 1, "-time", *times, "-values", *path)
    ops.pattern("Plain", 1, 1)
    for n in (5, 6, 7, 8):
        ops.sp(n, 3, lch)
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", 1.0e-9, 50, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    last = None
    for k in range(t):
        if ops.analyze(1) != 0:
            return False, k, t, last
        if k % 50 == 49 or k > 900:
            wt = sum(ops.eleResponse(1, "material", g, "damage")[0] for g in range(1, 9)) / 8.0
            last = (ops.nodeDisp(5, 3) / lch, wt)
    return True, t, t, last


@pytest.mark.xfail(strict=True, raises=AssertionError,
                   reason="V2: Tier-1 Newton fails once omega_t crosses omegaDead 0.998 in compression after "
                          "tension cracking (-noDead completes); flips when fixed")
@pytest.mark.parametrize("ele", ["stdBrick", "LadrunoBrick"])
def test_v2_reversal_through_the_dead_threshold_completes(ele):
    ok, done, steps, last = _v2_reversal(ele, ("-noDead",))
    _require(ok, f"{ele} -noDead completes the reversal path (stopped at step {done} of {steps}, last {last})")
    ok, done, steps, last = _v2_reversal(ele)
    assert ok, (f"{ele}: the global Newton failed at step {done} of {steps} "
                f"(last converged eps_zz, omega_t = {last})")


# ---------------------------------------------------------------------------------------------------------------
# #1231 / R3 / CR-01: -implex refuses the trial when only the implicit companion return refuses
# ---------------------------------------------------------------------------------------------------------------
_E, _NU, _FC, _FT, _GF, _GC, _LCH = 30000.0, 0.2, 30.0, 3.0, 0.1, 5.0, 50.0
_ECR = _FT / _E


def _brick(mat_args):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for t, c in _CUBE.items():
        ops.node(t, *c)
    ops.nDMaterial("LadrunoConcrete3D", 1, _E, _NU, _FC, _FT, _GF, _GC, "-lch", _LCH, *mat_args)
    ops.element("LadrunoBrick", 1, *range(1, 9), 1)
    ops.timeSeries("Constant", 1)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Penalty", 1.0e12, 1.0e12)
    ops.integrator("LoadControl", 1.0)
    ops.algorithm("Linear")
    ops.analysis("Static")


class _Imposer:
    """Homogeneous strain e = (exx, eyy, ezz, gxy, gyz, gzx) (engineering shear) imposed by sp, one load pattern per
    step (the previous one removed), u = eps . x; one `algorithm Linear` step each."""

    def __init__(self):
        self.pat = 0

    def __call__(self, e):
        if self.pat:
            ops.remove("loadPattern", self.pat)
        self.pat += 1
        ops.pattern("Plain", self.pat, 1)
        exx, eyy, ezz, gxy, gyz, gzx = e
        for t, (x, y, z) in _CUBE.items():
            ops.sp(t, 1, exx * x + 0.5 * gxy * y + 0.5 * gzx * z)
            ops.sp(t, 2, 0.5 * gxy * x + eyy * y + 0.5 * gyz * z)
            ops.sp(t, 3, 0.5 * gzx * x + 0.5 * gyz * y + ezz * z)
        return ops.analyze(1)


def _r3_step(mat_args):
    """R3 (robustness/implex_element.py): tension ray x eps_cr (1, -0.05, -0.05, 0.3, 0, 0) in steps of 1 eps_cr until
    the committed omega_t >= 0.996, then one |d eps| = 0.01 step along a fixed unit direction. Returns
    (rc of that step, committed omega_t before it, GP1 stress after it)."""
    _brick(mat_args)
    imp = _Imposer()
    ray = (1.0, -0.05, -0.05, 0.3, 0.0, 0.0)
    x = 1.0
    while True:
        e = [c * x * _ECR for c in ray]
        _require(imp(e) == 0, f"the R3 history step at x = {x} eps_cr integrates ({mat_args})")
        wt = ops.eleResponse(1, "material", 1, "damage")[0]
        if wt >= 0.996:
            break
        x += 1.0
        _require(x < 200, "the R3 ray reaches omega_t 0.996")
    u = (0.8, 0.3, -0.2, 0.4, 0.1, -0.25)
    nu = math.sqrt(sum(c * c for c in u))
    rc = imp([a + 0.01 * b / nu for a, b in zip(e, u)])
    return rc, wt, list(ops.eleResponse(1, "material", 1, "stress"))


def _c4_step(mode, implex):
    """The checker's deck (challenge/c4_implex_refusal.py): 40 Path steps to 40 eps_cr along (1, -0.2, -0.2), then one
    step of 0.8 along x. Returns (rc of the wild step, GP1 stress after it).
    WP-295: the checker's 0.6 is a knife-edge in `deterministic` mode: scanning 0.30..1.00 by 0.02, Tier-1 refuses at
    scattered step sizes (ladruno ....R.RRRR.....RRRRR.RRRRRRRRRRRRRRR, the SD eigensolver .....RRR.R......R.RR.RRRRRRRRRRRRR..)
    and 0.6 integrates under SD. Both kernels refuse throughout 0.72..0.96 (`refuse` mode everywhere), so 0.8."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for t, c in _CUBE.items():
        ops.node(t, *c)
    ops.nDMaterial("LadrunoConcrete3D", 1, _E, _NU, _FC, _FT, _GF, _GC, "-lch", _LCH, "-subIncr", mode,
                   *(["-implex"] if implex else []))
    ops.element("LadrunoBrick", 1, *range(1, 9), 1)
    npre = 40
    e0 = (40.0 * _ECR, -0.2 * 40.0 * _ECR, -0.2 * 40.0 * _ECR)
    e1 = (e0[0] + 0.8, e0[1], e0[2])
    tag = 0
    for i, c in _CUBE.items():
        for d in range(3):
            tag += 1
            ops.timeSeries("Path", tag, "-time", 0.0, float(npre), float(npre + 1),
                           "-values", 0.0, e0[d] * c[d], e1[d] * c[d])
            ops.pattern("Plain", tag, tag)
            ops.sp(i, d + 1, 1.0)
    ops.constraints("Transformation")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", 1.0e-9, 10, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    for k in range(npre):
        _require(ops.analyze(1) == 0, f"the c4 preload step {k} integrates ({mode}, implex={implex})")
    rc = ops.analyze(1)
    return rc, list(ops.eleResponse(1, "material", 1, "stress"))


def test_1231_r3_implex_step_is_not_refused_by_its_companion():
    rc_t1, _, _ = _r3_step(["-gcLegacy", "-subIncr", "refuse"])
    _require(rc_t1 != 0, f"Tier-1 refuses R3's 0.01 step (the companion return fails there; rc {rc_t1})")
    rc, wt, sig = _r3_step(["-gcLegacy", "-subIncr", "refuse", "-implex"])
    _require(0.996 <= wt < 0.998, f"R3's committed point is live and cracked (omega_t {wt})")
    assert rc == 0, f"-implex refused R3's 0.01 step at omega_t {wt:.5f} (rc {rc})"
    assert all(math.isfinite(s) for s in sig), f"-implex stress after the step is not finite: {sig}"


@pytest.mark.parametrize("mode", ["refuse", "deterministic"])          # WP-289 fixed #1231: no longer xfail
def test_1231_c4_implex_wild_step_is_not_refused_by_its_companion(mode):
    rc_t1, _ = _c4_step(mode, implex=False)
    _require(rc_t1 != 0, f"Tier-1 refuses the 0.8 step from 40 eps_cr ({mode}; rc {rc_t1})")
    rc, sig = _c4_step(mode, implex=True)
    assert rc == 0, f"-implex ({mode}) refused the 0.8 step from 40 eps_cr (rc {rc})"
    assert all(math.isfinite(s) for s in sig), f"-implex stress after the step is not finite: {sig}"


# ---------------------------------------------------------------------------------------------------------------
# T-05: the direct tension return at extreme single steps from the virgin state
# ---------------------------------------------------------------------------------------------------------------
def _t05_trial(exx, lat=0.3, mode="refuse"):
    """One LadrunoBrick, homogeneous normal strain (exx, lat exx, lat exx) imposed by sp from the virgin state in one
    `algorithm Linear` step (challenge/c1_window.py brick_trial)."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for t, c in _CUBE.items():
        ops.node(t, *c)
    ops.nDMaterial("LadrunoConcrete3D", 1, _E, _NU, _FC, _FT, _GF, _GC, "-lch", _LCH, "-gcLegacy", "-subIncr", mode)
    ops.element("LadrunoBrick", 1, *range(1, 9), 1)
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    eps = (exx, lat * exx, lat * exx)
    for t, c in _CUBE.items():
        for d in range(3):
            ops.sp(t, d + 1, eps[d] * c[d])
    ops.constraints("Transformation")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", 1.0e-9, 5, 0)
    ops.algorithm("Linear")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    return ops.analyze(1)


@pytest.mark.xfail(strict=True, raises=AssertionError,
                   reason="T-05: the direct tension return refuses extreme single-step trials from virgin "
                          "(lateral +0.3, eps_xx 0.14 / 0.17, -subIncr refuse); flips when fixed")
@pytest.mark.parametrize("exx", [0.14, 0.17])
def test_t05_extreme_single_step_tension_trial_integrates(exx):
    _require(_t05_trial(0.10) == 0, "the same deck integrates eps_xx 0.10 (lateral +0.3, refuse)")
    pts = [exx * (1.0 + 2.0e-6 * i / 4) for i in range(4)]
    refused = [p for p in pts if _t05_trial(p) != 0]
    assert not refused, f"eps_xx {exx}: {len(refused)} of {len(pts)} single-step trials refused"
