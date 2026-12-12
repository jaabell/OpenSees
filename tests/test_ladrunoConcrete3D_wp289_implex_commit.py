"""LadrunoConcrete3D IMPL-EX: the implicit companion at commit, and a commit that never refuses (WP-289, ADR-288).

Under `-implex` the reported stress and secant are built from the committed state alone, so the trial runs no return map:
the implicit companion (the hardening return + the dual damage update) runs once per step, in commitState, at the strain
and dt the last trial recorded. A companion that fails there commits the extrapolated state the step used (the explicit
commit) instead of refusing, because nothing can undo a commit (ADR-288 D1-D2). `-implexControl tol tmin` keeps the
companion in every trial and refuses the trial on ASDConcrete3D's error rule (D4); `-implexControl 1e300 0` is therefore
exactly the pre-WP-289 `-implex`, which is what the equivalence gates compare against on the same build.

Gates (ADR-288 §3):
- G2 equivalence: wherever the companion converges, the deferred path commits bit-identical states and reports
  bit-identical stresses, damages, kappa_p, effective stresses and plastic strains (3D brick with -autoRegularization,
  the plane-stress quad, which condenses sigma_22 on the explicit stress).
- G1 / G5: the #1231 decks no longer refuse under -implex (the pins in test_ladrunoConcrete3D_assessment_pins.py flip);
  the explicit commits are counted; the continuation stays finite; a discarding host (stdBrick) does not abort on a
  commit refusal; and -implexControl still refuses the same step at the trial. A static check pins that the commit-time
  companion path never declares a commit refusal.
- G4: forced explicit commits (-implexTestFallback k, a test hook) keep the analysis converging and finite.
- D4: -implexControl refuses on the error rule while dt >= tmin dt0 and accepts once the step is cut below it.
- #1257: LogStrain over LadrunoConcrete3D commits b^e = exp(2 C_e : sigma_eff), the effective stress, not the nominal one.
"""
import math
import os
import re

import numpy as np
import pytest

from _testbed import ops

pytestmark = [pytest.mark.zone_a]

_E, _NU, _FC, _FT, _GF, _GC, _LCH = 30000.0, 0.2, 30.0, 3.0, 0.1, 5.0, 50.0
_ECR = _FT / _E
_CUBE = {1: (0, 0, 0), 2: (1, 0, 0), 3: (1, 1, 0), 4: (0, 1, 0),
         5: (0, 0, 1), 6: (1, 0, 1), 7: (1, 1, 1), 8: (0, 1, 1)}
_RESP = ("stress", "damage", "kappaP", "effectiveStress", "plasticStrain")


def _mat(tag, *opts, lch=_LCH):
    ops.nDMaterial("LadrunoConcrete3D", tag, _E, _NU, _FC, _FT, _GF, _GC, "-lch", lch, *opts)


def _analysis(tol=1.0e-10, iters=25):
    ops.constraints("Transformation")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", tol, iters, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")


# ---------------------------------------------------------------------------------------------------------------------
# G2: bit-identical to the trial-time companion wherever it converges
# ---------------------------------------------------------------------------------------------------------------------
def _brick_cycle(opts, ele="LadrunoBrick"):
    """One brick, homogeneous strain along a tension -> compression -> tension path (Path series on every dof), Newton
    each step. Returns the per-step material responses of GP 1 and the analyze codes."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for t, c in _CUBE.items():
        ops.node(t, *c)
    _mat(1, *opts)
    ops.element(ele, 1, *range(1, 9), 1)
    # (exx, eyy, ezz) waypoints in eps_cr: crack in x under lateral contraction, close it, crush a little, reopen
    way = [(0, 0, 0), (12, -2, -1), (40, -6, -3), (-30, 5, 4), (-80, 14, 9), (25, -3, -2)]
    times = [0.0, 15.0, 45.0, 85.0, 120.0, 160.0]
    tag = 0
    for i, c in _CUBE.items():
        for d in range(3):
            tag += 1
            ops.timeSeries("Path", tag, "-time", *times, "-values", *[w[d] * _ECR * c[d] for w in way])
            ops.pattern("Plain", tag, tag)
            ops.sp(i, d + 1, 1.0)
    _analysis()
    rows, codes = [], []
    for _ in range(int(times[-1])):
        codes.append(ops.analyze(1))
        rows.append(tuple(tuple(ops.eleResponse(1, "material", 1, r)) for r in _RESP))
    return rows, codes


@pytest.mark.parametrize("extra", [(), ("-autoRegularization",), ("-subIncr", "adaptive")])
def test_g2_brick_deferred_equals_trial_time_companion(extra):
    ref, ref_codes = _brick_cycle(("-implex", "-implexControl", 1.0e300, 0.0) + extra)
    new, new_codes = _brick_cycle(("-implex",) + extra)
    assert ref_codes == new_codes and all(c == 0 for c in new_codes), (ref_codes, new_codes)
    damaged = max(r[1][0] for r in new)
    assert damaged > 0.5, f"the cycle should crack the point (omega_t max {damaged})"
    diff = [k for k, (a, b) in enumerate(zip(ref, new)) if a != b]
    assert not diff, f"deferred IMPL-EX differs from the trial-time companion at steps {diff[:5]}: {ref[diff[0]]} vs {new[diff[0]]}"


def _quad_cycle(opts):
    """Plane-stress quad (the sigma_22 = 0 condensation runs on the explicit stress), cyclic x stretch."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    for t, (x, y) in {1: (0, 0), 2: (1, 0), 3: (1, 1), 4: (0, 1)}.items():
        ops.node(t, x, y)
    _mat(1, *opts)
    ops.element("quad", 1, 1, 2, 3, 4, 1.0, "PlaneStress", 1)
    ops.fix(1, 1, 1)
    ops.fix(2, 0, 1)
    ops.fix(4, 1, 0)
    ops.timeSeries("Path", 1, "-time", 0.0, 30.0, 70.0, 100.0, "-values", 0.0, 30.0 * _ECR, -40.0 * _ECR, 20.0 * _ECR)
    ops.pattern("Plain", 1, 1)
    ops.sp(2, 1, 1.0)
    ops.sp(3, 1, 1.0)
    ops.equalDOF(2, 3, 2)
    _analysis()
    rows, codes = [], []
    for _ in range(100):
        codes.append(ops.analyze(1))
        rows.append(tuple(tuple(ops.eleResponse(1, "material", 1, r)) for r in _RESP))
    return rows, codes


def test_g6_plane_stress_deferred_equals_trial_time_companion():
    ref, ref_codes = _quad_cycle(("-implex", "-implexControl", 1.0e300, 0.0))
    new, new_codes = _quad_cycle(("-implex",))
    assert ref_codes == new_codes and all(c == 0 for c in new_codes), (ref_codes, new_codes)
    assert max(r[1][0] for r in new) > 0.5
    diff = [k for k, (a, b) in enumerate(zip(ref, new)) if a != b]
    assert not diff, f"plane stress: deferred differs at steps {diff[:5]}"


def test_deferred_trial_runs_no_return_map():
    """The deferred trial runs no return map: the per-instance return-map counters move only at commit, once per step."""
    _brick_cycle(("-implex",))
    trials, _ = ops.eleResponse(1, "material", 1, "tangentForms")
    sub_def = ops.eleResponse(1, "material", 1, "substeps")[0]
    _brick_cycle(("-implex", "-implexControl", 1.0e300, 0.0))
    sub_ctl = ops.eleResponse(1, "material", 1, "substeps")[0]
    assert sub_def <= sub_ctl, (sub_def, sub_ctl)


# ---------------------------------------------------------------------------------------------------------------------
# G1 / G5: the #1231 class commits explicitly instead of refusing
# ---------------------------------------------------------------------------------------------------------------------
def _c4(opts, ele="LadrunoBrick", extra_steps=0):
    """The assessment's c4 deck: 40 steps to 40 eps_cr along (1, -0.2, -0.2), one 0.8 step along x (WP-295: 0.6 is a
    `deterministic` knife-edge, see test_ladrunoConcrete3D_assessment_pins._c4_step), then `extra_steps`
    steps holding the strain. Returns (codes after the preload, GP1 stress, fallbacks)."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for t, c in _CUBE.items():
        ops.node(t, *c)
    _mat(1, *opts)
    ops.element(ele, 1, *range(1, 9), 1)
    npre = 40
    e0 = (40.0 * _ECR, -0.2 * 40.0 * _ECR, -0.2 * 40.0 * _ECR)
    e1 = (e0[0] + 0.8, e0[1], e0[2])
    tag = 0
    for i, c in _CUBE.items():
        for d in range(3):
            tag += 1
            ops.timeSeries("Path", tag, "-time", 0.0, float(npre), float(npre + 1), float(npre + 1 + extra_steps + 1),
                           "-values", 0.0, e0[d] * c[d], e1[d] * c[d], e1[d] * c[d])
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
        assert ops.analyze(1) == 0, f"preload step {k}"
    codes = [ops.analyze(1) for _ in range(1 + extra_steps)]
    sig = list(ops.eleResponse(1, "material", 1, "stress"))
    # summed over the 8 Gauss points: the homogeneous deck's points drift apart by round-off, and under `deterministic`
    # some converge their companion on the wild step while others fall back (measured at 0.8: GP 1 converges, 3 of 8 fall back,
    # which 3 depends on round-off: they differ between the Jacobi and the SD eigensolver; at 0.6 it was 4 of 8)
    fb = sum(ops.eleResponse(1, "material", g, "implexFallbacks")[0] for g in range(1, 9)) if ele == "LadrunoBrick" else None
    return codes, sig, fb


@pytest.mark.parametrize("mode", ["refuse", "deterministic"])
def test_g1_c4_wild_step_commits_explicitly_and_continues(mode):
    codes, sig, fb = _c4(("-subIncr", mode, "-implex"), extra_steps=5)
    assert all(c == 0 for c in codes), f"-implex ({mode}): {codes}"
    assert all(math.isfinite(s) for s in sig), sig
    assert fb >= 1, f"the companion fails on the wild step, so explicit commits are counted ({fb})"


@pytest.mark.parametrize("mode", ["refuse", "deterministic"])
def test_g1_implex_control_still_refuses_the_wild_step_at_the_trial(mode):
    codes, _, _ = _c4(("-subIncr", mode, "-implexControl", 1.0e300, 0.0))
    assert codes[0] < 0, f"-implexControl keeps the trial-time companion, which refuses the 0.8 step ({codes})"


def test_g5_discarding_host_does_not_abort_on_a_commit_refusal():
    """stdBrick drops the material's trial code; before WP-289 the WP-99 latch aborted its commit (Domain -1)."""
    codes, sig, _ = _c4(("-subIncr", "refuse", "-implex"), ele="stdBrick", extra_steps=3)
    assert all(c == 0 for c in codes), codes
    assert all(math.isfinite(s) for s in sig), sig


def test_g5_commit_companion_never_declares_a_commit_refusal():
    src = os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, "SRC", "material", "nD",
                       "LadrunoConcrete3D.cpp")
    text = open(src, encoding="utf-8").read()
    m = re.search(r"int LadrunoConcrete3D::commitImplexCompanion\(void\)\s*\{(.*?)\n\}", text, re.S)
    assert m, "commitImplexCompanion not found"
    body = m.group(1)
    assert "ladrunoNoteCommitRefusal" not in body and "LADRUNO_MATERIAL_REFUSED" not in body


# ---------------------------------------------------------------------------------------------------------------------
# G4: forced explicit commits
# ---------------------------------------------------------------------------------------------------------------------
def _uniaxial_softening(opts, nsteps=60, de=1.0 * _ECR):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for t, c in _CUBE.items():
        ops.node(t, *c)
    _mat(1, *opts)
    ops.element("LadrunoBrick", 1, *range(1, 9), 1)
    for t, c in _CUBE.items():
        if c[0] == 0: ops.fix(t, 1, 0, 0)
        if c[1] == 0: ops.fix(t, 0, 1, 0)
        if c[2] == 0: ops.fix(t, 0, 0, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for t, c in _CUBE.items():
        if c[0] == 1: ops.sp(t, 1, de)
    _analysis()
    out = []
    for _ in range(nsteps):
        rc = ops.analyze(1)
        out.append((rc, ops.eleResponse(1, "material", 1, "stress")[0], ops.eleResponse(1, "material", 1, "damage")[0],
                    ops.eleResponse(1, "material", 1, "implexError")[0]))
    fb = ops.eleResponse(1, "material", 1, "implexFallbacks")[0]
    return out, fb


@pytest.mark.parametrize("every", [2, 5])
def test_g4_forced_explicit_commits_converge_and_stay_finite(every):
    """Every k-th commit falls back. (k = 1 from the virgin state never learns a rate: dw_n = depl_n = 0, so every explicit
    commit is elastic and the point never softens. That is the explicit commit's definition, not a defect.)"""
    ref, fb0 = _uniaxial_softening(("-implex",))
    run, fb = _uniaxial_softening(("-implex", "-implexTestFallback", every))
    assert fb0 == 0
    assert fb == pytest.approx(60 / every, abs=1), fb
    assert all(r[0] == 0 for r in run), [r[0] for r in run]
    assert all(math.isfinite(r[1]) for r in run)
    errs = [r[3] for r in run]
    assert any(math.isinf(e) for e in errs), "an explicit commit reports an infinite error estimate"
    if every > 1:
        assert all(math.isfinite(e) for k, e in enumerate(errs) if (k + 1) % every != 0)
    # softening still happens: the stress at the end is far below the peak
    assert max(r[1] for r in run) > 2.0 and run[-1][1] < 0.5 * max(r[1] for r in run)


# ---------------------------------------------------------------------------------------------------------------------
# D4: -implexControl's error rule refuses at the trial and accepts once the step is cut below tmin dt0
# ---------------------------------------------------------------------------------------------------------------------
def test_d4_implex_control_error_rule_cuts_and_recovers():
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for t, c in _CUBE.items():
        ops.node(t, *c)
    _mat(1, "-implexControl", 0.01, 0.2)
    ops.element("LadrunoBrick", 1, *range(1, 9), 1)
    for t, c in _CUBE.items():
        if c[0] == 0: ops.fix(t, 1, 0, 0)
        if c[1] == 0: ops.fix(t, 0, 1, 0)
        if c[2] == 0: ops.fix(t, 0, 0, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for t, c in _CUBE.items():
        if c[0] == 1: ops.sp(t, 1, 1.0 * _ECR)
    _analysis()
    dt, cuts, done = 1.0, 0, 0.0
    while done < 12.0 - 1e-12:
        ops.integrator("LoadControl", dt)
        if ops.analyze(1) == 0:
            done += dt
            continue
        dt *= 0.5
        cuts += 1
        assert dt >= 1.0 / 64, "the error rule should stop refusing once dt < tmin dt0"
    refusals = ops.eleResponse(1, "material", 1, "implexErrorRefusals")[0]
    assert cuts >= 1 and refusals >= 1, (cuts, refusals)
    assert ops.eleResponse(1, "material", 1, "damage")[0] > 0.3


# ---------------------------------------------------------------------------------------------------------------------
# #1257: LogStrain commits b^e from the effective stress
# ---------------------------------------------------------------------------------------------------------------------
def _ce_eng():
    """Engineering-shear compliance of the isotropic elastic law (Voigt 00,11,22,01,12,02)."""
    lam = _E * _NU / ((1 + _NU) * (1 - 2 * _NU))
    mu = _E / (2 * (1 + _NU))
    C = np.zeros((6, 6))
    C[:3, :3] = lam
    for i in range(3):
        C[i, i] += 2 * mu
    for i in range(3, 6):
        C[i, i] = mu
    return np.linalg.inv(C)


def _voigt_eng_to_tensor(v):
    return np.array([[v[0], v[3] / 2, v[5] / 2], [v[3] / 2, v[1], v[4] / 2], [v[5] / 2, v[4] / 2, v[2]]])


@pytest.mark.parametrize("implex", [False, True])
def test_1257_logstrain_commits_be_from_the_effective_stress(implex):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for t, c in _CUBE.items():
        ops.node(t, *c)
    _mat(1, *(["-implex"] if implex else []), lch=1.0)
    ops.nDMaterial("LogStrain", 2, 1)
    ops.element("LadrunoBrick", 1, *range(1, 9), 2, "-geom", "finite")
    for t, c in _CUBE.items():
        if c[0] == 0: ops.fix(t, 1, 0, 0)
        if c[1] == 0: ops.fix(t, 0, 1, 0)
        if c[2] == 0: ops.fix(t, 0, 0, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for t, c in _CUBE.items():
        if c[0] == 1: ops.sp(t, 1, 2.0 * _ECR)
    _analysis()
    for _ in range(40):
        assert ops.analyze(1) == 0
    wt = ops.eleResponse(1, "material", 1, "damage")[0]
    assert wt > 0.9, f"the point must be heavily cracked (omega_t {wt})"
    be = np.array(ops.eleResponse(1, "material", 1, "be")).reshape(3, 3)
    w, V = np.linalg.eigh(be)
    eps_e = V @ np.diag(0.5 * np.log(w)) @ V.T                    # Hencky elastic strain of the committed b^e
    sig_eff = np.array(ops.eleResponse(1, "material", 1, "effectiveStress"))
    sig_nom = np.array(ops.eleResponse(1, "material", 1, "stress"))
    want = _voigt_eng_to_tensor(_ce_eng() @ sig_eff)
    old = _voigt_eng_to_tensor(_ce_eng() @ sig_nom)
    scale = np.abs(want).max()
    assert np.abs(eps_e - want).max() <= 1.0e-9 * max(scale, 1e-12) + 1e-14, (eps_e, want)
    assert np.abs(old - want).max() > 0.5 * scale, "vacuous: nominal and effective elastic strains coincide"
