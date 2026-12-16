"""WP-1312 (#1312): ASDSteel1D `-implex -implexControl`: the step must run, and the control error must reach the analysis.

`ASDSteel1DMaterial::setTrialStrain` declared `int retval;` and the `-implexControl`
branches declared their own `retval` again (`int` in the plain branch, `double` in the
`-buckling` branch). The function therefore returned the outer, uninitialized value, and
the `EC_IMPLEX_Error_Control` set inside the block was lost. Any ASDSteel1D with
`-implex -implexControl tol rlim` (no `-buckling`) failed on its first step, even with
`-implexControl 1e9 1e9` on an elastic step; the same model without `-implexControl` ran.
Found on the HoM ASCE 41 pushover (fiber columns, control on concrete only as a workaround).

The fix: `retval` is initialized to 0 and never redeclared; an implicit-companion failure is
returned, the explicit pass's code is kept, and the control error replaces only a success.

Deck: one truss, L = 1, A = 1, node 2 driven by an imposed displacement (`sp` in a Linear
pattern, LoadControl), so ops_Dt is the load-factor increment (the material's pseudo-time).
ASDSteel1D E = 200000, sy = 400, su = 500, eu = 0.1 (ey = 0.002).

  * loose control (`-implexControl 1e9 1e9`): ten steps to 5 ey run, and every step's
    stress equals the plain `-implex` run (the control adds only the implicit companion);
  * tight control (`-implexControl 1e-4 0.01`): an elastic step (0.5 ey) runs (error 0), a
    full-size step to 3 ey is refused by the control (analyze < 0), while the same step under
    plain `-implex` runs.
"""
import pytest

from _testbed import ops

pytestmark = [pytest.mark.zone_a]

E, SY, SU, EU = 200000.0, 400.0, 500.0, 0.1
EY = SY / E
L = 1.0


def _model(implex_args, u_total):
    """Truss to an imposed end displacement `u_total` at load factor 1."""
    ops.wipe()
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    ops.node(1, 0.0)
    ops.node(2, L)
    ops.fix(1, 1)
    ops.uniaxialMaterial("ASDSteel1D", 1, E, SY, SU, EU, *implex_args)
    ops.element("Truss", 1, 1, 2, 1.0, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.sp(2, 1, u_total)
    ops.constraints("Transformation")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", 1.0e-10, 20, 0)
    ops.algorithm("Newton")


def _stress():
    return ops.eleResponse(1, "material", "stress")[0]


def _run(implex_args, u_total, nsteps):
    """Run `nsteps` equal steps to u_total; return the analyze codes and stresses."""
    _model(implex_args, u_total)
    ops.integrator("LoadControl", 1.0 / nsteps)
    ops.analysis("Static")
    codes, stresses = [], []
    for _ in range(nsteps):
        rc = ops.analyze(1)
        codes.append(rc)
        if rc != 0:
            break
        stresses.append(_stress())
    ops.wipe()
    return codes, stresses


def test_loose_control_runs_and_matches_plain_implex():
    """The HoM symptom: `-implexControl 1e9 1e9` failed the first step."""
    codes, s_ctrl = _run(["-implex", "-implexControl", 1.0e9, 1.0e9], 5.0 * EY * L, 10)
    assert codes == [0] * 10, f"analyze codes with loose -implexControl: {codes}"
    codes_ref, s_ref = _run(["-implex"], 5.0 * EY * L, 10)
    assert codes_ref == [0] * 10
    assert s_ctrl == pytest.approx(s_ref, rel=1e-12, abs=1e-9)
    # the walk did reach the plastic range: the last stress is past yield
    assert s_ctrl[-1] > SY


def test_tight_control_passes_elastic_step():
    """Error 0 on an elastic step: the tight control must not refuse it."""
    codes, s = _run(["-implex", "-implexControl", 1.0e-4, 0.01], 0.5 * EY * L, 1)
    assert codes == [0], f"elastic step refused: {codes}"
    assert s[0] == pytest.approx(0.5 * SY, rel=1e-10)


def test_tight_control_refuses_full_step():
    """A full-size step past yield: the control error must reach analyze."""
    codes_ref, _ = _run(["-implex"], 3.0 * EY * L, 1)
    assert codes_ref == [0], "plain -implex should take the step"
    codes, _ = _run(["-implex", "-implexControl", 1.0e-4, 0.01], 3.0 * EY * L, 1)
    assert codes[-1] < 0, f"-implexControl 1e-4 did not refuse the full step: {codes}"
