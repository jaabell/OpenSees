# ------------------------------------------------------------------------------
# Ladruno OpenSees fork — file added by the Ladruno project
# Author:    Nicolas Mora Bowen — APE Ingenieria (ladruno.com)
# Provenance: Original fork-authored source; not present in upstream OpenSees.
# License:   See root LICENSE.md (upstream academic/non-commercial terms apply
#            to upstream-derived portions; fork additions are (c) the author).
# ------------------------------------------------------------------------------
"""WP-281 (gap G01): every parameter route reaches the Gauss-point materials of bbarQuad,
nineNodeMixedQuad, 20NodeBrick and LadrunoSolidShell.

Before WP-281 these four elements declared no ``setParameter``, so the ``MovableObject``
default (-1) answered for them:

  * ``updateMaterialStage`` printed "MaterialStageParameter::setDomain() - no effect with
    material tag" and a mesh made only of these elements stayed in LadrunoHS stage 0 (elastic)
    for the rest of the run (Esmeralda probe job 13796, gap assessment G01);
  * ``parameter ... element ...`` printed "no objects were able to identify parameter" and the
    material did not change;
  * the WP-274 switch ``setParameter -val 1 -ele 1 cornerSens`` raised "no element in the
    selection has this tangent switch".

quad (PlaneStrain) and stdBrick forward, and are the controls: they pass before and after.

Section 4 pins a side effect (WP-281 review): in a mixed mesh MaterialStageParameter stops at the
first element that accepts, so a lower-tagged forwarding element takes the flip from a
LadrunoUP, whose stage caches then stay at stage 0. Higher tag passes; lower tag is a strict
xfail until the LadrunoUP-side follow-up.

Deck (job 13796): one element, homogeneous oedometric strain prescribed by sp on every node,
LadrunoHS 20000 20000 60000 0.5 1 30 0 -nu 0.2 -pref 100 -stage 0. Stage 0 to eps_v = -1e-3 in
10 steps, the flip, stage 1 to eps_v = -1.1e-2 in 20 steps.

Every case uses its own LadrunoHS tag: the LadrunoHS stage registry is process-wide and shared
with the rest of the HS battery, and distinct tags keep these cases independent of each other
and of the refcount cleanup at wipe.
"""
import math

import pytest

from _testbed import ops

pytestmark = [pytest.mark.zone_a]

# ---- the material and the geometry -------------------------------------------------------
_EOED = 20000.0
_MAT = (20000.0, _EOED, 60000.0, 0.5, 1.0, 30.0, 0.0, "-nu", 0.2, "-pref", 100.0, "-stage", 0)

_Q4 = [(1.0, 0.0), (2.0, 0.0), (2.0, 1.0), (1.0, 1.0)]
_Q9 = _Q4 + [(1.5, 0.0), (2.0, 0.5), (1.5, 1.0), (1.0, 0.5), (1.5, 0.5)]
_H8 = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
_H20 = _H8 + [(.5, 0, 0), (1, .5, 0), (.5, 1, 0), (0, .5, 0),
              (.5, 0, 1), (1, .5, 1), (.5, 1, 1), (0, .5, 1),
              (0, 0, .5), (1, 0, .5), (1, 1, .5), (0, 1, .5)]

# name -> (ndm, node coordinates, element(matTag) -> args, number of Gauss points)
_ELEMENTS = {
    "quad": (2, _Q4, lambda t: ("quad", 1, 1, 2, 3, 4, 1.0, "PlaneStrain", t), 4),
    "stdBrick": (3, _H8, lambda t: ("stdBrick", 1, *range(1, 9), t), 8),
    "bbarQuad": (2, _Q4, lambda t: ("bbarQuad", 1, 1, 2, 3, 4, 1.0, t), 4),
    "nineNodeMixedQuad": (2, _Q9, lambda t: ("nineNodeMixedQuad", 1, *range(1, 10), t), 9),
    "20NodeBrick": (3, _H20, lambda t: ("20NodeBrick", 1, *range(1, 21), t), 27),
    "LadrunoSolidShell": (3, _H8, lambda t: ("LadrunoSolidShell", 1, *range(1, 9), t), 8),
    # 12 GP: a forwarding loop that hard-codes 8 points fails here
    "LadrunoSolidShell-nz3": (3, _H8, lambda t: ("LadrunoSolidShell", 1, *range(1, 9), t,
                                                   "-nz", 3), 12),
}
_STAGE_ELEMENTS = ["quad", "stdBrick", "bbarQuad", "nineNodeMixedQuad", "20NodeBrick",
                   "LadrunoSolidShell"]
_ALL_ELEMENTS = list(_ELEMENTS)

# ---- the anchors (job 13796, gcc; equal to Windows MSVC on 32851315c to the last digit) ----
_PP_FLIP = 79.13084038887276        # p_p set by applyStageTransition from the gravity stress
_PP_END = 313.7300960741
_GAMMA_END = 9.287079962015e-3
_SVERT_END = -395.4406682919
# Tolerance fixed when this test was written (WP-281), not after a run: the 11 element types
# of job 13796 agree to under 2e-13 relative, and MSVC on 32851315c matches the gcc values digit
# for digit. 1e-9 leaves 4 decades for compiler drift and is about 10 orders of magnitude below
# the failure (p_p 0.1 against 313.7, s_vert -1100 against -395.4).
_RTOL = 1.0e-9

_STAGE_WARNING = "no effect with material tag"
_PARAM_WARNING = "no objects were able to identify parameter"


def _build(name, tag, mat=_MAT):
    ndm, coords, ele, _ = _ELEMENTS[name]
    ops.wipe()
    ops.model("basic", "-ndm", ndm, "-ndf", ndm)
    ops.nDMaterial("LadrunoHS", tag, *mat)
    for i, xyz in enumerate(coords, 1):
        ops.node(i, *map(float, xyz))
    ops.element(*ele(tag))


def _gp(k, what):
    return list(ops.eleResponse(1, "material", k, what))


def _close(got, want, label):
    assert math.isclose(got, want, rel_tol=_RTOL, abs_tol=0.0), \
        f"{label}: {got!r} vs {want!r} (rtol {_RTOL})"


def _text(capfd):
    cap = capfd.readouterr()
    return cap.out + cap.err


# =============================================================================
#  1. the stage flip reaches every Gauss point, through both routes
# =============================================================================
@pytest.mark.parametrize("name", _STAGE_ELEMENTS)
@pytest.mark.parametrize("route", ["updateMaterialStage", "parameter"])
def test_stage_flip_reaches_every_gauss_point(route, name, capfd):
    tag = 28100 + 10 * ["updateMaterialStage", "parameter"].index(route) \
        + _STAGE_ELEMENTS.index(name)
    ndm, coords, _, ngp = _ELEMENTS[name]
    vert = ndm - 1
    _build(name, tag)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for i, xyz in enumerate(coords, 1):
        for d in range(ndm):
            ops.sp(i, d + 1, -1.0e-3 * (float(xyz[vert]) if d == vert else 0.0))
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Transformation")
    ops.test("NormDispIncr", 1.0e-10, 50, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.1)
    ops.analysis("Static")
    for step in range(10):
        assert ops.analyze(1) == 0, f"{name}: stage-0 step {step + 1} failed"
    _text(capfd)                                     # drop the text before the flip

    if route == "updateMaterialStage":
        ops.updateMaterialStage("-material", tag, "-stage", 1)
    else:                                            # LadrunoHS parameter id 13
        ops.parameter(7, "element", 1, "stage")
        ops.updateParameter(7, 1.0)
    text = _text(capfd)
    assert _STAGE_WARNING not in text and _PARAM_WARNING not in text, \
        f"{name}/{route}: the flip did not reach the material:\n{text}"
    _close(_gp(1, "p_p")[0], _PP_FLIP, f"{name}/{route}: GP1 p_p right after the flip")

    ops.integrator("LoadControl", 0.5)
    for step in range(20):
        assert ops.analyze(1) == 0, f"{name}: stage-1 step {step + 1} failed"
    for k in range(1, ngp + 1):
        assert _gp(k, "regime")[0] == 4.0, f"{name}/{route}: GP{k} is not in regime 4"
        _close(_gp(k, "p_p")[0], _PP_END, f"{name}/{route}: GP{k} p_p")
        _close(_gp(k, "gamma_p")[0], _GAMMA_END, f"{name}/{route}: GP{k} gamma_p")
        _close(_gp(k, "stress")[vert], _SVERT_END, f"{name}/{route}: GP{k} vertical stress")
    ops.wipe()


def test_capture_sees_the_stage_warning(capfd):
    """The absence checks of test 1 are not vacuous: capfd does see the warning."""
    _build("quad", 28190)
    ops.nDMaterial("LadrunoHS", 28191, *_MAT)        # carried by no element
    _text(capfd)
    try:
        ops.updateMaterialStage("-material", 28191, "-stage", 1)
    except Exception:   # whether the command also fails is not what this test checks
        pass
    text = _text(capfd)
    assert _STAGE_WARNING in text, f"capfd did not capture the stage warning:\n{text}"
    ops.wipe()


# =============================================================================
#  2. `parameter ... element` reaches every Gauss point, forall and one by one
# =============================================================================
def _reference_capparams(values):
    """capParams of a FRESH LadrunoHS built with Eoedref = v, one per value (stdBrick, GP1).

    A fresh build and an updateParameter give bit-identical capParams: both run
    LadrunoHS finalize on the same parameter set, with no element arithmetic."""
    refs = {}
    for i, v in enumerate(values):
        mat = list(_MAT)
        mat[1] = v
        _build("stdBrick", 28600 + i, mat)
        refs[v] = _gp(1, "capParams")
    ops.wipe()
    return refs


@pytest.mark.parametrize("name", _ALL_ELEMENTS)
def test_parameter_route_reaches_every_gauss_point(name, capfd):
    tag = 28200 + _ALL_ELEMENTS.index(name)
    ngp = _ELEMENTS[name][3]
    per_point = {k: 20000.0 + 100.0 * k for k in range(1, ngp + 1)}
    refs = _reference_capparams([_EOED, 25000.0] + list(per_point.values()))
    assert refs[25000.0] != refs[_EOED]              # vacuity: Eoed moves capParams

    _build(name, tag)
    for k in range(1, ngp + 1):
        assert _gp(k, "capParams") == refs[_EOED], f"{name}: GP{k} built off the reference"
    _text(capfd)

    # Tolerance: exact equality (the value is LadrunoHS finalize on identical parameter sets).
    # Eoed and not phi: K0nc does not depend on it, so the WP-282 K0nc work cannot move it.
    ops.parameter(1, "element", 1, "Eoed")
    ops.updateParameter(1, 25000.0)
    for k in range(1, ngp + 1):
        assert _gp(k, "capParams") == refs[25000.0], f"{name}: forall Eoed missed GP{k}"

    for k in range(1, ngp + 1):
        ops.parameter(100 + k, "element", 1, "material", k, "Eoed")
        ops.updateParameter(100 + k, per_point[k])
    for j in range(1, ngp + 1):
        assert _gp(j, "capParams") == refs[per_point[j]], \
            f"{name}: 'material k Eoed' did not land on GP{j} alone"
    text = _text(capfd)
    assert _PARAM_WARNING not in text, f"{name}: a parameter found no object:\n{text}"
    ops.wipe()


# =============================================================================
#  3. the WP-274 runtime tangent switch reaches LadrunoHS
# =============================================================================
@pytest.mark.parametrize("name", _ALL_ELEMENTS)
def test_tangent_switch_reaches_hs(name):
    tag = 28300 + _ALL_ELEMENTS.index(name)
    ngp = _ELEMENTS[name][3]
    _build(name, tag)
    assert [_gp(k, "tangentMode")[0] for k in range(1, ngp + 1)] == [0.0] * ngp
    ops.setParameter("-val", 1, "-ele", 1, "cornerSens")
    assert [_gp(k, "tangentMode")[0] for k in range(1, ngp + 1)] == [1.0] * ngp
    ops.wipe()


# =============================================================================
#  4. mixed meshes: MaterialStageParameter stops at the first element that accepts
# =============================================================================
# LadrunoUP caches K0, the initial solid K and the auto-alpha moduli and dirties them in its
# updateParameter(1). That call happens only when a LadrunoUP is the element where
# MaterialStageParameter's scan stopped: LadrunoUP co-registers itself on an accepted
# updateMaterialStage and then dirties every LadrunoUP sibling. The scan runs in ascending
# element tag and stops at the first acceptor. Since WP-281, 20NodeBrick and LadrunoSolidShell
# accept, so one with a lower tag than the LadrunoUP takes the flip and the LadrunoUP keeps its
# stage-0 K0 (quirk WP-281-element-without-setparameter, Corollary). stdBrick accepted before
# WP-281 and shows the same thing. Found by the WP-281 review (probe mixed_mesh.py); the root fix
# belongs to LadrunoUP and is a follow-up issue linked from PR #1236.
#
# Deck: LadrunoUP H8, tag 10, -stab auto, on PDMY 3D, plus one disconnected, fully fixed element
# on the same PDMY tag. Observable: LadrunoUP's stiffInitial after `updateMaterialStage 1`,
# against the same LadrunoUP alone. Every run builds a new PDMY tag (each PDMY construction takes
# a fresh stage slot set to 0, so a tag reused after wipe would also start at stage 0).
_UP_TAG = 10
_PDMY = (3, 2.0, 5.5e4, 1.5e5, 33.0, 0.1, 80.0, 0.5, 27.0, 0.17, 0.0, 0.0, 10.0, 0.02, 1.0, 20)
_UP_OPTS = ("-Kf", 2.2e5, "-poro", 0.4, "-rhoF", 1.0, "-perm", 1e-5, 1e-5, 1e-5,
            "-dynSeepage", "off", "-stab", "auto", 0.25)
_MIXED = {
    "stdBrick": (_H8, "stdBrick"),
    "20NodeBrick": (_H20, "20NodeBrick"),
    "LadrunoSolidShell": (_H8, "LadrunoSolidShell"),
}
# Tolerances fixed when this section was written (WP-281 review), not after a run:
# - vacuity: on the LadrunoUP alone the flip moves K0 by 0.925 relative (Frobenius; the PDMY
#   stage-1 initial tangent at zero confinement is far softer than the stage-0 elastic one).
#   0.5 asserts a move of that order without depending on its last digits.
# - agreement: the LadrunoUP with and without the extra element runs the same arithmetic on the
#   same material state, so the expected difference is 0 (the review probe measured 0.0). 1e-12
#   leaves room for summation order only, 13 orders of magnitude under the failure (12.4).
_K0_MOVE_MIN = 0.5
_K0_RTOL = 1.0e-12


def _rel_diff(a, b):
    """Frobenius norm of a - b over that of b (flat lists of the same length)."""
    assert len(a) == len(b) and len(b) > 0
    num = math.sqrt(sum((x - y) ** 2 for x, y in zip(a, b)))
    den = math.sqrt(sum(y * y for y in b))
    return num / den


def _up_stiff_initial(pdmy_tag, other=None, other_tag=None):
    """LadrunoUP stiffInitial before and after `updateMaterialStage 1` (flat lists)."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 4)
    ops.nDMaterial("PressureDependMultiYield", pdmy_tag, *_PDMY)
    for i, xyz in enumerate(_H8, 1):
        ops.node(i, *map(float, xyz))
    ops.element("LadrunoUP", _UP_TAG, *range(1, 9), pdmy_tag, *_UP_OPTS)
    if other is not None:
        coords, ele_type = _MIXED[other]
        ops.model("basic", "-ndm", 3, "-ndf", 3)
        for i, xyz in enumerate(coords, 1):
            ops.node(100 + i, float(xyz[0]) + 5.0, float(xyz[1]), float(xyz[2]))
            ops.fix(100 + i, 1, 1, 1)
        ops.element(ele_type, other_tag, *range(101, 101 + len(coords)), pdmy_tag)
    pre = list(ops.eleResponse(_UP_TAG, "stiffInitial"))
    ops.updateMaterialStage("-material", pdmy_tag, "-stage", 1)
    post = list(ops.eleResponse(_UP_TAG, "stiffInitial"))
    ops.wipe()
    return pre, post


def _check_mixed(other, other_tag, pdmy_tag):
    ref_pre, ref_post = _up_stiff_initial(pdmy_tag)
    moved = _rel_diff(ref_post, ref_pre)
    assert moved > _K0_MOVE_MIN, f"vacuity: the flip moved LadrunoUP K0 by only {moved:.3e}"
    pre, post = _up_stiff_initial(pdmy_tag + 1, other, other_tag)
    d_pre = _rel_diff(pre, ref_pre)
    assert d_pre <= _K0_RTOL, f"{other} tag {other_tag}: K0 before the flip differs by {d_pre:.3e}"
    d_post = _rel_diff(post, ref_post)
    assert d_post <= _K0_RTOL, \
        f"{other} tag {other_tag}: LadrunoUP K0 after the flip differs from LadrunoUP alone " \
        f"by {d_post:.3e} (the flip moves it by {moved:.3e})"


@pytest.mark.parametrize("other", list(_MIXED))
def test_mixed_mesh_higher_tag_leaves_the_flip_to_ladrunoup(other):
    """The forwarding element has a higher tag than the LadrunoUP: the scan stops at the
    LadrunoUP, which dirties its stage caches."""
    _check_mixed(other, 20, 28400 + 2 * list(_MIXED).index(other))


_SCAN_XFAIL = ("known limitation, quirk WP-281-element-without-setparameter (Corollary); "
               "issue #1249: MaterialStageParameter stops at the "
               "lower-tagged element, LadrunoUP never co-registers and keeps its stage-0 K0")


@pytest.mark.parametrize("other", [
    pytest.param("stdBrick", marks=pytest.mark.xfail(
        strict=True, reason="pre-existing (stdBrick forwarded before WP-281); " + _SCAN_XFAIL)),
    pytest.param("20NodeBrick", marks=pytest.mark.xfail(
        strict=True, reason="since WP-281; " + _SCAN_XFAIL)),
    pytest.param("LadrunoSolidShell", marks=pytest.mark.xfail(
        strict=True, reason="since WP-281; " + _SCAN_XFAIL)),
])
def test_mixed_mesh_lower_tag_takes_the_flip_from_ladrunoup(other):
    """The forwarding element has a lower tag than the LadrunoUP: the LadrunoUP must still see
    the flip. Strict xfail: it does not (a fix turns this into XPASS, which fails)."""
    _check_mixed(other, 1, 28410 + 2 * list(_MIXED).index(other))
