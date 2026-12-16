# ------------------------------------------------------------------------------
# Ladruno OpenSees fork — file added by the Ladruno project
# Author:    Nicolas Mora Bowen — APE Ingenieria (ladruno.com)
# Provenance: Original fork-authored source; not present in upstream OpenSees.
# License:   See root LICENSE.md (upstream academic/non-commercial terms apply
#            to upstream-derived portions; fork additions are (c) the author).
# ------------------------------------------------------------------------------
"""WP-282 gap G22: LadrunoHS / LadrunoHSSmall refuse invalid inputs and report parameter guards.

Measured on the WP-282 tip before this gap (ladrunoBuild c3cc9d85f / 5505d53d6), every case
below was accepted with no message:
  * c = -5 (parser and runtime id 5): accepted; the apex a = c cot(phi) moves to the
    compressive side.
  * -e0 0.8 -emax 0.6, -e0 0.65 -emax 0.65, and -emax 0.45 with the default e0 0.50: accepted;
    the dilatancy cut-off acts from the first step.
  * -sig03 -50 100 100: accepted, and the cube reports sigma11 = +50 (tension).
  * LadrunoHSSmall with G0ref <= Gurref: built silently and runs as plain HS (G_sec = Gur).
  * `updateMaterialStage -stage 2` (a PressureDependMultiYield habit), 7 or -1: no exception;
    HS stored the value in its tag registry, so every Gauss point of the tag went
    elastoplastic WITHOUT the stage 0 -> 1 initialisation (p_p stays 100.0 instead of 136.8,
    and a shear step gives gamma_p 0.00862 on both elements, including the one
    MaterialStageParameter never reaches). Id 13 with 2.0 did the same; with 0.5 it truncated
    to stage 0.
  * A runtime Eoed update that hits the cap-calibration guard printed nothing, although the
    parser prints the guard for the same parameters; a runtime G0 below Gur printed nothing.
  * Runtime ids 10/11/12 stored OCR < 1, pop < 0 and rho < 0, which the parser refuses.

The fix (G22): HSParams::finalize refuses c < 0 (so the parser and runtime id 5 refuse it);
the parser refuses emax <= e0 and a tensile or mixed-sign -sig03; updateParameter ids 1 and
13 refuse a stage other than 0 / 1 BEFORE the tag registry is written; ids 10/11/12 keep the
parser's bounds; an inert small-strain overlay (G0ref <= Gurref) warns at parse and at
runtime; the cap-calibration guard also prints after a runtime update, once per material tag
and verdict.

Route asymmetry (#1204, quirk WP-274-setparameter-discarded-refusals): OpenSeesPy
`updateMaterialStage` raises on a refusal (OPS_updateMaterialStage returns the summed -1s);
`parameter` + `updateParameter` and a plain `setParameter` discard the return. The tests
therefore assert an exception only for `updateMaterialStage`, and the stderr text plus the
state on the other routes.

Deck: the condensed-pin HS set E50ref 30000, Eoedref 30000, Eurref 90000, m 0.55, c 5, phi 38,
psi 10 (nu_ur 0.2, so Gurref = 90000 / 2.4 = 37500). It parses with no cap-calibration
warning. One stdBrick unit cube, or two stdBricks sharing material tag 1, every node
prescribed (homogeneous strain).

Tolerances: every assertion is exact (an exception, a substring, a count, == 0.0, == the value
before). The one margin is the control's `pp > pp0 + 10`: the 0 -> 1 initialisation moves p_p
by about 37 kPa on this deck (100 -> 136.8), and 10 kPa is the margin
test_ladruno_hs_material.py::test_stage_transition_and_implex_mode already uses for the same
transition. Fixed when the test was written (2026-12-09).
"""

from __future__ import annotations

import os
import sys

import pytest

from _testbed import ops

sys.path.insert(0, os.path.dirname(__file__))
import ladruno_hs_reference as ref  # noqa: E402

pytestmark = [pytest.mark.zone_a]

# Condensed-pin set: E50ref Eoedref Eurref m c phi psi.
CLEAN = [30000.0, 30000.0, 90000.0, 0.55, 5.0, 38.0, 10.0]
NU_UR = 0.2                                     # the parser default
GUR = CLEAN[2] / (2.0 * (1.0 + NU_UR))          # finalize's Gur_ref, same operations: 37500
G0_STIFF = 112500.0                             # 3 Gur: an active overlay
GAMMA07 = 2.0e-4

STAGE_REFUSAL = "stage wants 0 (elastic) or 1 (plastic)"
CALIB_GUARD = "cap auto-calibration hit a guard"

_CUBE = {
    1: (0.0, 0.0, 0.0),
    2: (1.0, 0.0, 0.0),
    3: (1.0, 1.0, 0.0),
    4: (0.0, 1.0, 0.0),
    5: (0.0, 0.0, 1.0),
    6: (1.0, 0.0, 1.0),
    7: (1.0, 1.0, 1.0),
    8: (0.0, 1.0, 1.0),
}

# Two unit cubes side by side along x (probe3 deck): nodes on x in {0, 1, 2}.
_NODES2 = {}
for _x in (0.0, 1.0, 2.0):
    for _y in (0.0, 1.0):
        for _z in (0.0, 1.0):
            _NODES2[len(_NODES2) + 1] = (_x, _y, _z)
_IDX2 = {xyz: n for n, xyz in _NODES2.items()}


def _hs(*opts) -> list:
    return ["LadrunoHS", 1, *CLEAN, *opts]


def _hssmall(g0: float, *opts) -> list:
    return ["LadrunoHSSmall", 1, *CLEAN, g0, GAMMA07, *opts]


def _builds(mat_args: list) -> bool:
    """True when `nDMaterial` accepts the arguments, False when it raises."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    try:
        ops.nDMaterial(*mat_args)
    except Exception:
        return False
    return True


def _analysis():
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-10, 20, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")


def _build_cube(mat_args: list):
    """Single stdBrick unit cube with all 8 nodes prescribed (homogeneous strain probe)."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for n, xyz in _CUBE.items():
        ops.node(n, *xyz)
        ops.fix(n, 1, 1, 1)
    ops.nDMaterial(*mat_args)
    ops.element("stdBrick", 1, *range(1, 9), 1)
    _analysis()


def _build_two_bricks(mat_args: list):
    """Two stdBricks sharing material tag 1: MaterialStageParameter reaches element 1 only."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for n, xyz in _NODES2.items():
        ops.node(n, *xyz)
        ops.fix(n, 1, 1, 1)
    ops.nDMaterial(*mat_args)
    for e, x0 in ((1, 0.0), (2, 1.0)):
        corners = [(x0, 0, 0), (x0 + 1, 0, 0), (x0 + 1, 1, 0), (x0, 1, 0),
                   (x0, 0, 1), (x0 + 1, 0, 1), (x0 + 1, 1, 1), (x0, 1, 1)]
        ops.element("stdBrick", e, *[_IDX2[tuple(float(a) for a in c)] for c in corners], 1)
    _analysis()


def _impose(nodes: dict, eps6_open) -> int:
    """Prescribe the nodal displacements of an OpenSees (tension-positive) Voigt strain."""
    exx, eyy, ezz, gxy, gyz, gxz = [float(v) for v in eps6_open]
    for n, (x, y, z) in nodes.items():
        ops.setNodeDisp(n, 1, exx * x + 0.5 * gxy * y + 0.5 * gxz * z, "-commit")
        ops.setNodeDisp(n, 2, 0.5 * gxy * x + eyy * y + 0.5 * gyz * z, "-commit")
        ops.setNodeDisp(n, 3, 0.5 * gxz * x + 0.5 * gyz * y + ezz * z, "-commit")
    return ops.analyze(1)


def _resp(ele: int, gp: int, name: str) -> float:
    return ops.eleResponse(ele, "material", gp, name)[0]


GRAVITY = [0.0, -5.0e-4, 0.0, 0.0, 0.0, 0.0]
SHEAR = [0.0, -5.0e-4, 0.0, 1.0e-2, 0.0, 0.0]


# ---------------------------------------------------------------------------------------------
# Parser refusals
# ---------------------------------------------------------------------------------------------
def test_g22_parser_refuses_negative_cohesion(capfd):
    bad = ["LadrunoHS", 1, 30000.0, 30000.0, 90000.0, 0.55, -5.0, 38.0, 10.0]
    bad_small = ["LadrunoHSSmall", 1, 30000.0, 30000.0, 90000.0, 0.55, -5.0, 38.0, 10.0,
                 G0_STIFF, GAMMA07]
    for args in (bad, bad_small):
        capfd.readouterr()
        assert not _builds(args), f"c = -5 accepted: {args}"
        assert "cohesion wants c >= 0" in capfd.readouterr().err
    assert _builds(_hs())                                   # control: c = 5
    assert _builds(_hssmall(G0_STIFF))


def test_g22_reference_refuses_negative_cohesion():
    with pytest.raises(ValueError):
        ref.HSParams(30000.0, 30000.0, 90000.0, 0.55, -5.0, 38.0, 10.0)
    ref.HSParams(30000.0, 30000.0, 90000.0, 0.55, 0.0, 38.0, 10.0)   # control: c = 0


def test_g22_parser_refuses_emax_not_above_e0(capfd):
    for opts in (("-e0", 0.8, "-emax", 0.6),
                 ("-e0", 0.65, "-emax", 0.65),
                 ("-emax", 0.45)):                          # default e0 = 0.50
        capfd.readouterr()
        assert not _builds(_hs(*opts)), f"accepted: {opts}"
        assert "want emax > e0" in capfd.readouterr().err
    # Controls: the Tcl-parity deck of test_ladruno_hs_material.py, and -emax above the default.
    assert _builds(_hs("-e0", 0.65, "-emax", 0.653))
    assert _builds(_hs("-emax", 0.6))


def test_g22_parser_refuses_tensile_sig03(capfd):
    for s3 in ((-50.0, 100.0, 100.0), (100.0, -1.0, 100.0), (100.0, 100.0, -1.0)):
        capfd.readouterr()
        assert not _builds(_hs("-sig03", *s3)), f"accepted: -sig03 {s3}"
        assert "-sig03 wants compressive s11 s22 s33 >= 0" in capfd.readouterr().err
    assert _builds(_hs("-sig03", 120.0, 60.0, 60.0))        # control: the tangent-gate deck


# ---------------------------------------------------------------------------------------------
# Inert small-strain overlay: a warning, not a refusal
# ---------------------------------------------------------------------------------------------
def test_g22_inert_small_strain_overlay_warns_but_builds(capfd):
    for args in (_hssmall(0.8 * GUR), _hssmall(GUR), _hs("-smallStrain", 0.8 * GUR, GAMMA07)):
        capfd.readouterr()
        assert _builds(args), f"refused: {args}"
        err = capfd.readouterr().err
        assert "G0ref" in err and "inert" in err, f"no inert-overlay warning for {args}:\n{err}"
    capfd.readouterr()
    assert _builds(_hssmall(G0_STIFF))                      # control: G0 = 3 Gur
    assert "inert" not in capfd.readouterr().err


# ---------------------------------------------------------------------------------------------
# Runtime stage: only 0 / 1, refused before the tag registry is written (the P1 sub-item)
# ---------------------------------------------------------------------------------------------
def test_g22_runtime_stage_refuses_values_other_than_0_and_1(capfd):
    _build_two_bricks(_hs("-stage", 0, "-sig0", 100.0))
    assert _impose(_NODES2, GRAVITY) == 0
    pp0 = [_resp(e, 1, "pp") for e in (1, 2)]

    for s in (2, 7, -1):
        capfd.readouterr()
        with pytest.raises(Exception):
            ops.updateMaterialStage("-material", 1, "-stage", s)
        err = capfd.readouterr().err
        assert STAGE_REFUSAL in err and f"got {s};" in err, err
        assert [_resp(e, 1, "pp") for e in (1, 2)] == pp0

    # Id 13 through parameter + updateParameter (the return is discarded: no exception).
    ops.parameter(20, "element", 2, "material", 1, "stage")
    for v, shown in ((2.0, "got 2;"), (0.5, "got 0.5;")):
        capfd.readouterr()
        ops.updateParameter(20, v)
        err = capfd.readouterr().err
        assert STAGE_REFUSAL in err and shown in err, err
        assert [_resp(e, 1, "pp") for e in (1, 2)] == pp0

    # Still stage 0 at every point of both elements: the registry was never written (a write
    # would flip element 2 too, which MaterialStageParameter never reaches).
    assert _impose(_NODES2, SHEAR) == 0
    for e in (1, 2):
        for gp in range(1, 9):
            assert _resp(e, gp, "gamma_p") == 0.0, (e, gp)

    # Control on a fresh build: stage 1 initialises p_p on both elements and goes plastic.
    _build_two_bricks(_hs("-stage", 0, "-sig0", 100.0))
    assert _impose(_NODES2, GRAVITY) == 0
    pp0 = [_resp(e, 1, "pp") for e in (1, 2)]
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    for e in (1, 2):
        assert _resp(e, 1, "pp") > pp0[e - 1] + 10.0
    assert _impose(_NODES2, SHEAR) == 0
    for e in (1, 2):
        assert _resp(e, 1, "gamma_p") > 0.0


# ---------------------------------------------------------------------------------------------
# Parameter guards after a runtime update: printed once per tag and verdict
# ---------------------------------------------------------------------------------------------
def test_g22_runtime_update_reports_guards_once_per_verdict(capfd):
    _build_cube(_hs("-sig0", 100.0))
    assert CALIB_GUARD not in capfd.readouterr().err        # the clean set parses silently

    ops.parameter(30, "element", 1, "material", 1, "Eoed")
    ops.updateParameter(30, 400000.0)
    assert capfd.readouterr().err.count(CALIB_GUARD) == 1

    ops.setParameter("-val", 400000.0, "-ele", 1, "Eoed")   # 8 points, same verdict
    assert capfd.readouterr().err.count(CALIB_GUARD) == 0

    _build_cube(_hs("-sig0", 100.0))
    capfd.readouterr()
    ops.setParameter("-val", 400000.0, "-ele", 1, "Eoed")   # 8 points, one new verdict
    assert capfd.readouterr().err.count(CALIB_GUARD) == 1

    _build_cube(_hssmall(G0_STIFF, "-sig0", 100.0))
    assert "inert" not in capfd.readouterr().err
    ops.parameter(31, "element", 1, "material", 1, "G0")
    ops.updateParameter(31, 0.8 * GUR)
    assert "inert" in capfd.readouterr().err

    _build_cube(_hs("-sig0", 100.0))
    capfd.readouterr()
    ops.parameter(32, "element", 1, "material", 1, "c")
    ops.updateParameter(32, -5.0)
    assert "update refused" in capfd.readouterr().err


# ---------------------------------------------------------------------------------------------
# Runtime ids 10/11/12 keep the parser's bounds
# ---------------------------------------------------------------------------------------------
def _ocr_flip(runtime_ocr: tuple, parsed_opts: tuple) -> list:
    """Stage-0 gravity, runtime OCR values (id 10 on all 8 points), flip, one shear step.
    Returns p_p, gamma_p and the stress of all 8 points after the flip and after the step."""
    _build_cube(_hs(*parsed_opts, "-stage", 0, "-sig0", 100.0))
    assert _impose(_CUBE, GRAVITY) == 0
    if runtime_ocr:
        ops.parameter(40, "element", 1, "OCR")
        for v in runtime_ocr:
            ops.updateParameter(40, v)
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    out = []
    for when in ("flip", "step"):
        if when == "step":
            assert _impose(_CUBE, [0.0, -5.0e-4, 0.0, 2.0e-3, 0.0, 0.0]) == 0
        for gp in range(1, 9):
            out.append((when, gp, _resp(1, gp, "pp"), _resp(1, gp, "gamma_p"),
                        tuple(ops.eleResponse(1, "material", gp, "stress"))))
    return out


def test_g22_runtime_ocr_pop_rho_keep_parser_bounds(capfd):
    for name, val, needle in (("OCR", 0.5, "OCR wants OCR >= 1"),
                              ("pop", -1.0, "pop wants pop >= 0"),
                              ("rho", -1.0, "rho wants rho >= 0")):
        _build_cube(_hs("-stage", 0, "-sig0", 100.0))
        capfd.readouterr()
        ops.parameter(41, "element", 1, "material", 1, name)
        ops.updateParameter(41, val)
        assert needle in capfd.readouterr().err, name

    # A valid runtime OCR acts like the parsed one (G19's positive control, folded in here):
    # OCR 2.0 at stage 0, then the flip, equals a -OCR 2 twin exactly; a refused 0.5 after the
    # 2.0 keeps OCR = 2.
    twin = _ocr_flip((), ("-OCR", 2.0))
    assert _ocr_flip((2.0,), ()) == twin
    capfd.readouterr()
    assert _ocr_flip((2.0, 0.5), ()) == twin
    assert "OCR wants OCR >= 1" in capfd.readouterr().err
