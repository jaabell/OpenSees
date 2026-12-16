"""PressureDependMultiYield02: results pinned to the original implementation.

The material integrates each trial strain once and works on fixed-size storage;
the arithmetic is unchanged. Model: a 2 x 2 x 2 m block of six FourNodeTetrahedron
under gravity and confinement, then cyclic shear past the phase transformation
line, without and with the liquefaction (PPZ) rules. The final displacement and
stress must equal those of the code before the change (REF), and repeated stress
queries during the analysis must not change anything.
"""
import math

import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops

TETS = ((1, 2, 3, 7), (1, 3, 4, 7), (1, 4, 8, 7), (1, 8, 5, 7), (1, 5, 6, 7), (1, 6, 2, 7))
XYZ = ((0, 0, 0), (2, 0, 0), (2, 2, 0), (0, 2, 0), (0, 0, 2), (2, 0, 2), (2, 2, 2), (0, 2, 2))

# last top displacement (x, z) and stress of element 1
REF = {
    0.0: [0.0008433002049592592, -0.00136519130137157, -113.05876644040363, -113.05876644040363,
          -119.99999995659023, 0.0, 0.0, 49.99999994712189],
    1.0: [0.0008434168361498975, -0.001366176020970461, -113.0463158419773, -113.0463158419773,
          -119.99999995648004, 0.0, 0.0, 49.999999946561886],
}


def run(liq, query=False):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    ops.nDMaterial("PressureDependMultiYield02", 1, 3, 2.0, 1.0e5, 2.333e5, 33.5, 0.1,
                   101.0, 0.5, 15.0, 0.045, 0.15, 0.06, 0.15, 20, 5.0, 3.0, liq, 0.0,
                   0.6, 0.9, 0.02, 0.7, 101.0, 0.1)
    for i, x in enumerate(XYZ, 1):
        ops.node(i, *map(float, x))
        ops.fix(i, *((1, 1, 1) if i < 5 else (0, 1, 0)))
    for i, t in enumerate(TETS, 1):
        ops.element("FourNodeTetrahedron", i, *t, 1, 0.0, 0.0, -20.0)
    for i in (6, 7, 8):
        ops.equalDOF(5, i, 1, 3)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(5, 0.0, 0.0, -400.0)
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", 1.0e-10, 100)
    ops.algorithm("KrylovNewton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    assert ops.analyze(1) == 0
    ops.loadConst("-time", 0.0)
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    ops.timeSeries("Trig", 2, 0.0, 1.0e9, 16.0)
    ops.pattern("Plain", 2, 2)
    ops.load(5, 200.0, 0.0, 0.0)
    for _ in range(36):
        assert ops.analyze(1) == 0
        if query:
            for e in range(1, 7):
                ops.eleForce(e)
                ops.eleResponse(e, "stresses")
    out = [ops.nodeDisp(5, 1), ops.nodeDisp(5, 3)] + ops.eleResponse(1, "stresses")
    ops.wipe()
    return out


@pytest.mark.parametrize("liq", sorted(REF))
def test_results_match_original_implementation(liq):
    out = run(liq)
    scale = [abs(out[0]), abs(out[1])] + [max(map(abs, out[2:]))] * 6
    for a, b, s in zip(out, REF[liq], scale):
        assert math.isclose(a, b, rel_tol=0.0, abs_tol=1.0e-6 * s), (a, b)


@pytest.mark.parametrize("liq", sorted(REF))
def test_stress_queries_do_not_change_results(liq):
    assert run(liq, query=True) == run(liq)
