"""PressureDependMultiYield and PressureDependMultiYield02 with plain CentralDifference.

CentralDifference with the Linear algorithm sets the trial strain and commits
without asking for the stress. The materials integrate lazily in getStress, so
commitState stored a stale stress and the stress stayed at its gravity value for
the whole run, with no message. The result must now match CentralDifferenceLadruno,
which asks for the stress after every update.

A column of ten bricks, gravity, then vertical and horizontal base shaking.
"""
import math

import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops

H, DT, NSTEP = 10, 1e-4, 1500


def column(material, integrator):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for k in range(H + 1):
        for j, (x, y) in enumerate(((0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0))):
            ops.node(4 * k + j + 1, x, y, float(k))
            ops.fix(4 * k + j + 1, *((1, 1, 1) if k == 0 else (0, 0, 0)))
    for k in range(1, H + 1):
        for j in (2, 3, 4):
            ops.equalDOF(4 * k + 1, 4 * k + j, 1, 2, 3)
    if material == "PressureDependMultiYield":
        ops.nDMaterial(material, 1, 3, 0.0, 70632.0, 117720.0, 43.5, 0.1, 101.0, 0.5, 43.5,
                       0.045, 0.06, 0.0, 0.0, 0.0, 0.0, 20, 0.2, 0.9, 0.02, 0.7, 101.0, 0.1, 0.0, 1.0)
    else:
        ops.nDMaterial(material, 1, 3, 0.0, 70632.0, 117720.0, 43.5, 0.1, 101.0, 0.5, 43.5,
                       0.045, 0.15, 0.06, 0.15, 20, 0.0, 0.0, 0.0, 0.0,
                       0.2, 0.9, 0.02, 0.7, 101.0, 0.1, 0.0, 1.0)
    for k in range(H):
        ops.element("stdBrick", k + 1, *range(4 * k + 1, 4 * k + 9), 1, 0.0, 0.0, -22.0725)
    for k in range(1, H + 1):
        m = 2.25 / 4 * (0.5 if k == H else 1.0)
        for j in range(4):
            ops.mass(4 * k + j + 1, m, m, m)

    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormUnbalance", 1e-6, 50)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    ops.updateMaterialStage("-material", 1, "-stage", 0)
    assert ops.analyze(2) == 0
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    ops.algorithm("KrylovNewton")
    ops.test("NormDispIncr", 1e-9, 100)
    ops.analyze(3)
    ops.setTime(0.0)
    ops.wipeAnalysis()
    s0 = ops.eleResponse(1, "stresses")[2]

    for d, a, f in ((3, 0.3, 3.0), (1, 0.3, 2.1)):
        v = [a * 9.81 * math.sin(2 * math.pi * f * i * DT) * min(1.0, i * DT / 0.5)
             for i in range(NSTEP + 2)]
        ops.timeSeries("Path", d, "-dt", DT, "-values", *v)
        ops.pattern("UniformExcitation", 10 + d, d, "-accel", d)
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("Diagonal")
    ops.algorithm("Linear")
    ops.integrator(integrator)
    ops.analysis("Transient")
    szz = []
    for s in range(NSTEP):
        assert ops.analyze(1, DT) == 0
        if s % 100 == 99:
            szz.append(ops.eleResponse(1, "stresses")[2])
    ops.wipe()
    return s0, szz


@pytest.mark.parametrize("material", ["PressureDependMultiYield", "PressureDependMultiYield02"])
def test_central_difference_stress_not_frozen(material):
    s0, plain = column(material, "CentralDifference")
    _, ladruno = column(material, "CentralDifferenceLadruno")
    # the stress must move away from its gravity value
    assert max(abs(s - s0) for s in plain) > 5.0
    for a, b in zip(plain, ladruno):
        assert a == pytest.approx(b, rel=1e-8, abs=1e-6)
