"""PressureDependMultiYield: no stress jumps when the soil opens and is compressed again.

getLoadingFunc() limits the plastic modulus and corrects the plastic potential to
match. The potential was passed by value, so the correction was lost and the stress
could jump by a large multiple of the pressure in one small strain increment, after
dilation had started near zero pressure.

One brick with prescribed strains: it opens and closes while the shear direction
rotates (shear in one direction only does not trigger the jump).
"""
import math

import pytest

try:
    import opensees as ops
except ModuleNotFoundError:
    import openseespy.opensees as ops

XYZ = ((0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1))
G, K, P0 = 70632.0, 117720.0, 100.0


def largest_change(n):
    """Largest stress change in one step (kPa); n steps per cycle."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for i, x in enumerate(XYZ, 1):
        ops.node(i, *map(float, x))
    ops.nDMaterial("PressureDependMultiYield", 1, 3, 2.25, G, K, 43.5, 0.1, 101.0, 0.5, 43.5,
                   0.045, 0.06, 0.0, 0.0, 0.0, 0.0, 20, 0.2, 0.9, 0.02, 0.7, 101.0, 0.1)
    ops.element("stdBrick", 1, *range(1, 9), 1)
    e0 = -P0 / K
    t = [0.0, 1.0] + [2.0 + i / n for i in range(0, 4 * n + 1)]
    ev, gx, gy = [0.0, e0], [0.0, 0.0], [0.0, 0.0]
    for i in range(0, 4 * n + 1):
        s = 2.0 * math.pi * i / n
        ev.append(e0 + 2.0e-3 * (1.0 - math.cos(s / 2.0)))
        gx.append(0.01 * (math.sin(0.75 * s + 1.0) - math.sin(1.0)))
        gy.append(0.01 * (math.sin(0.45 * s + 2.0) - math.sin(2.0)))
    tag = 0
    for k, x in enumerate(XYZ, 1):
        for d in (1, 2, 3):
            tag += 1
            g = {1: gx, 2: gy, 3: [0.0] * len(gx)}[d]
            v = [e / 3 * x[d - 1] + a * x[2] for e, a in zip(ev, g)]
            ops.timeSeries("Path", tag, "-time", *t, "-values", *v, "-useLast")
            ops.pattern("Plain", tag, tag)
            ops.sp(k, d, 1.0)
    ops.node(100, 0., 0., 0.)
    ops.node(101, 0., 0., 0.)
    ops.fix(100, 1, 1, 1)
    ops.fix(101, 0, 1, 1)
    ops.uniaxialMaterial("Elastic", 99, 1.0)
    ops.element("zeroLength", 99, 100, 101, "-mat", 99, "-dir", 1)
    ops.constraints("Transformation")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.algorithm("Linear")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    ops.updateMaterialStage("-material", 1, "-stage", 0)
    assert ops.analyze(1) == 0
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    assert ops.analyze(1) == 0
    ops.integrator("LoadControl", 1.0 / n)
    worst, old = 0.0, ops.eleResponse(1, "stresses")[:6]
    for i in range(4 * n):
        assert ops.analyze(1) == 0
        new = ops.eleResponse(1, "stresses")[:6]
        worst = max(worst, math.sqrt(sum((1 if j < 3 else 2) * (a - b) ** 2
                                         for j, (a, b) in enumerate(zip(new, old)))))
        old = new
    ops.wipe()
    return worst


# the original code gives 1100 and 750 kPa; now it is 27 and 4.9 kPa
@pytest.mark.parametrize("n,limit", [(500, 100.0), (4000, 20.0)])
def test_no_stress_jump_in_a_small_step(n, limit):
    assert largest_change(n) < limit
