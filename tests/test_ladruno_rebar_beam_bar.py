"""LadrunoEmbeddedRebar with 6-DOF beam bar nodes in a 3-DOF LadrunoBrick mesh.

Two stacked 200 mm bricks, every host node prescribed; a vertical bar of eight
50 mm dispBeamColumn segments (ndf 6) is tied at each node (translations only).
  * axial stretch: the beam bar gives the same reactions as a Truss bar;
  * a host field that is linear in z: the bar rotates rigidly, no bending;
  * a kink (slip band in the upper brick): the tie forces on the bar nodes equal
    the nodal shears of the same beam with those translations prescribed and free
    rotations (penalty error only);
  * the tie reports ndm DOFs per 3-DOF node and 6 per beam node.
The twist about the bar axis is fixed at one node: ties on the axis cannot hold it.
"""
import math

import pytest

ops = pytest.importorskip("opensees")

GAM, H, NSEG, XB, YB, KP = 1e-3, 200.0, 8, 50.0, 80.0, 1e10
DB, ES = 10.0, 200000.0
A, I = math.pi * DB**2 / 4, math.pi * DB**4 / 64


def solve():
    ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("UmfPack")
    ops.test("NormDispIncr", 1e-12, 10); ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0); ops.analysis("Static")
    assert ops.analyze(1) == 0
    ops.reactions()


def beam_elements(nodes):
    ops.section("Elastic", 1, ES, A, I, I, ES / 2.6, 2 * I)
    ops.beamIntegration("Lobatto", 1, 1, 3)
    ops.geomTransf("Linear", 1, 1.0, 0.0, 0.0)
    for i in range(NSEG):
        ops.element("dispBeamColumn", 2000 + i, nodes[i], nodes[i + 1], 1, 1)


def model(bar, ux, uz=lambda z: 0.0):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    ops.nDMaterial("ElasticIsotropic", 1, 30000.0, 0.2)
    lay, tag = [], 0
    for k in range(3):
        ids = []
        for x, y in [(0, 0), (200, 0), (200, 200), (0, 200)]:
            tag += 1
            ops.node(tag, x, y, k * H)
            ops.fix(tag, 1, 1, 1)
            ids.append(tag)
        lay.append(ids)
    for k in range(2):
        ops.element("LadrunoBrick", 100 + k, *lay[k], *lay[k + 1], 1)
    ops.model("basic", "-ndm", 3, "-ndf", 6 if bar == "beam" else 3)
    bn = [1000 + i for i in range(NSEG + 1)]
    for i, n in enumerate(bn):
        ops.node(n, XB, YB, i * 50.0)
    if bar == "beam":
        beam_elements(bn)
        ops.fix(bn[0], 0, 0, 0, 0, 0, 1)
    else:
        ops.uniaxialMaterial("Elastic", 1, ES)
        for i in range(NSEG):
            ops.element("Truss", 2000 + i, bn[i], bn[i + 1], A, 1)
    for i, n in enumerate(bn):
        z = i * 50.0
        k = min(int(z // H), 1)
        ops.element("LadrunoEmbeddedRebar", 3000 + i, n, "-host", 100 + k,
                    "-xi", 2 * XB / 200 - 1, 2 * YB / 200 - 1, 2 * (z - k * H) / H - 1,
                    "-dir", 0, 0, 1, "-perfect", KP, "-kt", KP)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for k in range(3):
        for nd in lay[k]:
            ops.sp(nd, 1, ux(k * H))
            ops.sp(nd, 3, uz(k * H))
    solve()
    return lay, bn


def test_axial_beam_bar_equals_truss_bar():
    rz = {}
    for bar in ("truss", "beam"):
        lay, _ = model(bar, lambda z: 0.0, lambda z: 1e-3 * z)
        rz[bar] = [sum(ops.nodeReaction(n, 3) for n in L) for L in lay]
    assert rz["beam"] == pytest.approx(rz["truss"], rel=1e-9, abs=1e-6)


def test_linear_host_field_rotates_the_bar_rigidly():
    _, bn = model("beam", lambda z: GAM * z)
    for n in bn:
        assert ops.nodeDisp(n, 5) == pytest.approx(GAM, rel=1e-6)
    for i in range(NSEG + 1):
        assert abs(ops.eleForce(3000 + i)[0]) < 1e-3


def test_kink_matches_the_standalone_beam():
    kink = lambda z: GAM * max(0.0, z - H)
    _, bn = model("beam", kink)
    tie = [ops.eleForce(3000 + i)[0] for i in range(NSEG + 1)]
    ndof = {len(ops.eleForce(3000 + i)) for i in range(NSEG + 1)}
    assert ndof == {6 + 8 * 3}
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    for i in range(NSEG + 1):
        ops.node(i + 1, XB, YB, i * 50.0)
        ops.fix(i + 1, 1, 1, 1, 0, 0, 1 if i == 0 else 0)
    beam_elements(list(range(1, NSEG + 2)))
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for i in range(NSEG + 1):
        ops.sp(i + 1, 1, kink(i * 50.0))
    solve()
    ref = [ops.nodeReaction(i + 1, 1) for i in range(NSEG + 1)]
    scale = max(map(abs, ref))
    assert scale > 100.0
    assert max(abs(t + r) for t, r in zip(tie, ref)) < 1e-5 * scale
