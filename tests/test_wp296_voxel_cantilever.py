"""WP-296 (ADR-296 C2): voxel cantilever -- the hex formulation for voxel models.

A box cantilever meshed with CUBIC hexes (voxels), n elements through the depth,
clamped at x = 0, tip shear by consistent nodal forces. Timoshenko reference
d = P L^3/(3EI) + P L/(k G A), k = 10(1+nu)/(12+11nu). PLA E = 3500, nu = 0.35.

Gate (print-physics program phase 0): `LadrunoBrick -formulation eas` within 2 %
of beam theory at L/H = 10 with 1 and 2 elements through the depth. Also pinned:
stdBrick locks (>= 30 % too stiff at 1 element), so a voxel model must not use it.
Full study (all formulations, 1-4 elements, an H20 3D reference):
Ladruno_files/testbed/print_voxel/voxel_cantilever.py.
"""
import pytest

from _testbed import ops

pytestmark = [pytest.mark.zone_a, pytest.mark.t1]

E, NU, P = 3500.0, 0.35, 1.0
H = B = 4.0
L = 10.0 * H


def _timoshenko():
    I = B * H ** 3 / 12.0
    G = E / (2.0 * (1.0 + NU))
    k = 10.0 * (1.0 + NU) / (12.0 + 11.0 * NU)
    return P * L ** 3 / (3.0 * E * I) + P * L / (k * G * B * H)


def _tip(n, ele, form=None):
    nx = 10 * n
    xs = [L * i / nx for i in range(nx + 1)]
    ys = [B * j / n for j in range(n + 1)]
    zs = [H * k / n for k in range(n + 1)]
    def nid(i, j, k):
        return 1 + i + (nx + 1) * (j + (n + 1) * k)
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for k in range(n + 1):
        for j in range(n + 1):
            for i in range(nx + 1):
                ops.node(nid(i, j, k), xs[i], ys[j], zs[k])
                if i == 0:
                    ops.fix(nid(i, j, k), 1, 1, 1)
    ops.nDMaterial("ElasticIsotropic", 1, E, NU)
    e = 0
    for k in range(n):
        for j in range(n):
            for i in range(nx):
                e += 1
                c = (nid(i, j, k), nid(i + 1, j, k), nid(i + 1, j + 1, k), nid(i, j + 1, k),
                     nid(i, j, k + 1), nid(i + 1, j, k + 1), nid(i + 1, j + 1, k + 1), nid(i, j + 1, k + 1))
                if form is None:
                    ops.element(ele, e, *c, 1)
                else:
                    ops.element(ele, e, *c, 1, "-formulation", form)
    w = {}
    for k in range(n + 1):
        for j in range(n + 1):
            wy = 0.5 if j in (0, n) else 1.0
            wz = 0.5 if k in (0, n) else 1.0
            w[nid(nx, j, k)] = wy * wz / (n * n)
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    for t, wi in w.items():
        ops.load(t, 0.0, 0.0, -P * wi)
    ops.constraints("Plain")
    ops.numberer("RCM")
    ops.system("ProfileSPD")
    ops.test("NormDispIncr", 1e-12, 3)
    ops.algorithm("Linear")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    assert ops.analyze(1) == 0
    return -sum(wi * ops.nodeDisp(t, 3) for t, wi in w.items())


@pytest.mark.parametrize("n", [1, 2])
def test_eas_within_2pct_of_timoshenko(n):
    r = _tip(n, "LadrunoBrick", "eas") / _timoshenko()
    assert abs(r - 1.0) <= 0.02, r


def test_stdbrick_locks_on_one_voxel_through_depth():
    r = _tip(1, "stdBrick") / _timoshenko()
    assert r <= 0.70, r      # measured 0.614: a third too stiff
