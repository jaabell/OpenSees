"""nDMaterial ASDConcrete3D -shearRetention beta0 eps0 (material point, NDTest).

Path: open a crack in x (tension beyond the peak), then shear across it (gamma_xy) at
held opening, back and forth. Checks:
  * -shearRetention 0 is the original law, bitwise;
  * beta0 > 0 is objective: the same path in a rigidly rotated frame gives the rotated
    stress (to round-off);
  * beta0 > 0 keeps shear stress across the open crack, the original law next to none,
    and beta decays with the opening (larger eps0 -> more shear).
"""
import math

import pytest

from _testbed import ops

pytestmark = [pytest.mark.zone_a]

E0, NU = 30000.0, 0.2
TE = [0.0, 1.0e-4, 1.5e-4, 1.0e-3, 5.0e-3, 5.0e-2]
TS = [0.0, 3.0, 3.0, 0.6, 0.003, 0.003]
TD = [0.0, 0.0] + [1.0 - s / (E0 * e) for e, s in zip(TE[2:], TS[2:])]
CE = [0.0, 1.0e-3, 2.0e-3, 1.0e-2]
CS = [0.0, 25.0, 40.0, 8.0]
CD = [0.0, 0.0, 0.0, 0.9]
TAG = 1


def build(*extra, implex=False):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    args = [TAG, E0, NU, "-Te", *TE, "-Ts", *TS, "-Td", *TD, "-Ce", *CE, "-Cs", *CS, "-Cd", *CD]
    if implex:
        args.append("-implex")
    ops.nDMaterial("ASDConcrete3D", *args, *extra)


def path():
    """crack open in x (eps_xx to 2e-3), then gamma_xy cycles at held opening"""
    p = [[e, 0, 0, 0, 0, 0] for e in (5e-5, 1e-4, 2e-4, 5e-4, 1e-3, 2e-3)]
    for g in (2e-4, 5e-4, 1e-3, 5e-4, 0.0, -5e-4, -1e-3, -5e-4, 0.0):
        p.append([2e-3, 0, 0, g, 0, 0])
    return p


_CUBE = {1: (0, 0, 0), 2: (1, 0, 0), 3: (1, 1, 0), 4: (0, 1, 0),
         5: (0, 0, 1), 6: (1, 0, 1), 7: (1, 1, 1), 8: (0, 1, 1)}


def run(p):
    """Drive the material through one stdBrick under a homogeneous prescribed strain (every dof by sp, u = eps.x with
    engineering shears) and return Gauss point 1's stress at each waypoint. The fork runs these material-point paths on
    an element, not NDTest: NDTest SetStrain segfaulted on the Linux CI runner (#1282, run 48878942580)."""
    for t, c in _CUBE.items():
        ops.node(t, *c)
    ops.element("stdBrick", 1, *range(1, 9), TAG)
    times = list(range(len(p) + 1))
    tag = 0
    for n, (x, y, z) in _CUBE.items():
        for d in range(3):
            vals = [0.0]
            for e in p:
                exx, eyy, ezz, gxy, gyz, gxz = (float(v) for v in e)
                if d == 0:
                    vals.append(exx * x + 0.5 * gxy * y + 0.5 * gxz * z)
                elif d == 1:
                    vals.append(0.5 * gxy * x + eyy * y + 0.5 * gyz * z)
                else:
                    vals.append(0.5 * gxz * x + 0.5 * gyz * y + ezz * z)
            tag += 1
            ops.timeSeries("Path", tag, "-time", *map(float, times), "-values", *vals)
            ops.pattern("Plain", tag, tag)
            ops.sp(n, d + 1, 1.0)
    ops.constraints("Transformation")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", 1.0e-12, 10, 0)
    ops.algorithm("Linear")      # every dof is prescribed: one solve per step imposes the strain exactly
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    out = []
    for _ in p:
        assert ops.analyze(1) == 0
        out.append(list(ops.eleResponse(1, "material", 1, "stress")))
    return out


def rot(a, b, c):
    """rotation matrix from three angles (z-y-x)"""
    ca, sa, cb, sb, cc, sc = math.cos(a), math.sin(a), math.cos(b), math.sin(b), math.cos(c), math.sin(c)
    Rz = [[ca, -sa, 0], [sa, ca, 0], [0, 0, 1]]
    Ry = [[cb, 0, sb], [0, 1, 0], [-sb, 0, cb]]
    Rx = [[1, 0, 0], [0, cc, -sc], [0, sc, cc]]
    mm = lambda A, B: [[sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
    return mm(mm(Rz, Ry), Rx)


def to_tensor(v, eng_shear):
    f = 0.5 if eng_shear else 1.0
    return [[v[0], f * v[3], f * v[5]], [f * v[3], v[1], f * v[4]], [f * v[5], f * v[4], v[2]]]


def to_voigt(T, eng_shear):
    f = 2.0 if eng_shear else 1.0
    return [T[0][0], T[1][1], T[2][2], f * T[0][1], f * T[1][2], f * T[0][2]]


def rotate(v, R, eng_shear):
    T = to_tensor(v, eng_shear)
    RT = [[sum(R[i][k] * T[k][l] * R[j][l] for k in range(3) for l in range(3)) for j in range(3)] for i in range(3)]
    return to_voigt(RT, eng_shear)


@pytest.mark.parametrize("implex", [False, True])
def test_zero_is_the_original_law_bitwise(implex):
    build(implex=implex)
    a = run(path())
    build("-shearRetention", 0.0, 1.0, implex=implex)
    b = run(path())
    assert a == b


@pytest.mark.parametrize("implex", [False, True])
def test_objective_under_rotation(implex):
    R = rot(0.4, -0.7, 1.1)
    build("-shearRetention", 0.2, 5e-3, implex=implex)
    ref = run(path())
    build("-shearRetention", 0.2, 5e-3, implex=implex)
    rp = [rotate(e, R, True) for e in path()]
    out = run(rp)
    scale = max(abs(x) for s in ref for x in s)
    for s_ref, s_rot in zip(ref, out):
        expected = rotate(s_ref, R, False)
        # 1e-8: the original law (beta0 = 0) shows 1-2e-9 here too (eigen decomposition round-off)
        assert max(abs(x - y) for x, y in zip(expected, s_rot)) < 1e-8 * scale


@pytest.mark.parametrize("implex", [False, True])
def test_shear_is_retained_across_the_open_crack(implex):
    p = path()
    i = 6 + 2   # gamma_xy = 1e-3 at eps_xx = 2e-3 (first shear peak)
    build(implex=implex)
    tau0 = run(p)[i][3]
    build("-shearRetention", 0.2, 5e-3, implex=implex)
    tau_a = run(p)[i][3]
    build("-shearRetention", 0.2, 5e-2, implex=implex)
    tau_b = run(p)[i][3]
    G = E0 / (2 * (1 + NU))
    if implex:
        # IMPL-EX extrapolates the damage from the last two commits, so on this coarse path the
        # original law still carries ~3 MPa at the first shear peak (implicit: 0.07). Retention
        # must add shear on top of that, and less decay (larger eps0) must add more.
        assert tau0 < tau_a < tau_b
        return
    assert abs(tau0) < 0.02 * G * 1e-3          # original law: about no shear across the crack
    assert tau_a > 0.05 * G * 1e-3              # retained
    assert tau_b > tau_a                        # less decay with a larger eps0
    # constant-step secant: beta = 0.2 / (1 + 2e-3 / eps0) of G gamma at most
    assert tau_b <= 0.2 * G * 1e-3 * 1.0001


def test_bad_arguments_are_rejected():
    for bad in ([1.5, 1e-3], [-0.1, 1e-3], [0.1, 0.0]):
        with pytest.raises(Exception):
            build("-shearRetention", *bad)
