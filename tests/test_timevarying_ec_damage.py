"""nDMaterial TimeVaryingEC over a stiffness-degrading reference (ASDConcrete3D).

The header of TimeVaryingECMaterial states that eta_n = C_n^-1 sigma_n is the
recoverable strain only if the unloading stiffness of the wrapped material,
mapped, equals C_n; for a damaged reference it is (1-d) C_n. These tests
measure that limitation on the native class through NDTest.

Reference: ASDConcrete3D whose tensile table has Td = 1 - Ts / (E Te), so the
plastic strain is zero and the whole mechanical strain is recoverable.

Oracle (A = 1, independent of the EC update): the mapped reference strain must
then be eps_ref = S(xi) eps_m with S = C0^-1 C(xi). A second copy of the
reference is driven along that history and sigma = sigma_ref. It is exact for
any damage history, including damage that grows while the properties change.

The xfail(strict=True) tests fail with the current eta (as-built) and must pass
once eta is built from the unloading stiffness of the wrapped material.
"""
import pytest

ops = pytest.importorskip("opensees")

E0, NU = 30000.0, 0.2
K0, G0 = E0 / (3 * (1 - 2 * NU)), E0 / (2 * (1 + NU))
TE = [0.0, 0.5e-4, 1.0e-4, 2.0e-4, 4.0e-4, 8.0e-4, 1.0e-2]
TS = [0.0, 1.5, 2.7, 3.0, 2.4, 1.2, 0.1]
TD = [0.0] + [max(0.0, 1.0 - s / (E0 * e)) for e, s in zip(TE[1:], TS[1:])]
CE = [0.0, 1.0e-3, 1.0e-2]
CS = [0.0, 30.0, 30.0]
CD = [0.0, 0.0, 1.0 - CS[2] / (E0 * CE[2])]
REF, ORACLE, EC = 1, 2, 10
LAW_T = [0.0, 1.0, 2.0]

# damage first (driver 0), then a property change at held strain, then loading
HELD = 1.5e-4
PATH = ([(0.0, [e, 0, 0, 0, 0, 0]) for e in (0.5e-4, 1.0e-4, HELD)]
        + [(x, [HELD, 0, 0, 0, 0, 0]) for x in (0.25, 0.5, 0.75, 1.0)]
        + [(1.0 + x, [HELD + x * 1e-4, 0, 0, 0, 0, 0]) for x in (0.25, 0.5, 0.75, 1.0)])
# ASDConcrete3D's elastic stress is (1 - 3.1e-7) C0 eps, a stiffness loss that EC
# itself mis-transports at the 1e-7 level; the damaged cases are off by 1e-2 .. 3.5e-1
REL_TOL = 1e-5


def concrete(tag):
    ops.nDMaterial("ASDConcrete3D", tag, E0, NU, "-Te", *TE, "-Ts", *TS, "-Td", *TD,
                   "-Ce", *CE, "-Cs", *CS, "-Cd", *CD)


def S_of(K, G):
    """C0^-1 C for isotropic C0 (K0, G0) and C (K, G)."""
    kr, gr = K / K0, G / G0
    a = (kr - gr) / 3.0
    S = [[0.0] * 6 for _ in range(6)]
    for i in range(3):
        for j in range(3):
            S[i][j] = a
        S[i][i] = a + gr
        S[i + 3][i + 3] = gr
    return S


def mv(M, v):
    return [sum(M[i][j] * v[j] for j in range(6)) for i in range(6)]


def run(scale, path=PATH):
    """EC and oracle along path; K and G scale linearly to `scale` at driver 1."""
    K = [K0, scale * K0, scale * K0]
    G = [G0, scale * G0, scale * G0]
    E = [9 * k * g / (3 * k + g) for k, g in zip(K, G)]
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    concrete(REF)
    concrete(ORACLE)
    ops.nDMaterial("TimeVaryingEC", EC, REF, len(LAW_T), *LAW_T, *E, *K, *[1.0] * len(LAW_T))
    rows = []
    for x, eps in path:
        ops.NDTest("UpdateDoubleParameter", EC, 4002, x)
        assert ops.NDTest("TrySetStrain", EC, *eps) == 0
        s_ec = list(ops.NDTest("GetStress", EC))
        k, g, a, _ = list(ops.NDTest("GetResponse", EC, "properties"))
        assert a == 1.0
        assert ops.NDTest("TrySetStrain", ORACLE, *mv(S_of(k, g), eps)) == 0
        s_or = list(ops.NDTest("GetStress", ORACLE))
        d_or = list(ops.NDTest("GetResponse", ORACLE, "damage"))[0]
        assert ops.NDTest("TryCommit", EC) == 0
        assert ops.NDTest("TryCommit", ORACLE) == 0
        rows.append(dict(xi=x, ratio=k / K0, ec=s_ec, oracle=s_or, d=d_or))
    return rows


def max_rel_err(rows):
    """Largest |sigma_EC - sigma_oracle| / |sigma_oracle| (Euclidean norms) along the path."""
    def norm(v):
        return sum(x * x for x in v) ** 0.5
    return max(norm([a - b for a, b in zip(r["ec"], r["oracle"])]) / norm(r["oracle"])
               for r in rows)


def test_oracle_matches_ec_without_damage():
    """Control: in the elastic range EC and the oracle agree, so the oracle is sound."""
    path = [(0.0, [3e-5, 0, 0, 0, 0, 0]), (0.5, [3e-5, 0, 0, 0, 0, 0]),
            (1.0, [2e-5, 1e-5, 0, 1e-5, 0, 0]), (2.0, [1e-5, 0, 0, 0, 0, 0])]
    for scale in (0.5, 1.5):
        rows = run(scale, path)
        assert all(r["d"] == 0.0 for r in rows)
        assert max_rel_err(rows) < REL_TOL


def test_as_built_error_is_the_closed_form():
    """As-built diagnosis: at held strain and frozen damage d, one property step of
    ratio r gives sigma_EC / sigma_target = [1 + (1-d)(r-1)] / r (softening, so d
    does not grow). Remove this test when eta is fixed."""
    rows = run(0.5)
    before, after = rows[2], rows[3]
    d = before["d"]
    assert 0.3 < d < 0.5 and after["d"] == d
    r = after["ratio"] / before["ratio"]
    expected = (1.0 + (1.0 - d) * (r - 1.0)) / r
    # 1e-6: the reported damage of ASDConcrete3D reproduces its secant to ~1e-8
    assert after["ec"][0] / after["oracle"][0] == pytest.approx(expected, rel=1e-6)


@pytest.mark.xfail(strict=True, reason="eta = C^-1 sigma ignores the damaged unloading stiffness (1-d)C")
def test_softening_with_frozen_damage():
    """Stiffness halves at held strain after damage d = 0.41; damage stays frozen.
    As built, EC overestimates the stress by up to 35 %."""
    assert max_rel_err(run(0.5)) < REL_TOL


@pytest.mark.xfail(strict=True, reason="eta = C^-1 sigma ignores the damaged unloading stiffness (1-d)C")
def test_stiffening_with_evolving_damage():
    """Stiffness grows 1.5x at held strain after damage; in the oracle the reference
    strain grows, so damage evolves from 0.41 to 0.61 during the property change
    and to 0.81 under further loading. As built, EC is off by -1 % to +5 %."""
    rows = run(1.5)
    assert rows[-1]["d"] > rows[2]["d"] + 0.3
    assert max_rel_err(rows) < REL_TOL


@pytest.mark.xfail(strict=True, reason="eta = C^-1 sigma ignores the damaged unloading stiffness (1-d)C")
@pytest.mark.parametrize("scale", [0.5, 0.75])
def test_softening_then_reload_with_evolving_damage(scale):
    """Acceptance path for a fix: damage, soften at held strain (damage frozen),
    then reload so damage grows again after the property change (0.41 -> 0.66
    for x0.5, -> 0.81 for x0.75). As built, EC is +37 % / +13 % after the
    change and stays 2-3 % off (sign flipped) while damage grows."""
    path = ([(0.0, [e, 0, 0, 0, 0, 0]) for e in (0.5e-4, 1.0e-4, HELD)]
            + [(x, [HELD, 0, 0, 0, 0, 0]) for x in (0.5, 1.0)]
            + [(1.0 + 0.1 * k, [HELD + k * 0.5e-4, 0, 0, 0, 0, 0]) for k in range(1, 8)])
    rows = run(scale, path)
    assert rows[-1]["d"] > rows[4]["d"] + 0.2
    assert max_rel_err(rows) < REL_TOL
