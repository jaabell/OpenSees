"""nDMaterial TimeVaryingEC over a stiffness-degrading reference (ASDConcrete3D).

eta_n, the recoverable strain carried by EC, is U_n^-1 sigma_n with U_n the
unloading stiffness of the committed state. ASDConcrete3D provides it through
NDMaterial::getUnloadingTangent; without it EC would use C_n and, for damage d,
the stress after a property step of ratio r at held strain would be
[1 + (1-d)(r-1)] / r of the target (measured +35 % for d = 0.41, r = 0.5).

Reference: ASDConcrete3D whose tensile table has Td = 1 - Ts / (E Te), so the
plastic strain is zero and the whole mechanical strain is recoverable.

Oracle (A = 1, independent of the EC update): the mapped reference strain must
then be eps_ref = S(xi) eps_m with S = C0^-1 C(xi). A second copy of the
reference is driven along that history and sigma = sigma_ref. It is exact for
any damage history, including damage that grows after the property change.
The error is checked at every step of the path, not only at its end.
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
# ASDConcrete3D lifts the zero stress of the first table point to 1e-6 x the
# smallest stress step (adjust(): m_ytolerance), a ~3e-7 relative offset that it
# treats as plastic, not as damage; the zero-plastic-strain oracle cannot resolve
# below that level. With eta = C^-1 sigma the errors were 1e-2 .. 3.7e-1.
REL_TOL = 2e-6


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
    """EC and oracle along path; K and G scale linearly to `scale` at driver 1
    (scale > 1 needs -allowIncrease)."""
    K = [K0, scale * K0, scale * K0]
    G = [G0, scale * G0, scale * G0]
    E = [9 * k * g / (3 * k + g) for k, g in zip(K, G)]
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    concrete(REF)
    concrete(ORACLE)
    opt = ["-allowIncrease"] if scale > 1.0 else []
    ops.nDMaterial("TimeVaryingEC", EC, REF, len(LAW_T), *LAW_T, *E, *K, *[1.0] * len(LAW_T), *opt)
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


def test_softening_with_frozen_damage():
    """Stiffness halves at held strain after damage d = 0.41; damage stays frozen.
    With eta = C^-1 sigma EC overestimated the stress by up to 35 %."""
    assert max_rel_err(run(0.5)) < REL_TOL


def test_stiffening_with_evolving_damage():
    """EXCLUDED CASE, not a target: rising properties are rejected without
    -allowIncrease, because EC raises the stress at held strain, and here that
    stress drives damage 0.41 -> 0.61 during the stiffening alone (it would not
    happen in a hydrating material). The test only pins that, with the option,
    EC still follows its own definition (the oracle)."""
    rows = run(1.5)
    assert rows[-1]["d"] > rows[2]["d"] + 0.3
    assert max_rel_err(rows) < REL_TOL


@pytest.mark.parametrize("scale", [0.5, 0.75])
def test_softening_then_reload_with_evolving_damage(scale):
    """Damage, soften at held strain (damage frozen), then reload so damage grows
    again after the property change (0.41 -> 0.66 for x0.5, -> 0.81 for x0.75).
    With eta = C^-1 sigma EC was +37 % / +13 % after the change and 1-3 % off,
    sign flipped, while damage grew."""
    path = ([(0.0, [e, 0, 0, 0, 0, 0]) for e in (0.5e-4, 1.0e-4, HELD)]
            + [(x, [HELD, 0, 0, 0, 0, 0]) for x in (0.5, 1.0)]
            + [(1.0 + 0.1 * k, [HELD + k * 0.5e-4, 0, 0, 0, 0, 0]) for k in range(1, 8)])
    rows = run(scale, path)
    assert rows[-1]["d"] > rows[4]["d"] + 0.2
    assert max_rel_err(rows) < REL_TOL


def _define(K, G, *opt):
    E = [9 * k * g / (3 * k + g) for k, g in zip(K, G)]
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    concrete(REF)
    ops.nDMaterial("TimeVaryingEC", EC, REF, 3, *LAW_T, *E, *K, 1.0, 1.0, 1.0, *opt)


def test_rising_properties_are_rejected_without_opt_in():
    with pytest.raises(Exception):
        _define([K0, 1.2 * K0, 1.2 * K0], [G0, G0, G0])        # K rises
    with pytest.raises(Exception):
        _define([K0, K0, K0], [G0, 0.8 * G0, 0.9 * G0])         # G rises
    with pytest.raises(Exception):
        _define([K0, 0.8 * K0, 0.8 * K0], [G0, G0, G0], "-bogus")
    _define([K0, 1.2 * K0, 1.2 * K0], [G0, G0, G0], "-allowIncrease")
    _define([K0, K0, 0.5 * K0], [G0, G0, 0.5 * G0])             # constant, then falling
