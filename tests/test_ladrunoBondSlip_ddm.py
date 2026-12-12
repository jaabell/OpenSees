"""WP-267: DDM sensitivities of LadrunoBondSlip, end to end.

Before WP-267 LadrunoBondSlip had no setParameter and inherited
UniaxialMaterial's sensitivity stubs, so a bond law in a DDM run contributed
d(tau)/d(theta) = 0 (quirk WP-262-uniaxial-ddm-stubs-silent-zero). WP-267 adds
the parameters (tau_max s1 s2 s3 tau_f alpha Gf s0) and implements the
sensitivities with dual numbers on the templated kernel
(LadrunoBondSlipKernel.h): one Dual<1> pass seeded on the active parameter and
on the committed (Cslip, Cstress, CslipMaxAbs) sensitivities. The class keeps
the RAW user inputs and derives the effective values from them, so
updateParameter cannot ratchet a clamp and a defaulted s0 follows s1.

The gate: a 1-DOF zeroLength (the DOF is the slip, the force the bond stress)
with the bond law in parallel with an elastic zeroLength (10 > the softening
slope 4), under LOAD control: up into softening, an elastic unload, and a
reload past the old peak. sensNodeDisp(2, 1, g) must equal a central FD of the
run at every step:
  * tau_max, s1 (with the default s0 = 0.1 s1 following it), s2, s3, tau_f and
    alpha; Gf on a backbone whose s3 Gf overrides; s0 given explicitly;
  * FD by rebuilding the model AND by ops.updateParameter on one model (s0
    defaulted included: seeding it makes it user-set at 0.1 s1);
  * two parameters in one run; a parameter of ANOTHER object (the parallel
    spring's E), where the bond law carries only history sensitivities.
A Steel01 run of the same harness is the control.

VALID RANGE. The protocol stays off the two branches where the material
reports k0 instead of the consistent tangent 0 (the plateau, here
1 < s <= 1.05, and sliding at the cap). The DDM solve uses the reported
tangent, so there it would not be the derivative of the run; the material
prints a one-time warning when a sensitivity pass lands there. See
tests/test_ladrunoBondSlip_dual_cpp.py (TAN).
"""
import numpy as np
import pytest

from _testbed import ops

pytestmark = [pytest.mark.zone_a, pytest.mark.t1]

BASE = dict(tau_max=10.0, s1=1.0, s2=1.05, s3=3.0, tau_f=2.0, alpha=0.4)
BASE_GF = dict(BASE, Gf=7.8)        # s3 = s2 + 2 Gf/(tau_max - tau_f) = 3.0 (s3 inert)
BASE_S0 = dict(BASE, s0=0.1)        # the default value, given explicitly
KE = 10.0
TOL = 1e-5


def _protocol():
    # F = tau(s) + KE s; F = 20 at the peak s1, 20.5 at the plateau end s2: no
    # load level lands in [19.9, 20.6] on a virgin branch, and the reload passes
    # the old peak (26.6) without revisiting it.
    up = 1.9 * np.arange(1, 15)                     # 1.9 .. 26.6
    down = 26.6 - 1.8 * np.arange(1, 8)             # 24.8 .. 14.0 (elastic unload)
    re = 14.0 + 1.7 * np.arange(1, 11)              # 15.7 .. 31.0 (past the old peak)
    return np.concatenate([up, down, re])


def _material(kind, vals):
    if kind == "Steel01":
        ops.uniaxialMaterial("Steel01", 1, vals["Fy"], vals["E"], 0.02)
        return
    extra = []
    if "Gf" in vals:
        extra += ["-Gf", vals["Gf"]]
    if "s0" in vals:
        extra += ["-s0", vals["s0"]]
    ops.uniaxialMaterial("LadrunoBondSlip", 1, vals["tau_max"], vals["s1"], vals["s2"],
                         vals["s3"], vals["tau_f"], vals["alpha"], *extra)


def _run(kind, vals, sens=(), updates=()):
    """Run the protocol. sens: parameter names ('KE' = the parallel spring's E);
    updates: (name, value) pairs applied in order by ops.updateParameter before
    the run. Returns the slip per step and the DDM d(slip)/d(param), shape
    (nsteps, len(sens))."""
    ke = vals.get("KE", KE)
    ops.wipe()
    ops.model("basic", "-ndm", 1, "-ndf", 1)
    ops.node(1, 0.0)
    ops.node(2, 0.0)
    ops.fix(1, 1)
    _material(kind, vals)
    ops.uniaxialMaterial("Elastic", 2, ke)
    ops.element("zeroLength", 1, 1, 2, "-mat", 1, "-dir", 1)
    ops.element("zeroLength", 2, 1, 2, "-mat", 2, "-dir", 1)
    prot = _protocol()
    ops.timeSeries("Path", 1, "-time", *range(len(prot) + 1),
                   "-values", 0.0, *[float(v) for v in prot])
    ops.pattern("Plain", 1, 1)
    ops.load(2, 1.0)
    names = list(sens)
    for name, _ in updates:
        if name not in names:
            names.append(name)
    for i, name in enumerate(names):
        if name == "KE":
            ops.parameter(i + 1, "element", 2, "material", 1, "E")
        else:
            ops.parameter(i + 1, "element", 1, "material", 1, name)
    for name, value in updates:
        ops.updateParameter(names.index(name) + 1, value)
    ops.constraints("Plain")
    ops.numberer("Plain")
    ops.system("FullGeneral")
    ops.test("NormDispIncr", 1.0e-14, 200)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    if sens:
        ops.sensitivityAlgorithm("-computeAtEachStep")
    us, ss = [], []
    for k in range(len(prot)):
        assert ops.analyze(1) == 0, f"{kind}: step {k} failed"
        us.append(ops.nodeDisp(2, 1))
        ss.append([ops.sensNodeDisp(2, 1, i + 1) for i in range(len(sens))])
    ops.wipe()
    return np.array(us), np.array(ss)


def _fd(kind, base, par, via_update=False, theta0=None, rel_h=1.0e-6):
    t0 = base[par] if theta0 is None else theta0
    h = rel_h * abs(t0)
    if via_update:
        up, _ = _run(kind, base, updates=[(par, t0 + h)])
        um, _ = _run(kind, base, updates=[(par, t0 - h)])
    else:
        vp = dict(base)
        vp[par] = t0 + h
        vm = dict(base)
        vm[par] = t0 - h
        up, _ = _run(kind, vp)
        um, _ = _run(kind, vm)
    return (up - um) / (2.0 * h)


def _err(ddm, fd):
    scale = np.abs(fd).max()
    assert scale > 0.0, "the response does not depend on the parameter"
    assert np.abs(ddm).max() > 0.0, "DDM sensitivity is identically zero (the pre-WP-267 stub)"
    return np.abs(ddm - fd).max() / scale


def _check(kind, base, par, via_update=False, theta0=None):
    _, ddm = _run(kind, base, (par,))
    return _err(ddm[:, 0], _fd(kind, base, par, via_update, theta0))


BASE_S01 = dict(Fy=10.0, E=30.0)     # yields at F = 13.33: between two load levels


def test_protocol_softens_and_unloads_elastically():
    u, _ = _run("LadrunoBondSlip", BASE)
    prot = _protocol()
    tau = prot - KE * u                              # equilibrium: the bond stress
    i_pk = 13                                        # first peak, F = 26.6
    assert BASE["s2"] < u[i_pk] < BASE["s3"], "first peak not in softening"
    assert tau[i_pk] < 0.8 * BASE["tau_max"], "no real softening"
    assert np.all(np.diff(u[14:21]) < 0.0), "the unload does not unload"
    assert tau[20] > -tau[i_pk], "the unload reached the friction cap (inconsistent tangent)"
    assert u[-1] > u[i_pk] and u[-1] < BASE["s3"], "the reload does not pass the old peak"
    # never converged on the plateau (k0 reported there, not the consistent 0)
    assert not np.any((u > BASE["s1"]) & (u <= BASE["s2"]))


@pytest.mark.parametrize("par", ["Fy", "E"])
def test_control_steel01_harness(par):
    err = _check("Steel01", BASE_S01, par)
    assert err <= TOL, f"Steel01 control: DDM vs FD {err:.3e} -- the harness is wrong"


@pytest.mark.parametrize("base,par", [(BASE, "tau_max"), (BASE, "s1"), (BASE, "s2"), (BASE, "s3"),
                                      (BASE, "tau_f"), (BASE, "alpha"), (BASE_GF, "Gf"),
                                      (BASE_S0, "s0")],
                         ids=["tau_max", "s1", "s2", "s3", "tau_f", "alpha", "Gf", "s0"])
def test_ladruno_bond_slip_ddm_matches_fd(base, par):
    err = _check("LadrunoBondSlip", base, par)
    assert err <= TOL, f"LadrunoBondSlip d(u)/d({par}): DDM vs FD {err:.3e}"


@pytest.mark.parametrize("par,theta0", [("s1", None), ("tau_f", None), ("s0", 0.1)],
                         ids=["s1", "tau_f", "s0_defaulted"])
def test_ddm_matches_update_parameter_fd(par, theta0):
    """FD by ops.updateParameter on one model. s0 is defaulted in BASE: its
    parameter value is the effective 0.1 s1, and seeding it makes it user-set."""
    err = _check("LadrunoBondSlip", BASE, par, via_update=True, theta0=theta0)
    assert err <= TOL, f"d(u)/d({par}) vs updateParameter FD: {err:.3e}"


def test_update_parameter_does_not_ratchet_a_clamp():
    """s1 1.0 -> 1.3 -> 1.0 used to leave s2 clamped at 1.3 (setDerived wrote its
    clamps back); deriving from the raw inputs restores the untouched model."""
    u0, _ = _run("LadrunoBondSlip", BASE)
    u1, _ = _run("LadrunoBondSlip", BASE, updates=[("s1", 1.3), ("s1", 1.0)])
    assert np.array_equal(u0, u1), f"ratchet: max |du| = {np.abs(u1 - u0).max():.3e}"


def test_two_parameters_in_one_run():
    _, ddm = _run("LadrunoBondSlip", BASE, ("tau_max", "alpha"))
    for g, par in enumerate(("tau_max", "alpha")):
        err = _err(ddm[:, g], _fd("LadrunoBondSlip", BASE, par))
        assert err <= TOL, f"gradient {g + 1} ({par}) in a two-parameter run: {err:.3e}"


def test_foreign_parameter_carries_bond_history():
    """The parameter is the parallel spring's E: the bond law is not seeded, but
    its (Cslip, Cstress, CslipMaxAbs) sensitivities must still be carried."""
    err = _check("LadrunoBondSlip", dict(BASE, KE=KE), "KE")
    assert err <= TOL, f"d(u)/d(KE): DDM vs FD {err:.3e}"
