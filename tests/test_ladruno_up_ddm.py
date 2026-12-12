"""WP-271 (D-UPDDM): DDM sensitivities of the LadrunoUP element, end to end.

Before WP-271 LadrunoUP had no *Sensitivity method: `parameter ... element <t>
xPerm` was accepted (setParameter served updateParameter), and a DDM run then
returned sensNodeDisp = 0 with no warning -- the WP-262 failure class. WP-271
implements getResistingForceSensitivity / getDampSensitivity / getMassSensitivity
/ commitSensitivity as one Dual<1> pass of the block kernels seeded on the active
parameter (LadrunoUPSensKernel.h; kernel gates in test_ladruno_up_ddm_cpp.py).

Element parameters: xPerm yPerm zPerm perm biotAlpha poro Kf Ks. A skeleton
material parameter (here ElasticIsotropic E, 3D) comes through the material's own
getStressSensitivity.

The gates (each: DDM sensNodeDisp vs a central FD of the WHOLE run, the model
rebuilt from the perturbed input, <= 1e-5 relative, at every recorded step):

  1. Terzaghi consolidation (2D Q4 column, Newmark 0.6 0.6): d p / d k and
     d settlement / d k vs the FD, and vs the closed form of the Terzaghi series
     (discretization-aware tolerance);
  2. two element parameters in one run plus a FOREIGN parameter (the permeability
     of a disconnected element): the foreign sensitivity is exactly zero on the
     column;
  3. 3D H8 transient: biotAlpha, poro, Kf, Ks, zPerm and the material's E in one
     run, under Newmark(0.6, 0.6), Newmark(0.6, 0.3025), and LadrunoHHT and
     LadrunoGeneralizedAlpha under constraints Plain and Auto (-geom linear is consistent
     under every one: its p-row is the velocity form the integrators
     differentiate). The alpha methods under constraints Transformation are xfail:
     #1196, TransformationFE has no addK_Force;
  4. LoadControl steady seepage (2D and 3D, heterogeneous permeability, body
     load): yPerm on half the column, perm, biotAlpha, E; poro is exactly zero
     in statics on both sides;
  5. updateParameter == rebuild, for every new parameter id;
  6. MEASUREMENT (#1180 record, not a <= 1e-5 gate): -geom corot and -geom hypo
     DDM vs FD under Newmark(0.6, 0.6) (the c2 = 1/dt workaround) and
     Newmark(0.6, 0.3025) (c2 = 1.98/dt), small load (corot #1186), and
     LoadControl. Printed as `WP271-MEASURE ...` lines (run pytest with -s).
     These lanes are documented APPROXIMATE (quirk WP-271-up-ddm-lanes).
     Since WP-275 the transient corot leg is gated at 1e-5 and the transient
     hypo leg at 2e-2 (regression guards on the element-side history term).

Run (orchestrator, after the MSVC build):
  py -3.12 -S Ladruno_scripts/ci_run_pytest.py -- tests/test_ladruno_up_ddm.py -s
"""
import os
from pathlib import Path

import numpy as np
import pytest

_DIST = str(Path(__file__).resolve().parents[1] / "dist" / "bin")
if not os.path.isfile(os.path.join(_DIST, "opensees.pyd")):
    pytest.skip(f"worktree engine not built: {_DIST}", allow_module_level=True)

from _engine import bind_worktree_engine  # noqa: E402
ops = bind_worktree_engine(_DIST)

pytestmark = [pytest.mark.zone_a]

TOL = 1.0e-5
REL_H = 1.0e-4     # the review measured FD noise 4.7e-5 on Ks at 1e-6; truncation
                   # at 1e-4 is O(1e-8) on these decks

# ---------------------------------------------------------------------------
# parameter specs: name on the element -> how the FD perturbs the model inputs
#   (prop key, component or None, element set)
# ---------------------------------------------------------------------------
SPECS = {
    "perm":      ("k", "all", "all"),
    "perm@up":   ("k", "all", "up"),
    "yPerm+xPerm": ("k", (1, 0), "all"),   # ONE Parameter holding two ids
    "yPerm":     ("k", 1, "all"),
    "zPerm":     ("k", 2, "all"),
    "yPerm@low": ("k2", 1, "low"),
    "zPerm@low": ("k2", 2, "low"),
    "biotAlpha": ("alpha", None, "all"),
    "poro":      ("poro", None, "all"),
    "Kf":        ("Kf", None, "all"),
    "Ks":        ("Ks", None, "all"),
    "E":         ("E", None, "all"),
}


def _ele_name(spec):
    return spec.split("@")[0]


def _perturb(props, spec, h):
    key, comp, _ = SPECS[spec]
    p = {k: (list(v) if isinstance(v, list) else v) for k, v in props.items()}
    if key in ("k", "k2"):
        if p.get(key) is None:
            p[key] = list(p["k"])
        if comp == "all":
            p[key] = [x + h for x in p[key]]
        elif isinstance(comp, tuple):
            for c in comp:
                p[key][c] += h
        else:
            p[key][comp] += h
    else:
        p[key] += h
    return p


def _base_value(props, spec):
    key, comp, _ = SPECS[spec]
    if key in ("k", "k2"):
        v = props.get(key) or props["k"]
        if comp == "all":
            return v[0]
        return v[comp[0]] if isinstance(comp, tuple) else v[comp]
    return props[key]


# ---------------------------------------------------------------------------
# the columns
# ---------------------------------------------------------------------------
def _up_args(props, e, nel, ndm, geom, extra):
    k = props["k2"] if (props.get("k2") is not None and e <= nel // 2) else props["k"]
    args = ["-Kf", props["Kf"], "-poro", props["poro"], "-rhoF", props["rhoF"],
            "-perm", *k[:ndm], "-alpha", props["alpha"]]
    if props["Ks"] > 0.0:
        args += ["-Ks", props["Ks"]]
    if props.get("body") is not None:
        args += ["-body", *props["body"][:ndm]]
    # "stab": the -stab tokens ([] = the element default, auto 0.25)
    stab = props.get("stab", ["off"])
    if stab:
        args += ["-stab", *stab]
    args += ["-dynSeepage", "off"]
    if geom != "linear":
        args += ["-geom", geom]
    return args + list(extra)


def _col2(props, nel, L, geom="linear", extra=(), foreign=False):
    """2D Q4 column, 1 m wide: ux = 0 everywhere, uy = 0 at the base."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    nid, k = {}, 1
    for j in range(nel + 1):
        for i in range(2):
            ops.node(k, float(i), L * j / nel)
            nid[(i, j)] = k
            k += 1
    ops.nDMaterial("ElasticIsotropic", 1, props["E"], props["nu"], props["rho"])
    for j in range(nel):
        ops.element("LadrunoUP", j + 1, nid[(0, j)], nid[(1, j)], nid[(1, j + 1)],
                    nid[(0, j + 1)], 1, *_up_args(props, j + 1, nel, 2, geom, extra))
    for j in range(nel + 1):
        for i in range(2):
            ops.fix(nid[(i, j)], 1, (1 if j == 0 else 0), 0)
    if foreign:   # a disconnected one-element column with its own permeability
        for (t, x, y) in ((1001, 5.0, 0.0), (1002, 6.0, 0.0), (1003, 6.0, 1.0), (1004, 5.0, 1.0)):
            ops.node(t, x, y)
        fp = dict(props)
        fp["k"] = [3.0e-4, 3.0e-4, 3.0e-4]
        fp["k2"] = None
        ops.element("LadrunoUP", 1000, 1001, 1002, 1003, 1004, 1,
                    *_up_args(fp, 2, 1, 2, "linear", ()))
        for t in (1001, 1002):
            ops.fix(t, 1, 1, 0)
        for t in (1003, 1004):
            ops.fix(t, 1, 0, 1)
    return nid


def _col3(props, nel, L, geom="linear", extra=()):
    """3D H8 column 1 x 1 x L: ux = uy = 0 everywhere, uz = 0 at the base."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 4)
    nid, k = {}, 1
    for iz in range(nel + 1):
        for iy in range(2):
            for ix in range(2):
                ops.node(k, float(ix), float(iy), L * iz / nel)
                nid[(ix, iy, iz)] = k
                k += 1
    ops.nDMaterial("ElasticIsotropic", 1, props["E"], props["nu"], props["rho"])
    for iz in range(nel):
        hexn = [nid[(0, 0, iz)], nid[(1, 0, iz)], nid[(1, 1, iz)], nid[(0, 1, iz)],
                nid[(0, 0, iz + 1)], nid[(1, 0, iz + 1)], nid[(1, 1, iz + 1)],
                nid[(0, 1, iz + 1)]]
        ops.element("LadrunoUP", iz + 1, *hexn, 1, *_up_args(props, iz + 1, nel, 3, geom, extra))
    for (ix, iy, iz), n in nid.items():
        ops.fix(n, 1, 1, 1 if iz == 0 else 0, 0)
    return nid


def _params(specs, nel, foreign=False):
    for j, sp in enumerate(specs, start=1):
        if sp == "foreign":
            ops.parameter(j, "element", 1000, "yPerm")
            continue
        if "+" in sp:      # one Parameter, several ids per element (the mask)
            names = sp.split("+")
            ops.parameter(j, "element", 1, names[0])
            for e in range(1, nel + 1):
                for k, nm in enumerate(names):
                    if e == 1 and k == 0:
                        continue
                    ops.addToParameter(j, "element", e, nm)
            continue
        where = SPECS[sp][2]
        eles = {"all": range(1, nel + 1), "low": range(1, nel // 2 + 1),
                "up": range(nel // 2 + 1, nel + 1)}[where]
        eles = list(eles)
        ops.parameter(j, "element", eles[0], _ele_name(sp))
        for e in eles[1:]:
            ops.addToParameter(j, "element", e, _ele_name(sp))


def _integrator(integ):
    kind = integ[0]
    if kind == "Newmark":
        ops.integrator("Newmark", integ[1], integ[2])
    elif kind == "LadrunoHHT":
        ops.integrator("LadrunoHHT", integ[1])
    elif kind == "LadrunoGeneralizedAlpha":
        ops.integrator("LadrunoGeneralizedAlpha", integ[1], integ[2])
    else:
        raise ValueError(integ)


def _solver(newton, handler="Transformation"):
    ops.constraints(handler)
    ops.numberer("RCM")
    ops.system("BandGeneral")          # the honest-p tangent is unsymmetric
    if newton:
        # corot / hypo: Newton to |dU| 1e-9. Corot's first step (dt = 1e-3) stalls
        # at a 7.8e-10 round-off floor of the increment (measured on a pre-WP
        # build, 2026-11-29); tighter tests also wake corot's unstable mode #1186.
        # The FD step is widened to rel 1e-3 on these lanes (noise ~1e-4 on u).
        ops.test("NormDispIncr", 1.0e-9, 300)
        ops.algorithm("Newton")
    else:
        ops.test("NormDispIncr", 1.0e-12, 10)
        ops.algorithm("Linear")


# ---------------------------------------------------------------------------
# runners: response histories and, if specs, DDM histories
# ---------------------------------------------------------------------------
def _run_consolidation(dim, props, specs, integ, nel, L, q, dts, resp, geom="linear",
                       foreign=False, handler="Transformation"):
    """Instantaneous surcharge q on a drained-top column; dts: the step list.
    resp(nid) -> list of (node, dof). Returns (R [nstep, nresp], S [nstep, nresp, npar])."""
    newton = geom != "linear"
    if dim == 2:
        nid = _col2(props, nel, L, geom, foreign=foreign)
        top = [nid[(i, nel)] for i in range(2)]
        for t in top:
            ops.fix(t, 0, 0, 1)
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        for t in top:
            ops.load(t, 0.0, -q / 2.0, 0.0)
        if foreign:
            ops.load(1003, 0.0, -q / 2.0, 0.0)
            ops.load(1004, 0.0, -q / 2.0, 0.0)
    else:
        nid = _col3(props, nel, L, geom)
        top = [nid[(ix, iy, nel)] for iy in range(2) for ix in range(2)]
        for t in top:
            ops.fix(t, 0, 0, 0, 1)
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        for t in top:
            ops.load(t, 0.0, 0.0, -q / 4.0, 0.0)
    if props.get("rayleigh"):
        ops.rayleigh(*props["rayleigh"])
    if specs:
        _params(specs, nel, foreign)
    _solver(newton, handler)
    _integrator(integ)
    ops.analysis("Transient")
    if specs:
        ops.sensitivityAlgorithm("-computeAtEachStep")
    rlist = resp(nid)
    R, S = [], []
    for k, dt in enumerate(dts):
        assert ops.analyze(1, dt) == 0, f"step {k} failed ({geom}, {integ})"
        R.append([ops.nodeDisp(n, d) for (n, d) in rlist])
        if specs:
            S.append([[ops.sensNodeDisp(n, d, j + 1) for j in range(len(specs))]
                      for (n, d) in rlist])
    ops.wipe()
    return np.array(R), (np.array(S) if specs else None), rlist


def _run_seepage(dim, props, specs, nel, L, dP, nsteps, geom="linear", q=0.0):
    """Static steady seepage: base p = 0, top p = dP ramped over nsteps, body load,
    drained solid free to settle (heterogeneous k2 on the lower half)."""
    newton = geom != "linear"
    if dim == 2:
        nid = _col2(props, nel, L, geom)
        base = [nid[(i, 0)] for i in range(2)]
        top = [nid[(i, nel)] for i in range(2)]
        pdof = 3
    else:
        nid = _col3(props, nel, L, geom)
        base = [nid[(ix, iy, 0)] for iy in range(2) for ix in range(2)]
        top = [nid[(ix, iy, nel)] for iy in range(2) for ix in range(2)]
        pdof = 4
    for t in base:
        if dim == 2:
            ops.fix(t, 0, 0, 1)
        else:
            ops.fix(t, 0, 0, 0, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for t in top:
        ops.sp(t, pdof, dP)
        if q != 0.0:
            if dim == 2:
                ops.load(t, 0.0, -q / 2.0, 0.0)
            else:
                ops.load(t, 0.0, 0.0, -q / 4.0, 0.0)
    if specs:
        _params(specs, nel)
    _solver(newton)
    ops.integrator("LoadControl", 1.0 / nsteps)
    ops.analysis("Static")
    if specs:
        ops.sensitivityAlgorithm("-computeAtEachStep")
    udof = 2 if dim == 2 else 3
    mid = nel // 2
    if dim == 2:
        rlist = [(nid[(0, nel)], udof), (nid[(0, mid)], udof), (nid[(0, mid)], pdof),
                 (nid[(0, mid - 1)], pdof)]
    else:
        rlist = [(nid[(0, 0, nel)], udof), (nid[(0, 0, mid)], udof), (nid[(0, 0, mid)], pdof),
                 (nid[(0, 0, mid - 1)], pdof)]
    R, S = [], []
    for k in range(nsteps):
        assert ops.analyze(1) == 0, f"static step {k} failed ({geom})"
        R.append([ops.nodeDisp(n, d) for (n, d) in rlist])
        if specs:
            S.append([[ops.sensNodeDisp(n, d, j + 1) for j in range(len(specs))]
                      for (n, d) in rlist])
    ops.wipe()
    return np.array(R), (np.array(S) if specs else None), rlist


class FD:
    """Central FD of the whole run, the model rebuilt at theta +- h."""
    def __init__(self, runner, props, spec, R, rel_h=REL_H):
        self.h = rel_h * abs(_base_value(props, spec))
        Rp, _, _ = runner(_perturb(props, spec, +self.h))
        Rm, _, _ = runner(_perturb(props, spec, -self.h))
        self.d = (Rp - Rm) / (2.0 * self.h)
        self.R = R


def _err(ddm, fd):
    """Max |DDM - FD| over the steps, per response column, over that column's max |FD|.
    A column whose FD change (|FD| h) is below 1e-11 of the response's own magnitude
    carries no dependence (e.g. p vs biotAlpha in statics): there both must be at
    that noise floor. Returns (worst error, max |FD|)."""
    out = []
    for c in range(fd.d.shape[1]):
        sc = np.abs(fd.d[:, c]).max()
        mag = max(np.abs(fd.R[:, c]).max(), 1e-300)
        if sc * fd.h < 1e-11 * mag:
            out.append(np.abs(ddm[:, c]).max() * fd.h / mag * 1e6)   # must be ~0 too
        else:
            out.append(np.abs(ddm[:, c] - fd.d[:, c]).max() / sc)
    return max(out), np.abs(fd.d).max()


# ===========================================================================
# 1. Terzaghi (2D Q4, Newmark 0.6 0.6): d/dk vs FD and vs the closed form
# ===========================================================================
TERZ = dict(E=1.0e4, nu=0.2, rho=2.0, Kf=4444.0, poro=0.4, rhoF=1.0,
            k=[1.0e-4, 1.0e-4, 1.0e-4], k2=None, alpha=1.0, Ks=-1.0, body=None)
T_NEL, T_L, T_Q = 10, 10.0, 10.0


def _terz_geom():
    E, nu = TERZ["E"], TERZ["nu"]
    Eoed = E * (1 - nu) / ((1 + nu) * (1 - 2 * nu))
    ooQ = TERZ["poro"] / TERZ["Kf"]
    cv = TERZ["k"][1] / (1.0 / Eoed + ooQ)
    p0 = T_Q / (1.0 + ooQ * Eoed)
    s0 = T_Q * T_L / (Eoed + 1.0 / ooQ)
    sinf = T_Q * T_L / Eoed
    return Eoed, cv, p0, s0, sinf


def _terz_dts(tv_end=0.5, dt=0.05):
    _, cv, *_ = _terz_geom()
    t_end = tv_end * T_L * T_L / cv
    n = int(round((t_end - 1.0e-3) / dt))
    return [1.0e-3] + [dt] * n


def _terz_resp(nid):
    # settlement (top uy) and p along the left edge, interior nodes
    return [(nid[(0, T_NEL)], 2)] + [(nid[(0, j)], 3) for j in range(1, T_NEL)]


def _terz_runner(props, specs=(), integ=("Newmark", 0.6, 0.6), foreign=False):
    return _run_consolidation(2, props, list(specs), integ, T_NEL, T_L, T_Q, _terz_dts(),
                              _terz_resp, foreign=foreign)


@pytest.mark.t1
def test_terzaghi_dk_ddm_matches_fd_and_closed_form():
    R, S, rl = _terz_runner(TERZ, ["perm"])
    ddm = S[:, :, 0]
    assert np.abs(ddm).max() > 0.0, "DDM sensitivity is identically zero (the pre-WP-271 stub)"
    fd = FD(lambda p: _terz_runner(p), TERZ, "perm", R)
    err, sc = _err(ddm, fd)
    print(f"WP271-MEASURE terzaghi dk Newmark(0.6,0.6): DDM vs FD {err:.3e} (|fd| {sc:.3e})")
    assert err <= TOL, f"Terzaghi d(p, s)/dk: DDM vs FD {err:.3e}"

    # closed form (Terzaghi series) at Tv = 0.2 and 0.5: dp/dk = p0 sum(-2 M sin(MZ)
    # exp(-M^2 Tv)) Tv/k ;  ds/dk = (s_inf - s0) sum(2 exp(-M^2 Tv)) Tv/k
    Eoed, cv, p0, s0, sinf = _terz_geom()
    kk = TERZ["k"][1]
    m = np.arange(400)
    M = (2 * m + 1) * np.pi / 2.0
    dts = _terz_dts()
    tcum = np.cumsum(dts)
    # discretization-aware tolerances: the FD of the same deck on a pre-WP build
    # (2026-11-29) is off the series by dp/dk 7.9e-3 / 8.5e-3 / 2.4e-3 and
    # ds/dk 1.1e-3 / 8.6e-4 / 3.0e-4 at Tv = 0.1 / 0.2 / 0.5 (h = H/10, dt 0.05,
    # Newmark 0.6 0.6); gated at ~3-5x
    for tv_chk, tol_p, tol_s in ((0.1, 0.03, 0.005), (0.2, 0.03, 0.005), (0.5, 0.01, 0.002)):
        istep = int(np.argmin(np.abs(tcum * cv / T_L**2 - tv_chk)))
        tv = tcum[istep] * cv / T_L**2
        dp_cf = []
        for j in range(1, T_NEL):
            Z = (T_L - T_L * j / T_NEL) / T_L
            dp_cf.append(p0 * np.sum(-2.0 * M * np.sin(M * Z) * np.exp(-M * M * tv)) * tv / kk)
        dp_cf = np.array(dp_cf)
        ds_cf = (sinf - s0) * np.sum(2.0 * np.exp(-M * M * tv)) * tv / kk
        dp_fe = ddm[istep, 1:]
        ds_fe = -ddm[istep, 0]
        ep = np.abs(dp_fe - dp_cf).max() / np.abs(dp_cf).max()
        es = abs(ds_fe - ds_cf) / abs(ds_cf)
        print(f"WP271-MEASURE terzaghi closed form Tv={tv:.3f}: dp/dk rel {ep:.3e}, ds/dk rel {es:.3e}")
        assert ep <= tol_p, f"Tv={tv:.3f}: dp/dk vs closed form {ep:.3e}"
        assert es <= tol_s, f"Tv={tv:.3f}: ds/dk vs closed form {es:.3e}"


# ===========================================================================
# 2. two parameters in one run + a foreign parameter
# ===========================================================================
@pytest.mark.t1
def test_two_parameters_and_a_foreign_one():
    props = dict(TERZ, alpha=0.9, Ks=2.0e5)
    specs = ["perm", "poro", "foreign"]
    dts = _terz_dts(tv_end=0.2, dt=0.1)

    def run(p, sp=()):
        return _run_consolidation(2, p, list(sp), ("Newmark", 0.6, 0.6), T_NEL, T_L, T_Q,
                                  dts, _terz_resp, foreign=True)

    R, S, rl = run(props, specs)
    for j, sp in enumerate(specs[:2]):
        fd = FD(lambda p: run(p), props, sp, R)
        err, sc = _err(S[:, :, j], fd)
        assert sc > 0.0
        assert err <= TOL, f"two-parameter run, {sp}: DDM vs FD {err:.3e}"
    # the foreign parameter (yPerm of a disconnected element) is exactly zero here
    assert np.abs(S[:, :, 2]).max() == 0.0, "foreign parameter leaks into the column"


@pytest.mark.t1
def test_foreign_parameter_is_live_on_its_own_element():
    """Control for the leg above: the foreign element's own p DOF does respond."""
    props = dict(TERZ)
    dts = _terz_dts(tv_end=0.05, dt=0.1)
    _col2(props, T_NEL, T_L, foreign=True)
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(1003, 0.0, -T_Q / 2.0, 0.0)
    ops.load(1004, 0.0, -T_Q / 2.0, 0.0)
    ops.parameter(1, "element", 1000, "yPerm")
    _solver(False)
    _integrator(("Newmark", 0.6, 0.6))
    ops.analysis("Transient")
    ops.sensitivityAlgorithm("-computeAtEachStep")
    vals = []
    for dt in dts:
        assert ops.analyze(1, dt) == 0
        vals.append(ops.sensNodeDisp(1001, 3, 1))
    ops.wipe()
    assert np.abs(vals).max() > 0.0, "the foreign element's own sensitivity is zero"


# ===========================================================================
# 3. 3D H8 transient: six parameters in one run, four integrators
# ===========================================================================
COL3 = dict(E=1.0e4, nu=0.3, rho=2.0, Kf=2.2e5, poro=0.4, rhoF=1.0,
            k=[1.0e-4, 1.0e-4, 1.0e-4], k2=None, alpha=0.9, Ks=1.0e6, body=None)
C3_NEL, C3_L, C3_Q = 4, 4.0, 10.0
C3_SPECS = ["biotAlpha", "poro", "Kf", "Ks", "zPerm", "E"]


def _c3_resp(nid):
    return ([(nid[(0, 0, C3_NEL)], 3)] + [(nid[(0, 0, iz)], 4) for iz in range(0, C3_NEL)]
            + [(nid[(1, 1, 2)], 3)])


_ALPHA_METHOD_XFAIL = pytest.mark.xfail(
    strict=True,
    reason="#1196: the alpha-method DDM adds -(1-alpha) K dU_n through FE_Element::addK_Force, "
           "which TransformationFE does not override; TransformationFE::setID fills only modID, "
           "so the base myID stays zero and every DOF of an element touching a constrained node "
           "reads dU_n(0). Measured on 4fab36868: HHT 0.9 off by 0.07-0.16, generalized-alpha "
           "(1, 0.8) by 0.15-0.37; exact under constraints Plain and Auto.")


@pytest.mark.t1
@pytest.mark.parametrize("integ,handler", [
    (("Newmark", 0.6, 0.6), "Transformation"),
    (("Newmark", 0.6, 0.3025), "Transformation"),
    (("LadrunoHHT", 0.9), "Plain"),
    (("LadrunoGeneralizedAlpha", 1.0, 0.8), "Plain"),
    (("LadrunoHHT", 0.9), "Auto"),
    (("LadrunoGeneralizedAlpha", 1.0, 0.8), "Auto"),
    pytest.param(("LadrunoHHT", 0.9), "Transformation", marks=_ALPHA_METHOD_XFAIL),
    pytest.param(("LadrunoGeneralizedAlpha", 1.0, 0.8), "Transformation", marks=_ALPHA_METHOD_XFAIL),
], ids=["Newmark-0.6-0.6", "Newmark-0.6-0.3025", "LadrunoHHT-0.9-Plain",
        "LadrunoGeneralizedAlpha-1-0.8-Plain", "LadrunoHHT-0.9-Auto",
        "LadrunoGeneralizedAlpha-1-0.8-Auto", "LadrunoHHT-0.9-Transformation",
        "LadrunoGeneralizedAlpha-1-0.8-Transformation"])
def test_h8_transient_six_parameters(integ, handler):
    """The element is exact under every integrator; the alpha methods' DDM is exact
    only under constraints Plain or Auto until #1196 (an integrator / handler gap).
    Penalty and Lagrange crash in the vanilla sensitivity pass (#1200): not run."""
    dts = [1.0e-3] + [0.05] * 40

    def run(p, sp=()):
        return _run_consolidation(3, p, list(sp), integ, C3_NEL, C3_L, C3_Q, dts, _c3_resp,
                                  handler=handler)

    R, S, rl = run(COL3, C3_SPECS)
    errs = {}
    for j, sp in enumerate(C3_SPECS):
        fd = FD(lambda p: run(p), COL3, sp, R)
        err, sc = _err(S[:, :, j], fd)
        assert sc > 0.0, f"{sp}: the response does not depend on it"
        errs[sp] = err
    print("WP271-MEASURE h8 transient %s %s: %s" % (
        integ, handler, ", ".join(f"{k} {v:.2e}" for k, v in errs.items())))
    bad = {k: v for k, v in errs.items() if v > TOL}
    assert not bad, f"{integ} / {handler}: DDM vs FD above {TOL}: {bad}"


# ===========================================================================
# 4. LoadControl steady seepage (heterogeneous k, body load)
# ===========================================================================
SEEP = dict(E=1.0e4, nu=0.25, rho=2.0, Kf=2.2e5, poro=0.35, rhoF=1.0,
            k=[1.0e-4, 1.0e-4, 1.0e-4], k2=[2.0e-4, 3.0e-4, 4.0e-4],
            alpha=0.85, Ks=1.0e6, body=[0.0, -9.81, 0.0])


@pytest.mark.t1
@pytest.mark.parametrize("dim,specs", [
    (2, ["yPerm@low", "perm@up", "biotAlpha", "poro"]),
    (3, ["zPerm@low", "biotAlpha", "E", "poro"]),
], ids=["2D-Q4", "3D-H8"])
def test_static_steady_seepage(dim, specs):
    props = dict(SEEP)
    if dim == 3:
        props["body"] = [0.0, 0.0, -9.81]
    nel, L, dP, ns = 8, 4.0, 30.0, 4

    def run(p, sp=()):
        return _run_seepage(dim, p, list(sp), nel, L, dP, ns)

    R, S, rl = run(props, specs)
    for j, sp in enumerate(specs):
        fd = FD(lambda p: run(p), props, sp, R)
        if sp == "poro":   # storage only enters the rate terms: zero in statics, both sides
            assert np.abs(fd.d).max() == 0.0 and np.abs(S[:, :, j]).max() == 0.0, (
                f"poro in statics: DDM {np.abs(S[:, :, j]).max():.3e} FD {np.abs(fd.d).max():.3e}")
            continue
        err, sc = _err(S[:, :, j], fd)
        assert sc > 0.0, f"{sp}: the response does not depend on it"
        assert err <= TOL, f"{dim}D steady seepage, {sp}: DDM vs FD {err:.3e}"


# ===========================================================================
# 5. updateParameter == rebuild (the new ids re-derive 1/Qbar from raw inputs)
# ===========================================================================
@pytest.mark.t1
@pytest.mark.parametrize("spec,new", [("perm", 2.5e-4), ("biotAlpha", 0.7), ("poro", 0.3),
                                      ("Kf", 1.0e5), ("Ks", 5.0e5)])
def test_update_parameter_equals_rebuild(spec, new):
    dts = [1.0e-3] + [0.05] * 20
    props = dict(COL3)
    # rebuilt at the new value
    pr = _perturb(props, spec, new - _base_value(props, spec))
    Rr, _, _ = _run_consolidation(3, pr, [], ("Newmark", 0.6, 0.6), C3_NEL, C3_L, C3_Q, dts, _c3_resp)
    # built at the base value, then updateParameter before the analysis
    nid = _col3(props, C3_NEL, C3_L)
    top = [nid[(ix, iy, C3_NEL)] for iy in range(2) for ix in range(2)]
    for t in top:
        ops.fix(t, 0, 0, 0, 1)
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    for t in top:
        ops.load(t, 0.0, 0.0, -C3_Q / 4.0, 0.0)
    _params([spec], C3_NEL)
    ops.updateParameter(1, new)
    _solver(False)
    _integrator(("Newmark", 0.6, 0.6))
    ops.analysis("Transient")
    rl = _c3_resp(nid)
    Ru = []
    for dt in dts:
        assert ops.analyze(1, dt) == 0
        Ru.append([ops.nodeDisp(n, d) for (n, d) in rl])
    ops.wipe()
    Ru = np.array(Ru)
    rel = np.abs(Ru - Rr).max() / np.abs(Rr).max()
    assert rel <= 1e-12, f"updateParameter({spec}) vs rebuild: {rel:.3e}"


# ===========================================================================
# 6. MEASUREMENT: -geom corot | hypo (approximate lanes; the #1180 record)
# ===========================================================================
MEAS = dict(E=1.0e4, nu=0.3, rho=2.0, Kf=2.2e6, poro=0.4, rhoF=1.0,
            k=[1.0e-4, 1.0e-4, 1.0e-4], k2=None, alpha=0.9, Ks=-1.0, body=None)
M_NEL, M_L = 4, 4.0
M_Q = 0.01 * MEAS["E"]          # q/E = 0.01: small (corot's unstable mode #1186)
M_SPECS = ["zPerm", "biotAlpha"]


def _m_resp(nid):
    return [(nid[(0, 0, M_NEL)], 3), (nid[(0, 0, 0)], 4), (nid[(0, 0, 2)], 4)]


@pytest.mark.parametrize("geom", ["linear", "corot", "hypo"])
@pytest.mark.parametrize("integ", [("Newmark", 0.6, 0.6), ("Newmark", 0.6, 0.3025)],
                         ids=["Newmark-0.6-0.6", "Newmark-0.6-0.3025"])
def test_measure_corot_hypo_transient(geom, integ):
    # constant dt: a 1e-3 -> 0.1 jump leaves a large p-acceleration that the
    # velocity-form p-row of -geom linear carries under gamma = beta (the
    # Delta t (1 - gamma / 2 beta) a_n term) and the incremental form does not,
    # which would make the lanes' responses incomparable
    dts = [0.1] * 30

    def run(p, sp=()):
        return _run_consolidation(3, p, list(sp), integ, M_NEL, M_L, M_Q, dts, _m_resp, geom=geom)

    R, S, rl = run(MEAS, M_SPECS)
    out = {}
    rel_h = REL_H if geom == "linear" else 1.0e-3   # see _solver
    for j, sp in enumerate(M_SPECS):
        fd = FD(lambda p: run(p), MEAS, sp, R, rel_h)
        err, sc = _err(S[:, :, j], fd)
        out[sp] = err
        assert np.isfinite(S[:, :, j]).all() and np.abs(S[:, :, j]).max() > 0.0
    print("WP271-MEASURE transient geom=%s %s: %s" % (
        geom, integ, ", ".join(f"{k} DDM-vs-FD {v:.3e}" for k, v in out.items())))
    if geom == "linear":   # the exact lane, under either (gamma, beta)
        assert max(out.values()) <= TOL, out
    elif geom == "corot":
        # WP-275: the element supplies the incremental p-row's committed-state
        # history (pre-WP 0.08-0.13 here, through the integrators' velocity-
        # form term); measured 2.4e-7 / 1.2e-6. This oedometer has R ~ I, so
        # the trial-frame approximation of that history is not exercised.
        assert max(out.values()) <= 1.0e-5, out
    else:
        # hypo: what is left is WP-266's dominant-term tangent (6.5e-3 / 5.8e-3
        # measured on the WP-275 build; pre-WP 0.08-0.13): a regression guard
        assert max(out.values()) <= 2.0e-2, out


@pytest.mark.parametrize("integ", [("LadrunoHHT", 0.9), ("LadrunoGeneralizedAlpha", 1.0, 0.8)],
                         ids=["LadrunoHHT-0.9", "LadrunoGeneralizedAlpha-1-0.8"])
def test_corot_alpha_method_ddm_history(integ):
    """WP-275: under the alpha methods the incremental p-row's committed-state
    history is the integrator's -(1-alpha)*K*dU_n (K carrying the guard's
    rate block, addK_Force) plus the element's -(1/dt)[Q^T dU_n + S dp_n]:
    -alpha/dt in total, exact. Plain handler: #1196 rules out Transformation."""
    dts = [0.1] * 30

    def run(p, sp=()):
        return _run_consolidation(3, p, list(sp), integ, M_NEL, M_L, M_Q, dts, _m_resp,
                                  geom="corot", handler="Plain")

    R, S, rl = run(MEAS, M_SPECS)
    out = {}
    for j, sp in enumerate(M_SPECS):
        fd = FD(lambda p: run(p), MEAS, sp, R, 1.0e-3)
        err, sc = _err(S[:, :, j], fd)
        out[sp] = err
        assert np.isfinite(S[:, :, j]).all() and np.abs(S[:, :, j]).max() > 0.0
    print("WP271-MEASURE transient geom=corot %s Plain: %s" % (
        integ, ", ".join(f"{k} DDM-vs-FD {v:.3e}" for k, v in out.items())))
    assert max(out.values()) <= 1.0e-5, out


@pytest.mark.parametrize("geom", ["linear", "corot", "hypo"])
def test_measure_corot_hypo_static(geom):
    props = dict(MEAS, k2=[2.0e-4, 2.0e-4, 3.0e-4], body=[0.0, 0.0, -9.81])
    specs = ["zPerm@low", "biotAlpha"]

    def run(p, sp=()):
        return _run_seepage(3, p, list(sp), M_NEL, M_L, 20.0, 4, geom=geom, q=M_Q)

    R, S, rl = run(props, specs)
    out = {}
    rel_h = REL_H if geom == "linear" else 1.0e-3
    for j, sp in enumerate(specs):
        fd = FD(lambda p: run(p), props, sp, R, rel_h)
        err, sc = _err(S[:, :, j], fd)
        out[sp] = err
        assert np.isfinite(S[:, :, j]).all() and np.abs(S[:, :, j]).max() > 0.0
    print("WP271-MEASURE static geom=%s: %s" % (
        geom, ", ".join(f"{k} DDM-vs-FD {v:.3e}" for k, v in out.items())))
    if geom == "linear":
        assert max(out.values()) <= TOL, out


# ===========================================================================
# 7. review folds (WP-271 out-of-family review of 7387512d4)
# ===========================================================================
@pytest.mark.t1
def test_one_parameter_two_ids_on_one_element():
    """m2: `parameter 1 element e yPerm` + `addToParameter 1 element e xPerm`:
    Parameter::activate calls activateParameter twice on the same element; the
    element must keep BOTH ids (a mask), not the last one (xPerm alone has no
    effect on this laterally-confined column: last-wins would read ~0)."""
    dts = _terz_dts(tv_end=0.2, dt=0.1)

    def run(p, sp=()):
        return _run_consolidation(2, p, list(sp), ("Newmark", 0.6, 0.6), T_NEL, T_L, T_Q,
                                  dts, _terz_resp)

    R, S, _ = run(TERZ, ["yPerm+xPerm"])
    fd = FD(lambda p: run(p), TERZ, "yPerm+xPerm", R)
    err, sc = _err(S[:, :, 0], fd)
    assert sc > 0.0
    assert err <= TOL, f"one Parameter, two ids: DDM vs FD {err:.3e}"


# M1: the element's DEFAULT -stab auto and a stiffness-proportional Rayleigh term
STAB_CASES = {
    "stab-auto": dict(stab=[]),                       # the element default
    "rayleigh-betaK": dict(rayleigh=(0.0, 0.01, 0.0, 0.0)),
    "rayleigh-betaK0": dict(rayleigh=(0.0, 0.0, 0.01, 0.0)),
    "rayleigh-alphaM": dict(rayleigh=(0.05, 0.0, 0.0, 0.0)),
}


def _stab_run(case, p, sp=()):
    q = dict(p, **STAB_CASES[case])
    return _run_consolidation(3, q, list(sp), ("Newmark", 0.6, 0.3025), C3_NEL, C3_L, C3_Q,
                              [0.05] * 30, _c3_resp)


@pytest.mark.t1
@pytest.mark.parametrize("case", list(STAB_CASES))
def test_element_parameters_exact_under_default_stab_and_rayleigh(case):
    """Element parameters: alpha_stab and C_Ray do not depend on them, so the DDM
    stays exact with the default -stab auto and with any Rayleigh term."""
    specs = ["zPerm", "biotAlpha", "poro"]
    R, S, _ = _stab_run(case, COL3, specs)
    for j, sp in enumerate(specs):
        fd = FD(lambda p: _stab_run(case, p), COL3, sp, R)
        err, sc = _err(S[:, :, j], fd)
        assert sc > 0.0
        assert err <= TOL, f"{case}, {sp}: DDM vs FD {err:.3e}"


@pytest.mark.t1
def test_material_parameter_exact_with_mass_proportional_rayleigh():
    """E under alphaM-only Rayleigh and -stab off: C_Ray = alphaM M does not depend
    on E (ElasticIsotropic has no rho sensitivity either), so this is exact."""
    R, S, _ = _stab_run("rayleigh-alphaM", COL3, ["E"])
    fd = FD(lambda p: _stab_run("rayleigh-alphaM", p), COL3, "E", R)
    err, sc = _err(S[:, :, 0], fd)
    assert sc > 0.0 and err <= TOL, f"E, alphaM Rayleigh: DDM vs FD {err:.3e}"


_NO_TANGENT_SENS = pytest.mark.xfail(
    strict=True,
    reason="M1: ElasticIsotropicThreeDimensional implements getStressSensitivity only (no "
           "getTangentSensitivity / getInitialTangentSensitivity), so d(alpha_stab)/dE and "
           "betaK dK/dE cannot be carried; LadrunoUP warns once (quirk WP-271-up-ddm-lanes). "
           "Review measurement: 0.57 (stab auto), 0.24 (betaK 0.01)")


@pytest.mark.t1
@pytest.mark.parametrize("case", [
    pytest.param("stab-auto", marks=_NO_TANGENT_SENS),
    pytest.param("rayleigh-betaK", marks=_NO_TANGENT_SENS),
])
def test_material_parameter_under_stab_auto_and_betaK(case):
    R, S, _ = _stab_run(case, COL3, ["E"])
    fd = FD(lambda p: _stab_run(case, p), COL3, "E", R)
    err, sc = _err(S[:, :, 0], fd)
    print(f"WP271-MEASURE material E under {case}: DDM vs FD {err:.3e}")
    assert sc > 0.0 and err <= TOL, f"E under {case}: DDM vs FD {err:.3e}"


def _run_child(code):
    """Run a deck in a child interpreter bound to this worktree's engine (C-level
    stderr and the once-per-process notices are then observable)."""
    import subprocess
    import sys
    pre = ("import sys; sys.path.insert(0, %r)\n"
           "from _engine import bind_worktree_engine\n"
           "ops = bind_worktree_engine(%r)\n" % (str(Path(__file__).resolve().parent), _DIST))
    import os
    env = dict(os.environ, PYTHONPATH=os.pathsep.join(p for p in sys.path if p))
    flags = ["-S"] if sys.flags.no_site else []
    r = subprocess.run([sys.executable, *flags, "-c", pre + code], capture_output=True,
                       text=True, timeout=600, check=False, env=env)
    return r.returncode, r.stdout + r.stderr


_CHILD_DECK = """
src = open(%r, encoding="utf-8").read()
ns = {"__name__": "child", "__file__": %r}
exec(compile(src, "child", "exec"), ns)
props = dict(ns["COL3"], **%r)
for _ in range(2):   # two models: the notice must not repeat across ops.wipe()
    ns["_run_consolidation"](3, props, ["E"], ("Newmark", 0.6, 0.3025), 2, 2.0, 10.0,
                             [0.05] * 3, lambda nid: [(nid[(0, 0, 2)], 3)])
print("CHILD-DONE")
"""


@pytest.mark.t1
@pytest.mark.parametrize("case,warns", [("stab-auto", True), ("rayleigh-betaK", True),
                                         ("rayleigh-alphaM", False)])
def test_material_parameter_warning_printed_once(case, warns):
    """M1 + m7: the not-carried material-parameter case warns, ONCE per process (two
    models, 2 elements each, 3 sensitivity passes each); the exact case does not."""
    here = str(Path(__file__).resolve())
    rc, out = _run_child(_CHILD_DECK % (here, here, STAB_CASES[case]))
    assert rc == 0 and "CHILD-DONE" in out, out[-3000:]
    n = out.count("DDM of a skeleton-material parameter is NOT exact")
    assert n == (1 if warns else 0), f"{case}: the warning printed {n} times\n{out[-3000:]}"


@pytest.mark.t1
@pytest.mark.parametrize("geom,extra", [("linear", ()), ("corot", ()), ("hypo", ()),
                                        ("corot", ("-corotTangent", "consistent"))],
                         ids=["linear", "corot", "hypo", "corot_consistent"])
def test_update_parameter_mid_run_unchanged_value_is_a_no_op(geom, extra):
    """m5 / m6: updateParameter in the middle of a run with the SAME value rebuilds
    Q/H/S (corot: R-bar Q from the live frame; hypo: the per-evaluation caches) and
    must leave the run unchanged; a value outside 0 < n <= alpha <= 1 is refused
    and leaves it unchanged too.

    corot_consistent (merge of WP-269 into WP-271): under -corotTangent consistent the
    rebuilt coupling must be WP-269's exact G(Q), as update() builds it, not plain R-bar Q.
    On this near-oedometric column R is close to I, so the leg is a no-op regression
    check more than a sharp discriminator of that branch."""
    props = dict(MEAS)
    dts = [0.1] * 12

    def build():
        nid = _col3(props, M_NEL, M_L, geom, extra)
        top = [nid[(ix, iy, M_NEL)] for iy in range(2) for ix in range(2)]
        for t in top:
            ops.fix(t, 0, 0, 0, 1)
        ops.timeSeries("Constant", 1)
        ops.pattern("Plain", 1, 1)
        for t in top:
            ops.load(t, 0.0, 0.0, -M_Q / 4.0, 0.0)
        _params(["biotAlpha", "poro"], M_NEL)
        _solver(geom != "linear")
        _integrator(("Newmark", 0.6, 0.6))
        ops.analysis("Transient")
        return _m_resp(nid)

    def run(mid):
        rl = build()
        R = []
        for k, dt in enumerate(dts):
            if k == 6 and mid:
                ops.updateParameter(1, props["alpha"])      # same value
                ops.updateParameter(2, props["poro"])
                try:
                    ops.updateParameter(2, 0.95)            # n > alpha: refused
                except Exception:
                    pass
            assert ops.analyze(1, dt) == 0
            R.append([ops.nodeDisp(n, d) for (n, d) in rl])
        ops.wipe()
        return np.array(R)

    R0, R1 = run(False), run(True)
    rel = np.abs(R1 - R0).max() / np.abs(R0).max()
    assert rel <= 1e-12, f"{geom}: mid-run updateParameter changed the run by {rel:.3e}"


_PERM_CHILD = """
import numpy as np
src = open(%r, encoding="utf-8").read()
ns = {"__name__": "child", "__file__": %r}
exec(compile(src, "child", "exec"), ns)
ops = ns["ops"]


def run(k, update):
    props = dict(ns["COL3"], k=k)
    nid = ns["_col3"](props, 2, 2.0)
    top = [nid[(ix, iy, 2)] for iy in range(2) for ix in range(2)]
    for t in top:
        ops.fix(t, 0, 0, 0, 1)
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    for t in top:
        ops.load(t, 0.0, 0.0, -2.5, 0.0)
    if update:
        print("PARAM-CMD-RC", ops.parameter(1, "element", 1, "perm"))
        ops.updateParameter(1, 5.0e-4)
    ns["_solver"](False)
    ns["_integrator"](("Newmark", 0.6, 0.6))
    ops.analysis("Transient")
    out = []
    for _ in range(5):
        assert ops.analyze(1, 0.05) == 0
        out.append(ops.nodeDisp(nid[(0, 0, 0)], 4))
    ops.wipe()
    return np.array(out)


aniso, iso = [1.0e-4, 2.0e-4, 3.0e-4], [1.0e-4, 1.0e-4, 1.0e-4]
da = np.abs(run(aniso, True) - run(aniso, False)).max()
di = np.abs(run(iso, True) - run(iso, False)).max()
print("ANISO-CHANGE %%.3e" %% da)
print("ISO-CHANGE %%.3e" %% di)
print("CHILD-DONE")
"""


@pytest.mark.t1
def test_perm_refused_on_anisotropic_k():
    """m3: `perm` sets every k-bar_i to one value; on an anisotropic -perm the element
    REFUSES it: it prints a named error and registers nothing, so updateParameter
    and the DDM never reach it (the run is unchanged). The `parameter` COMMAND still
    returns success: OPS_Parameter ignores Parameter::addComponent's -1
    (OpenSeesParameterCommands.cpp, vanilla too; issue #1204), so the refusal cannot
    fail the command from the element. Control: an isotropic -perm registers."""
    here = str(Path(__file__).resolve())
    rc, out = _run_child(_PERM_CHILD % (here, here))
    assert rc == 0 and "CHILD-DONE" in out, out[-3000:]
    assert "'perm' sets every" in out and "needs an isotropic -perm" in out, out[-3000:]
    vals = {ln.split()[0]: float(ln.split()[1]) for ln in out.splitlines()
            if ln.startswith(("ANISO-CHANGE ", "ISO-CHANGE "))}
    da, di = vals["ANISO-CHANGE"], vals["ISO-CHANGE"]
    assert da == 0.0, f"perm reached an anisotropic element: the run changed by {da:.3e}"
    assert di > 0.0, "control: perm on an isotropic element did not register"


@pytest.mark.t1
def test_get_param_value_of_permeabilities():
    """m4: xPerm / yPerm / zPerm set the Parameter's value (getParamValue)."""
    props = dict(COL3, k=[1.0e-4, 2.0e-4, 3.0e-4])
    _col3(props, 2, 2.0)
    for j, nm in enumerate(("xPerm", "yPerm", "zPerm"), start=1):
        ops.parameter(j, "element", 1, nm)
    vals = [ops.getParamValue(j) for j in (1, 2, 3)]
    ops.wipe()
    assert np.allclose(vals, [1.0e-4, 2.0e-4, 3.0e-4], rtol=0, atol=0), vals


# m6: commitSensitivity through a history material (MultiYieldSurfaceClay)
def _run_clay(ele, G, c, par):
    """Q4 2 x 3, drained (every p fixed), MultiYieldSurfaceClay PlaneStrain,
    load - unload - reload in 30 static steps. ele: 'UP' (LadrunoUP) or 'quad'
    (the vanilla control)."""
    ops.wipe()
    ndf = 3 if ele == "UP" else 2
    ops.model("basic", "-ndm", 2, "-ndf", ndf)
    nid, t = {}, 1
    for j in range(4):
        for i in range(3):
            ops.node(t, float(i), float(j))
            nid[(i, j)] = t
            t += 1
    ops.nDMaterial("MultiYieldSurfaceClay", 1, 2, 2.0, G, 2.0e4, c, 0.1)
    eles, e = [], 1
    for j in range(3):
        for i in range(2):
            con = [nid[(i, j)], nid[(i + 1, j)], nid[(i + 1, j + 1)], nid[(i, j + 1)]]
            if ele == "UP":
                ops.element("LadrunoUP", e, *con, 1, "-Kf", 2.2e5, "-poro", 0.4, "-rhoF", 1.0,
                            "-perm", 1.0e-4, 1.0e-4, "-stab", "off")
            else:
                ops.element("quad", e, *con, 1.0, "PlaneStrain", 1)
            eles.append(e)
            e += 1
    for (i, j), n in nid.items():
        if ele == "UP":
            ops.fix(n, 1 if j == 0 else 0, 1 if j == 0 else 0, 1)   # drained: p = 0
        elif j == 0:
            ops.fix(n, 1, 1)
    ops.timeSeries("Path", 1, "-time", 0, 1, 2, 3, "-values", 0, 1, -0.5, 0.8)
    ops.pattern("Plain", 1, 1)
    for i in range(3):
        if ele == "UP":
            ops.load(nid[(i, 3)], 1.0, -0.3, 0.0)
        else:
            ops.load(nid[(i, 3)], 1.0, -0.3)
    if par:
        for j, nm in enumerate(("G", "cohesion"), start=1):
            ops.parameter(j, "element", eles[0], nm)
            for ee in eles[1:]:
                ops.addToParameter(j, "element", ee, nm)
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("BandGeneral")
    ops.test("NormDispIncr", 1.0e-11, 100)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.1)
    ops.analysis("Static")
    if par:
        ops.sensitivityAlgorithm("-computeAtEachStep")
    nodes = sorted(nid.values())
    R, S = [], []
    for k in range(30):
        assert ops.analyze(1) == 0, f"clay {ele} step {k}"
        R.append([ops.nodeDisp(n, d) for n in nodes for d in (1, 2)])
        if par:
            S.append([[ops.sensNodeDisp(n, d, j) for j in (1, 2)] for n in nodes for d in (1, 2)])
    ops.wipe()
    return np.array(R), (np.array(S) if par else None)


@pytest.mark.t1
def test_history_material_commit_sensitivity():
    """m6: the element forwards dε = B dU/dθ to a path-dependent material's
    commitSensitivity (MultiYieldSurfaceClay, drained, load - unload - reload).
    The material's own DDM is not exact to round-off: measured 2.4e-4 (G) and
    1.6e-4 (cohesion) on the MSVC build of 4fab36868, gated at 1e-3. There is no
    vanilla control: FourNodeQuad ('quad') has no sensitivity methods at all
    (its sensNodeDisp is 0, the WP-262 silent zero)."""
    G0, c0 = 1.0e4, 3.0
    R, S = _run_clay("UP", G0, c0, True)
    errs = []
    for j, base in enumerate((G0, c0)):
        h = 1.0e-5 * base
        a = [G0, c0]
        a[j] += h
        Rp, _ = _run_clay("UP", a[0], a[1], False)
        a[j] -= 2.0 * h
        Rm, _ = _run_clay("UP", a[0], a[1], False)
        fd = (Rp - Rm) / (2.0 * h)
        assert np.abs(fd).max() > 0.0
        errs.append(np.abs(S[:, :, j] - fd).max() / np.abs(fd).max())
    print(f"WP271-MEASURE MYSClay UP: G {errs[0]:.2e} cohesion {errs[1]:.2e}")
    assert max(errs) <= 1e-3, errs
