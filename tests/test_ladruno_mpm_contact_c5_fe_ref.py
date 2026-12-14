"""WP-232m R row: the FE contact reference for C5 (Hertz in plane strain). No `mpm` command.

C5's geometry, materials and load (tests/mpm_contact_cases.txt, c5_hertz_a16, whose half model
this is the full equivalent of): a cylinder of radius R = 1 on an elastic half-space x in
[-2R, 2R], y in [0, 2R]; both bodies E = 1e7, nu = 0.3, plane strain; the load is the cylinder's
weight, P = 1.72615e5 N/m, the Hertz load of a/R = 0.2 (mpm_contact_reference.c5_target). Quad
plane-strain elements (tri31 fan at the cylinder's centre) and the fork's 2D NTS contact
(`contactSurface` / `contact ... -outward`), adapting tests/test_adr85_contact2d_t4_hertz.py:

- R1 role swap: the half-space's top row is the SLAVE set, the cylinder's lower arc the MASTER,
  so the pressure tributary is the uniform slave spacing dx.
- R2 stagger: the cylinder's arc nodes sit at x = +-(k + 1/2) dx, the half-space's at x = i dx;
  no slave projects onto a master vertex. Identical materials (Dundurs beta = 0) give both
  surfaces the same ux, so the stagger survives the deformation.
- R3: the load is applied in many increments, each adding a penetration far below a facet length.
- The cylinder is deformable and FREE (no `sp` drive: the LadrunoContact handler does not enforce
  a non-homogeneous sp), loaded by its weight lumped to the nodes (element area / node count,
  scaled to P exactly) as the MPM deck loads it by gravity. It starts 1e-5 dx below contact so
  that the first iteration has a support; its two axis nodes (centre and top) carry ux = 0 by
  symmetry, which also removes the rigid rotation frictionless contact on a circle leaves free.
- R4 mask: a pair counts when ladrunoContactForce > 0 and the slave lies on or below the deformed
  master polyline (the stale-force defect of T4 is fixed; the mask is a second line of defence).

Output: the pressure p_i = ladrunoContactForce_i / w_i, fitted with C5's own semi-ellipse fit
(mpm_contact_reference.fit_semi_ellipse) for a and p0, and compared with Johnson, Contact
Mechanics (1985) §4.3, eqs 4.43 and 4.45 (mpm_contact_reference.hertz_2d), at the applied P (in
equilibrium the contact carries all of it; checked against the summed contact force).

Measured (installed build 79e0623, this box, 50 load steps; 200 steps agree to 7 digits):

| nb = a/dx | elements | a_fit/a_H | p0_fit/p0_H | pi a p0 / (2P) | sum f / P - 1 |
|---|---|---|---|---|---|
| 8  | 4883  | 1.00035 | 1.01230 | 1.0127 | 1.2e-3 |
| 16 | 14173 | 0.99775 | 1.00884 | 1.0066 | 1.2e-3 |
| 32 | 43099 | 0.99185 | 1.00992 | 1.0017 | 1.2e-3 |

Mesh convergence: the fitted ellipse's own load, pi a p0 / 2, closes on the applied P (1.3 %, 0.7 %,
0.2 %); a and p0 stay within a 0.9 % and 0.35 % spread. The FE reference is a/a_H = 0.992,
p0/p0_H = 1.010 at nb = 32, the offset C5 reports beside Hertz. Its sign fits a finite body
(2R deep, fixed base) being stiffer than Hertz's half-space; that cause is not isolated here.

Wall time (pytest --durations, this box): test_c5_fe_reference_nb8 17 s, runs by default;
test_c5_fe_reference_converges (nb = 16 and 32) 175 s, `slow` tier (conftest, --runslow).
"""
from __future__ import annotations

import math
import os
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import mpm_contact_reference as C

pytestmark = pytest.mark.zone_a

R = 1.0
E = 1.0e7
NU = 0.3
W2 = 2.0          # half-width of the half-space
H = 2.0           # depth of the half-space
KFAC = 1.0e4      # kn = KFAC * E * dx (T4's plateau: a moves < 0.1 % for KFAC >= 1e3)
RATIO = 1.15      # mesh grading outside the fine zone
FINE = 2.5        # the uniform fine zone spans +-FINE*a
P_C5 = C.c5_target(0.2, R, E, NU, 10.0)["P"]
NSTEP = 50


def _ops():
    try:
        from _testbed import ops
    except ImportError as exc:  # pragma: no cover - environment
        pytest.skip(f"opensees module not importable: {exc}")
    for cmd in ("contactSurface", "contact", "ladrunoContactForce"):
        if not hasattr(ops, cmd):
            pytest.skip(f"this opensees build has no `{cmd}`")
    return ops


def _graded(x_fine, n_fine, x_far, ratio):
    """[0, x_fine] uniform in n_fine cells, then geometric growth out to x_far."""
    h = x_fine / n_fine
    xs = [i * h for i in range(n_fine + 1)]
    x, hh = x_fine, h
    while x < x_far - 1e-12:
        hh *= ratio
        x = min(x + hh, x_far)
        xs.append(x)
    return xs


def run(ops, a_hint, nb, P_load, nstep=NSTEP, tol=1.0e-8, iters=100, delta0_fac=1e-5):
    """One solve; `a_hint` sizes the fine zone, nb = elements per a."""
    dx = a_hint / nb
    n_fine = max(round(FINE * a_hint / dx), 4)
    x_fine = n_fine * dx
    delta0 = delta0_fac * dx
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.nDMaterial("ElasticIsotropic", 1, E, NU)
    # ---- the half-space, a node at x = 0, fine at the top
    xh = _graded(x_fine, n_fine, W2, RATIO)
    xs = [-v for v in reversed(xh[1:])] + xh
    yh = _graded(x_fine, n_fine, H, RATIO)
    ys = [H - v for v in reversed(yh)]
    nx, ny = len(xs) - 1, len(ys) - 1
    nid, tag = {}, 1
    for j in range(ny + 1):
        for i in range(nx + 1):
            ops.node(tag, xs[i], ys[j])
            nid[(i, j)] = tag
            tag += 1
    base = [nid[(i, 0)] for i in range(nx + 1)]
    for t in base:
        ops.fix(t, 1, 1)                              # bottom: fixed
    for j in range(1, ny + 1):
        for i in (0, nx):
            ops.fix(nid[(i, j)], 1, 0)                # sides: rollers
    eid = 1
    for j in range(ny):
        for i in range(nx):
            ops.element("quad", eid, nid[(i, j)], nid[(i + 1, j)], nid[(i + 1, j + 1)],
                        nid[(i, j + 1)], 1.0, "PlaneStrain", 1)
            eid += 1
    # ---- the cylinder: polar quads, a tri31 fan at the centre, the full disc
    th = [math.asin((k + 0.5) * dx / R) for k in range(n_fine)]     # R2 stagger
    hh, s = dx, R * th[-1]
    while s < math.pi * R - 1e-12:
        hh *= RATIO
        s = min(s + hh, math.pi * R)
        th.append(s / R)
    th[-1] = math.pi                                  # the top node, on the axis
    angs = [-v for v in reversed(th[:-1])] + th       # periodic: -pi is +pi
    na = len(angs)
    yc = H + R * math.cos(th[0]) - delta0             # the lowest chord delta0 below the top row
    rr = [R - d for d in _graded(x_fine, n_fine, R, RATIO) if R - d > 0.04 * R]
    nr = len(rr)
    cyl, xy, ctag = {}, {}, 500001
    for k, r in enumerate(rr):
        for m, a in enumerate(angs):
            phi = -0.5 * math.pi + a
            px, py = (0.0 if m == na - 1 else r * math.cos(phi)), yc + r * math.sin(phi)
            ops.node(ctag, px, py)
            cyl[(k, m)] = ctag
            xy[ctag] = (px, py)
            ctag += 1
    centre = ctag
    ops.node(centre, 0.0, yc)
    xy[centre] = (0.0, yc)
    ctag += 1
    cells = []
    for k in range(nr - 1):
        for m in range(na):
            q = [cyl[(k, m)], cyl[(k, (m + 1) % na)], cyl[(k + 1, (m + 1) % na)], cyl[(k + 1, m)]]
            ops.element("quad", eid, *q, 1.0, "PlaneStrain", 1)
            cells.append(q)
            eid += 1
    for m in range(na):
        q = [cyl[(nr - 1, m)], cyl[(nr - 1, (m + 1) % na)], centre]
        ops.element("tri31", eid, *q, 1.0, "PlaneStrain", 1)
        cells.append(q)
        eid += 1
    weights, area = {}, 0.0
    for q in cells:
        A = 0.0
        for i in range(len(q)):
            x1, y1 = xy[q[i]]
            x2, y2 = xy[q[(i + 1) % len(q)]]
            A += x1 * y2 - x2 * y1
        A = abs(0.5 * A)
        area += A
        for t in q:
            weights[t] = weights.get(t, 0.0) + A / len(q)
    ops.fix(centre, 1, 0)                             # the axis nodes: ux = 0 by symmetry
    ops.fix(cyl[(0, na - 1)], 1, 0)
    # ---- contact (R1): master = the cylinder's arc near the bottom, slave = the top row
    lim_m = (FINE + 1.0) * a_hint
    marc = [cyl[(0, m)] for m in range(na)
            if abs(angs[m]) < 0.5 * math.pi and abs(R * math.sin(angs[m])) <= lim_m]
    chain = []
    for i in range(len(marc) - 1):
        chain += [marc[i], marc[i + 1]]
    ops.contactSurface(10, "-master", 2, *chain)
    slaves, sx, sw = [], {}, {}
    for i in range(1, nx):
        if abs(xs[i]) > FINE * a_hint:
            continue
        t = nid[(i, ny)]
        slaves.append(t)
        sx[t] = xs[i]
        sw[t] = 0.5 * (xs[i + 1] - xs[i - 1])
    ops.contactSurface(20, "-slave", *slaves)
    stag = min(min(abs(sx[t] - xy[m][0]) for m in marc) for t in slaves)
    assert stag > 0.25 * dx, f"R2 violated: a slave lies {stag:.3e} from a master vertex"
    kn = KFAC * E * dx
    # the cylinder's material is above its lower arc: the master's outward normal points down
    ops.contact(1, 10, 20, kn, 0.0, 0.0, "-outward", 0.0, -1.0)
    # ---- the load: the weight, lumped, scaled to P exactly
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for t, wgt in weights.items():
        ops.load(t, 0.0, -P_load * wgt / area)
    ops.constraints("LadrunoContact")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormUnbalance", tol * P_load, iters, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0 / nstep)
    ops.analysis("Static")
    rc = 0
    for _ in range(nstep):
        rc = ops.analyze(1)
        if rc != 0:
            break
    ops.reactions()
    Rbase = sum(ops.nodeReaction(t, 2) for t in base)
    # R4: the geometric mask against the deformed master polyline
    mx = np.array([ops.nodeCoord(t, 1) + ops.nodeDisp(t, 1) for t in marc])
    my = np.array([ops.nodeCoord(t, 2) + ops.nodeDisp(t, 2) for t in marc])
    o = np.argsort(mx)
    mx, my = mx[o], my[o]
    act = []
    for t in slaves:
        xq = sx[t] + ops.nodeDisp(t, 1)
        pen = H + ops.nodeDisp(t, 2) - float(np.interp(xq, mx, my))
        fq = ops.ladrunoContactForce(t)
        if fq > 0.0 and pen > -1e-9 * R:
            act.append((sx[t], fq, sw[t]))
    act.sort()
    out = {"rc": rc, "P": P_load, "Rbase": Rbase, "Fc": sum(f for _, f, _ in act), "dx": dx,
           "act": act, "nelem": eid - 1}
    if not act:
        return out
    x = np.array([v[0] for v in act])
    p = np.array([v[1] / v[2] for v in act])
    w = np.array([v[2] for v in act])
    aH, p0H, _ = C.hertz_2d(P_load, R, E, NU, E, NU)
    a_fit, p0_fit, _rms = C.fit_semi_ellipse(x, p, w)
    out.update(aH=aH, p0H=p0H, a_fit=a_fit, p0_fit=p0_fit, ra=a_fit / aH, rp=p0_fit / p0H,
               ra_node=float(np.max(np.abs(x))) / aH, rp_max=float(np.max(p)) / p0H,
               eq=abs(out["Fc"] - Rbase) / Rbase, base=abs(Rbase - P_load) / P_load,
               prod=0.5 * math.pi * a_fit * p0_fit / P_load,
               nspan=2.0 * aH / dx)
    return out


_RUNS: dict = {}


def result(nb):
    if nb not in _RUNS:
        _RUNS[nb] = run(_ops(), 0.2 * R, nb, P_C5)
    return _RUNS[nb]


def _check(tag, r, band):
    assert r["rc"] == 0, f"{tag}: the FE Hertz deck did not converge"
    assert r["act"], f"{tag}: the interface transmitted nothing"
    assert r["base"] < 1e-8, f"{tag}: base reaction {r['Rbase']!r} != P {r['P']!r}"
    # the contact forces are normal to the arc, the base reaction vertical: they differ by the
    # pressure-weighted 1 - cos(theta), O(a^2/(8R^2)) = 5e-3 here (T4's EQ_TOL argument)
    assert r["eq"] < 1e-2, f"{tag}: summed contact force vs P, rel {r['eq']:.2e}"
    assert r["nspan"] >= 16.0
    assert abs(r["ra"] - 1.0) < band, f"{tag}: a_fit/a_H = {r['ra']:.5f}"
    assert abs(r["rp"] - 1.0) < band, f"{tag}: p0_fit/p0_H = {r['rp']:.5f}"


def test_c5_fe_reference_nb8():
    """The FE reference at nb = a/dx = 8 (MPM's coarse C5 resolution) lies within 0.03 of Hertz."""
    _check("nb=8", result(8), 0.03)


@pytest.mark.slow
def test_c5_fe_reference_converges():
    """nb = 16 and 32: within 0.02 of Hertz; the fitted ellipse's load closes on P as the mesh
    refines, and a, p0 settle (spread < 0.01 over nb = 8, 16, 32)."""
    rs = [result(8), result(16), result(32)]
    _check("nb=16", rs[1], 0.02)
    _check("nb=32", rs[2], 0.02)
    gap = [abs(r["prod"] - 1.0) for r in rs]
    assert gap[2] < gap[1] < gap[0], f"pi a p0 / 2P - 1 does not close: {gap}"
    assert gap[2] < 5e-3
    for key in ("ra", "rp"):
        vals = [r[key] for r in rs]
        assert max(vals) - min(vals) < 0.01, f"{key} spread over nb = 8, 16, 32: {vals}"


if __name__ == "__main__":
    import time
    for nb in [int(v) for v in sys.argv[1:]] or [8]:
        t0 = time.time()
        r = run(_ops(), 0.2 * R, nb, P_C5)
        print(nb, {k: r[k] for k in ("rc", "nelem", "ra", "rp", "prod", "ra_node", "rp_max", "eq", "base")},
              f"{time.time() - t0:.1f}s", flush=True)
