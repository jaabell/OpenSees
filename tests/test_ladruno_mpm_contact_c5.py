"""WP-232m gate C5: Hertz in plane strain, a deformable cylinder on an elastic half-space, mode F.

The decks are tests/mpm_contact_cases.txt `c5_hertz_a8` (h = a/8), `c5_hertz_a16` (h = a/16, the
gated resolution) and `c5_hertz_a16_bonded` (the control, reported only): a half model, the
cylinder R = 1 (explicit `rings` particles, body 1) on a 2R x 2R half-space (body 2, geostatic
initial stress), both E = 1e7, nu = 0.3, fix ymin xy / xmin x / xmax x, gravity ramped over
0.25 s, local damping 0.8, run to 0.75 s. The cylinder's density makes its weight the Hertz load
of a/R = 0.2 (mpm_contact_reference.c5_target): P = 1.72615e5 N/m on the full cylinder.

Measured from the LAST step's pair-node dump (interface section 7) with
mpm_contact_reference.c5_measure: p(x) = sum of dp_n / (dt w) per column (w = h, h/2 on the
symmetry column), P = 2 sum p w (half model), the semi-ellipse fit for a and p0, Hertz (Johnson
section 4.3) at the measured P. The pre-registered gate is at a/16 (case file): |P/P_target - 1|
<= 0.02, |a/a_H - 1| <= 0.10, |p0/p0_H - 1| <= 0.10, and a/16's a and p0 errors below a/8's
(convergence). a/8 is REPORTED ONLY: no band is asserted on it. The FE reference
(test_ladruno_mpm_contact_c5_fe_ref.py) is a/a_H = 0.992, p0/p0_H = 1.010 on the same geometry.

Measured (engine 32b1d5cd3, this box):

| deck | P/P_target | a/a_H | p0/p0_H | wall |
|---|---|---|---|---|
| a8, contact | 0.9919 | 1.632 | 0.607 | 180 s |
| a8, bonded (particle stress, vs target Hertz) | - | 1.83 | 1.34 | 165 s |

At a/8 (reported) a is 63 % wide and p0 39 % low; equilibrium is met, the last 10 steps agree
to 5e-5. The owner's ruling (Round 3a): a gap criterion (K5') joins 232m; the band stays. Diagnosis: the multi-velocity contact acts at every node where both fields have mass, with
no gap test, so the half-space's top-row pair nodes carry pressure where the surfaces are still
0.6 h to 1.5 h apart; the profile is flat (p/p0_H 0.5 to 0.65) out to x = 1.6 a. The engaged
half-width ~ sqrt(a^2 + 2 R c h), c ~ 1.5, predicts a/a_H ~ 1.7 at a/8 and ~ 1.4 at a/16 (a
miss there too); the 0.10 band needs h <~ a/70. Secondary: on the symmetry column x = 0 the
pressure is ~0, because the K4' normal (mass gradient, no mirror mass) tilts toward x and the
xmin fix undoes the impulse's x part. The bonded control is no Hertz either: one field glues
the bodies over the same band (an edge peak 2.6 p0 at x = 1.08 a).

Round 3a diagnostics (the table above is the engine BEFORE Amendment 1, K5'):
- extraction fix: c5_measure counts corrected nodes only (flags 2, 3) and drops the ghost column
  x < 0 (GIMP padding, ~0 impulse), which the fit's |x| folded onto x = h. Re-fitting the K5'
  prototype's a/8 profile without it: a/a_H 1.059, p0/p0_H 0.944 (with it: 1.185, 0.777).
- the symmetry column x = 0 carries ~0 pressure: not extraction. Its K4' normal is nearly
  horizontal (n = (-0.999, -0.041) at y = 2.0): the one-sided mass gradient has no mirror mass,
  and with ux fixed in both fields v_rn ~ 0, so the node is flag 1 and the bodies overlap 0.14 h
  there. A spec question (zero the gradient's fixed components before section 4.6), not a test fix.
- K5''s profile alternates with period 2 h (a grid checkerboard, not particle stepping: the
  lattice is h-periodic); even-only and odd-only columns fit a/a_H 1.15 and 0.90.

PRE-REGISTERED EXTRACTION RULE (orchestrator ruling, 2026-12-04, before any engine C5 number
under Amendment 1): the column forces f_k = sum dp_n / dt are filtered with the force-conserving
[1, 2, 1]/4 filter, mirrored at the axis (mpm_contact_reference.smooth121: g_0 = f_0/2 + f_1/4,
g_1 = f_0/2 + f_1/2 + f_2/4, g_k = f_{k-1}/4 + f_k/2 + f_{k+1}/4, sum g = sum f), and the gates
use the semi-ellipse fit of the filtered profile g / w. Reported beside it, as R rows (never
gated): the unfiltered fit and the fits of the even and of the odd columns alone. P is the
unfiltered sum. The bands are unchanged.

QUASI-STATIC CRITERION K-C5s (orchestrator ruling, 2026-12-05; a set-up fix from a diagnostic,
before any further engine number; bands unchanged). Evidence: esmeralda jobs 12512/12513 on engine
2b845a566 recorded every step of the last 1000: a/8 is settled (P/Pt 0.9914 +- 0.0001, cylinder
mean vy -1.8e-4 m/s); a/16 is NOT at step 18750 (t = 0.75 s): P/Pt climbs 0.924 -> 0.938, vy
-0.0136 m/s and decaying, so its P/Pt 0.938 was read mid-settling (the engine loses no force).
The rule: run the deck's `steps`; then, while not settled, continue in blocks of 1000 steps; a
block end is settled when (i) |P/Pt(end) - P/Pt(start of block)| < 0.002 and (ii) |v_cm,y| of
the cylinder (body 1, weighted by `mpm particleData m`) < 1e-3 m/s. The deck's last 1000 steps
are the first block (P/Pt also measured at steps - 1000). Cap 3 x `steps`: a run not settled by
then FAILS C5 and says so; it is never measured unsettled. P/Pt, a and p0 are read on the dump of
the first settled block end's step (the dump recorded for that step only). The same for a/8,
a/16 and the bonded control (its P from the top row's particle stress, 2 sum p h/2); the step at
which each settled is printed. The oracle has no C5 runner (its C5 side is the extraction only).

Tiers: every case is `slow`. a/16 and the bonded control also need LADRUNO_C5_A16=1 (about
25 min each here, an esmeralda job).
"""
from __future__ import annotations

import os
import sys
import types

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import test_ladruno_mpm_contact_c0 as T0

import mpm_contact_reference as C
import mpm_reference as R

pytestmark = [pytest.mark.zone_a, pytest.mark.slow]

RAD, E, NU, G = 1.0, 1.0e7, 0.3, 10.0
TARGET = C.c5_target(0.2, RAD, E, NU, G)
A16 = pytest.mark.skipif(not os.environ.get("LADRUNO_C5_A16"),
                         reason="a/16 is an esmeralda job: set LADRUNO_C5_A16=1")
_RUNS: dict = {}


def _expect(name, key):
    for t in T0.CASES[name]:
        if t[0] == "expect" and t[1] == key:     # expect <key> eq <value> tol <abs> <rel>
            want = float(t[3])
            return want, float(t[5]) + float(t[6]) * abs(want)
    raise KeyError((name, key))


BLOCK = 1000           # K-C5s block length (steps)
TOL_P = 0.002          # K-C5s (i): |P/Pt(block end) - P/Pt(block start)|
TOL_V = 1.0e-3         # K-C5s (ii): |v_cm,y| of the cylinder, m/s


def run_c5(name):
    """One deck through the documented commands, run to the quasi-static criterion K-C5s (module
    docstring): the deck's `steps`, then blocks of BLOCK steps until a block end is settled, at
    most 3 x `steps`; the measures are those of the first settled block end's step."""
    if name in _RUNS:
        return _RUNS[name]
    ops = T0._ops()
    H, c = T0._harness_case(name)
    for cmd, args in T0._ordered(H.setup_commands(c)):
        getattr(ops, cmd)(*H._py_args(args))
    rows = [t for t in T0.CASES[name] if t[0] == "contact"]
    # WP-232m ready-flip: no try/skip here -- a broken `mpm contact` must fail the gate, not skip it
    for t in rows:
        ops.mpm("contact", int(t[1]), int(t[2]), "-mu", float(t[3]))
    lines = C.expand_rings(T0.CASES[name])
    grid = R.Grid([float(v) for v in R._get(lines, "origin")], float(R._get(lines, "h")[0]),
                  [int(v) for v in R._get(lines, "cells")])
    nd, dt, steps = c["ndm"], c["dt"], c["steps"]
    body = np.array(T0._flat(ops.mpm("particleData", "body"))).astype(int)
    m = np.array(T0._flat(ops.mpm("particleData", "m")))          # the documented mass query
    X0 = np.array(T0._flat(ops.mpm("particleData", "x"))).reshape(-1, nd)
    cyl = body == 1
    M1 = float(np.sum(m[cyl]))

    def vcm_y():
        v = np.array(T0._flat(ops.mpm("particleData", "v"))).reshape(-1, nd)
        return float(np.sum(m[cyl] * v[cyl, 1]) / M1)

    def measure_step():
        """Advance ONE step and measure on it (the dump recorded for that step only)."""
        if rows:
            ops.mpm("debug", "contact", "record", "on")
        ops.mpm("analyze", 1, dt)
        if rows:
            nodes = np.array(T0._flat(ops.mpm("debug", "contact", "nodes"))).reshape(-1, 13 + 9 * nd)
            ops.mpm("debug", "contact", "record", "off")
            r = C.c5_measure(list(nodes), grid, dt, RAD, E, NU, E, NU)
            out = {"P_ratio": r["P"] / TARGET["P"], "a_ratio": r["a_ratio"], "p0_ratio": r["p0_ratio"]}
            # R rows, reported beside the gate (never gated): unfiltered, even and odd columns
            out.update({k: r[k] for k in ("a_raw_ratio", "p0_raw_ratio", "a_even_ratio",
                                           "p0_even_ratio", "a_odd_ratio", "p0_odd_ratio") if k in r})
        else:
            # the bonded control: no dump; the half-space top row's particle stress, its load
            # P = 2 sum p (h/2) over x >= 0 (the particles' tributary, half model)
            x = np.array(T0._flat(ops.mpm("particleData", "x"))).reshape(-1, nd)
            sig = np.array(T0._flat(ops.mpm("particleData", "sig"))).reshape(-1, 3)
            eng = types.SimpleNamespace(X0=X0, body=body, x=x, sig=sig,
                                        lp=np.full((len(body), nd), grid.h / 4))
            xs, p = C.particle_pressure(eng, 2, 2.0, 1000.0, G)
            keep = xs >= 0.0
            wq = np.full(int(keep.sum()), grid.h / 2)
            a, p0, _rms = C.fit_semi_ellipse(xs[keep], p[keep], wq)
            out = {"P_ratio": 2.0 * float(np.sum(p[keep] * wq)) / TARGET["P"],
                   "a_ratio": a / TARGET["a"], "p0_ratio": p0 / TARGET["p0"]}
        out["vcm_y"] = vcm_y()
        return out

    # the deck's last BLOCK steps are the first block: measure at steps - BLOCK and at steps
    ops.mpm("analyze", steps - BLOCK - 1, dt)
    prev = measure_step()
    step = steps - BLOCK
    hist = []
    while True:
        ops.mpm("analyze", BLOCK - 1, dt)
        cur = measure_step()
        step += BLOCK
        dP = abs(cur["P_ratio"] - prev["P_ratio"])
        hist.append((step, round(cur["P_ratio"], 5), round(cur["vcm_y"], 6)))
        settled = dP < TOL_P and abs(cur["vcm_y"]) < TOL_V
        if settled or step + BLOCK > 3 * steps:
            break
        prev = cur
    out = dict(cur)
    out.update(settled=settled, settled_step=step if settled else None, last_step=step,
               blocks=hist)
    print(name, out)
    _RUNS[name] = out
    return out


def _settled(name, r):
    assert r["settled"], (f"{name}: NOT quasi-static by the cap 3 x steps (K-C5s), last block end "
                          f"{r['last_step']}: {r['blocks']}; C5 fails, nothing measured")


def _gate(name):
    r = run_c5(name)
    _settled(name, r)
    for key in ("P_ratio", "a_ratio", "p0_ratio"):
        want, band = _expect(name, "c5_" + key)
        assert abs(r[key] - want) <= band, f"{name}: {key} = {r[key]:.4f}, band {band}"
    return r


def test_c5_a8_reported():
    """Reported only: a/8 is the convergence baseline of the a/16 gate, no band."""
    r = run_c5("c5_hertz_a8")
    _settled("c5_hertz_a8", r)
    assert all(np.isfinite(r[k]) for k in ("P_ratio", "a_ratio", "p0_ratio")), r


@A16
def test_c5_a16():
    r8 = run_c5("c5_hertz_a8")
    r16 = _gate("c5_hertz_a16")
    assert abs(r16["a_ratio"] - 1.0) < abs(r8["a_ratio"] - 1.0)
    assert abs(r16["p0_ratio"] - 1.0) < abs(r8["p0_ratio"] - 1.0)


@A16
def test_c5_a16_bonded_control_reported():
    """Reported only (clarification A9): the particle-stress pressure of the bonded deck."""
    r = run_c5("c5_hertz_a16_bonded")
    _settled("c5_hertz_a16_bonded", r)
    assert np.isfinite(r["a_ratio"]) and np.isfinite(r["p0_ratio"])
