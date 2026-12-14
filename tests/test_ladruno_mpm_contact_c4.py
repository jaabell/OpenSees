"""WP-232m gate C4: a deformable block on an elastic slab under tilted gravity, mode F contact.

The decks are tests/mpm_contact_cases.txt `c4_incline_slide_2d` (mu 0.3) and `c4_incline_stick_2d`
(mu 0.7): 232b's incline_slide_2d with the rigid wall replaced by a meshed elastic slab (body 2)
and a `mpm contact 1 2 -mu` row. Gravity 10 m/s^2 tilted 30 deg, ramped linearly over 0.2 s,
5000 steps of 2e-4 s (t = 1 s), no damping, pure FLIP.

- slide, mu 0.3 < tan 30: the block's centre-of-mass x displacement at 1 s against the closed
  form 0.97678 m (the centre-of-mass theorem holds for a deformable block while its whole base
  slips), band 0.03 of it.
- stick, mu 0.7 > tan 30: |com_disp_x| <= 9.7678e-3 m (0.01 of the slide length).

The slab top's own drift is reported (stdout), not subtracted. Both run through the documented
commands only (232c's harness translation, the explicit particles after the body ICs as in C0,
`mpm contact`, `mpm analyze`).

Measured (engine 32b1d5cd3, this box): slide 0.976355 m (-0.044 %, the frozen-arithmetic oracle
gives the same 0.976355), stick 3.57e-4 m; slab-top drift 8.9e-5 / 1.2e-4 m; 2.3 s each.
"""
from __future__ import annotations

import os
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import test_ladruno_mpm_contact_c0 as T0

pytestmark = pytest.mark.zone_a

SLIDE = 0.976782340716318      # the closed form at t = 1 s (mpm_contact_cases.txt)


def run_case(name):
    """Drive a case through the documented commands; returns the block's and the slab top's
    mean x displacement and the last step's tallies."""
    ops = T0._ops()
    H, c = T0._harness_case(name)
    for cmd, args in T0._ordered(H.setup_commands(c)):
        getattr(ops, cmd)(*H._py_args(args))
    # WP-232m ready-flip: no try/skip here -- a broken `mpm contact` must fail the gate, not skip it
    for t in T0.CASES[name]:
        if t[0] == "contact":
            ops.mpm("contact", int(t[1]), int(t[2]), "-mu", float(t[3]))
    nd = c["ndm"]
    body = np.array(T0._flat(ops.mpm("particleData", "body"))).astype(int)
    m = np.array(T0._flat(ops.mpm("particleData", "m")))
    x0 = np.array(T0._flat(ops.mpm("particleData", "x"))).reshape(-1, nd)
    rc = ops.mpm("analyze", c["steps"], c["dt"])
    x1 = np.array(T0._flat(ops.mpm("particleData", "x"))).reshape(-1, nd)
    b1 = body == 1
    com = float(np.sum(m[b1] * (x1[b1, 0] - x0[b1, 0])) / np.sum(m[b1]))
    top = (body == 2) & (x0[:, 1] > 0.4 - 0.05)
    drift = float(np.mean(x1[top, 0] - x0[top, 0]))
    out = {"rc": rc, "com_disp_x": com, "slab_drift": drift,
           "tally": T0._flat(ops.mpm("debug", "contact"))}
    print(name, out)
    return out


def test_c4_slide():
    r = run_case("c4_incline_slide_2d")
    assert r["rc"] in (0, None)
    assert abs(r["com_disp_x"] - SLIDE) <= 0.03 * SLIDE, r


def test_c4_stick():
    r = run_case("c4_incline_stick_2d")
    assert r["rc"] in (0, None)
    assert abs(r["com_disp_x"]) <= 0.01 * SLIDE, r
