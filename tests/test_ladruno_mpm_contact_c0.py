"""WP-232m gate C0: the contact engine against the numpy oracle, rel 1e-12.

The oracle (tests/mpm_contact_reference.py) is written from tests/mpm_contact_interface.md alone;
its numbers are stored in tests/mpm_contact_cases.txt (the c0_* cases: (i) one grid update on a
2x2 patch, gimp, linear and the normal's tie branch; (ii) two blocks closing on a 6x6 grid for 10
steps, mu 0 and 0.3, gimp and linear; (iii) clarification A8: a fix face at the pair nodes (K3a),
local damping (K3'), the zero-normal branch, explicit ids out of storage order (A5)). Amendment 1
(K5', the extent gap test) is in: the pair record carries d last (13 + 9 nd), the tallies are 16
(nGapOpen), flag 4 is a gap-open node; the blocks of (ii) show flag 4, those of (iii) start with
their extents touching (d = 0 is closed) so its face-node K3a and damping paths stay exercised. The engine runs the same decks through the documented
commands (232c's harness translation, then `mpm contact`, `mpm debug contact record on`,
`mpm analyze`) and is compared through `mpm debug contact`, its `nodes` and `grid` dumps
(interface §7) and `mpm particleData`.

The engine half skips cleanly while the build has no `mpm contact`. The oracle half (self-checks:
the case file is the oracle's, momentum to round-off, label-swap symmetry, the dumps' own algebra,
a contact step with no pair node is 232b's step, the C5 helpers) is numpy only and always runs.
No contact number runs before C0 passes (232m brief).

Comparison rule (orchestrator ruling on the first engine run): integer columns exactly; every
other column to rel 1e-12 of a scale that is the max |.| over its whole field GROUP (all records,
all components of that group: x, v, F, V, sigma, sigma_hat, eps_hat for particles; the masses, the
gradients, the normal, the velocities, the impulse, the work for the pair-node dump; the mass, the
gradient, the momentum, the velocities, the acceleration for the field-node dump), never per
column. F's scale is 1, so an off-diagonal of F that is round-off zero in both codes passes. This
fixes the scale; it does not widen rel 1e-12.

Command order: the explicit `mpm particle` commands go after the body initial conditions (see
`_ordered`), so that each keeps its own v and s, as the case grammar and the oracle have it.
"""
from __future__ import annotations

import math
import os
import sys
import tempfile

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import mpm_contact_reference as C  # noqa: E402
import mpm_reference as R  # noqa: E402

pytestmark = pytest.mark.zone_a

CASES = C.parse_cases()
C0 = [n for n in CASES if n.startswith("c0_")]
REL = 1e-12
INT_NODE_COLS = (0, 1, 2, 3, 4, 5)       # id, fA, fB, bodyA, bodyB, flag
INT_GRID_COLS = (0, 1)                   # f, id


def _expected(name, obs):
    for t in CASES[name]:
        if t[0] == "expect" and t[1] == obs:
            o, args, op, vals, tol = R.split_expect(t[1:])
            return np.array([float(v) for v in vals])
    raise KeyError((name, obs))


def _expected_body(name, obs, body):
    for t in CASES[name]:
        if t[0] == "expect" and t[1] == obs and len(t) > 2 and t[2] == str(body):
            o, args, op, vals, tol = R.split_expect(t[1:])
            return np.array([float(v) for v in vals])
    raise KeyError((name, obs, body))


def _groups(what, nd):
    """The field groups of a record (module docstring, comparison rule): lists of column indices."""
    r = lambda a, n: list(range(a, a + n))  # noqa: E731
    if what == "nodes":     # id fA fB bA bB flag | mA mB | GA GB | n | vA vB vcm vrn t red | dp | vA1 vB1 | dW | d
        vel = r(8 + 3 * nd, 3 * nd) + r(8 + 6 * nd, 3) + r(11 + 7 * nd, 2 * nd)
        return [[6, 7], r(8, 2 * nd), r(8 + 2 * nd, nd), vel, r(11 + 6 * nd, nd), [11 + 9 * nd],
                [12 + 9 * nd]]
    if what == "grid":      # f id | m | G | p | v1 | acc | vs
        return [[2], r(3, nd), r(3 + nd, nd), r(3 + 2 * nd, nd) + r(3 + 4 * nd, nd), r(3 + 3 * nd, nd)]
    nv, nn = (6, 9) if nd == 3 else (3, 4)   # fields: x | v | F | V | sig | sigHat | epsHat
    o = 2 * nd + nn + 1
    return [r(0, nd), r(nd, nd), r(2 * nd, nn), [2 * nd + nn]] + [r(o + k * nv, nv) for k in range(3)]


def _cmp_records(got, exp, int_cols, what):
    """Record-by-record, column-by-column: integer columns exactly, the others to rel 1e-12 of
    their field group's largest magnitude (module docstring, comparison rule)."""
    bad = []
    if len(got) != len(exp):
        return [f"{what}: {len(got)} records, {len(exp)} expected"]
    if not exp:
        return bad
    E = np.array(exp)
    Gt = np.array(got)
    if Gt.shape != E.shape:
        return [f"{what}: shape {Gt.shape}, expected {E.shape}"]
    scale = np.max(np.abs(E), axis=0)
    nd = {"nodes": (E.shape[1] - 13) // 9, "grid": (E.shape[1] - 3) // 5}.get(what)
    if nd is None:
        nd = 3 if E.shape[1] == 2 * 3 + 9 + 1 + 3 * 6 else 2
    cols = [c for g in _groups(what, nd) for c in g]
    assert sorted(cols + list(int_cols)) == list(range(E.shape[1])), (what, E.shape)
    for g in _groups(what, nd):
        scale[g] = np.max(scale[g])
    for r in range(E.shape[0]):
        for c in range(E.shape[1]):
            g, x = Gt[r, c], E[r, c]
            if c in int_cols:
                ok = g == x
            else:
                ok = abs(g - x) <= REL * max(abs(x), scale[c])
            if not ok:
                bad.append(f"{what} record {r} (id {E[r, int_cols[-1] if what == 'grid' else 0]:.0f}) "
                           f"col {c}: got {g!r}, expected {x!r}")
    return bad


# --------------------------------------------------------------------------- #
#  The oracle's self-checks (numpy only)                                       #
# --------------------------------------------------------------------------- #

_RUNS: dict = {}


def oracle(name, lines=None):
    if lines is not None:
        return C.run_case(lines)
    if name not in _RUNS:
        _RUNS[name] = C.run_case(CASES[name])
    return _RUNS[name]


@pytest.mark.parametrize("name", C0)
def test_oracle_reproduces_the_case_file(name):
    """The stored numbers are the oracle's (a stale case file fails here, not in the engine test)."""
    res = oracle(name)
    lines = CASES[name]
    assert np.array_equal(res["contact_last"], _expected(name, "contact_last"))
    assert not _cmp_records(res["nodes"], C.records(lines, "cnode"), INT_NODE_COLS, "nodes")
    assert not _cmp_records(res["grid"], C.records(lines, "cgrid"), INT_GRID_COLS, "grid")
    stored = {int(r[0]): r[1:] for r in C.records(lines, "field")}
    for pid, vec in res["fields"].items():
        assert np.allclose(vec, stored[pid], rtol=1e-15, atol=0.0), pid


@pytest.mark.parametrize("name", [n for n in C0 if "blocks" in n])
def test_oracle_momentum_to_roundoff(name):
    """No gravity, no conditions: Σ m v is the initial one after every step (the exchange is equal
    and opposite, §4.7), to round-off: 1e-14 of Σ m |v|."""
    res = oracle(name)
    eng = res["engine"]
    ref = float(np.sum(eng.m * np.linalg.norm(eng.v, axis=1)))
    h = np.array(res["momentum_hist"])
    assert len(h) == 11
    assert np.max(np.abs(h - h[0])) <= 1e-14 * ref, np.max(np.abs(h - h[0])) / ref


def _swap_labels(lines):
    """Bodies 1 and 2 exchange labels; particles, order and ids unchanged."""
    sw = {"1": "2", "2": "1"}
    out = []
    for t in lines:
        t = list(t)
        if t[0] in ("body", "velocity", "stress", "shift", "rings"):
            t[1] = sw.get(t[1], t[1])
        elif t[0] == "particle":
            t[2] = sw.get(t[2], t[2])
        elif t[0] == "contact":
            t[1], t[2] = sw.get(t[1], t[1]), sw.get(t[2], t[2])
        out.append(t)
    return out


@pytest.mark.parametrize("name", C0)
def test_oracle_label_swap_is_bit_identical(name):
    """§4.6: swapping the labels gives −n bit for bit, so every particle state is unchanged bit for
    bit (C2's symmetry, here at the oracle)."""
    a = oracle(name)
    b = oracle(None, _swap_labels(CASES[name]))
    for pid in a["fields"]:
        assert np.array_equal(a["fields"][pid], b["fields"][pid]), pid
    for ra, rb in zip(a["nodes"], b["nodes"]):
        nd = 2
        n_a = ra[8 + 2 * nd:8 + 3 * nd]
        n_b = rb[8 + 2 * nd:8 + 3 * nd]
        assert np.array_equal(n_a, -n_b) or int(ra[5]) == 0
    assert np.array_equal(a["contact_last"], b["contact_last"])


@pytest.mark.parametrize("name", C0)
def test_oracle_dumps_obey_the_impulse_algebra(name):
    """Every corrected pair node: vA1 = vA0 + dp/mA, vB1 = vB0 − dp/mB (no conditions here), the
    pair's momentum unchanged, the normal relative velocity removed, |red| ≤ μ v_rn, and the
    tallies are the sums of the records."""
    res = oracle(name)
    nd = 2
    mu = float([t for t in CASES[name] if t[0] == "contact"][0][3])
    eng = res["engine"]
    fixed = {}                     # node -> axes a `fix` face holds (K3a acts there)
    for face, axes in eng.fixes:
        nodes, _ = eng.grid.face_nodes(face)
        for i in nodes:
            fixed.setdefault(int(i), set()).update(axes)
    Jn = Jt = W = 0.0
    for r in res["nodes"]:
        flag, mA, mB = int(r[5]), r[6], r[7]
        o = 8
        n = r[o + 2 * nd:o + 3 * nd]
        vA0, vB0 = r[o + 3 * nd:o + 4 * nd], r[o + 4 * nd:o + 5 * nd]
        q = o + 6 * nd
        vrn, t, red, dp = r[q], r[q + 1], r[q + 2], r[q + 3:q + 3 + nd]
        vA1, vB1 = r[q + 3 + nd:q + 3 + 2 * nd], r[q + 3 + 2 * nd:q + 3 + 3 * nd]
        if flag not in (2, 3):     # 0 zero normal, 1 not approaching, 4 gap open (Amendment 1)
            assert np.array_equal(vA1, vA0) and np.array_equal(vB1, vB0)
            assert flag != 4 or (vrn > 0.0 and r[12 + 9 * nd] > 0.0 and t == red == 0.0)
            continue
        assert r[12 + 9 * nd] <= 0.0                      # corrected only with the gap closed
        fx = fixed.get(int(r[0]), set())
        free = [a for a in range(nd) if a not in fx]
        for a in fx:               # K3a: the conditions win over the correction
            assert vA1[a] == 0.0 and vB1[a] == 0.0
        assert np.allclose(vA1[free], (vA0 + dp / mA)[free], rtol=1e-14, atol=1e-15)
        assert np.allclose(vB1[free], (vB0 - dp / mB)[free], rtol=1e-14, atol=1e-15)
        p0 = mA * vA0 + mB * vB0
        assert np.allclose((mA * vA1 + mB * vB1)[free], p0[free], rtol=0,
                           atol=1e-13 * (mA + mB) * max(1.0, np.abs(vA0).max()))
        if not fx:
            assert abs(np.dot(vA1 - vB1, n)) <= 1e-13 * max(1.0, abs(vrn))
        assert red <= mu * vrn * (1 + 1e-15) and red <= t * (1 + 1e-15)
        assert (flag == 3) == (mu * vrn >= t)
        mr = (mA * mB) / (mA + mB)
        Jn += mr * vrn
        Jt += mr * red
        W += r[11 + 9 * nd]        # dW; d is the last column (A1.7)
    tl = res["contact_last"]
    assert tl[7] == Jn and tl[8] == Jt and tl[9] == W


def test_oracle_fixture_iii_reaches_its_branches():
    """A8: fixture (iii) reaches the zero-normal branch (flag 0, n = 0, no correction, vcm still
    dumped: A6), K4'' (Amendment 2: a corrected node on the fix face whose raw G has a y part,
    dumped, while its normal and impulse have none), K3a (the held component is 0 after the
    correction), damping above zero (K3'), and storage order that is not id order (A5)."""
    name = "c0_fixdamp_2d_gimp"
    res = oracle(name)
    eng = res["engine"]
    nd = 2
    assert eng.damping > 0.0
    assert not np.all(np.diff(eng.id) > 0), "storage order should differ from id order here"
    flags = [int(r[5]) for r in res["nodes"]]
    assert 0 in flags and res["contact_last"][5] == flags.count(0) > 0
    for r in res["nodes"]:
        if int(r[5]) == 0:
            GA, GB = r[8:8 + nd], r[8 + nd:8 + 2 * nd]
            assert np.array_equal(GA, GB)                      # an exact tie, zero difference
            assert not np.any(r[8 + 2 * nd:8 + 3 * nd])        # n = 0
            mA, mB = r[6], r[7]
            vA0, vB0 = r[8 + 3 * nd:8 + 4 * nd], r[8 + 4 * nd:8 + 5 * nd]
            assert np.array_equal(r[8 + 5 * nd:8 + 6 * nd], (mA * vA0 + mB * vB0) / (mA + mB))
    face, _ = eng.grid.face_nodes("ymin")
    q = 8 + 6 * nd
    k4 = [r for r in res["nodes"] if int(r[5]) in (2, 3) and int(r[0]) in set(face.tolist())
          and (r[8 + 1] != 0.0 or r[8 + nd + 1] != 0.0)]
    assert k4, "no corrected node on the fix face with a raw y gradient"
    for r in k4:
        assert r[8 + 2 * nd + 1] == 0.0 and r[q + 3 + 1] == 0.0          # n_y = 0, dp_y = 0
        assert r[q + 3 + nd + 1] == 0.0 and r[q + 3 + 2 * nd + 1] == 0.0  # vA1_y = vB1_y = 0


def test_oracle_storage_order_is_insertion_order():
    """A5: listing the same explicit particles in another order changes the storage order and
    therefore may change the last bits of the sums, never the physics: rel 1e-13."""
    lines = [list(t) for t in CASES["c0_fixdamp_2d_gimp"]
             if t[0] not in ("expect", "cnode", "cgrid", "field")]
    parts = [t for t in lines if t[0] == "particle"]
    other = [t for t in lines if t[0] != "particle"] + sorted(parts, key=lambda t: int(t[1]))
    a = C.run_case(lines)
    b = C.run_case(other)
    assert list(a["engine"].id[-4:]) == [35, 34, 33, 32] and list(b["engine"].id[-4:]) == [32, 33, 34, 35]
    for pid in a["fields"]:
        assert np.allclose(a["fields"][pid], b["fields"][pid], rtol=1e-13, atol=1e-13), pid


def test_oracle_contact_without_pair_nodes_is_the_232b_step():
    """A row between two bodies that never share a node: the contact step's per-field sums are the
    single field's (each node sees one body's particles, in the same ascending order), so the
    state equals 232b's oracle (rel 1e-14; 232b forms the external force as m_i·b, the contact
    step as Σ S m b, §4.2, and there is no gravity here)."""
    base = [list(t) for t in CASES["c0_blocks_2d_gimp_mu03"]]
    lines = []
    for t in base:
        if t[0] == "body" and t[1] == "2":
            t = ["body", "2", "box", "4.5", "2.5", "6.0", "4.5"] + t[7:]
        if t[0] == "velocity":
            t = t[:3] + ["0.0", "0.3"] if t[1] == "1" else t[:3] + ["0.0", "-0.3"]
        if t[0] in ("expect", "cnode", "cgrid", "field"):
            continue
        lines.append(t)
    a = C.run_case(lines)
    assert a["contact_last"][2] == 0.0, "the bodies were meant never to share a node"
    b = R.run_case([t for t in lines if t[0] != "contact"])
    for pid in a["fields"]:
        assert np.allclose(a["fields"][pid], b["fields"][pid], rtol=1e-14, atol=1e-14), pid


def test_c5_helpers():
    """Hertz in plane strain (Johnson §4.3) at the C5 numbers; the semi-ellipse fit recovers a
    sampled Hertz profile; the half-ring seeding carries the half disc's area exactly."""
    t = C.c5_target(0.2, 1.0, 1.0e7, 0.3, 10.0)
    a, p0, Es = C.hertz_2d(t["P"], 1.0, 1.0e7, 0.3, 1.0e7, 0.3)
    assert math.isclose(Es, 1.0e7 / (2 * (1 - 0.09)), rel_tol=1e-15)
    assert math.isclose(a, 0.2, rel_tol=1e-14) and math.isclose(p0, t["p0"], rel_tol=1e-14)
    assert math.isclose(t["rho_cyl"], 5494.505494505494, rel_tol=1e-14)
    h = 0.0125
    x = np.arange(0.0, 0.5, h)
    p = 5.4945e5 * np.sqrt(np.clip(1 - (x / 0.2) ** 2, 0, None))
    w = np.where(x == 0.0, h / 2, h)
    af, pf, rms = C.fit_semi_ellipse(x, p, w)
    assert abs(af / 0.2 - 1) < 2e-3 and abs(pf / 5.4945e5 - 1) < 2e-3
    xs, V0, lp = C.ring_particles(0.0, 3.0, 1.0, 0.00625, True)
    assert np.all(xs[:, 0] > 0.0) and np.all(lp <= h / 2)
    assert math.isclose(float(np.sum(V0)), math.pi / 2, rel_tol=1e-12)


# --------------------------------------------------------------------------- #
#  The engine (skips while the build lacks `mpm contact`)                      #
# --------------------------------------------------------------------------- #

def _ops():
    try:
        from _testbed import ops
    except Exception as exc:  # pragma: no cover - environment
        pytest.skip(f"opensees module not importable: {exc}")
    if not hasattr(ops, "mpm"):
        pytest.skip("this opensees build has no `mpm` command")
    return ops


def _harness_case(name):
    """232c's harness translation of the deck's 232b keys (contact keys and records dropped)."""
    import ladruno_mpm_harness as H
    keep = ("kind", "desc", "ndm", "basis", "origin", "h", "cells", "material", "body", "shift",
            "velocity", "stress", "particle", "fix", "wall", "gravity", "series", "damping", "flip",
            "masscut", "safety", "dt", "steps")
    lines = C.expand_rings(CASES[name])
    text = [f"case {name}"] + [" ".join(t) for t in lines if t[0] in keep] + ["end", ""]
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False, encoding="ascii") as fh:
        fh.write("\n".join(text))
        path = fh.name
    try:
        return H, H.parse_cases(path)[0]
    finally:
        os.unlink(path)


def _flat(v):
    if v is None:
        return []
    if isinstance(v, (list, tuple)):
        return [float(x) for x in v]
    return [float(v)]


_ENGINE: dict = {}


def _ordered(cmds):
    """The explicit `mpm particle` commands after the body initial conditions. A case's explicit
    particle carries its own v and s (mpm_cases.txt grammar; interface section 5 gives the body's
    velocity and stress to the lattice particles), but `mpm velocity|stress <body>` sets every
    particle the body has when it is issued, and the harness emits the particles first: fixture
    (iii)'s coincident particles would start at +-(1, 0.2) and stop coinciding after step 1."""
    def is_(x, keys):
        return x[0] == "mpm" and x[1][0] in keys
    parts = [x for x in cmds if is_(x, ("particle",))]
    rest = [x for x in cmds if not is_(x, ("particle",))]
    at = [i for i, x in enumerate(rest) if is_(x, ("grid", "body", "shift", "velocity", "stress"))]
    k = at[-1] + 1 if at else len(rest)
    return rest[:k] + parts + rest[k:]


def engine(name):
    if name in _ENGINE:
        return _ENGINE[name]
    ops = _ops()
    H, c = _harness_case(name)
    for cmd, args in _ordered(H.setup_commands(c)):
        getattr(ops, cmd)(*H._py_args(args))
    rows = [t for t in CASES[name] if t[0] == "contact"]
    # WP-232m ready-flip: no try/skip here -- a broken `mpm contact` must fail the gate, not skip it
    for t in rows:
        ops.mpm("contact", int(t[1]), int(t[2]), "-mu", float(t[3]))
    ops.mpm("debug", "contact", "record", "on")
    for _ in range(c["steps"]):
        ops.mpm("analyze", 1, c["dt"])
    nd = c["ndm"]
    r = {"last": _flat(ops.mpm("debug", "contact")),
         "nodes": _flat(ops.mpm("debug", "contact", "nodes")),
         "grid": _flat(ops.mpm("debug", "contact", "grid")),
         "id": [int(round(v)) for v in _flat(ops.mpm("particleData", "id"))],
         "m": _flat(ops.mpm("particleData", "m")),
         "body": [int(round(v)) for v in _flat(ops.mpm("particleData", "body"))]}
    for f in H.FIELDS_END:
        r[f] = _flat(ops.mpm("particleData", f))
    ln, lg = 13 + 9 * nd, 3 + 5 * nd            # Amendment 1, A1.7: d appended
    assert len(r["nodes"]) % ln == 0 and len(r["grid"]) % lg == 0
    r["node_records"] = [np.array(r["nodes"][k:k + ln]) for k in range(0, len(r["nodes"]), ln)]
    r["grid_records"] = [np.array(r["grid"][k:k + lg]) for k in range(0, len(r["grid"]), lg)]
    r["nd"] = nd
    _ENGINE[name] = r
    return r


@pytest.mark.parametrize("name", C0)
def test_c0_tallies(name):
    r = engine(name)
    exp = _expected(name, "contact_last")
    got = np.array(r["last"])
    assert got.shape == exp.shape, (got, exp)
    bad = [f"value {k} ({C.TALLY_NAMES[k]}): got {g!r}, expected {x!r}"
           for k, (g, x) in enumerate(zip(got, exp)) if abs(g - x) > REL * abs(x)]
    assert not bad, "\n".join(bad)


@pytest.mark.parametrize("name", C0)
def test_c0_pair_node_dump(name):
    r = engine(name)
    bad = _cmp_records(r["node_records"], C.records(CASES[name], "cnode"), INT_NODE_COLS, "nodes")
    assert not bad, "\n".join(bad[:40])


@pytest.mark.parametrize("name", C0)
def test_c0_field_node_dump(name):
    r = engine(name)
    bad = _cmp_records(r["grid_records"], C.records(CASES[name], "cgrid"), INT_GRID_COLS, "grid")
    assert not bad, "\n".join(bad[:40])


@pytest.mark.parametrize("name", C0)
def test_c0_particle_fields_and_momentum(name):
    r = engine(name)
    nd = r["nd"]
    nv, nn = (6, 9) if nd == 3 else (3, 4)
    stored = {int(rec[0]): rec[1:] for rec in C.records(CASES[name], "field")}
    got = []
    for p, pid in enumerate(r["id"]):
        got.append(np.array(r["x"][nd * p:nd * p + nd] + r["v"][nd * p:nd * p + nd] +
                            r["F"][nn * p:nn * p + nn] + [r["V"][p]] + r["sig"][nv * p:nv * p + nv] +
                            r["sigHat"][nv * p:nv * p + nv] + r["epsHat"][nv * p:nv * p + nv]))
    exp = [stored[pid] for pid in r["id"]]
    bad = _cmp_records(got, exp, (), "fields")
    assert not bad, "\n".join(bad[:40])
    m = np.array(r["m"])
    v = np.array(r["v"]).reshape(-1, nd)
    mom = np.sum(m[:, None] * v, axis=0)
    exp_m = _expected(name, "momentum")
    scale = float(np.sum(m * np.linalg.norm(v, axis=1)))
    assert np.all(np.abs(mom - exp_m) <= REL * scale), (mom, exp_m)
    if "blocks" in name:
        b1 = np.array(r["body"]) == 1
        mom1 = np.sum(m[b1, None] * v[b1], axis=0)
        assert np.all(np.abs(mom1 - _expected_body(name, "momentum", 1)) <= REL * scale)
