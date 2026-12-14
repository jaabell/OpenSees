"""WP-232m (program #1075, phase 7): mode F's multi-body frictional contact through the binaries.

The spec is tests/mpm_contact_interface.md (frozen at 9534c9769). The oracle comparison (C0 and
the case deck) is 232m-V's: tests/mpm_contact_reference.py, tests/mpm_contact_cases.txt and
tests/test_ladruno_mpm_contact_c0.py. This file is the engine side's own checks, through the
real `mpm` command:

* §2.2 -- every command refusal, with its message; rows are canonical, a repeated pair replaces
  mu, `-clear` empties them, `mpm reset` keeps them and zeroes the tallies (§7);
* §2.3 -- mode A refuses a row at `mpm analyze` (C9');
* §6 -- K6 (three fields at a node) and K6a (a contact body against the common field) refuse the
  step with nothing changed, and the host line names the step (C8);
* C1 (structural) -- bodies with a row that never meet give the no-row run bit for bit;
* Amendment 1 (K5') -- the extent gap test: a pair node that approaches with its bodies' extents
  apart is flag 4, uncorrected, counted in `nGapOpen` (index 15), its `d > 0` the last column of a
  13 + 9 nd pair record; every corrected node has `d <= 0`;
* C2 / C7 smoke -- two approaching bodies: total momentum conserved, swapping the bodies'
  labels gives the same bits, the contact is active (impulses > 0), and n threads equal 1
  thread bit for bit, tallies and dumps included.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

TESTS = Path(__file__).resolve().parent
sys.path.insert(0, str(TESTS))
from _testbed.subprocess_run import run_python_script  # noqa: E402

pytestmark = pytest.mark.zone_a

FIELDS = ("x", "v", "V", "F", "sig")


def _ops():
    try:
        from _testbed import ops
    except Exception as exc:  # pragma: no cover - environment
        pytest.skip(f"opensees module not importable: {exc}")
    if not hasattr(ops, "mpm"):
        pytest.skip("this opensees build has no `mpm` command")
    return ops


def _l(x):
    return [float(v) for v in x] if isinstance(x, (list, tuple)) else [float(x)]


@pytest.fixture(autouse=True)
def _one_thread_after():
    yield
    try:
        from _testbed import ops
        ops.ladrunoThreads(1)
    except Exception:
        pass


# --------------------------------------------------------------------------- #
#  Models (command lists, run in-process or in a child)                        #
# --------------------------------------------------------------------------- #
def blocks(gap=0.0625, contact=True, swap=False, basis="linear", mu=0.3, third=None, rows=None):
    """Two 2D blocks moving toward each other, no gravity, no grid condition: total momentum
    is conserved exactly by the contact (and by the linear basis). `third`: a body 7 placed at
    (lo, hi) -- in the common field unless a row names it. `rows`: explicit rows."""
    a, b = (2, 1) if swap else (1, 2)
    cmds = [("wipe", []), ("model", ["basic", "-ndm", 2, "-ndf", 2]),
            ("nDMaterial", ["ElasticIsotropic", 1, 2.0e7, 0.3]),
            ("mpm", ["grid", 232, "-origin", 0.0, 0.0, "-h", 0.125, "-cells", 32, 16,
                     "-basis", basis]),
            ("mpm", ["body", a, "box", 0.5, 0.5, 1.5, 1.5, "-ppc", 2, "-mat", 1, "-rho", 2000.0]),
            ("mpm", ["body", b, "box", 1.5 + gap, 0.625, 2.5 + gap, 1.625, "-ppc", 2, "-mat", 1,
                     "-rho", 2000.0])]
    if third is not None:
        lo, hi = third
        cmds.append(("mpm", ["body", 7, "box", lo[0], lo[1], hi[0], hi[1], "-ppc", 2, "-mat", 1,
                             "-rho", 2000.0]))
    cmds += [("mpm", ["velocity", a, "uniform", 3.0, 0.4]),
             ("mpm", ["velocity", b, "uniform", -2.0, -0.3])]
    if rows is not None:
        for r in rows:
            cmds.append(("mpm", ["contact", r[0], r[1], "-mu", r[2]]))
    elif contact:
        cmds.append(("mpm", ["contact", 1, 2, "-mu", mu]))
    return cmds


def build(ops, cmds):
    for name, args in cmds:
        getattr(ops, name)(*args)


def run(cmds, k=60, dt=2.0e-4, nthreads=1, record=False):
    ops = _ops()
    build(ops, cmds)
    if record:
        ops.mpm("debug", "contact", "record", "on")
    ops.ladrunoThreads(nthreads)
    p0 = _momentum(ops)
    for _ in range(k):
        ops.mpm("analyze", 1, dt)
    out = {f: _l(ops.mpm("particleData", f)) for f in FIELDS}
    out["p0"], out["p1"] = p0, _momentum(ops)
    out["tally"] = _l(ops.mpm("debug", "contact"))
    out["nodes"] = _l(ops.mpm("debug", "contact", "nodes"))
    out["grid"] = _l(ops.mpm("debug", "contact", "grid"))
    ops.ladrunoThreads(1)
    return out


def _momentum(ops):
    """Sum m v over the particles: m = rho V0 is constant, so the step's V is not needed --
    the seeded blocks all have rho 2000 and V0 = (h / ppc)^2."""
    v = _l(ops.mpm("particleData", "v"))
    n = len(v) // 2
    m = 2000.0 * (0.125 / 2) ** 2
    return [m * sum(v[2 * p] for p in range(n)), m * sum(v[2 * p + 1] for p in range(n))]


# --------------------------------------------------------------------------- #
#  Child-process runner (the WARNING / ERROR text is captured)                 #
# --------------------------------------------------------------------------- #
_CHILD = r'''
import json, sys
sys.path.insert(0, sys.argv[1])
from _testbed import ops
for i, (name, args) in enumerate(json.loads(sys.argv[2])):
    try:
        r = getattr(ops, name)(*args)
        print("STEP", i, "OK", json.dumps(r if isinstance(r, (int, float, list)) else None), flush=True)
    except Exception:
        print("STEP", i, "EXC", flush=True)
'''


def _child(cmds):
    code, out = run_python_script(_CHILD, argv=(str(TESTS), json.dumps(cmds)))
    assert code == 0, out[-3000:]
    steps = {}
    for ln in out.splitlines():
        t = ln.split(" ", 3)
        if len(t) >= 3 and t[0] == "STEP":
            steps[int(t[1])] = (t[2], json.loads(t[3]) if len(t) > 3 and t[3] != "null" else None)
    return out, steps


# --------------------------------------------------------------------------- #
#  §2.2 -- the command and its refusals                                        #
# --------------------------------------------------------------------------- #
_REFUSALS = [
    (["contact", 1], "contact <bodyA> <bodyB> -mu <mu> | -clear"),
    (["contact", 1, 2], "contact <bodyA> <bodyB> -mu <mu> | -clear"),
    (["contact", 1, 2, "-mu", 0.3, "-foo"], "contact -- unknown option '-foo'"),
    (["contact", "-foo"], "contact -- unknown option '-foo'"),
    (["contact", 1, 9, "-mu", 0.3],
     "contact -- body 9 is unknown: no particle carries it (seed, add or load the body first)"),
    (["contact", 1, 1, "-mu", 0.3],
     "contact -- body 1 is paired with itself: a contact row joins two different bodies"),
    (["contact", 1, 2, "-mu", -0.1], "contact -- -mu must be a finite number >= 0"),
    # a forgotten -mu: Python hands the stray 0.3 to the parser as no string; the usage, not "''"
    (["contact", 1, 2, 0.3], "contact <bodyA> <bodyB> -mu <mu> | -clear"),
]


def test_command_refusals_store_nothing():
    cmds = blocks(contact=False)
    first = len(cmds)
    cmds += [("mpm", list(c)) for c, _ in _REFUSALS]
    cmds.append(("mpm", ["debug", "contact", "rows"]))
    out, steps = _child(cmds)
    for j, (c, msg) in enumerate(_REFUSALS):
        assert steps[first + j][0] == "EXC", (c, steps.get(first + j))
        assert "WARNING mpm " + msg in out, (c, msg, out[-2000:])
    assert steps[first + len(_REFUSALS)] == ("OK", []), steps[first + len(_REFUSALS)]


def test_rows_tallies_and_reset():
    ops = _ops()
    build(ops, blocks(contact=False))
    assert _l(ops.mpm("debug", "contact", "rows")) == []
    q = _l(ops.mpm("debug", "contact"))
    assert len(q) == 16 and q[0] == 0.0 and q[1] == -1.0, q
    ops.mpm("contact", 2, 1, "-mu", 0.3)                 # stored canonically (1, 2)
    assert _l(ops.mpm("debug", "contact", "rows")) == [1.0, 2.0, 0.3]
    ops.mpm("contact", 1, 2, "-mu", 0.5)                 # a repeated pair replaces mu
    assert _l(ops.mpm("debug", "contact", "rows")) == [1.0, 2.0, 0.5]
    for _ in range(3):
        ops.mpm("analyze", 1, 2.0e-4)
    q = _l(ops.mpm("debug", "contact"))
    assert q[0] == 1.0 and q[1] == 1.0 and q[10] == 3.0, q
    ops.mpm("reset")                                     # keeps the rows, zeroes the tallies
    assert _l(ops.mpm("debug", "contact", "rows")) == [1.0, 2.0, 0.5]
    q = _l(ops.mpm("debug", "contact"))
    assert q[0] == 1.0 and q[1] == -1.0 and all(v == 0.0 for v in q[2:]), q
    ops.mpm("contact", "-clear")
    assert _l(ops.mpm("debug", "contact", "rows")) == []
    assert _l(ops.mpm("debug", "contact"))[0] == 0.0


# --------------------------------------------------------------------------- #
#  §2.3 and §6 -- refusals at `mpm analyze`                                    #
# --------------------------------------------------------------------------- #
def test_mode_a_refuses_a_row():
    cmds = blocks()
    cmds.insert(4, ("mpm", ["mode", "quasiStatic"]))
    cmds += [("constraints", ["Plain"]), ("numberer", ["RCM"]), ("system", ["UmfPack"]),
             ("test", ["NormDispIncr", 1.0e-10, 20]), ("algorithm", ["Newton"]),
             ("integrator", ["LoadControl", 0.1]), ("analysis", ["Static"]),
             ("mpm", ["analyze", 1, 0.1])]
    out, steps = _child(cmds)
    assert steps[len(cmds) - 1][0] == "EXC", out[-2000:]
    assert ("`mpm contact` is mode F only: implicit contact is decided with phase 8's seam"
            " (ADR 232 §9; 232m K1)") in out, out[-2000:]


def test_matrix_free_refuses_a_row():
    """WP-298's matrix-free driver skips admitAnalysis; it must refuse a row too (C9')."""
    cmds = blocks()
    cmds.insert(4, ("mpm", ["mode", "implicit", "-matrixFree"]))
    cmds += [("mpm", ["solver", "matrixFree", "-tol", 1.0e-10, "-newmark", 0.5, 0.25]),
             ("mpm", ["analyze", 1, 1.0e-3])]
    out, steps = _child(cmds)
    assert steps[len(cmds) - 1][0] == "EXC", out[-2000:]
    assert ("`mpm contact` is mode F only: implicit contact is decided with phase 8's seam"
            " (ADR 232 §9; 232m K1)") in out, out[-2000:]


def _refused_step(cmds, tag):
    """The bodies share nodes from the start, so every step is refused: the error line carries
    the K6 / K6a text and the step index, the particles keep their state, and the tallies are a
    refused attempt's (§6: accepted 0, nRefused > 0, every other per-step value 0)."""
    script = cmds + [("mpm", ["particleData", "x"])]
    script += [("mpm", ["analyze", 1, 2.0e-4]) for _ in range(3)]
    script += [("mpm", ["particleData", "x"]), ("mpm", ["debug", "contact"])]
    out, steps = _child(script)
    n = len(cmds)
    err = [ln for ln in out.splitlines() if "ERROR mpm analyze" in ln]
    assert err and tag in err[-1], (tag, out[-2000:])
    for j in range(1, 4):
        assert steps[n + j][0] == "EXC", (j, steps.get(n + j))
    assert steps[n][1] == steps[n + 4][1], "a refused step must leave the particles untouched"
    q = steps[n + 5][1]
    assert q[1] == 0.0 and q[6] > 0.0 and q[10] == 0.0, q
    assert all(q[k] == 0.0 for k in (2, 3, 4, 5, 7, 8, 9, 14, 15)), q
    return err[-1], steps, n


def test_k6a_common_field_against_a_contact_body():
    # body 7, in no row, sits just above body 1: their supports share nodes at once
    cmds = blocks(third=((0.5, 1.5 + 0.0625), (1.5, 2.0)))
    line, steps, n = _refused_step(cmds, "(232m K6a)")
    assert "contact: grid node " in line and "common (bodies 7)" in line and "body 1" in line, line
    assert "(step 1 of this mpm analyze); particles keep their committed state" in line, line


def test_k6_three_fields_at_a_node():
    # three bodies, every pair joined, meeting at one corner node
    cmds = blocks(third=((0.5, 1.5 + 0.0625), (1.5, 2.0)), rows=[(1, 2, 0.3), (1, 7, 0.3),
                                                                (2, 7, 0.3)])
    cmds = [c for c in cmds if not (c[0] == "mpm" and c[1][0] == "body" and c[1][1] == 2)]
    cmds.insert(5, ("mpm", ["body", 2, "box", 1.5 + 0.0625, 0.5, 2.0, 1.5, "-ppc", 2, "-mat", 1,
                            "-rho", 2000.0]))
    line, steps, n = _refused_step(cmds, "(232m K6)")
    assert "fields (" in line and "v1 admits at most two contacting fields per node" in line, line
    assert "(step 1 of this mpm analyze)" in line, line


# --------------------------------------------------------------------------- #
#  C1, C2, C7 smoke                                                            #
# --------------------------------------------------------------------------- #
def test_bodies_that_never_meet_take_the_no_row_path_bit_for_bit():
    a = run(blocks(gap=1.0), k=20)
    b = run(blocks(gap=1.0, contact=False), k=20)
    assert a["tally"][0] == 1.0 and a["tally"][1] == 1.0 and a["tally"][2] == 0.0, a["tally"]
    assert b["tally"][1] == -1.0, b["tally"]
    for f in FIELDS:
        assert a[f] == b[f], f


def test_contact_momentum_swap_and_activity():
    a = run(blocks(), k=80)
    assert a["tally"][10] == 80.0, a["tally"]
    assert a["tally"][11] > 0.0 and a["tally"][13] > 0.0, a["tally"]   # JnCum, WCum
    for d in range(2):
        assert abs(a["p1"][d] - a["p0"][d]) <= 1e-12 * abs(a["p0"][d]), (d, a["p0"], a["p1"])
    s = run(blocks(swap=True), k=80)
    for f in FIELDS:
        assert a[f] == s[f], f


def test_threads_bit_identical_with_contact():
    ops = _ops()
    hw = int(ops.ladrunoThreads(1024))
    ops.ladrunoThreads(1)
    ns = sorted({n for n in (2, 4, min(8, hw)) if 2 <= n <= hw})
    if not ns:
        pytest.skip("this machine has one hardware thread")
    ref = run(blocks(), k=60, record=True)
    assert ref["tally"][2] > 0.0 and ref["nodes"] and ref["grid"], ref["tally"]
    for nt in ns:
        got = run(blocks(), k=60, nthreads=nt, record=True)
        for f in FIELDS + ("tally", "nodes", "grid"):
            assert got[f] == ref[f], (nt, f)


# --------------------------------------------------------------------------- #
#  Amendment 1 (K5'): the extent gap test                                      #
# --------------------------------------------------------------------------- #
def _records(nodes, nd=2):
    L = 13 + 9 * nd
    assert len(nodes) % L == 0, (len(nodes), L)
    return [nodes[k:k + L] for k in range(0, len(nodes), L)]


def test_k5p_gap_open_then_closed():
    """blocks(): the faces start 0.0625 apart (half a cell), so the first steps have approaching
    pair nodes whose extents do not meet: flag 4, no correction, d > 0 last, counted in nGapOpen
    and not in nApproach. Later the gap closes and the corrected nodes all carry d <= 0."""
    nd = 2
    ops = _ops()
    build(ops, blocks())
    ops.mpm("debug", "contact", "record", "on")
    ops.mpm("analyze", 1, 2.0e-4)
    q = _l(ops.mpm("debug", "contact"))
    assert len(q) == 16, q
    recs = _records(_l(ops.mpm("debug", "contact", "nodes")), nd)
    assert len(recs) == q[2] > 0, (len(recs), q)
    open4 = [r for r in recs if r[5] == 4.0]
    assert q[15] == len(open4) > 0, q
    assert q[3] == len([r for r in recs if r[5] in (2.0, 3.0)]), q
    for r in open4:
        rsc = 8 + 6 * nd
        assert r[-1] > 0.0 and r[rsc] > 0.0, r                  # d > 0, v_rn > 0
        assert r[rsc + 1] == r[rsc + 2] == 0.0 and r[-2] == 0.0, r   # t, red, dW
        assert all(v == 0.0 for v in r[rsc + 3:rsc + 3 + nd]), r      # dp
        assert r[rsc + 3 + nd:rsc + 3 + 3 * nd] == r[8 + 3 * nd:8 + 5 * nd], r   # v1 == v0
    corrected = 0
    for _ in range(80):
        ops.mpm("analyze", 1, 2.0e-4)
        for r in _records(_l(ops.mpm("debug", "contact", "nodes")), nd):
            if r[5] in (2.0, 3.0):
                corrected += 1
                assert r[-1] <= 0.0, r
            elif r[5] == 4.0:
                assert r[-1] > 0.0, r
            elif r[5] == 0.0:
                assert r[-1] == 0.0, r
    assert corrected > 0, "the gap never closed"
    q = _l(ops.mpm("debug", "contact"))
    assert q[11] > 0.0, q


# --------------------------------------------------------------------------- #
#  Amendment 2 (K4''): fixed components leave the normal                       #
# --------------------------------------------------------------------------- #
def test_k4pp_symmetry_plane_normal_is_vertical_and_corrected():
    """A half model on `fix xmin x`: block 2 falls onto block 1, both against x = 0. At the pair
    nodes on the plane the raw gradients keep an x part (no mirror mass), but x is held by the
    fix, so K4'' zeroes it: n = (0, +-1) exactly, and the node is corrected once the gap closes
    (with K4' alone n was almost horizontal there and v_rn ~ 0: never corrected, C5's 0.14 h)."""
    nd = 2
    ops = _ops()
    cmds = [("wipe", []), ("model", ["basic", "-ndm", 2, "-ndf", 2]),
            ("nDMaterial", ["ElasticIsotropic", 1, 2.0e7, 0.3]),
            ("mpm", ["grid", 232, "-origin", 0.0, 0.0, "-h", 0.125, "-cells", 8, 16,
                     "-basis", "linear"]),
            ("mpm", ["body", 1, "box", 0.0, 0.5, 0.5, 1.0, "-ppc", 2, "-mat", 1, "-rho", 2000.0]),
            ("mpm", ["body", 2, "box", 0.0, 1.0625, 0.5, 1.5625, "-ppc", 2, "-mat", 1,
                     "-rho", 2000.0]),
            ("mpm", ["velocity", 2, "uniform", 0.0, -5.0]),
            ("mpm", ["fix", "xmin", "x"]), ("mpm", ["contact", 1, 2, "-mu", 0.3])]
    build(ops, cmds)
    ops.mpm("debug", "contact", "record", "on")
    plane, corrected = 0, 0
    for _ in range(100):
        ops.mpm("analyze", 1, 2.0e-4)
        for r in _records(_l(ops.mpm("debug", "contact", "nodes")), nd):
            GA, n = r[8:8 + nd], r[8 + 2 * nd:8 + 3 * nd]
            if GA[0] != 0.0 and n[0] == 0.0 and r[5] != 0.0:   # a plane node: raw x kept, n has none
                plane += 1
                assert abs(n[1]) == 1.0, r
                corrected += r[5] in (2.0, 3.0)
    assert plane > 0, "no pair node on the symmetry plane"
    assert corrected > 0, "the plane's pair nodes were never corrected"
