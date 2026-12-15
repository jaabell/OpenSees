"""WP-232m (program #1075, phase 7): the engine side's pre-registered gates C2, C3, C6, C7, C8, C9'.

The gates and their bands are `.claude/skills/ladruno-mpm/references/wp-briefs.md` "232m" (gate
table and Round-1 rulings); the spec is tests/mpm_contact_interface.md. C0 (the oracle), C4 and
C5 are 232m-V's and live in their own files. No band here was set after a run.

* **C2 momentum and symmetry.** The `impact_discs_2d` deck (tests/mpm_cases.txt, through the
  232c harness) with `mpm contact 1 2 -mu 0`: total momentum (an exact `math.fsum` of m v) is
  conserved to rel 1e-13 of sum |m v| at every step; swapping the two bodies' labels (same seeding
  order, so the same particle storage) gives the same particle states to rel 1e-13.
* **C3 separation.** The same impact: the centres' normal relative velocity changes sign, and no
  particle of one disc is inside the other's particle cloud by more than 0.5 h at any step (h =
  R/4). At h = R/8 and R/16 (orchestrator ruling, 2026-12-04, made before any engine number for
  these gates; it replaces the strict-xfail "contact e beats single-field e", whose premise was
  wrong: frictionless elastic discs conserve energy and rebound with e < 1 because vibration stays
  trapped, and single-field MPM is no reference for e, its shared field cushions the impact over
  ~2 h and excites less vibration):
  - separation without bonding: vrel changes sign, no pair node is corrected (nApproach +
    nApproach2 = 0) in the last 10 % of the steps, and the particle extents end apart along the
    centre line (min_B x.n - max_A x.n - 2 w > 0, w = h / (2 ppc));
  - e converges: |e(R/16) - e(R/8)| <= 0.5 |e(R/8) - e(R/4)|;
  - energy GUARD, not a precision claim: |E_end / E0 - 1| <= 0.05 (E = kinetic + strain,
    1/2 sum V sigHat . epsHat; sigma0 = 0). The band was set AFTER seeing the oracle's +2.7 % at
    R/16; it guards against a loss or a blow-up only. Energy growth with refinement is a v1 open
    finding, filed as a follow-up issue.
  - reported only (never gated): e with contact and single-field, E_end / E0 of both, the rigid
    KE fraction, K9 W_cum / KE0.
  The oracle (tests/mpm_contact_reference.py, Amendments 1-2), R/4 . R/8 . R/16: contact e 0.775 .
  0.886 . 0.899, E_end/E0 0.949 . 1.009 . 1.027; single-field e 0.929 . 0.944 . 0.929, E_end/E0
  1.003 . 1.006 . 1.011; contact corrections end 0.58-0.66 s after the sign change.
* **C6 3D.** A cube thrown down onto a FREE block (no grid condition anywhere: the K3a ruling),
  mu 0.3, with a tangential velocity so that friction acts: momentum rel 1e-13 every step,
  interpenetration <= 0.5 h (measured as in C3), 1/2/4/8 threads bit-identical. No gravity, so
  "momentum exact" means a constant: the cube arrives at its drop speed.
* **C7 threads.** 1/2/4/8 threads bit-identical to 1 on C2, the C4 set-up (the ruling's incline
  with its slab, a shortened run), C6, a shuffled-particle contact case, and a `bspline3` C2 (Q1).
* **C8 refusals** not already in test_ladruno_mpm_contact_engine.py: route S, and K6a's second
  case (two contact fields with no row between them). The "contact row (A, B): body b has no
  particle" refusal at `mpm analyze` cannot be reached through the command set in v1: a row needs
  a particle of each body when it is given, mode F only ever adds particles, `mpm reset` restores
  the same particles, and `database restore` brings back the rows with the very particles they
  were given with (WP-301: a mode-F pack v6 carries both). It stays as a guard.
* **C9'.** The `mpm contact`-in-mode-A refusal at the first `mpm analyze` is
  test_ladruno_mpm_contact_engine.py::test_mode_a_refuses_a_row; the mode-A restart tests run
  unchanged (test_ladruno_mpm_soil_restart.py and the lifecycle / contracts files).

Interpenetration measure (C3, C6). With n the unit vector from body A's centre toward body B's,
w = h / (2 ppc) the particle half-spacing, and a particle q of B "covering" a particle p of A when
the lateral distance |(x_q - x_p) - ((x_q - x_p).n) n| <= w sqrt(ndm - 1) (q's column contains p),
the depth of p in B's cloud is  (x_p - x_f).n + w,  x_f the covering q with the smallest x.n (B's
face nearest A on that column is at x_f.n - w). The same with A and B exchanged; the gate takes
the larger depth over both bodies and every particle, every step.

Measured wall time (nmb box, 24 threads, build 32b1d5cd3): about 75 s for the file, of which the C3
R/16 pair is 40 s and R/8 10 s; nothing here is slow-tier.
"""
from __future__ import annotations

import math
import random
import sys
from pathlib import Path

import pytest

TESTS = Path(__file__).resolve().parent
sys.path.insert(0, str(TESTS))
import ladruno_mpm_harness as H  # noqa: E402
from test_ladruno_mpm_contact_engine import _child, _refused_step, blocks  # noqa: E402

np = pytest.importorskip("numpy")

pytestmark = pytest.mark.zone_a

FIELDS = ("x", "v", "V", "F", "sig")
R_DISC = 0.2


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


def _a(ops, f, nd=None):
    v = np.array(_l(ops.mpm("particleData", f)))
    return v.reshape(-1, nd) if nd else v


def _thread_counts():
    ops = _ops()
    hw = int(ops.ladrunoThreads(8))          # clamped to the box's hardware threads
    ops.ladrunoThreads(1)
    return [n for n in (2, 4, 8) if n <= hw]


@pytest.fixture(autouse=True)
def _one_thread_after():
    yield
    try:
        from _testbed import ops
        ops.ladrunoThreads(1)
    except Exception:
        pass


# --------------------------------------------------------------------------- #
#  Models                                                                      #
# --------------------------------------------------------------------------- #
def discs(div=4, contact=True, mu=0.0, swap=False, basis=None):
    """The `impact_discs_2d` deck at h = R / div (the deck itself is div = 4), its own dt and
    steps. `swap` relabels body 1 <-> 2 in the same seeding order."""
    c = H.case_by_name("impact_discs_2d")
    h = R_DISC / div
    c["h"], c["cells"] = h, [int(round(1.0 / h))] * 2
    if basis is not None:
        c["basis"] = basis
    cmds = H.setup_commands(c)
    if swap:
        def relabel(name, args):
            if name == "mpm" and args[0] in ("body", "velocity"):
                return name, [args[0], 3 - int(args[1]), *args[2:]]
            return name, args
        cmds = [relabel(n, a) for n, a in cmds]
    if contact:
        cmds.append(("mpm", ["contact", 1, 2, "-mu", mu]))
    return cmds, c["dt"], c["steps"], h


def cube_on_block(contact=True, mu=0.3, basis="gimp"):
    """C6: a 0.4 m cube 0.3 m (three cells) above a free 0.8 x 0.8 x 0.4 block, thrown down at
    1 m/s with 0.2 m/s sideways (mu v_n > v_t: the friction rule acts). No gravity, no fix, no
    wall, mass cutoff 0: nothing but the contact acts on the total momentum."""
    return [("wipe", []), ("model", ["basic", "-ndm", 3, "-ndf", 3]),
            ("nDMaterial", ["ElasticIsotropic", 1, 1.0e5, 0.3]),
            ("mpm", ["grid", 232, "-origin", 0.0, 0.0, 0.0, "-h", 0.1, "-cells", 12, 12, 16,
                     "-basis", basis]),
            ("mpm", ["body", 1, "box", 0.4, 0.4, 0.9, 0.8, 0.8, 1.3, "-ppc", 2, "-mat", 1,
                     "-rho", 1000.0]),
            ("mpm", ["body", 2, "box", 0.2, 0.2, 0.2, 1.0, 1.0, 0.6, "-ppc", 2, "-mat", 1,
                     "-rho", 1000.0]),
            ("mpm", ["velocity", 1, "uniform", 0.2, 0.0, -1.0]),
            ("mpm", ["massCutoff", 0.0])] + (
        [("mpm", ["contact", 1, 2, "-mu", mu])] if contact else [])


def c4_setup():
    """The C4 set-up as the Round-1 ruling states it (incline_slide_2d + an elastic slab, body 2,
    fix ymin xy / xmin x / xmax x, both bodies E 1e7 nu 0.3 rho 1000 ppc 2, gimp, damping 0)."""
    return [("wipe", []), ("model", ["basic", "-ndm", 2, "-ndf", 2]),
            ("nDMaterial", ["ElasticIsotropic", 1, 1.0e7, 0.3]),
            ("mpm", ["grid", 232, "-origin", 0.0, 0.0, "-h", 0.1, "-cells", 50, 10,
                     "-basis", "gimp"]),
            ("mpm", ["body", 1, "box", 0.5, 0.4, 1.5, 0.8, "-ppc", 2, "-mat", 1, "-rho", 1000.0]),
            ("mpm", ["body", 2, "box", 0.0, 0.0, 5.0, 0.4, "-ppc", 2, "-mat", 1, "-rho", 1000.0]),
            ("mpm", ["fix", "ymin", "xy"]), ("mpm", ["fix", "xmin", "x"]),
            ("mpm", ["fix", "xmax", "x"]),
            ("mpm", ["gravity", 4.99999999999999911e+00, -8.66025403784438730e+00]),
            ("timeSeries", ["Path", 9001, "-time", 0.0, 0.2, 1.0e9, "-values", 0.0, 1.0, 1.0]),
            ("mpm", ["timeSeries", 9001]), ("mpm", ["damping", "local", 0.0]),
            ("mpm", ["flip", 1.0]), ("mpm", ["contact", 1, 2, "-mu", 0.3])]


def shuffled_blocks(seed=2321):
    """test_ladruno_mpm_contact_engine.blocks() with its two bodies' particles given one by one,
    interleaved in a seeded random order: the storage order is spatially incoherent and the two
    fields' particles alternate in it (the per-field gather filter at its busiest)."""
    hs, rho = 0.0625, 2000.0
    pts = []
    for body, (x0, y0) in ((1, (0.5, 0.5)), (2, (1.5625, 0.625))):
        pts += [(body, x0 + (i + 0.5) * hs, y0 + (j + 0.5) * hs) for j in range(16) for i in range(16)]
    random.Random(seed).shuffle(pts)
    cmds = [c for c in blocks() if not (c[0] == "mpm" and c[1][0] in ("body", "contact"))]
    at = next(n for n, c in enumerate(cmds) if c[0] == "mpm" and c[1][0] == "grid") + 1
    cmds[at:at] = [("mpm", ["particle", p, b, 1, rho, hs * hs, "-x", x, y, "-lp", hs / 2, hs / 2])
                   for p, (b, x, y) in enumerate(pts)]
    cmds.append(("mpm", ["contact", 1, 2, "-mu", 0.3]))
    return cmds


# --------------------------------------------------------------------------- #
#  Measures                                                                    #
# --------------------------------------------------------------------------- #
def momentum(m, v):
    """Exact (fsum) total momentum and its scale sum |m v|."""
    nd = v.shape[1]
    mv = m[:, None] * v
    return [math.fsum(mv[:, d]) for d in range(nd)], math.fsum(np.sqrt((mv * mv).sum(axis=1)))


def depth_into(xa, xb, n, w):
    """The largest depth of a particle of A inside B's cloud along n (A -> B); see the module
    docstring. Negative when no particle of A is inside (only candidates near B are scanned)."""
    nd = xa.shape[1]
    sa, sb = xa @ n, xb @ n
    ca = xa[sa >= sb.min() - 12.0 * w]              # within ~3 h of the other's face
    cb = xb[sb <= sa.max() + 12.0 * w]
    if len(ca) == 0 or len(cb) == 0:
        return -math.inf
    D = cb[None, :, :] - ca[:, None, :]
    s = D @ n                                       # (x_q - x_p).n
    lat = np.linalg.norm(D - s[..., None] * n, axis=2)
    cover = lat <= w * math.sqrt(nd - 1) * (1.0 + 1e-12)
    s = np.where(cover, s, np.inf)
    smin = s.min(axis=1)                            # (x_f - x_p).n per p, inf if uncovered
    ok = np.isfinite(smin)
    return float((-smin[ok] + w).max()) if ok.any() else -math.inf


def penetration(xa, xb, n, w):
    return max(depth_into(xa, xb, n, w), depth_into(xb, xa, -n, w))


# --------------------------------------------------------------------------- #
#  Runners                                                                     #
# --------------------------------------------------------------------------- #
def build(ops, cmds):
    for name, args in cmds:
        getattr(ops, name)(*H._py_args(args))


def run_pair(cmds, dt, steps, h, ppc=2, nthreads=1, track=True, normal=None, snap_every=0):
    """Two bodies, A = body 1 and B = body 2 by their particles' body ids. Per step (when
    `track`): the momentum drift, the centres' normal relative velocity, the interpenetration and
    the tallies' nApproach (for K5). `normal`: a fixed n (else the centres' direction)."""
    ops = _ops()
    build(ops, cmds)
    ops.ladrunoThreads(nthreads)
    nd = int(cmds[1][1][cmds[1][1].index("-ndm") + 1])
    m = _a(ops, "m")
    body = _a(ops, "body")
    A, B = body == 1, body == 2
    MA, MB = math.fsum(m[A]), math.fsum(m[B])
    w = h / (2.0 * ppc)
    v = _a(ops, "v", nd)
    p0, scale = momentum(m, v)
    out = {"p0": p0, "scale": scale, "ke0": 0.5 * math.fsum(m * (v * v).sum(axis=1)), "drift": 0.0, "pen": -math.inf, "pen_step": -1,
           "vrel": [], "k5_gap": None, "k5_step": None, "snaps": [], "stopped": None, "corr": []}
    out["E0"] = out["ke0"] + _strain_energy(ops)

    def centres(x, v):
        cA = (m[A, None] * x[A]).sum(0) / MA
        cB = (m[B, None] * x[B]).sum(0) / MB
        vA = (m[A, None] * v[A]).sum(0) / MA
        vB = (m[B, None] * v[B]).sum(0) / MB
        n = normal if normal is not None else (cB - cA) / np.linalg.norm(cB - cA)
        return n, float((vB - vA) @ n)

    x = _a(ops, "x", nd)
    _, vr0 = centres(x, v)
    out["vrel"].append(vr0)
    for s in range(steps):
        try:
            ops.mpm("analyze", 1, dt)
        except Exception:
            out["stopped"] = s
            break
        if not track:
            continue
        xprev = x
        x, v = _a(ops, "x", nd), _a(ops, "v", nd)
        p, _ = momentum(m, v)
        out["drift"] = max(out["drift"], math.sqrt(sum((p[d] - p0[d]) ** 2 for d in range(nd))))
        n, vr = centres(x, v)
        out["vrel"].append(vr)
        pen = penetration(x[A], x[B], n, w)
        if pen > out["pen"]:
            out["pen"], out["pen_step"] = pen, s + 1
        tl = _l(ops.mpm("debug", "contact"))
        out["corr"].append(tl[3] + tl[14])               # corrected pair nodes, both projections
        if out["k5_step"] is None and tl[3] > 0.0:
            # the first step with an approaching pair node: the clouds' face gap at its start
            sa, sb = xprev[A] @ n, xprev[B] @ n
            out["k5_step"], out["k5_gap"] = s + 1, float(sb.min() - sa.max() - 2.0 * w)
        if snap_every and (s + 1) % snap_every == 0:
            out["snaps"].append({f: _l(ops.mpm("particleData", f)) for f in FIELDS})
    out["end"] = {f: _l(ops.mpm("particleData", f)) for f in FIELDS}
    x, v = _a(ops, "x", nd), _a(ops, "v", nd)
    out["E1"] = 0.5 * math.fsum(m * (v * v).sum(axis=1)) + _strain_energy(ops)
    rig = 0.0
    for sel, M in ((A, MA), (B, MB)):
        vc = (m[sel, None] * v[sel]).sum(0) / M
        rig += 0.5 * M * float(vc @ vc)
    out["rigid_ke"] = rig
    n_end, _ = centres(x, v)
    out["gap_end"] = float((x[B] @ n_end).min() - (x[A] @ n_end).max() - 2.0 * w)
    out["tally"] = _l(ops.mpm("debug", "contact"))
    out["nodes"] = _l(ops.mpm("debug", "contact", "nodes"))
    ops.ladrunoThreads(1)
    return out


def restitution(r):
    return -r["vrel"][-1] / r["vrel"][0]


def _strain_energy(ops):
    """1/2 sum V sigHat . epsHat (Voigt: tensor-shear stress, engineering-shear strain, so the
    dot is the work); exact for an elastic body with zero initial stress."""
    V = np.array(_l(ops.mpm("particleData", "V")))
    sh = np.array(_l(ops.mpm("particleData", "sigHat"))).reshape(V.size, -1)
    eh = np.array(_l(ops.mpm("particleData", "epsHat"))).reshape(V.size, -1)
    return 0.5 * math.fsum(V * (sh * eh).sum(axis=1))


def run_plain(cmds, dt, steps, nthreads, record=True):
    """C7: K steps at n threads; every particle array, the tallies and the dumps."""
    ops = _ops()
    build(ops, cmds)
    if record:
        ops.mpm("debug", "contact", "record", "on")
    ops.ladrunoThreads(nthreads)
    x0 = _l(ops.mpm("particleData", "x"))
    for _ in range(steps):
        ops.mpm("analyze", 1, dt)
    out = {f: _l(ops.mpm("particleData", f)) for f in FIELDS}
    out["moved"] = max(abs(a - b) for a, b in zip(out["x"], x0))
    for k in ("", "nodes", "grid"):
        out["dbg" + k] = _l(ops.mpm("debug", "contact", *([k] if k else [])))
    ops.ladrunoThreads(1)
    return out


def _rel_close(a, b, rel):
    a, b = np.array(a), np.array(b)
    scale = max(float(np.abs(a).max()), 1e-300)
    return float(np.abs(a - b).max()) <= rel * scale, float(np.abs(a - b).max()) / scale


# --------------------------------------------------------------------------- #
#  C2                                                                          #
# --------------------------------------------------------------------------- #
@pytest.fixture(scope="module")
def c2_runs():
    cmds, dt, steps, h = discs()
    a = run_pair(cmds, dt, steps, h, snap_every=500)
    cmds, dt, steps, h = discs(swap=True)
    b = run_pair(cmds, dt, steps, h, snap_every=500)
    return a, b, h


def test_c2_momentum_every_step(c2_runs):
    a, _, _ = c2_runs
    assert a["stopped"] is None, a["stopped"]
    assert a["tally"][12] > 0.0 or a["tally"][11] > 0.0, a["tally"]       # the contact acted
    print(f"\nC2 momentum: max |P - P0| / sum|mv| = {a['drift'] / a['scale']:.3e}")
    assert a["drift"] <= 1e-13 * a["scale"], (a["drift"], a["scale"])


def test_c2_label_swap(c2_runs):
    a, b, _ = c2_runs
    worst, bits = 0.0, True
    for sa, sb in zip(a["snaps"] + [a["end"]], b["snaps"] + [b["end"]]):
        for f in FIELDS:
            ok, r = _rel_close(sa[f], sb[f], 1e-13)
            worst, bits = max(worst, r), bits and sa[f] == sb[f]
            assert ok, (f, r)
    print(f"\nC2 swap: worst rel {worst:.3e}, bit-identical {bits}")


# --------------------------------------------------------------------------- #
#  C3                                                                          #
# --------------------------------------------------------------------------- #
def test_c3_separation_and_interpenetration(c2_runs):
    a, _, h = c2_runs
    vr = a["vrel"]
    assert vr[0] < 0.0, vr[0]
    flip = next((k for k, v in enumerate(vr) if v > 0.0), None)
    print(f"\nC3 (h = R/4): vrel0 {vr[0]:.6g}, sign change at step {flip}, vrel_end {vr[-1]:.6g}, "
          f"e = {restitution(a):.4f}; max depth {a['pen'] / h:.4f} h at step {a['pen_step']}; "
          f"K5: first approach at step {a['k5_step']}, face gap {a['k5_gap']} "
          f"({(a['k5_gap'] or 0.0) / h:.3f} h)")
    cmds, dt, steps, _ = discs(contact=False)
    s = run_pair(cmds, dt, steps, h)
    print(f"C3 (h = R/4) reported: e single-field {restitution(s):.4f}; K9 WCum / KE0 "
          f"{a['tally'][13] / a['ke0']:.4f}")
    assert flip is not None, "the discs never separate"
    assert a["pen"] <= 0.5 * h, (a["pen"] / h, a["pen_step"])


@pytest.fixture(scope="module")
def c3_runs(c2_runs):
    """Contact at R/4 (C2's run), R/8, R/16; single-field at R/8, R/16 (reported only)."""
    out = {("c", 4): c2_runs[0]}
    for div in (8, 16):
        for contact in (True, False):
            cmds, dt, steps, h = discs(div=div, contact=contact)
            r = run_pair(cmds, dt, steps, h)
            r["h"] = h
            out[("c" if contact else "s", div)] = r
    for div in (4, 8, 16):
        c, s_ = out[("c", div)], out.get(("s", div))
        print(f"\nC3 (h = R/{div}) reported: e contact {restitution(c):.4f}"
              + (f", single-field {restitution(s_):.4f}" if s_ else "")
              + f"; E_end/E0 contact {c['E1'] / c['E0']:.4f}"
              + (f", single-field {s_['E1'] / s_['E0']:.4f}" if s_ else "")
              + f"; rigid KE / KE0 {c['rigid_ke'] / c['ke0']:.4f}; K9 WCum / KE0 "
              f"{c['tally'][13] / c['ke0']:.4f}")
    return out


@pytest.mark.parametrize("div", [8, 16])
def test_c3_separates_without_bonding(c3_runs, div):
    r = c3_runs[("c", div)]
    assert r["stopped"] is None, r["stopped"]
    vr = r["vrel"]
    assert vr[0] < 0.0 and any(v > 0.0 for v in vr), "the discs never separate"
    tail = r["corr"][-max(1, len(r["corr"]) // 10):]
    last = max((k + 1 for k, c in enumerate(r["corr"]) if c > 0.0), default=None)
    print(f"\nC3 (h = R/{div}): last corrected step {last} of {len(r['corr'])}; end gap "
          f"{r['gap_end'] / r['h']:.3f} h")
    assert not any(c > 0.0 for c in tail), f"corrections in the last 10 % (last at step {last})"
    assert r["gap_end"] > 0.0, r["gap_end"]


def test_c3_restitution_converges(c3_runs):
    e4, e8, e16 = (restitution(c3_runs[("c", d)]) for d in (4, 8, 16))
    print(f"\nC3 e: R/4 {e4:.4f}, R/8 {e8:.4f}, R/16 {e16:.4f}")
    assert abs(e16 - e8) <= 0.5 * abs(e8 - e4), (e4, e8, e16)


@pytest.mark.parametrize("div", [8, 16])
def test_c3_energy_guard(c3_runs, div):
    """A guard against a loss or a blow-up, NOT a precision claim; the band was set after the
    oracle's +2.7 % at R/16 was seen (module docstring)."""
    c, s_ = c3_runs[("c", div)], c3_runs[("s", div)]
    rc, rs = c["E1"] / c["E0"], s_["E1"] / s_["E0"]
    print(f"\nC3 (h = R/{div}) energy: E_end/E0 contact {rc:.4f}, single-field {rs:.4f}")
    assert abs(rc - 1.0) <= 0.05, rc


# --------------------------------------------------------------------------- #
#  C6                                                                          #
# --------------------------------------------------------------------------- #
C6_DT, C6_STEPS, C6_H = 1.0e-3, 450, 0.1


def test_c6_cube_on_free_block():
    r = run_pair(cube_on_block(), C6_DT, C6_STEPS, C6_H, normal=np.array([0.0, 0.0, -1.0]))
    assert r["stopped"] is None, r["stopped"]
    assert r["tally"][11] > 0.0 and r["tally"][12] > 0.0, r["tally"]    # normal and friction
    print(f"\nC6: momentum {r['drift'] / r['scale']:.3e}, max depth {r['pen'] / C6_H:.4f} h at "
          f"step {r['pen_step']}, vrel {r['vrel'][0]:.4g} -> {r['vrel'][-1]:.4g}, "
          f"JnCum {r['tally'][11]:.4g} JtCum {r['tally'][12]:.4g}; K5 face gap "
          f"{(r['k5_gap'] or 0.0) / C6_H:.3f} h at step {r['k5_step']}")
    assert r["drift"] <= 1e-13 * r["scale"], (r["drift"], r["scale"])
    assert r["pen"] <= 0.5 * C6_H, (r["pen"] / C6_H, r["pen_step"])


# --------------------------------------------------------------------------- #
#  C7 (C6's thread gate is the c6 entry)                                       #
# --------------------------------------------------------------------------- #
def _c2(basis=None):
    cmds, dt, steps, _ = discs(basis=basis)
    return cmds, dt, steps


C7 = {
    "c2_gimp": lambda: _c2(),
    "c2_bspline3": lambda: _c2("bspline3"),
    "c4_incline_slab": lambda: (c4_setup(), 2.0e-4, 1500),
    "c6_cube_block": lambda: (cube_on_block(), C6_DT, C6_STEPS),
    "shuffled_blocks": lambda: (shuffled_blocks(), 2.0e-4, 80),
}


@pytest.mark.parametrize("name", sorted(C7))
def test_c7_threads_bit_identical(name):
    ns = _thread_counts()
    if not ns:
        pytest.skip("one hardware thread")
    cmds, dt, steps = C7[name]()
    ref = run_plain(cmds, dt, steps, 1)
    assert ref["moved"] > 0.0 and ref["dbg"][13] > 0.0, (name, ref["dbg"])   # WCum: contact acted
    for nt in ns:
        got = run_plain(cmds, dt, steps, nt)
        for f in FIELDS + ("dbg", "dbgnodes", "dbggrid"):
            assert got[f] == ref[f], (name, nt, f)


# --------------------------------------------------------------------------- #
#  C8                                                                          #
# --------------------------------------------------------------------------- #
def test_c8_route_s_refuses_a_row():
    cmds = blocks() + [("mpm", ["pfix", "ymax", 0.0]), ("mpm", ["analyze", 1, 2.0e-4])]
    out, steps = _child(cmds)
    assert steps[len(cmds) - 1][0] == "EXC", out[-2000:]
    assert ("ERROR mpm analyze -- `mpm contact` is refused with a two-phase body, a plate, pfix or"
            " a traction in route S (the u-p step carries one velocity field)") in out, out[-2000:]


def test_c8_k6a_two_contact_fields_without_a_row():
    # body 7 touches body 2; rows (1, 2) and (1, 7) make both contact fields, with no row (2, 7)
    cmds = blocks(third=((2.625, 0.625), (3.0, 1.625)), rows=[(1, 2, 0.3), (1, 7, 0.3)])
    line, _, _ = _refused_step(cmds, "(232m K6a)")
    assert "with no `mpm contact` row between them (body 2, body 7)" in line, line
    assert "(step 1 of this mpm analyze)" in line, line
