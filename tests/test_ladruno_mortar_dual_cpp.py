"""WP-270 (D-MORTAR): LadrunoMortarKernel templated on the scalar, linearizePair by dual
numbers, and the consistent normal-contact tangent pairNormalTangent.

Compiles tests/ladruno_mortar_dual_check.cpp (pure: SRC/domain/contact/LadrunoMortarKernel.h,
LadrunoContactProjection.h and SRC/material/nD/LadrunoDual.h) with g++ -ffp-contract=off and
asserts:

  * BITS / DVAL / PROJ: the double path is bit-identical to a VERBATIM copy of the pre-WP kernel
    (2400 random pairs, every facet kind and rule order, the -1 and -2 statuses included); the
    dual run's value part equals the double run bit for bit; the templated master projection
    equals LadrunoContactProjection::projectFull bit for bit;
  * LIN: linearizePair's dD, dM, dg~, darea, dn, dxi_s, dxi_m, dn_gp, dgN equal a 4th-order
    central FD on inclined, curved (cylinder / sphere facets) and partially overlapping pairs, and
    a 2nd-order one on a quad8-quad8 pair (48 directions: two Dual<24> chunks);
  * ORACLE: the dual tangent equals a 4th-order central FD of the pair's normal residual (the
    LadrunoContactFE C2.2 force) at round-off, on the same states plus the ALM, mixed-active and
    ADR-159 smoothed-law variants; the shipped penalty Gram misses it by GRAM_DROP_MIN or more;
  * MUT (break-the-gate): the tangent without dn, without p*dD / p*dM, without da, and the Gram
    itself all miss the FD;
  * KINK / KJUMP: the clip-topology events. A vertex crossing an edge line is C1 (the dual
    matches both sides); a matched (edge-on-edge) state is a real kink (the one-sided slopes
    differ); a non-affine pair's residual JUMPS across a vertex event by the quadrature error
    (the fan centroid is the vertex mean). Pinned so a change to either is seen.
Skipped if no C++ compiler is available.
"""
import os
import shutil
import subprocess
import tempfile

import pytest

from _cxx import cxx_runtime_flags  # WP-199: static GCC runtime on Windows

pytestmark = [pytest.mark.zone_a, pytest.mark.t1]

_HERE = os.path.dirname(os.path.abspath(__file__))
_SRC = os.path.normpath(os.path.join(_HERE, "..", "SRC"))

ORACLE_CASES = {"inclined_quad", "inclined_tri_quad", "curved_cyl_quad", "curved_sphere_tri",
                "partial_quad_quad", "partial_tri_tri", "alm_inclined_quad", "mixed_active_quad",
                "smooth_law_quad"}
FD_H = 5e-4             # the oracle's FD step (facets ~1 long)
ORACLE_TOL = 1e-9       # measured <= 2.6e-11
WARP_TOL = 1e-8         # measured 8.3e-12 (warped master: the projection's IFT carries d.x_,xi-eta)
LIN_TOL = 1e-7          # measured <= 4.7e-9 (dxi_m: the FD of a 1e-12-converged projection)
LIN8_TOL = 1e-6         # quad8-quad8, two Dual<24> chunks, 2nd-order FD at h = 1e-7 (the ADR-78
                        # midside guard forbids a larger step): measured <= 1.1e-7 (dxi_m), dD 3.5e-9
GRAM_DROP_MIN = 1e-2    # measured 2.7e-2 .. 1.8e-1
MUT_FLOOR = 1e-3        # measured >= 8.2e-3


@pytest.fixture(scope="module")
def run():
    gpp = shutil.which("g++") or shutil.which("c++") or shutil.which("clang++")
    if gpp is None:
        # Zone-A (GitHub Actions, Ubuntu) has g++: there this check is the ONLY guard that the
        # mortar kernel's projectFullT copy equals LadrunoContactProjection::projectFull, so a
        # missing compiler must fail it, never skip it (WP-270 review m7).
        if os.environ.get("GITHUB_ACTIONS") == "true":
            pytest.fail("no C++ compiler on the CI runner: the WP-270 bit-identity/PROJ gate cannot run")
        pytest.skip("no C++ compiler available")
    src = os.path.join(_HERE, "ladruno_mortar_dual_check.cpp")
    with tempfile.TemporaryDirectory() as td:
        exe = os.path.join(td, "lmd.exe")
        cc = subprocess.run([gpp, "-O2", "-std=c++17", "-ffp-contract=off", "-Wall",
                             "-I", os.path.join(_SRC, "domain", "contact"),
                             "-I", os.path.join(_SRC, "material", "nD"),
                             src, "-o", exe, *cxx_runtime_flags()],
                            stdin=subprocess.DEVNULL, capture_output=True, text=True)
        assert cc.returncode == 0, f"g++ failed:\n{cc.stderr}"
        rr = subprocess.run([exe], stdin=subprocess.DEVNULL, capture_output=True, text=True)
        assert rr.returncode == 0, f"run failed:\n{rr.stderr}"
    out = {"BITS": None, "DVAL": None, "PROJ": None, "ORACLE": {}, "WARP": {}, "LIN": {},
           "MUT": {}, "KINK": {}, "KJUMP": {}, "FAIL": [], "DONE": False}
    for line in rr.stdout.splitlines():
        p = line.split()
        if not p:
            continue
        k = p[0]
        if k in ("BITSFAIL", "DVALFAIL"):
            out["FAIL"].append(line)
        elif k == "BITS":
            out["BITS"] = (int(p[1]), int(p[2]), int(p[4]), int(p[6]), int(p[8]))
        elif k == "DVAL":
            out["DVAL"] = (int(p[1]), int(p[2]))
        elif k == "PROJ":
            out["PROJ"] = (int(p[1]), int(p[2]), int(p[4]), int(p[6]))
        elif k in ("ORACLE", "WARP"):
            d = {p[i]: float(p[i + 1]) for i in range(2, len(p) - 1, 2)}
            out[k][p[1]] = d
        elif k == "LIN":
            out["LIN"][p[1]] = {p[i]: float(p[i + 1]) for i in range(2, len(p) - 1, 2)}
        elif k == "MUT":
            out["MUT"][(p[1], p[2])] = float(p[3])
        elif k == "KINK":
            out["KINK"][p[1]] = {p[i]: float(p[i + 1]) for i in range(2, len(p) - 1, 2)}
        elif k == "KJUMP":
            out["KJUMP"][(p[1], float(p[3]))] = float(p[5])
        elif k == "DONE":
            out["DONE"] = True
    assert out["DONE"], rr.stdout[-2000:]
    return out


def test_double_path_is_bit_identical_to_the_pre_wp_kernel(run):
    assert not run["FAIL"], run["FAIL"][:5]
    n, ok, s0, s1, s2 = run["BITS"]
    assert n == ok == 2400
    assert s0 >= 1000 and s1 >= 50 and s2 >= 50, "the population must visit 0 / -1 / -2"
    n, ok = run["DVAL"]
    assert n == ok == 2400, "value(dual) differs from the double path"
    n, ok, nout, nfail = run["PROJ"]
    assert n == ok == 4000, "projectFullT<double> drifted from LadrunoContactProjection::projectFull"
    assert nout >= 100 and nfail >= 10


def test_linearizePair_matches_fd(run):
    assert set(run["LIN"]) == ORACLE_CASES | {"warped_master_quad", "quad8_quad8"}
    assert run["LIN"]["quad8_quad8"]["chunks"] == 2.0, "the quad8 case must exercise two chunks"
    for case, d in run["LIN"].items():
        assert d["topo"] == 1.0, f"{case}: the FD stencil changed the clip topology"
        tol = LIN8_TOL if case == "quad8_quad8" else LIN_TOL
        for q in ("dD", "dM", "dg", "dA", "dn", "dxiS", "dxiM", "dnGP", "dgN"):
            assert d[q] <= tol, f"{case}: {q} off by {d[q]:.3e}"


def test_dual_tangent_matches_fd_of_the_mortar_residual(run):
    assert set(run["ORACLE"]) == ORACLE_CASES
    for case, d in run["ORACLE"].items():
        assert d["st"] == 0 and d["nact"] >= 1, case
        assert d["kinkdist"] >= 4 * FD_H, f"{case}: oracle state too close to a clip event"
        assert d["err"] <= ORACLE_TOL, f"{case}: dual tangent vs FD {d['err']:.3e}"
        # what the shipped penalty Gram drops (its distance from the consistent tangent)
        assert d["gram_drop"] >= GRAM_DROP_MIN, f"{case}: the Gram is too close ({d['gram_drop']:.3e})"
        assert d["asym"] > 1e-3, f"{case}: the consistent mortar tangent is not symmetric"
    w = run["WARP"]["warped_master_quad"]
    assert w["err"] <= WARP_TOL, f"warped master: {w['err']:.3e}"


def test_mutants_missing_a_term_fail(run):
    """Break-the-gate: each dropped term (dn, p*dD/p*dM, da) and the shipped Gram miss the FD."""
    muts = run["MUT"]
    assert {c for c, _ in muts} == ORACLE_CASES
    for (case, m), err in muts.items():
        assert err >= MUT_FLOOR, f"{case}/{m}: a mutant matched the FD ({err:.3e})"
    for case in ORACLE_CASES:
        assert muts[(case, "gram")] >= 1e6 * run["ORACLE"][case]["err"]


def test_clip_topology_events_are_pinned(run):
    k = run["KINK"]
    v = k["kink_vertex_on_edge"]
    assert v["err_fwd"] <= 1e-8 and v["err_bwd"] <= 1e-8, "a vertex-on-edge event is C1"
    m = k["kink_matched_quad"]
    assert m["jump"] >= 1e-3, "a matched (edge-on-edge) state must show its kink"
    assert m["one_side"] <= 1e-4, "per direction the dual follows (nearly) one side"
    j = run["KJUMP"]
    assert j[("affine_tri_tri", 1e-9)] <= 1e-7, "an affine pair's residual is continuous"
    assert j[("nonaffine_quad", 1e-9)] >= 1e-6, "the non-affine fan-centroid jump disappeared"
