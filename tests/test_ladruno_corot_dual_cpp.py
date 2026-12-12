"""WP-269 (D-COROT): the SolidTransformationCorot consistent tangent by
Dual<3n>, checked WITHOUT building OpenSees.

Compiles tests/ladruno_corot_dual_check.cpp (pure: it includes only
SRC/element/solidTransformation/LadrunoCorotKernel.h, LadrunoCorotLever.h (WP-276) and
SRC/material/nD/LadrunoDual.h), runs it and asserts every gate it prints:

  A  bit-identity of the double path: corotFrame / corotLocalize / corotForce
     <double> against a verbatim copy of the pre-WP-269 SolidTransformationCorot
     code (R, the centred clouds, Gamma, u_d, f, the aliased f), H8 and Tet10;
  B  polarRotation<Dual<9>> (closed form at the converged point) vs FD;
  C  the Dual<24> (H8) / Dual<30> (Tet10) Jacobian of the element force = a
     central FD on a plateau, on large-rotation, near-pi, large-strain, plastic
     and small-strain states; the production corotConsistentTangent<N> = the
     oracle; elastic symmetry;
  D  the deferred-term table, the remainder proven = the rotational lever
     Gamma^T W Gamma;
  E  break-the-gate: the shipped v2.0 tangent and two term-dropping mutants fail;
  G  the issue #1186 model (LadrunoUP corot consolidation column);
  H  WP-276: lever (the UP default) = v2 + the rotational lever (the production
     helper LadrunoCorotLever.h) is the oracle minus only the two deferred terms;
     sign-flip and dropped-lever mutants fail; the #1186 model loses its mode.

Skipped if no C++ compiler is present.
"""
import os
import re
import shutil
import subprocess
import tempfile

import pytest

from _cxx import cxx_runtime_flags  # WP-199: static GCC runtime on Windows

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.normpath(os.path.join(_HERE, ".."))
_INC = [os.path.join(_ROOT, "SRC", "element", "solidTransformation"),
        os.path.join(_ROOT, "SRC", "material", "nD")]
_STATES = ("h8_rot_large", "h8_near_pi", "h8_strain_large", "h8_plastic", "h8_plastic_large",
           "h8_small", "tet10_rot_large", "tet10_strain_large", "tet10_plastic")


@pytest.fixture(scope="module")
def run_check():
    gpp = shutil.which("g++") or shutil.which("c++") or shutil.which("clang++")
    if gpp is None:
        pytest.skip("no C++ compiler available")
    src = os.path.join(_HERE, "ladruno_corot_dual_check.cpp")
    with tempfile.TemporaryDirectory() as td:
        exe = os.path.join(td, "corotd.exe")
        # -ffp-contract=off is LOAD-BEARING for the bit-identity legs (A, C value parts).
        cmd = [gpp, "-O2", "-std=c++17", "-ffp-contract=off", "-Wall", "-Wextra"]
        for d in _INC:
            cmd += ["-I", d]
        cc = subprocess.run(cmd + [src, "-o", exe, *cxx_runtime_flags()],
                            stdin=subprocess.DEVNULL, capture_output=True, text=True,
                            encoding="utf-8", errors="replace", timeout=900)
        assert cc.returncode == 0, f"g++ failed:\n{cc.stderr}"
        rr = subprocess.run([exe], stdin=subprocess.DEVNULL, capture_output=True, text=True,
                            encoding="utf-8", errors="replace", timeout=600)
    return rr.returncode, rr.stdout + rr.stderr


@pytest.mark.zone_a
@pytest.mark.t1
def test_cpp_corot_dual_all_gates(run_check):
    rc, out = run_check
    fails = [ln for ln in out.splitlines() if ln.startswith("FAIL")]
    assert rc == 0 and "RESULT: PASS" in out and not fails, "\n".join(fails) + "\n\n" + out
    m = re.search(r"\[checks\] (\d+) gates", out)
    assert m and int(m.group(1)) >= 90, out


@pytest.mark.zone_a
@pytest.mark.t1
def test_cpp_corot_dual_bit_identity(run_check):
    _, out = run_check
    m = re.search(r"ok  : A double path bit-identical .*: (\d+)/(\d+) states", out)
    assert m and m.group(1) == m.group(2) and int(m.group(2)) >= 48, out


@pytest.mark.zone_a
@pytest.mark.t1
def test_cpp_corot_dual_oracle_every_state(run_check):
    _, out = run_check
    for st in _STATES:
        m = re.search(r"ok  : C \[%s\] Dual<\d+> Jacobian == central FD \(plateau\): (\S+)" % st, out)
        assert m and float(m.group(1)) <= 1e-7, f"{st}:\n{out}"
        m = re.search(r"ok  : C \[%s\] production corotConsistentTangent<\d+> == oracle: (\S+)" % st, out)
        assert m and float(m.group(1)) <= 1e-12, f"{st}:\n{out}"


@pytest.mark.zone_a
@pytest.mark.t1
def test_cpp_corot_dual_deferred_table(run_check):
    _, out = run_check
    rows = [ln for ln in out.splitlines() if ln.startswith("TABLE ") and " | " in ln]
    body = {}
    for ln in rows[1:]:
        cells = [c.strip() for c in ln[len("TABLE "):].split(" | ")]
        body[cells[0]] = [float(c) for c in cells[1:]]
    assert set(body) == set(_STATES), rows
    # the shipped tangent misses by > 1e-2 at the large-strain states
    assert body["h8_strain_large"][1] > 1e-2 and body["tet10_strain_large"][1] > 1e-2
    # the remainder is the rotational lever, and it is the largest single piece at h8_rot_large
    assert body["h8_rot_large"][5] > body["h8_rot_large"][2]


@pytest.mark.zone_a
@pytest.mark.t1
def test_cpp_corot_issue1186_model(run_check):
    _, out = run_check
    rows = [ln for ln in out.splitlines() if ln.startswith("TABLE1186 ") and " | " in ln][1:]
    vals = {}
    for ln in rows:
        c = [x.strip() for x in ln[len("TABLE1186 "):].split(" | ")]
        vals[(c[0], c[1])] = [float(x) for x in c[2:]]
    shipped, lever, kuu, coup, full = vals[("0.20", "Newmark(0.60,0.6000)")]
    assert shipped > 1.0, "the model should reproduce a growing Newton mode at q/E = 0.2"
    assert full < 1e-6 and lever < 0.05 and kuu < 1e-6
    assert vals[("0.05", "Newmark(0.60,0.6000)")][0] < 1.0


# --------------------------------------------------------------------------- #
#  WP-276: -corotTangent lever = v2 + the rotational lever (the UP default)  #
# --------------------------------------------------------------------------- #
@pytest.mark.zone_a
@pytest.mark.t1
def test_cpp_corot_wp276_default_is_oracle_minus_deferred(run_check):
    """Leg H: lever (v2 + ladruno_corot::corotRotationalLever, the helper
    globalizeStiff calls) equals the Dual oracle with ONLY the polar Hessian and
    the material-frame pair removed, to round-off, on every state; the sign-flip
    and the dropped-lever mutants fail that identity; the lever is exactly zero
    at zero core force."""
    _, out = run_check
    for st in _STATES:
        m = re.search(r"ok  : H \[%s\] the production corotRotationalLever .*: (\S+)" % st, out)
        assert m and float(m.group(1)) <= 1e-14, f"{st}:\n{out}"
        m = re.search(r"ok  : H \[%s\] lever == the oracle minus ONLY .*: (\S+)" % st, out)
        assert m and float(m.group(1)) <= 1e-12, f"{st}:\n{out}"
        for mut in ("FLIPPED", "DROPPED"):
            assert re.search(r"ok  : H \[%s\] break-the-gate: the lever .*%s" % (st, mut), out), f"{st} {mut}:\n{out}"
        assert re.search(r"ok  : H \[%s\] zero core force: the lever is exactly zero" % st, out), st
    rows = [ln for ln in out.splitlines() if ln.startswith("TABLEH ") and " | " in ln][1:]
    body = {}
    for ln in rows:
        c = [x.strip() for x in ln[len("TABLEH "):].split(" | ")]
        body[c[0]] = [float(x) for x in c[1:]]
    assert set(body) == set(_STATES), rows
    # [max strain, v2 gap, lever gap, polar Hessian, material-frame pair]
    for st, (eps, leg, new, hess, pair) in body.items():
        assert new <= hess + pair + 1e-12, (st, body[st])
    # the lever is the bulk of the v2 gap on the plastic H8 states
    assert body["h8_plastic"][2] < 0.1 * body["h8_plastic"][1]
    assert body["h8_plastic_large"][2] < 0.1 * body["h8_plastic_large"][1]


@pytest.mark.zone_a
@pytest.mark.t1
def test_cpp_corot_wp276_issue1186_model(run_check):
    """Leg G with the production helper: lever (the UP default) removes the
    expanding #1186 mode (rho <= 1e-2 with matched c2 at every q/E; < 1 under
    the model's Newmark(0.6, 0.3025) rows, which keep the pre-WP-275 #1180 c2
    mismatch)."""
    _, out = run_check
    assert re.search(r"ok  : G \[#1186 model\] break-the-gate: v2 .* expands", out), out
    assert re.search(r"ok  : H \[#1186 model\] lever .*matched c2", out), out
    assert re.search(r"ok  : H \[#1186 model\] lever has no expanding mode", out), out
    for kind in ("brick/elastic", "brick/j2", "tet10/elastic", "tet10/j2"):
        assert re.search(r"ok  : H \[binary %s\] v2 misses" % kind, out), (kind, out)
