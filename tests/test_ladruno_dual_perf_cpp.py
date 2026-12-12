"""WP-273 (D-PERF): the per-call cost work on the dual tangents changes no number it was
not meant to change, checked WITHOUT building OpenSees.

Compiles tests/ladruno_dual_perf_check.cpp (header-only, OpenSees-free: LadrunoDual.h,
LadrunoMortarKernel.h, LadrunoSANISANDKernel.h, LadrunoCorotKernel.h) with g++ -O2
-std=c++17 -ffp-contract=off and asserts every gate it prints:

  P  every LadrunoDual.h operator equals a verbatim copy of the pre-WP-273 header bit for
     bit, value and every lane, N = 1..30 and nested, specials included;
  M  mortar pairNormalTangent with an equation mask: the assembled columns bit-identical to
     the all-direction pass, the masked ones 0, both lane widths (Dual<12>, Dual<24>); an
     inactive pair returns K = 0;
  S  SANISAND ddContr / ddCov short forms and stateDependent's cached n.n, tr(n.n.n) equal
     the verbatim expressions bit for bit.

Each leg has a break-the-gate mutant it must catch (a regrouped division, epsN one ulp up,
a reversed contraction sum).

The cost lines (T) are printed for the record, not gated. The non-bit-identical derivative
changes (corot spin-map lanes, mortar local Newtons on the values) are held to their FD
oracles by test_ladruno_corot_dual_cpp.py and test_ladruno_mortar_dual_cpp.py.
"""
import os
import re
import shutil
import subprocess
import tempfile

import pytest

from _cxx import cxx_runtime_flags  # WP-199: static GCC runtime on Windows

pytestmark = [pytest.mark.zone_a, pytest.mark.t1]

_HERE = os.path.dirname(os.path.abspath(__file__))
_SRC = os.path.normpath(os.path.join(_HERE, "..", "SRC"))
_INC = [os.path.join(_SRC, "material", "nD"), os.path.join(_SRC, "domain", "contact"),
        os.path.join(_SRC, "element", "solidTransformation")]


@pytest.fixture(scope="module")
def out():
    gpp = shutil.which("g++") or shutil.which("c++") or shutil.which("clang++")
    if gpp is None:
        if os.environ.get("GITHUB_ACTIONS") == "true":
            pytest.fail("no C++ compiler on the CI runner: the WP-273 bit-identity gates cannot run")
        pytest.skip("no C++ compiler available")
    src = os.path.join(_HERE, "ladruno_dual_perf_check.cpp")
    with tempfile.TemporaryDirectory() as td:
        exe = os.path.join(td, "ldp.exe")
        # -ffp-contract=off is LOAD-BEARING: the legs compare bits.
        cmd = [gpp, "-O2", "-std=c++17", "-ffp-contract=off", "-Wall"]
        for d in _INC:
            cmd += ["-I", d]
        cc = subprocess.run(cmd + [src, "-o", exe, *cxx_runtime_flags()], stdin=subprocess.DEVNULL,
                            capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=900)
        assert cc.returncode == 0, f"g++ failed:\n{cc.stderr}"
        rr = subprocess.run([exe], stdin=subprocess.DEVNULL, capture_output=True, text=True,
                            encoding="utf-8", errors="replace", timeout=600)
    return rr.returncode, rr.stdout + rr.stderr


def _line(text, prefix):
    for ln in text.splitlines():
        if ln.startswith(prefix):
            return ln
    return None


def test_all_gates_pass(out):
    rc, text = out
    fails = [ln for ln in text.splitlines() if ln.startswith("FAIL")]
    assert rc == 0 and "RESULT: PASS" in text and not fails, "\n".join(fails) + "\n\n" + text
    m = re.search(r"\[checks\] (\d+) gates", text)
    assert m and int(m.group(1)) >= 14, text


def test_break_the_gate_legs_bite(out):
    _, text = out
    for leg in ("P", "M", "S"):
        assert _line(text, "ok  : %s break-the-gate" % leg), "the %s mutant was not caught:\n%s" % (leg, text)


def test_primitive_bit_identical(out):
    _, text = out
    ln = _line(text, "ok  : P LadrunoDual.h operators")
    m = ln and re.search(r": (\d+) results, (\d+) mismatches", ln)
    assert m and int(m.group(1)) >= 600000 and int(m.group(2)) == 0, text
    ln = _line(text, "ok  : P nested")
    assert ln and ln.endswith(" 0 mismatches"), text


def test_mortar_mask_bit_identical(out):
    _, text = out
    ln = _line(text, "ok  : M pairNormalTangent with an eqn mask")
    m = ln and re.search(r"\((\d+) pairs, (\d+) entries, Dual<12> (\d+) / Dual<18> (\d+) / Dual<24> (\d+) masks\), (\d+) mismatches", ln)
    assert m, text
    pairs, entries, n12, n18, n24, bad = (int(g) for g in m.groups())
    assert pairs >= 300 and entries > 100000 and n12 > 0 and n18 > 0 and n24 > 0 and bad == 0, ln
    assert _line(text, "ok  : M masked") and _line(text, "ok  : M an inactive pair"), text
    assert _line(text, "ok  : M a non-finite tangent returns -4"), text


def test_pow_zero_power_at_zero(out):
    _, text = out
    assert _line(text, "ok  : P pow(x, 0) at x = 0"), text


def test_sanisand_shortcuts_bit_identical(out):
    _, text = out
    ln = _line(text, "ok  : S ddContr / ddCov")
    m = ln and re.search(r"\((\d+) contractions, (\d+) with a non-finite result", ln)
    assert m and int(m.group(1)) >= 40000 and int(m.group(2)) > 0 and ln.endswith(" 0 mismatches"), text
    ln = _line(text, "ok  : S stateDependent")
    assert ln and ln.endswith(" 0 mismatches"), text
