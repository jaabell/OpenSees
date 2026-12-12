"""WP-278: the safe first step of LadrunoSANISAND's default tangent, on the real classes.

g++ compiles and links LadrunoSANISAND, its two wrappers and ManzariDafalias as they are (only
the interpreter, LAPACK and a few unrelated materials are stubbed) with
tests/ladruno_sanisand_dual_window_check.cpp, which checks, per point and for IntScheme 1 and 2,
3D and plane strain: when the window arms, what keeps it open (a hold, a cut step), what closes
it, what is handed out inside and after it, getCopy and the wire mid-window, the older wire
values, the runtime switch, and that a point with no stage 0 runs as an explicit `on`.

BREAK THE GATE: each sabotaged copy of LadrunoSANISAND.cpp in MUTANTS must make that program
fail on the checks named for it. A mutant is an exact text replacement, and its anchor must
still be in the source, so a refactor cannot turn one into a no-op unnoticed.
"""
import concurrent.futures
import os
import shutil
import subprocess

import pytest

from _cxx import cxx_runtime_flags

pytestmark = [pytest.mark.zone_a]

_HERE = os.path.dirname(os.path.abspath(__file__))
_SRC = os.path.join(os.path.dirname(_HERE), "SRC")
_MAT = os.path.join(_SRC, "material", "nD", "LadrunoSANISAND.cpp")
_HDR = os.path.join(_SRC, "material", "LadrunoMaterialStatus.h")
_FILES = ["material/nD/LadrunoSANISAND3D.cpp", "material/nD/LadrunoSANISANDPlaneStrain.cpp",
          "material/nD/LadrunoSANISANDSasME.cpp", "material/nD/UWmaterials/ManzariDafalias.cpp",
          "material/nD/UWmaterials/ManzariDafalias3D.cpp",
          "material/nD/UWmaterials/ManzariDafaliasPlaneStrain.cpp", "material/nD/NDMaterial.cpp",
          "material/Material.cpp", "material/nD/BeamFiberMaterial.cpp",
          "material/nD/BeamFiberMaterial2d.cpp", "material/nD/BeamFiberMaterial2dPS.cpp",
          "material/nD/PlaneStressMaterial.cpp", "material/nD/PlateFiberMaterial.cpp", "matrix/Vector.cpp", "matrix/Matrix.cpp", "matrix/ID.cpp",
          "tagged/TaggedObject.cpp", "tagged/storage/MapOfTaggedObjects.cpp",
          "tagged/storage/MapOfTaggedObjectsIter.cpp", "actor/actor/MovableObject.cpp",
          "actor/channel/Channel.cpp", "element/Information.cpp",
          "recorder/response/Response.cpp", "recorder/response/MaterialResponse.cpp",
          "domain/component/Parameter.cpp", "handler/OPS_Stream.cpp", "handler/DummyStream.cpp",
          "handler/StandardStream.cpp"]

# name -> ([(old, new), ...], the checks that must fail); a name in HEADER_MUTANTS edits
# LadrunoMaterialStatus.h (the failed-step flag) instead of LadrunoSANISAND.cpp
HEADER_MUTANTS = {"flag_never_set", "flag_left_set_after_the_revert"}
MUTANTS = {
    "rearm_without_the_flag": (
        [("    if (ladrunoFailedStepRevert() &&\n        mLadrunoDualTangent == 2",
          "    if (\n        mLadrunoDualTangent == 2")],
        ["a by-design revert (no failed-step flag) does not re-arm"]),
    "flag_never_set": (
        [("    LadrunoFailedStepRevertScope() { ++ladrunoFailedStepRevertDepth(); }",
          "    LadrunoFailedStepRevertScope() { }")],
        ["a failed real step re-arms (mode 2), and is counted"]),
    "flag_left_set_after_the_revert": (
        [("    ~LadrunoFailedStepRevertScope() { --ladrunoFailedStepRevertDepth(); }",
          "    ~LadrunoFailedStepRevertScope() { }")],
        ["a by-design revert (no failed-step flag) does not re-arm"]),
    "close_on_the_first_commit": (
        [("    if (this->GetNorm_Cov(d) > kLadrunoDualRealStep)\n        mLadrunoDualArmed = false;",
          "    mLadrunoDualArmed = false;")],
        ["a hold commit does not close"]),
    "close_on_ops_Dt": (
        [("    if (this->GetNorm_Cov(d) > kLadrunoDualRealStep)\n        mLadrunoDualArmed = false;",
          "    if (ops_Dt != 0.0)\n        mLadrunoDualArmed = false;")],
        ["a hold commit does not close"]),
    "close_in_a_trial": (
        [("    mLadrunoDualCapped = false;\n    if (mElastFlag == 0 ||",
          "    mLadrunoDualCapped = false;\n    if (mElastFlag != 0) this->ladrunoDualWindowCommit();\n"
          "    if (mElastFlag == 0 ||")],
        # (a cut step re-arms in mode 2 since the re-arm on revert, so this mutant is caught
        # where a trial closes the window before the step that should be the safe one)
        ["in the window the tangent is off's, bit for bit"]),
    "arm_in_a_trial": (
        [("    mLadrunoDualCapped = false;\n    if (mElastFlag == 0 ||",
          "    mLadrunoDualCapped = false;\n    if (mElastFlag == 0) mLadrunoDualArmed = true;\n"
          "    if (mElastFlag == 0 ||")],
        ["a stage-0 TRIAL does not arm"]),
    "flag_not_on_the_wire": (
        [("((mLadrunoDualTangent == 2 && mLadrunoDualArmed) ? 1.0 : 0.0);", "0.0;")],
        ["a restore mid-window keeps the mode and the armed flag"]),
    "flag_not_in_getCopy": (
        [("        clone->mLadrunoDualArmed = mLadrunoDualArmed;", "        // sabotaged")],
        ["getCopy(type) carries the mode and the armed flag"]),
    "dual_pass_in_the_window": (
        [("    const bool window = (mLadrunoDualTangent == 2 && mLadrunoDualArmed);       // Ladruno WP-278",
          "    const bool window = false;"),
         ("        const bool window = (onCPPM && mLadrunoDualTangent == 2 && mLadrunoDualArmed);   // Ladruno WP-278",
          "        const bool window = false;")],
        ["no dual pass ran in the window"]),
    "window_never_closes": (
        [("    if (this->GetNorm_Cov(d) > kLadrunoDualRealStep)\n        mLadrunoDualArmed = false;", "")],
        ["the first real plastic commit closes"]),
    "no_rearm_on_revert": (
        [("            mLadrunoDualArmed = true;\n            mLadrunoDualStats[6] += 1.0;",
          "            mLadrunoDualStats[6] += 1.0;")],
        ["a failed real step re-arms (mode 2), and is counted"]),
    "rearm_on_a_revert_without_a_real_trial": (
        [("        if (this->GetNorm_Cov(d) > kLadrunoDualRealStep) {\n            mLadrunoDualArmed = true;",
          "        if (true) {\n            mLadrunoDualArmed = true;")],
        ["a revert with no trial since the commit does not re-arm"]),
    "rearm_in_every_mode": (
        [("        mLadrunoDualTangent == 2 && mElastFlag != 0 && !mLadrunoDualArmed) {",
          "        mElastFlag != 0 && !mLadrunoDualArmed) {")],
        ["modes 0 and 1 never re-arm"]),
    "explicit_on_gets_the_window": (
        [("    const bool window = (mLadrunoDualTangent == 2 && mLadrunoDualArmed);       // Ladruno WP-278",
          "    const bool window = (mLadrunoDualTangent != 0 && mLadrunoDualArmed);")],
        ["VACUOUS unless on's tangent differs from off's here"]),
}
CASES = ["scheme1_3d", "scheme1_ps", "scheme2_3d", "scheme2_ps"]


def _source(name=None):
    with open(_HDR if name in HEADER_MUTANTS else _MAT, encoding="utf-8", newline="") as fh:
        return fh.read().replace("\r\n", "\n")


def _mutate(name):
    s = _source(name)
    for old, new in MUTANTS[name][0]:
        want = 2 if name == "flag_not_in_getCopy" else 1
        assert s.count(old) == want, f"mutant {name}: its anchor is gone (found {s.count(old)}): {old!r}"
        s = s.replace(old, new)
    return s


@pytest.mark.parametrize("name", sorted(MUTANTS))
def test_mutant_anchors_are_in_the_source(name):
    assert _mutate(name) != _source(name)


class _Build:
    def __init__(self, td):
        self.gpp = shutil.which("g++") or shutil.which("c++") or shutil.which("clang++")
        if self.gpp is None:
            pytest.skip("no C++ compiler available")
        self.td = str(td)
        self.inc = [a for d, _, fs in os.walk(_SRC) if any(f.endswith(".h") for f in fs)
                    for a in ("-I", d)]
        rsp = os.path.join(self.td, "inc.rsp")     # a response file: the list exceeds a Windows command line
        with open(rsp, "w", encoding="utf-8") as fh:
            fh.write("\n".join('"%s"' % a.replace("\\", "/") if a != "-I" else a for a in self.inc))
        self.rsp = "@" + rsp

    def obj(self, src, name, first_inc=None):
        out = os.path.join(self.td, name + ".o")
        pre = ["-I", first_inc] if first_inc else []
        cc = subprocess.run([self.gpp, "-O1", "-std=c++17", "-ffp-contract=off",
                             "-DOPS_PROFILE_DISABLE", "-w", *pre, self.rsp, "-c", src, "-o", out],
                            stdin=subprocess.DEVNULL, capture_output=True, text=True)
        assert cc.returncode == 0, f"g++ failed on {src}:\n{cc.stderr[-4000:]}"
        return out

    def run(self, objs, name):
        exe = os.path.join(self.td, name + ".exe")
        ld = subprocess.run([self.gpp, *objs, "-o", exe, *cxx_runtime_flags()],
                            stdin=subprocess.DEVNULL, capture_output=True, text=True)
        assert ld.returncode == 0, f"link failed:\n{ld.stderr[-4000:]}"
        rr = subprocess.run([exe], stdin=subprocess.DEVNULL, capture_output=True, text=True, timeout=300)
        ok = [ln[3:] for ln in rr.stdout.splitlines() if ln.startswith("ok ")]
        bad = [ln[5:] for ln in rr.stdout.splitlines() if ln.startswith("FAIL ")]
        return rr.returncode, ok, bad, rr.stdout + rr.stderr


@pytest.fixture(scope="module")
def build(tmp_path_factory):
    b = _Build(tmp_path_factory.mktemp("wp278_window"))
    jobs = [(os.path.join(_SRC, f), os.path.basename(f)[:-4]) for f in _FILES]
    jobs.append((os.path.join(_HERE, "ladruno_sanisand_dual_window_check.cpp"), "check"))
    jobs.append((_MAT, "LadrunoSANISAND"))
    with concurrent.futures.ThreadPoolExecutor(os.cpu_count() or 2) as ex:
        objs = list(ex.map(lambda j: b.obj(*j), jobs))
    b.common, b.real = objs[:-1], objs[-1]
    b.check = objs[-2]
    return b


def test_window_on_the_real_classes(build):
    rc, ok, bad, out = build.run(build.common + [build.real], "real")
    assert rc == 0 and not bad, "\n".join(bad) or out[-3000:]
    assert {ln.split("/")[0] for ln in ok} == set(CASES)
    assert len(ok) >= 4 * 30, len(ok)


@pytest.mark.parametrize("name", sorted(MUTANTS))
def test_break_the_gate(build, name):
    if name in HEADER_MUTANTS:     # the header is inlined into the check and the material: rebuild both
        inc = os.path.join(build.td, f"inc_{name}")
        os.makedirs(inc, exist_ok=True)
        with open(os.path.join(inc, "LadrunoMaterialStatus.h"), "w", encoding="utf-8") as fh:
            fh.write(_mutate(name))
        objs = [o for o in build.common if o != build.check]
        objs += [build.obj(os.path.join(_HERE, "ladruno_sanisand_dual_window_check.cpp"), f"chk_{name}", inc),
                 build.obj(_MAT, f"mat_{name}", inc)]
    else:
        src = os.path.join(build.td, f"mut_{name}.cpp")
        with open(src, "w", encoding="utf-8") as fh:
            fh.write(_mutate(name))
        objs = build.common + [build.obj(src, f"mut_{name}")]
    rc, _, bad, out = build.run(objs, f"mut_{name}")
    assert rc != 0 and bad, f"mutant {name} SURVIVED:\n{out[-2000:]}"
    for want in MUTANTS[name][1]:
        assert any(want in ln for ln in bad), (name, want, bad)
