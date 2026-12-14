"""WP-279: LadrunoSANISAND's lazy dual tangent, on the real classes.

g++ compiles and links LadrunoSANISAND, its two wrappers and ManzariDafalias as they are (only
the interpreter, LAPACK and a few unrelated materials are stubbed; the file list and the stubs are
WP-278's, tests/test_wp278_sanisand_dual_window_cpp.py) with
tests/ladruno_sanisand_lazy_dual_check.cpp, which drives each point under the three strategies
(eager, lazy, adaptive) through the same calls, for IntScheme 1 and 2, 3D and plane strain, and
requires the same tangent bits at every read: after an update, after a commit, after a revert,
after a new update, from a getCopy, across a strategy switch, in mode 2's window; a read to
leave the state and the census untouched; and the census of what was computed.

BREAK THE GATE: each sabotaged copy in MUTANTS must make that program fail on the checks named
for it. A mutant is an exact text replacement in one source file, and its anchor must still be
in the source, so a refactor cannot turn one into a no-op unnoticed.

THREADS (the 4-thread hang of #1223): when this g++ can build OpenMP, the check is compiled with
-fopenmp and its section 10 drives 48 instances per strategy and scheme through `omp parallel
for` update / tangent / commit loops (4 threads, 1 MB worker stacks) against a serial twin set,
bit for bit.
"""
import os
import subprocess

import pytest

from _cxx import cxx_runtime_flags
import test_wp278_sanisand_dual_window_cpp as w278

pytestmark = [pytest.mark.zone_a]

_HERE = os.path.dirname(os.path.abspath(__file__))
_SRC = os.path.join(os.path.dirname(_HERE), "SRC")
_TARGETS = {
    "mat": os.path.join(_SRC, "material", "nD", "LadrunoSANISAND.cpp"),
    "w3d": os.path.join(_SRC, "material", "nD", "LadrunoSANISAND3D.cpp"),
}
_CHECK = os.path.join(_HERE, "ladruno_sanisand_lazy_dual_check.cpp")

_ENSURE_REPLAY = ("    double D[36], Ce[36];\n"
                  "    if (!KGlue::replayME(mLadrunoDualRec, D, Ce))")
_CPPM_COMPUTE = ("    double D[36];\n"
                 "    if (!KGlue::cppmTangent(mLadrunoDualRec, D)) {")

# name -> (target file, [(old, new), ...], the checks that must fail)
MUTANTS = {
    # the replay re-integrates the material in place instead of a scratch copy (the census moves)
    "replay_writes_state": ("mat", [
        (_ENSURE_REPLAY, "    double D[36], Ce[36];\n"
                         "    KGlue::integrateME<ladruno_dual::Dual<6> >(*this, D);\n"
                         "    if (!KGlue::replayME(mLadrunoDualRec, D, Ce))")],
        ["a read leaves the state and the census untouched"]),
    "cppm_replay_writes_state": ("mat", [
        (_CPPM_COMPUTE, "    double D[36];\n"
                        "    ManzariDafalias::integrate();\n"
                        "    if (!KGlue::cppmTangent(mLadrunoDualRec, D)) {")],
        ["a read leaves the state and the census untouched"]),
    # the owed dual is forgotten at the commit / the revert (eager keeps its tangent across both)
    "record_dropped_at_commit": ("mat", [
        ("    mLadrunoDualReadThisStep = false;\n\n",
         "    mLadrunoDualReadThisStep = false;\n    this->ladrunoDualDrop();\n\n")],
        ["a read after the commit is eager's (the record survives the commit)"]),
    "record_dropped_at_revert": ("mat", [
        ("    int res = ManzariDafalias::revertToLastCommit();",
         "    this->ladrunoDualDrop();\n    int res = ManzariDafalias::revertToLastCommit();")],
        ["a read after a revert is eager's (the record survives the revert)"]),
    # the replay reads the inputs off the members at the read: after a commit they have moved
    "inputs_read_at_the_read": ("mat", [
        (_ENSURE_REPLAY, "    double D[36], Ce[36];\n"
                         "    KGlue::record(*this, mLadrunoDualRec.preZ, mLadrunoDualRec.preDG, mLadrunoDualRec);\n"
                         "    if (!KGlue::replayME(mLadrunoDualRec, D, Ce))")],
        ["a read after the commit is eager's (the record survives the commit)"]),
    # IntScheme 2: the IFT reads the committed state, mK, mG off the members at the read
    "cppm_inputs_read_at_the_read": ("mat", [
        (_CPPM_COMPUTE, "    double D[36];\n"
                        "    KGlue::record(*this, mLadrunoDualRec.preZ, mDGamma, mLadrunoDualRec);\n"
                        "    if (!KGlue::cppmTangent(mLadrunoDualRec, D)) {")],
        ["a read after the commit is eager's (the record survives the commit)"]),
    # a cache that outlives the update it belongs to
    "stale_cache_after_a_new_integrate": ("mat", [
        ("    mLadrunoDualValid = false;\n    // Another path produced the state",
         "    // Another path produced the state"),
        ("    if (kind == 0)\n        return;", "    if (kind == 0 || mLadrunoDualValid)\n        return;")],
        ["a read after a new update is eager's (no stale cache)"]),
    # the read does not compute the owed dual
    "read_skips_the_replay": ("mat", [
        ("    const int kind = mLadrunoDualPending;\n", "    const int kind = 0;\n")],
        ["Newton pattern: lazy and adaptive hand out eager's bits at every read"]),
    # the adaptive guess ignores reads (cost only: caught by the census)
    "adaptive_ignores_the_read": ("mat", [
        ("    mLadrunoDualReadSinceUpdate = true;\n    mLadrunoDualReadThisStep = true;\n",
         "    mLadrunoDualReadThisStep = true;\n")],
        ["after a read the adaptive update runs eagerly"]),
    "no_carry_at_commit": ("mat", [
        ("    if (mLadrunoDualReadThisStep)\n        mLadrunoDualReadSinceUpdate = true;\n", "")],
        ["a read before the commit makes the update after it eager (the carry)"]),
    # WP-280: the construction default slides back to adaptive
    "default_not_lazy": ("mat", [
        ("    if (s == 0)\n        return 2;", "    if (s == 0)\n        return 0;")],
        ["lazy is the default (WP-280)"]),
    # the 3D wrapper's getTangent bypasses the gate
    "getTangent_without_the_gate": ("w3d", [
        ("\tif (mLadrunoDualTangent != 0)                             // Ladruno WP-279: compute an owed dual tangent\n"
         "\t\tthis->ladrunoDualEnsure();\n", "")],
        ["Newton pattern: lazy and adaptive hand out eager's bits at every read"]),
}
CASES = ["scheme1_3d", "scheme1_ps", "scheme2_3d", "scheme2_ps"]


def _source(target):
    with open(_TARGETS[target], encoding="utf-8", newline="") as fh:
        return fh.read().replace("\r\n", "\n")


def _mutate(name):
    target, reps, _ = MUTANTS[name]
    s = _source(target)
    for old, new in reps:
        assert s.count(old) == 1, f"mutant {name}: its anchor is gone or ambiguous (found {s.count(old)}): {old!r}"
        s = s.replace(old, new)
    return s


@pytest.mark.parametrize("name", sorted(MUTANTS))
def test_mutant_anchors_are_in_the_source(name):
    assert _mutate(name) != _source(MUTANTS[name][0])


def _openmp_flag(b):
    """'-fopenmp' when this g++ builds and links an OpenMP program, else None (the check's
    threaded leg, section 10, is then compiled out and test_threaded_leg_ran skips)."""
    src = os.path.join(b.td, "omp_probe.cpp")
    with open(src, "w", encoding="utf-8") as fh:
        fh.write("#include <omp.h>\nint main() { int n = 0;\n#pragma omp parallel reduction(+:n)\n"
                 "n += 1;\nreturn n > 0 ? 0 : 1; }\n")
    exe = os.path.join(b.td, "omp_probe.exe")
    r = subprocess.run([b.gpp, "-fopenmp", src, "-o", exe, *cxx_runtime_flags()],
                       stdin=subprocess.DEVNULL, capture_output=True, text=True)
    return "-fopenmp" if r.returncode == 0 else None


def _obj_omp(b, src, name, flag):
    """b.obj with the OpenMP flag (the check only: the material sources carry no pragma)."""
    if flag is None:
        return b.obj(src, name)
    out = os.path.join(b.td, name + ".o")
    cc = subprocess.run([b.gpp, "-O1", "-std=c++17", "-ffp-contract=off", "-DOPS_PROFILE_DISABLE",
                         "-w", flag, b.rsp, "-c", src, "-o", out],
                        stdin=subprocess.DEVNULL, capture_output=True, text=True)
    assert cc.returncode == 0, f"g++ failed on {src}:\n{cc.stderr[-4000:]}"
    return out


@pytest.fixture(scope="module")
def build(tmp_path_factory):
    import concurrent.futures
    b = w278._Build(tmp_path_factory.mktemp("wp279_lazy"))
    b.omp = _openmp_flag(b)
    jobs = [(os.path.join(_SRC, f), os.path.basename(f)[:-4]) for f in w278._FILES]
    jobs.append((_TARGETS["mat"], "LadrunoSANISAND"))
    with concurrent.futures.ThreadPoolExecutor(os.cpu_count() or 2) as ex:
        objs = list(ex.map(lambda j: b.obj(*j), jobs))
    b.objs = dict(zip([j[1] for j in jobs], objs))
    b.objs["check279"] = _obj_omp(b, _CHECK, "check279", b.omp)
    return b


def _link(build, replace=None):
    """Every object, with `replace` = {basename: object} swapped in, plus the OpenMP flag when
    the check was built with it (b.run hands this list straight to the linker)."""
    objs = dict(build.objs)
    objs.update(replace or {})
    return list(objs.values()) + ([build.omp] if build.omp else [])


@pytest.fixture(autouse=True)
def _no_strategy_override(monkeypatch):
    # WP-280: the check pins the construction default; an inherited override would move it
    monkeypatch.delenv("LADRUNO_SANISAND_DUAL_STRATEGY", raising=False)


@pytest.fixture
def omp_env(monkeypatch):
    # 4 threads, and 1 MB worker stacks (the Windows default reserve): a replay whose frames
    # would not fit an OpenMP worker fails here too, not only on the engine
    monkeypatch.setenv("OMP_STACKSIZE", "1M")
    monkeypatch.setenv("OMP_NUM_THREADS", "4")


def test_lazy_dual_on_the_real_classes(build, omp_env):
    rc, ok, bad, out = build.run(_link(build), "real279")
    assert rc == 0 and not bad, "\n".join(bad) or out[-3000:]
    labels = {ln.split("/")[0] for ln in ok}
    assert set(CASES) <= labels <= set(CASES) | {"omp_scheme1", "omp_scheme2"}, labels
    assert len(ok) >= 4 * 30, len(ok)
    print(f"\n{len(ok)} checks passed")


def test_threaded_leg_ran(build, omp_env):
    """The 4-thread hang of #1223: the OpenMP leg must have run, on more than one thread, for
    all three strategies and both schemes, bit-identical to its serial twins."""
    if build.omp is None:
        pytest.skip("this g++ cannot build OpenMP programs")
    rc, ok, bad, out = build.run(_link(build), "omp279")
    assert rc == 0 and not bad, "\n".join(bad) or out[-3000:]
    omp = [ln for ln in ok if ln.startswith("omp_")]
    assert any("more than one thread" in ln for ln in omp), omp
    for sch in ("omp_scheme1", "omp_scheme2"):
        for s in ("eager", "lazy", "adaptive"):
            assert any(ln.startswith(sch + "/") and f"OpenMP, {s}: every read" in ln for ln in omp), \
                (sch, s, omp)


@pytest.mark.parametrize("name", sorted(MUTANTS))
def test_break_the_gate(build, name):
    target = MUTANTS[name][0]
    src = os.path.join(build.td, f"mut279_{name}.cpp")
    with open(src, "w", encoding="utf-8") as fh:
        fh.write(_mutate(name))
    base = "LadrunoSANISAND" if target == "mat" else "LadrunoSANISAND3D"
    obj = build.obj(src, f"mut279_{name}")
    rc, _, bad, out = build.run(_link(build, {base: obj}), f"mut279_{name}")
    assert rc != 0 and bad, f"mutant {name} SURVIVED:\n{out[-2000:]}"
    for want in MUTANTS[name][2]:
        assert any(want in ln for ln in bad), (name, want, bad)
