"""WP-278 (dual-number program #1174): the LadrunoSANISAND default is the dual tangent, with a
safe first step.

Owner decisions 2026-12-01 and 2026-12-03. Why a dual default: on the SFIM model (9,248
SANISAND elements) a run on the old default (TanType 2's substep-chained mCep_Consistent,
IntScheme 1) reached a DIFFERENT load path, -29 % settlement at step 20 against a 1e-8 reference
(#1215; its cause is not proven); the dual tangent and TanType 1 agreed with the reference. Why
the safe step: on a staged footing an explicit `on` fails the first push after the stage flip,
where `off` runs (tests/test_wp278_sanisand_safe_step.py).

The parser decides it (LadrunoSANISAND.cpp, OPS_LadrunoSANISAND, after construction): without
`-dualTangent` the mode is 2 wherever the dual can act -- IntScheme 1 or 2, TanType 2, no
-implex, and not IntScheme 2 under `-cppmTangent vanilla` -- and 0 (off) elsewhere. Mode 2 is
the dual, except that each point hands out what `off` hands out during its first real plastic
step after a stage flip. The MEMBER's construction value stays 0, so getCopy, recvSelf and the
wire carry the value they are handed: a database written before WP-278 (flag 0 or 1) restores
it unchanged. `tangentMode` reads [exact, raw mode]: off [0, 0], on [1, 1], default [1, 2].

Gates here:
  * the default is the dual tangent on a plastic deck (dualTangentStats attempts > 0), for
    IntScheme 1 and 2: its first plastic step is `off`'s, bit for bit, and every later one is
    `-dualTangent on`'s (zero-free-DOF tangent rows); on a free-DOF Newton deck its first push
    step is `off`'s and the rest is the dual from there;
  * `-dualTangent off` reproduces the PRE-WP digest bit for bit, tangent included (the WP-129
    baseline, deck ls3d_s1; the full WP-127/129/130 baselines run under `-dualTangent off` in
    their own tests);
  * persistence: an off database restores off onto a DEFAULT skeleton, and a default database
    onto an off skeleton restores the default; with LADRUNO_PRE_WP278_DIST pointing at a pre-WP-278 dist
    (opensees.pyd), a database written by THAT engine restores off here;
  * the quiet-off decks (IntScheme 129, TanType 0 and 1, -implex, IntScheme 2 under
    -cppmTangent vanilla) build without error or WARNING and report off; an EXPLICIT
    `-dualTangent off` there is accepted as a no-op (owner, WP-278), `on` still refused;
  * the startup line names the mode;
  * WP-274: `dualTangent 0` returns the default deck to TanType 2 and `tangentMode` reads it;
  * MPM soil particles (WP-232k, mode A) run with the default and use the dual tangent.
"""
import json
import math
import os
import sys
import tempfile

import pytest

from _testbed import ops
import test_ladruno_sanisand as sani
import wp127_sanisand_byteid as b127
import wp129_sanisand_byteid as b129

pytestmark = [pytest.mark.zone_a]

_HERE = os.path.dirname(os.path.abspath(__file__))

ON = ("-dualTangent", "on")
OFF = ("-dualTangent", "off")


def _g(name, ele=1, gp=1):
    return list(ops.eleResponse(ele, "material", gp, name))


def _hex(v):
    return [float(x).hex() for x in v]


def _db_try(path):
    try:
        ops.database("File", path)
    except Exception as exc:  # noqa: BLE001 - a build without FE_Datastore
        pytest.skip(f"database() unsupported in this build: {exc}")


# =============================================================================
#  1. the default is the dual tangent, and IS `-dualTangent on`
# =============================================================================
def _plastic_rows(positionals, extra):
    """The WP-127 3D cube (zero free DOF), 10 elastic + 20 plastic steps; per step the
    analyze rc, the delivered tangent and the stress, as hex."""
    incs = b127._iso_dev(40, 5.0e-3, 0.5)[:20]
    b127._build_3d("LadrunoSANISAND", b127._PARAMS, tuple(positionals) + tuple(extra), 10,
                   3.0e-6, incs)
    rows = []
    ops.updateMaterialStage("-material", 1, "-stage", 0)
    for _ in range(10):
        rows.append([ops.analyze(1)] + _hex(_g("tangent")) + _hex(_g("stress")))
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    for _ in range(len(incs)):
        rows.append([ops.analyze(1)] + _hex(_g("tangent")) + _hex(_g("stress")))
    return rows, _g("dualTangentStats"), _g("tangentMode")


@pytest.mark.parametrize("positionals", [(), (2, 2, 1, 1e-7, 1e-7)], ids=["intscheme1", "intscheme2"])
def test_default_is_the_dual_tangent(positionals):
    """Rows 0-9 are stage 0, row 10 the first plastic step (the safe step: off's tangent), rows
    11+ the dual (on's tangent: the state is the same bits in all three runs)."""
    dflt, st, mode = _plastic_rows(positionals, ())
    on, st_on, mode_on = _plastic_rows(positionals, ON)
    off, st_off, mode_off = _plastic_rows(positionals, OFF)
    for name, rows in (("default", dflt), ("on", on), ("off", off)):
        assert all(r[0] == 0 for r in rows), f"VACUOUS: a step failed under {name}"
    assert mode == [1.0, 2.0] and mode_on == [1.0, 1.0] and mode_off == [0.0, 0.0], (mode, mode_on, mode_off)
    assert st[0] == 1.0 and st[1] > 0, f"the default did not run the dual tangent: {st}"
    assert st[8] > 0 and st[9] == 0.0, f"the safe step did not run, or did not close: {st}"
    assert st_on[8] == 0.0 and st_off[1] == 0.0 and st_off[8] == 0.0, (st_on, st_off)
    assert all(a[-6:] == b[-6:] == c[-6:] for a, b, c in zip(dflt, on, off)), "the state moved"
    assert dflt[:10] == off[:10], "the elastic stage moved"
    assert dflt[10] == off[10], "the first plastic step is not off's, bit for bit"
    assert dflt[11:] == on[11:], "after the first plastic step the default is not on, bit for bit"
    assert any(a[1:37] != b[1:37] for a, b in zip(dflt[11:], off[11:])), \
        "VACUOUS: the default and -dualTangent off hand out the same tangent on every plastic step"


def _free_cube(extra, nsteps=8):
    """A free-DOF Newton deck (the M1 harness cube: confinement by loads, lateral faces free,
    top u_z prescribed): per step (rc, Newton iterations, the free node's displacements)."""
    from _testbed import sanisand_newton_count as snc
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for n, (x, y, z) in snc._CUBE.items():
        ops.node(n, float(x), float(y), float(z))
        ops.fix(n, 1 if x == 0 else 0, 1 if y == 0 else 0, 1 if z == 0 else 0)
    ops.nDMaterial("LadrunoSANISAND", 1, *snc.PARAMS, 1, 2, 1, 1e-7, 1e-7, *extra)
    ops.element("stdBrick", 1, 1, 2, 3, 4, 5, 6, 7, 8, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for n, (x, y, z) in snc._CUBE.items():
        ops.load(n, -25.0 if x == 1 else 0.0, -25.0 if y == 1 else 0.0, -25.0 if z == 1 else 0.0)
    snc._solver(ops, 1.0e-2, 100, "Newton")
    ops.integrator("LoadControl", 0.1)
    ops.updateMaterialStage("-material", 1, "-stage", 0)
    for _ in range(10):
        assert ops.analyze(1) == 0, "confinement failed"
    ops.loadConst("-time", 0.0)
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    assert ops.analyze(1) == 0
    ops.loadConst("-time", 0.0)
    uz0 = ops.nodeDisp(5, 3)
    ops.timeSeries("Path", 2, "-time", 0.0, 1.0e3, "-values", uz0, uz0 - 1.0e3)
    ops.pattern("Plain", 2, 2)
    for n in (5, 6, 7, 8):
        ops.sp(n, 3, 1.0)
    ops.integrator("LoadControl", 1.0e-4)
    out = []
    for _ in range(nsteps):
        rc = ops.analyze(1)
        out.append([rc, ops.testIter()] + _hex(ops.nodeDisp(7)))
    return out


def test_default_on_a_free_dof_deck():
    """Like for like: the same deck and solver, the tangent the only difference. The settle step
    after the flip is a hold (measured ||deps|| ~1e-19), so the safe step is push step 1: it is
    off's, bit for bit (same tangent, same iterates, same committed state); from step 2 on the
    default runs the dual from that state, so it differs from both."""
    dflt, on, off = _free_cube(()), _free_cube(ON), _free_cube(OFF)
    assert all(r[0] == 0 for r in dflt + on + off), (dflt, on, off)
    assert dflt[0] == off[0], "push step 1 is not off's, bit for bit"
    assert dflt[1:] != off[1:], "VACUOUS: after step 1 the default still took off's Newton path"
    assert dflt != on, "VACUOUS: the safe step changed nothing"
    print(f"\nfree cube, {len(dflt)} steps: Newton iterations default {sum(r[1] for r in dflt)}, "
          f"-dualTangent off {sum(r[1] for r in off)}")


# =============================================================================
#  2. `-dualTangent off` IS the pre-WP digest, tangent included
# =============================================================================
def _rows_equal(a, b):
    if sys.platform == "win32":
        return a == b
    # the baseline is MSVC's; elsewhere the fork's 1e-6 cross-platform floor
    # ci-coverage: partial -- bit equality on win32, the 1e-6 floor elsewhere
    if len(a) != len(b):
        return False
    for ra, rb in zip(a, b):
        if len(ra) != len(rb):
            return False
        for x, y in zip(ra, rb):
            if isinstance(x, str) and isinstance(y, str) and "0x" in x + y:
                fx, fy = float.fromhex(x), float.fromhex(y)
                if not (abs(fx - fy) <= 1e-6 * max(1.0, abs(fy)) or (fx != fx and fy != fy)):
                    return False
            elif x != y:
                return False
    return True


def test_off_reproduces_the_pre_wp_digest():
    """WP-129's ls3d_s1 (IntScheme 1, TanType 2, zero free DOF): its baseline row holds the
    stress, strain, state, the DELIVERED TANGENT and the census, from a pre-WP-278 binary.
    `-dualTangent off` reproduces it; the default (dual) reproduces every column but the
    tangent, and differs there on the plastic rows."""
    with open(b129.BASELINE) as fh:
        ref = json.load(fh)["decks"]["ls3d_s1"]
    off = b129._deck_3d("LadrunoSANISAND", 1, 2, b129._INCS_3D)     # names -dualTangent off
    assert _rows_equal(off, ref), "-dualTangent off does not reproduce the pre-WP digest"
    b127._build_3d("LadrunoSANISAND", b129._PARAMS, (1, 2, 1, 1.0e-7, 1.0e-7), 10, 3.0e-6,
                   b129._INCS_3D)
    dflt = b129._run(10, len(b129._INCS_3D))
    assert all(r[0] == 0 for r in dflt), "VACUOUS: a step of the default run failed"
    nstate = len(_g("state"))
    nstats = len(_g("substepStats"))
    t0 = 1 + 6 + 6 + nstate                  # rc, stress, strain, state, then the tangent
    assert all(len(r) == t0 + 36 + nstats for r in dflt), "row layout changed"
    strip = lambda rows: [r[:t0] + r[t0 + 36:] for r in rows]
    assert _rows_equal(strip(dflt), strip(ref)), "the default moved the state or the census"
    assert any(a[t0:t0 + 36] != b[t0:t0 + 36] for a, b in zip(dflt[10:], ref[10:])), \
        "VACUOUS: the default delivers the pre-WP tangent on every plastic row"


# =============================================================================
#  3. persistence: the wire carries the value it is handed
# =============================================================================
def _one_plastic_step():
    """One more step on a restored point, on the plastic stage (the class-wide stage flag is
    re-asserted: the skeleton's constructor reset it) and a fresh analysis."""
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    sani._analysis()
    assert ops.analyze(1) == 0


def _save_restore(build_saved, build_skeleton, td):
    db = os.path.join(td, "rt")
    build_saved()
    sani._elastic_leg(1)
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    for _ in range(5):
        assert ops.analyze(1) == 0
    mid = sani._stress()
    _db_try(db)
    ops.save(1)
    build_skeleton()
    ops.database("File", db)
    ops.restore(1)
    assert sani._stress() == mid
    mode = _g("tangentMode")
    before = _g("dualTangentStats")
    _one_plastic_step()
    after = _g("dualTangentStats")
    return mode, before, after


def test_off_database_restores_off_onto_a_default_skeleton():
    """The likely subtle bug: a database written with the flag 0 -- every pre-WP-278 default
    deck, whose wire block is byte-identical to a `-dualTangent off` one (layout tag 272.1,
    LWIRE_DUAL = 0) -- restored onto a skeleton built with the NEW default (on). The restored
    points must run off: the 0 comes from the wire, the skeleton's 1 must not leak."""
    with tempfile.TemporaryDirectory(prefix="wp278_db_", ignore_cleanup_errors=True) as td:
        mode, before, after = _save_restore(lambda: sani._build("LadrunoSANISAND", 1, OFF),
                                             lambda: sani._build("LadrunoSANISAND", 1, ()), td)
        ops.wipe()
    assert mode == [0.0, 0.0], f"an off database restored as {mode} onto a default skeleton"
    assert after[0] == 0.0 and after[1] == before[1], (before, after)


def test_default_database_restores_the_default_onto_an_off_skeleton():
    with tempfile.TemporaryDirectory(prefix="wp278_db_", ignore_cleanup_errors=True) as td:
        mode, before, after = _save_restore(lambda: sani._build("LadrunoSANISAND", 1, ()),
                                            lambda: sani._build("LadrunoSANISAND", 1, OFF), td)
        ops.wipe()
    assert mode == [1.0, 2.0], f"a default database restored as {mode} onto an off skeleton"
    assert after[0] == 1.0 and after[1] > before[1], (before, after)


def test_on_database_restores_on_onto_a_default_skeleton():
    """An explicit `on` saved stays `on` (1, no safe step), whatever the skeleton's default."""
    with tempfile.TemporaryDirectory(prefix="wp278_db_", ignore_cleanup_errors=True) as td:
        mode, before, after = _save_restore(lambda: sani._build("LadrunoSANISAND", 1, ON),
                                            lambda: sani._build("LadrunoSANISAND", 1, ()), td)
        ops.wipe()
    assert mode == [1.0, 1.0], f"an on database restored as {mode} onto a default skeleton"
    assert after[8] == 0.0, after


def test_restore_mid_window_keeps_the_safe_step(capfd):
    """A default point saved in its window (after the stage flip and a hold, before any real
    plastic step) restores armed, and its next real step is still the safe one. The restore
    prints the mode in force once, since it differs from the skeleton's printed one."""
    with tempfile.TemporaryDirectory(prefix="wp278_db_", ignore_cleanup_errors=True) as td:
        db = os.path.join(td, "rt")
        sani._build("LadrunoSANISAND", 1, ())
        sani._elastic_leg(1)
        assert _g("dualTangentStats")[9] == 1.0, "a stage-0 commit did not arm"
        _db_try(db)
        ops.save(1)
        sani._build("LadrunoSANISAND", 1, OFF)
        capfd.readouterr()
        ops.database("File", db)
        ops.restore(1)
        err = "".join(capfd.readouterr())
        assert err.count("LadrunoSANISAND tag 1: restored with -dualTangent default") == 1, err[-2000:]
        assert _g("tangentMode") == [1.0, 2.0] and _g("dualTangentStats")[9] == 1.0
        _one_plastic_step()
        st = _g("dualTangentStats")
        assert st[8] > 0 and st[9] == 0.0, f"the restored point did not take its safe step: {st}"
        ops.wipe()


_OLD_ENGINE_CHILD = r'''
import os, sys
dist = {dist!r}
# started with -S and PYTHONPATH = dist only: no site .pth may have imported an engine
assert "opensees" not in sys.modules, "an opensees was imported before the script ran"
sys.path.insert(0, dist)
if hasattr(os, "add_dll_directory"):
    os.add_dll_directory(dist)
import opensees as ops
eng = os.path.normcase(os.path.abspath(ops.__file__))
assert eng.startswith(os.path.normcase(dist)), ("the child loaded another engine", eng, dist)
P = {params!r}
XY = [(0., 0.), (1., 0.), (1., 1.), (0., 1.)]
ops.wipe()
ops.model("basic", "-ndm", 3, "-ndf", 3)
for k in range(2):
    for j, (x, y) in enumerate(XY):
        ops.node(4 * k + j + 1, x, y, float(k))
ops.nDMaterial("LadrunoSANISAND", 1, *P)          # the OLD default: no -dualTangent
ops.element("stdBrick", 1, 1, 2, 3, 4, 5, 6, 7, 8, 1)
for k in range(2):
    for j, (x, y) in enumerate(XY):
        ops.fix(4 * k + j + 1, 1 if x == 0. else 0, 1 if y == 0. else 0, 1 if k == 0 else 0)
ops.timeSeries("Linear", 1)
ops.pattern("Plain", 1, 1)
for k in range(2):
    for j, (x, y) in enumerate(XY):
        n = 4 * k + j + 1
        if x == 1.:
            ops.sp(n, 1, {lat!r} * {eax!r})
        if y == 1.:
            ops.sp(n, 2, {lat!r} * {eax!r})
        if k == 1:
            ops.sp(n, 3, -{eax!r})
ops.constraints("Transformation"); ops.numberer("Plain"); ops.system("FullGeneral")
ops.test("NormDispIncr", 1.0e-13, 25, 0); ops.algorithm("Newton")
ops.integrator("LoadControl", 1.0 / {ntot!r}); ops.analysis("Static")
ops.updateMaterialStage("-material", 1, "-stage", 0)
for _ in range({nel!r}):
    assert ops.analyze(1) == 0
ops.updateMaterialStage("-material", 1, "-stage", 1)
for _ in range(5):
    assert ops.analyze(1) == 0
ops.database("File", {db!r})
ops.save(1)
print("OLDENGINE", ops.ladrunoBuild() if hasattr(ops, "ladrunoBuild") else "?",
      " ".join(float(x).hex() for x in ops.eleResponse(1, "material", 1, "stress")))
'''


@pytest.mark.skipif(not os.environ.get("LADRUNO_PRE_WP278_DIST"),
                    reason="set LADRUNO_PRE_WP278_DIST to a pre-WP-278 dist\\bin (opensees.pyd)")
def test_pre_wp278_engine_database_restores_off():
    """A database written by a GENUINE pre-WP-278 engine (its default deck, no -dualTangent)
    restores off onto this engine's default (on) skeleton. Local-only: needs the old dist."""
    import subprocess
    dist = os.path.abspath(os.environ["LADRUNO_PRE_WP278_DIST"])
    # A CLEAN child (first version: run_python_script, no -S and the parent's PYTHONPATH,
    # so a site .pth / the path handed it THIS engine): `-S` (no site), PYTHONPATH = the
    # old dist only, no engine pin. The old database is written there and restored here.
    env = {k: v for k, v in os.environ.items()
           if k not in ("PYTHONPATH", "PYTHONHOME", "LADRUNO_EXPECT_OPENSEES")}
    env["PYTHONPATH"] = dist
    with tempfile.TemporaryDirectory(prefix="wp278_olddb_", ignore_cleanup_errors=True) as td:
        db = os.path.join(td, "old")
        script = _OLD_ENGINE_CHILD.format(dist=dist, params=list(sani._PARAMS), lat=sani._LAT,
                                          eax=sani._E_AX, ntot=sani._NTOT, nel=sani._N_EL, db=db)
        p = subprocess.run([sys.executable, "-S", "-u", "-c", script], cwd=td, env=env,
                           stdin=subprocess.DEVNULL, capture_output=True, text=True,
                           encoding="utf-8", errors="replace", timeout=300)
        rc, out = p.returncode, p.stdout + (p.stderr or "")
        line = next((ln for ln in out.splitlines() if ln.startswith("OLDENGINE")), None)
        assert rc == 0 and line is not None, out[-3000:]
        old_build, *sig_hex = line.split()[1:]
        assert old_build != ops.ladrunoBuild(), "LADRUNO_PRE_WP278_DIST is this engine"
        sani._build("LadrunoSANISAND", 1, ())       # the NEW default skeleton: mode 2
        assert _g("tangentMode") == [1.0, 2.0]
        ops.database("File", db)
        ops.restore(1)
        assert _hex(sani._stress()) == sig_hex
        assert _g("tangentMode") == [0.0, 0.0], "a pre-WP-278 database restored ON"
        _one_plastic_step()
        st = _g("dualTangentStats")
        assert st[0] == 0.0 and st[1] == 0.0, st
        ops.wipe()


# =============================================================================
#  4. where the dual cannot act, the default is quietly off
# =============================================================================
@pytest.mark.parametrize("opts,why", [
    ((129, 2, 1, 1e-7, 1e-7), "needs IntScheme 1"),                                 # SAS-ME
    ((1, 1, 1, 1e-7, 1e-7), "TanType"),
    ((1, 0, 1, 1e-7, 1e-7), "TanType"),
    ((1, 2, 1, 1e-7, 1e-7, "-implex", "-maxSubsteps", 500), "-implex"),
    ((2, 2, 1, 1e-7, 1e-7, "-cppmTangent", "vanilla"), "-cppmTangent vanilla"),
], ids=["sasme", "tantype1", "tantype0", "implex", "cppm_vanilla"])
def test_quiet_off_where_the_dual_cannot_act(opts, why, capfd):
    capfd.readouterr()
    sani._build("LadrunoSANISAND", 1, opts)
    err = capfd.readouterr()
    text = err.err + err.out
    assert "-dualTangent off (default for this deck" in text and why in text, text[-3000:]
    assert not any("WARNING" in ln and "dualTangent" in ln for ln in text.splitlines()), text
    assert _g("tangentMode") == [0.0, 0.0]
    sani._elastic_leg(1)
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    for _ in range(3):
        ops.analyze(1)
    st = _g("dualTangentStats")
    assert st[0] == 0.0 and st[1] == 0.0, st


@pytest.mark.parametrize("opts,why", [
    ((129, 2, 1, 1e-7, 1e-7), "needs IntScheme 1"),
    ((1, 1, 1, 1e-7, 1e-7), "TanType"),
    ((1, 2, 1, 1e-7, 1e-7, "-implex", "-maxSubsteps", 500), "-implex"),
], ids=["sasme", "tantype1", "implex"])
def test_explicit_off_is_accepted_as_a_no_op_there(opts, why, capfd):
    """Owner's WP-278 ruling: `-dualTangent off` may be written on EVERY deck (to reproduce
    pre-WP-278 behaviour); where the dual cannot act it is a no-op, reported, never warned."""
    warn = lambda t: [ln for ln in t.splitlines() if "WARNING" in ln]
    capfd.readouterr()
    sani._build("LadrunoSANISAND", 1, tuple(opts))
    base = "".join(capfd.readouterr())
    sani._build("LadrunoSANISAND", 1, tuple(opts) + OFF)
    text = "".join(capfd.readouterr())
    assert "-dualTangent off (user; a no-op on this deck" in text and why in text, text[-3000:]
    assert not any("dualTangent" in ln for ln in warn(text)), text[-3000:]
    assert warn(text) == warn(base), "the explicit `off` added a WARNING"
    assert _g("tangentMode") == [0.0, 0.0]


@pytest.mark.parametrize("opts", [
    (129, 2, 1, 1e-7, 1e-7, "-dualTangent", "on"),
    (1, 1, 1, 1e-7, 1e-7, "-dualTangent", "on"),
    (1, 2, 1, 1e-7, 1e-7, "-implex", "-maxSubsteps", 500, "-dualTangent", "on"),
])
def test_explicit_on_is_still_refused_there(opts):
    with pytest.raises(Exception):
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 3)
        ops.nDMaterial("LadrunoSANISAND", 1, *sani._PARAMS, *opts)


# =============================================================================
#  5. the startup line names the mode
# =============================================================================
@pytest.mark.parametrize("opts,want", [
    ((), "-dualTangent default (dual with a safe first step) (WP-278"),
    ((2, 2, 1, 1e-7, 1e-7), "-dualTangent default (dual with a safe first step) (WP-278"),
    (ON, "-dualTangent on (user)"),
    (OFF, "-dualTangent off (user)"),
])
def test_startup_line_names_the_mode(opts, want, capfd):
    capfd.readouterr()
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    ops.nDMaterial("LadrunoSANISAND", 1, *sani._PARAMS, *opts)
    text = "".join(capfd.readouterr())
    assert text.count("LadrunoSANISAND tag 1: -dualTangent ") == 1, text[-3000:]
    assert want in text, text[-3000:]


# =============================================================================
#  6. WP-274: the runtime switch still returns to the constructor's TanType
# =============================================================================
def test_runtime_switch_on_the_default_deck():
    incs = b127._iso_dev(40, 5.0e-3, 0.5)[:12]
    b127._build_3d("LadrunoSANISAND", b127._PARAMS, (), 10, 3.0e-6, incs)
    ops.updateMaterialStage("-material", 1, "-stage", 0)
    for _ in range(10):
        assert ops.analyze(1) == 0
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    for _ in range(5):
        assert ops.analyze(1) == 0
    assert _g("tangentMode") == [1.0, 2.0]
    ops.setParameter("-val", 0, "-ele", 1, "dualTangent")
    assert _g("tangentMode") == [0.0, 0.0]
    assert ops.analyze(1) == 0
    assert _g("tangent") == _g("consistentTangent"), "dualTangent 0 did not return to TanType 2"
    ops.setParameter("-val", 2, "-ele", 1, "dualTangent")        # WP-278: back to the default
    assert _g("tangentMode") == [1.0, 2.0]
    before = _g("dualTangentStats")
    assert ops.analyze(1) == 0
    st = _g("dualTangentStats")
    assert st[1] > before[1], (before, st)       # the dual tangent was attempted again
    if st[6] == 1.0:                             # a valid one is what the element got
        assert _g("tangent") == _g("dualTangent")


# =============================================================================
#  7. MPM soil particles (WP-232k) run with the default
# =============================================================================
def test_mpm_soil_column_runs_with_the_default():
    """The S6 column (mode A, gimp, l0 4): staged, flipped, part of the surcharge. Every
    particle carries the default and runs the dual tangent on its plastic stage. The
    symmetric-SOE admission (unsymmetricSoil) is unchanged: SANISAND without -implex is
    unsymmetric, as TanType 2 was."""
    if not hasattr(ops, "mpm"):
        pytest.skip("this opensees build has no `mpm` command")
    sys.path.insert(0, _HERE)
    import ladruno_mpm_soil_s_harness as S
    cmd = S.load("s2_column.json")["decks"]["sanisand"]["cmd"]
    assert "-dualTangent" not in cmd
    S.column_build(ops, cmd, "gimp", "A", l0=4.0)
    ops.mpm("analyze", 10, 0.1)
    ops.mpm("stage", 1, 1)
    ops.mpm("analyze", 2, 0.1)
    y = S._l(ops.mpm("particleData", "x"))[1::2]
    m = S._l(ops.mpm("particleData", "m"))
    ytop = max(y)
    for i in (1, 2, 3):
        bf = []
        for k in range(len(m)):
            f = -(50.0 * 0.25) * i / 6 if ytop - y[k] < 0.125 else 0.0
            bf += [0.0, f / m[k]]
        ops.mpm("particleBodyForce", *bf)
        assert int(ops.mpm("analyze", 1, 0.1)) == 0
    st = S._l(ops.mpm("particleResponse", "dualTangentStats"))
    assert len(st) % 18 == 0 and st, st      # WP-279: 18 slots (11 before)
    per = [st[18 * p:18 * p + 18] for p in range(len(st) // 18)]
    assert all(r[0] == 1.0 for r in per), "a particle lost the default"
    assert sum(r[1] for r in per) > 0, "no particle ran a dual tangent"
    sig = S._l(ops.mpm("particleData", "sig"))
    assert all(math.isfinite(x) for x in sig)
    ops.wipe()
