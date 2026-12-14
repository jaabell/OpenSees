"""WP-282 gap G02: LadrunoHS under `InitialStateAnalysis on/off`, and the wrapper's parameters.

`InitialStateAnalysis off` calls Domain::revertToStart BEFORE it clears the
ops_InitialStateAnalysis flag (SRC/interpreter/OpenSeesMiscCommands.cpp), to zero the gravity
displacements. Guarded materials (DruckerPrager, ManzariDafalias, LadrunoSANISAND, PM4Sand)
keep their committed state while the flag is on. LadrunoHS did not: its revertToStart always
re-initialised the committed state, so the McGann recipe wiped the gravity stress, p_p,
gamma_p and the HSsmall history. Measured on the unmodified WP-282 build (ladruno 32851315c),
stdBrick oedometer, 100 kPa:
  * wrapped stage 1: after `off` syy -22.35 (gravity -100), p_p 15.34 (gravity 69.90); the hold
    step settles uy -2.844e-2 (gravity -9.34e-3, 0 expected); +50 kPa gives duy -1.5527e-3
    against the no-ISA reference -1.5258e-3;
  * bare stage 1: the hold step fails (NormDispIncr, 50 iterations, rc -3);
  * `updateMaterialStage` aimed at the HS tag inside InitialStateAnalysisWrapper prints
    "no effect" and the material stays elastic (p_p 0.1 against 70.415);
  * `setParameter ... cornerSens` through the wrapper is refused.

The fix (G02): LadrunoHS::revertToStart returns at once while the flag is on (the start state
moved into a private initStartState(), which the constructors call); the vanilla wrapper
forwards every parameter name it does not own (and an owned name aimed at the wrapped
material's tag; aimed at a third tag it stays refused, as vanilla) to the wrapped material,
and updateParameter returns the wrapped material's code.

Wrapped (the McGann recipe) the displacements are zeroed exactly: the wrapper's strain offset
makes the post-off strain increment bitwise 0, which takes the kernel's exact elastic branch.
Bare, the committed state is kept, but the zeroed displacements unload the point (the
WP-152 quirk) and the next step re-settles to the gravity displacement.

Deck: one stdBrick unit cube as an oedometer (ux, uz fixed everywhere, uy fixed at y = 0,
25 kPa per top node) and a PlaneStrain quad 1 x 1 (ux fixed everywhere, uy at y = 0, 50 per
top node). HS set 30000 30000 90000 0.5 0 35 5 -nu 0.2 -pref 100 -Rf 0.9; HSsmall adds
G0ref 120000, gamma07 2e-4. Gravity in 10 LoadControl steps of 0.1, NormDispIncr 1e-10 50,
Newton, FullGeneral. Hold = LoadControl 0.0 x 1; +50 kPa = a second pattern, 0.2 x 5.
"""
import pytest

from _testbed import ops

pytestmark = [pytest.mark.zone_a]

CUBE = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
SQUARE = [(0, 0), (1, 0), (1, 1), (0, 1)]
HS = [30000.0, 30000.0, 90000.0, 0.5, 0.0, 35.0, 5.0, "-nu", 0.2, "-pref", 100.0, "-Rf", 0.9]
HSSMALL = HS[:7] + [120000.0, 2.0e-4] + HS[7:]
MATS = {"LadrunoHS": HS, "LadrunoHSSmall": HSSMALL}

# ---------------------------------------------------------------------------------------------
# Tolerances, fixed when the test was written (2026-12-09), each with its reason.
# ---------------------------------------------------------------------------------------------
# T_off: wrapped, the post-off strain increment is bitwise 0, which takes the kernel's
# elastic branch (norm_deps_sq <= 1e-30); that branch returns the committed state exactly.
T_OFF_SYY = 1.0e-9          # kPa, absolute
T_OFF_STATE = 1.0e-12       # p_p and gamma_p, relative
# T_hold: NormDispIncr 1e-10 bounds a hold step from an equilibrium state to ~1e-10 m,
# about 1e-8 of the 9.3e-3 m settlement (1e-7 of the 7.6e-4 m stage-0 settlement).
T_HOLD_UY = 1.0e-6          # |uy_hold| <= T_HOLD_UY |uy_grav|
# stiffness <= 1e5 kPa times 1e-10 m: 1e-5 kPa; 1e-4 kPa is 1e-6 of the applied stress.
T_HOLD_SYY = 1.0e-4         # kPa, absolute
T_HOLD_STATE = 1.0e-8       # p_p, relative
# T_inc: 5 steps x NormDispIncr 1e-10 is ~5e-10 m against a 1.5e-3 m increment.
T_INC = 1.0e-6              # dUY(+50) and p_p(+50), relative to the no-ISA reference
# Identical operation sequences (the flag only changes what a guarded revertToStart does).
T_SAME = 1.0e-12


@pytest.fixture(autouse=True)
def _isa_flag_off():
    """ops_InitialStateAnalysis is a process global that wipe() does not reset: a test that
    dies between `on` and `off` would make every later HS revert in this pytest process keep
    its state. Clear it before and after every test."""
    ops.wipe()
    ops.InitialStateAnalysis("off")
    yield
    ops.wipe()
    ops.InitialStateAnalysis("off")


class Deck:
    def __init__(self, elem):
        self.elem = elem
        if elem == "stdBrick":
            self.top = [i for i, (x, y, z) in enumerate(CUBE, 1) if y == 1]
            self.ngp, self.ncomp, self.ndim = 8, 6, 3
        else:
            self.top = [3, 4]
            self.ngp, self.ncomp, self.ndim = 4, 3, 2

    def nodal(self, fy):
        return [0.0, fy] + ([0.0] if self.ndim == 3 else [])


def build(elem="stdBrick", cmd="LadrunoHS", wrap=False, stage=None, isa_before_mesh=False):
    """The oedometer deck. Wrapped: HS tag 2 inside InitialStateAnalysisWrapper 1; bare: HS
    tag 1. The element always uses material tag 1."""
    ops.wipe()
    d = Deck(elem)
    ops.model("basic", "-ndm", d.ndim, "-ndf", d.ndim)
    if isa_before_mesh:
        ops.InitialStateAnalysis("on")
    if elem == "stdBrick":
        for i, (x, y, z) in enumerate(CUBE, 1):
            ops.node(i, float(x), float(y), float(z))
            ops.fix(i, 1, int(y == 0), 1)
    else:
        for i, (x, y) in enumerate(SQUARE, 1):
            ops.node(i, float(x), float(y))
            ops.fix(i, 1, int(y == 0))
    extra = ["-stage", stage] if stage is not None else []
    if wrap:
        ops.nDMaterial(cmd, 2, *MATS[cmd], *extra)
        ops.nDMaterial("InitialStateAnalysisWrapper", 1, 2, d.ndim)
    else:
        ops.nDMaterial(cmd, 1, *MATS[cmd], *extra)
    if elem == "stdBrick":
        ops.element("stdBrick", 1, *range(1, 9), 1)
    else:
        ops.element("quad", 1, 1, 2, 3, 4, 1.0, "PlaneStrain", 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for n in d.top:
        ops.load(n, *d.nodal(-100.0 / len(d.top)))
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-10, 50, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.1)
    ops.analysis("Static")
    return d


def mat(name, gp=1):
    return float(ops.eleResponse(1, "material", gp, name)[0])


def snap(d):
    s = [float(a) for a in ops.eleResponse(1, "stresses")]
    return {
        "syy": sum(s[d.ncomp * k + 1] for k in range(d.ngp)) / d.ngp,
        "uy": sum(float(ops.nodeDisp(n, 2)) for n in d.top) / len(d.top),
        "p_p": mat("p_p"),
        "gamma_p": mat("gamma_p"),
        "regime": mat("regime"),
    }


def gravity():
    rc = ops.analyze(10)
    assert rc == 0, f"gravity failed, rc {rc}"
    ops.loadConst("-time", 0.0)


def hold():
    ops.integrator("LoadControl", 0.0)
    return ops.analyze(1)


def plus50(d):
    ops.pattern("Plain", 2, 1)
    for n in d.top:
        ops.load(n, *d.nodal(-50.0 / len(d.top)))
    ops.integrator("LoadControl", 0.2)
    return ops.analyze(5)


def rel(a, b):
    return abs(a - b) / max(abs(b), 1.0e-300)


def check_hold(h, g, pp_ref, why):
    assert abs(h["uy"]) <= T_HOLD_UY * abs(g["uy"]), \
        f"{why}: the hold step moved uy {h['uy']!r} (gravity {g['uy']!r}; 0 expected)"
    assert abs(h["syy"] + 100.0) <= T_HOLD_SYY, f"{why}: hold syy {h['syy']!r}, -100 expected"
    assert rel(h["p_p"], pp_ref) <= T_HOLD_STATE, f"{why}: hold p_p {h['p_p']!r} vs {pp_ref!r}"


def check_inc(h, f, ref_h, ref_f, why):
    duy, duy_ref = f["uy"] - h["uy"], ref_f["uy"] - ref_h["uy"]
    assert rel(duy, duy_ref) <= T_INC, f"{why}: +50 kPa duy {duy!r} vs no-ISA reference {duy_ref!r}"
    assert rel(f["p_p"], ref_f["p_p"]) <= T_INC, \
        f"{why}: +50 kPa p_p {f['p_p']!r} vs no-ISA reference {ref_f['p_p']!r}"


# =============================================================================================
#  1. the McGann recipe on a stage-1 HS: off keeps the gravity state exactly
# =============================================================================================
@pytest.mark.parametrize("cmd", ["LadrunoHS", "LadrunoHSSmall"])
@pytest.mark.parametrize("elem", ["stdBrick", "quad"])
def test_wrapped_isa_off_keeps_the_gravity_state(elem, cmd):
    # Reference: bare, no ISA.
    d = build(elem, cmd, wrap=False)
    gravity()
    assert hold() == 0
    ref_h = snap(d)
    assert plus50(d) == 0
    ref_f = snap(d)

    # Run: wrapped, ISA on, gravity, off, hold, +50.
    d = build(elem, cmd, wrap=True)
    ops.InitialStateAnalysis("on")
    gravity()
    g = snap(d)
    ops.InitialStateAnalysis("off")
    o = snap(d)
    rc = hold()
    h = snap(d)
    why = f"{elem} {cmd}: gravity {g}, after off {o}, after hold {h}"
    assert abs(o["syy"] - g["syy"]) <= T_OFF_SYY, f"off changed syy: {why}"
    assert rel(o["p_p"], g["p_p"]) <= T_OFF_STATE, f"off changed p_p: {why}"
    assert rel(o["gamma_p"], g["gamma_p"]) <= T_OFF_STATE, f"off changed gamma_p: {why}"
    assert o["uy"] == 0.0, f"off did not zero the displacements: {why}"
    assert rc == 0, f"hold rc {rc}: {why}"
    check_hold(h, g, g["p_p"], why)
    assert plus50(d) == 0
    f = snap(d)
    check_inc(h, f, ref_h, ref_f, f"{why}, after +50 {f}")


# =============================================================================================
#  2. stage 0 inside the wrapper, flipped through the wrapper tag, before or after off
# =============================================================================================
@pytest.mark.parametrize("order", ["off_then_flip", "flip_then_off"])
def test_wrapped_stage0_off_and_flip_in_either_order(order):
    # Reference: bare -stage 0, no ISA, gravity, flip, hold, +50 (probe3 R_noISA_flip:
    # p_p 70.41516152661308, dUY -1.5154148861584325e-3 on 8f3a83341).
    d = build("stdBrick", "LadrunoHS", wrap=False, stage=0)
    gravity()
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    pp_flip = mat("p_p")
    assert hold() == 0
    ref_h = snap(d)
    assert plus50(d) == 0
    ref_f = snap(d)

    d = build("stdBrick", "LadrunoHS", wrap=True, stage=0)
    ops.InitialStateAnalysis("on")
    gravity()
    g = snap(d)
    if order == "off_then_flip":
        ops.InitialStateAnalysis("off")
        ops.updateMaterialStage("-material", 1, "-stage", 1)    # the wrapper tag
    else:
        ops.updateMaterialStage("-material", 1, "-stage", 1)
        ops.InitialStateAnalysis("off")
    o = snap(d)
    rc = hold()
    h = snap(d)
    why = f"{order}: gravity {g}, after off and flip {o}, after hold {h}; reference flip p_p {pp_flip!r}"
    assert rc == 0, f"hold rc {rc}: {why}"
    check_hold(h, g, pp_flip, why)
    assert plus50(d) == 0
    f = snap(d)
    check_inc(h, f, ref_h, ref_f, f"{why}, after +50 {f}")


# =============================================================================================
#  3. bare HS: the state is kept, the zeroed displacements re-settle; a real reset still resets
# =============================================================================================
def test_bare_isa_off_keeps_the_state_and_resettles():
    """Bare, LadrunoHS cannot zero the displacements (it does not know the strain offset the
    wrapper keeps): the `off` update unloads each point to zero strain (WP-152 quirk), and the
    hold step re-settles to the gravity displacement from the kept committed state. A
    post-fix emulation (state kept, displacements zeroed) re-settled in 8 Newton iterations
    to uy -9.338917944214417e-3 against gravity -9.338917944214025e-3.

    The reset leg guards a fix that turns revertToStart into a no-op: with the flag off,
    `ops.reset()` must return the material to its start state. The reference is a fresh build
    followed by the same `ops.reset()`: Domain::revertToStart ends with an update at zero
    strain, and from the stress-free start (c = 0) that update lands on the kernel's tension
    apex (syy = -p_min = -0.1), so the reset state is compared with that sequence, not with 0."""
    d = build("stdBrick", "LadrunoHS", wrap=False)
    p_p_start = mat("p_p")
    ops.reset()
    start = snap(d)

    d = build("stdBrick", "LadrunoHS", wrap=False)
    ops.InitialStateAnalysis("on")
    gravity()
    g = snap(d)
    ops.InitialStateAnalysis("off")
    o = snap(d)
    rc = hold()
    h = snap(d)
    why = f"gravity {g}, after off {o}, after hold {h}"
    assert rc == 0, f"bare hold rc {rc}: {why}"
    assert abs(h["uy"] / g["uy"] - 1.0) <= T_HOLD_UY, f"bare hold did not re-settle: {why}"
    assert abs(h["syy"] + 100.0) <= T_HOLD_SYY, f"bare hold syy: {why}"
    assert rel(h["p_p"], g["p_p"]) <= T_HOLD_STATE, f"bare hold p_p: {why}"

    ops.reset()      # the flag is off now: a real revert
    r = snap(d)
    why = f"after reset {r}, fresh build + reset {start}, p_p at build {p_p_start!r}"
    assert rel(r["p_p"], p_p_start) <= T_SAME, f"reset kept p_p: {why}"
    assert abs(r["syy"] - start["syy"]) <= T_SAME, f"reset kept syy: {why}"
    assert rel(r["gamma_p"], start["gamma_p"]) <= T_SAME, f"reset kept gamma_p: {why}"
    assert r["uy"] == 0.0, why


# =============================================================================================
#  4. the wrapper forwards what it does not own
# =============================================================================================
def test_wrapper_forwards_what_it_does_not_own(capfd):
    # (a) updateMaterialStage aimed at the HS tag (2) inside the wrapper (1), against the same
    #     flip aimed at the wrapper tag: same committed state, same applyStageTransition.
    d = build("stdBrick", "LadrunoHS", wrap=True, stage=0)
    gravity()
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    pp_wrapper_tag = mat("p_p")

    d = build("stdBrick", "LadrunoHS", wrap=True, stage=0)
    gravity()
    capfd.readouterr()
    ops.updateMaterialStage("-material", 2, "-stage", 1)
    err = capfd.readouterr().err
    pp_hs_tag = mat("p_p")
    assert "no effect with material tag 2" not in err, f"the flip aimed at the HS tag was dropped:\n{err}"
    assert rel(pp_hs_tag, pp_wrapper_tag) <= T_SAME, \
        f"flip via the HS tag gives p_p {pp_hs_tag!r}, via the wrapper tag {pp_wrapper_tag!r}"

    # (b) the WP-274 runtime switch through the wrapper.
    build("stdBrick", "LadrunoHS", wrap=True)
    assert [mat("tangentMode", gp) for gp in range(1, 9)] == [0.0] * 8
    ops.setParameter("-val", 1, "-ele", 1, "cornerSens")
    modes = [mat("tangentMode", gp) for gp in range(1, 9)]
    assert modes == [1.0] * 8, f"cornerSens through the wrapper: tangentMode {modes}"


T_ELASTIC = 1.0e-9   # linear elastic oedometer: Newton is exact in one iteration; round-off ~1e-15


@pytest.mark.parametrize("target, scaled", [(None, False), (1, True), (2, True), (99, False)],
                         ids=["no_update", "wrapper_tag", "wrapped_tag", "neither_tag"])
def test_wrapper_owned_name_reaches_only_the_wrapped_tag(target, scaled):
    """An owned name (`shearModulus`) is the wrapper's when aimed at the wrapper's tag (1, vanilla:
    id 10 to the wrapped material), is forwarded when aimed at the WRAPPED material's tag (2), and
    stays refused when aimed at any other tag (99), as vanilla. DruckerPrager's setParameter does
    not check the tag, so forwarding an owned name aimed at ANY tag (the first G02 draft) let
    `shearModulus 99` change its G (probe: uy -4.2857e-4 instead of -6e-4); vanilla refused the
    wrapped tag 2. MaterialStageParameter stops at the first element that claims
    `updateMaterialStage`, so a tag-blind wrapped material must not claim one meant for another
    material. Elastic DruckerPrager oedometer, K 1e5, G 5e4: uy = -100 / (K + 4G/3)."""
    K, G = 1.0e5, 5.0e4
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for i, (x, y, z) in enumerate(CUBE, 1):
        ops.node(i, float(x), float(y), float(z))
        ops.fix(i, 1, int(y == 0), 1)
    ops.nDMaterial("DruckerPrager", 2, K, G, 1.0e9, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0)
    ops.nDMaterial("InitialStateAnalysisWrapper", 1, 2, 3)
    ops.element("stdBrick", 1, *range(1, 9), 1)
    if target is not None:
        ops.setParameter("-val", 2.0 * G, "-ele", 1, "shearModulus", str(target))
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    top = [i for i, (x, y, z) in enumerate(CUBE, 1) if y == 1]
    for n in top:
        ops.load(n, 0.0, -25.0, 0.0)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-10, 50, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.1)
    ops.analysis("Static")
    assert ops.analyze(10) == 0
    uy = sum(float(ops.nodeDisp(n, 2)) for n in top) / len(top)
    g = 2.0 * G if scaled else G
    want = -100.0 / (K + 4.0 * g / 3.0)
    assert rel(uy, want) <= T_ELASTIC, \
        f"shearModulus aimed at tag {target}: uy {uy!r}, want {want!r} (G {'x2' if scaled else 'kept'})"


# =============================================================================================
#  5. regression guard (passes on the unmodified build too)
# =============================================================================================
def test_hs_built_while_isa_is_on_starts_from_its_start_state():
    """Regression guard; it passes on the unmodified build as well. An HS instance built while
    the flag is on must start from its start state: a fix that left `revertToStart()` in the
    constructors would start it from the HSState defaults (p_p 100) with an uninitialised
    tangent. The flag-off build runs the identical operation sequence."""
    d = build("stdBrick", "LadrunoHS", wrap=False)
    gravity()
    ref = snap(d)

    d = build("stdBrick", "LadrunoHS", wrap=False, isa_before_mesh=True)
    gravity()
    got = snap(d)
    ops.InitialStateAnalysis("off")
    for k in ("syy", "uy", "p_p", "gamma_p"):
        assert rel(got[k], ref[k]) <= T_SAME, f"{k}: built under ISA {got}, flag off {ref}"
