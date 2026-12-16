# ------------------------------------------------------------------------------
# Ladruno OpenSees fork — file added by the Ladruno project
# Author:    Nicolas Mora Bowen — APE Ingenieria (ladruno.com)
# Provenance: Original fork-authored source; not present in upstream OpenSees.
# License:   See root LICENSE.md (upstream academic/non-commercial terms apply
#            to upstream-derived portions; fork additions are (c) the author).
# ------------------------------------------------------------------------------
"""WP-285 gap G07: the tension cutoff at the floored apex goes through solve_tension_corner.

LadrunoHS cuts tension on the MEAN stress, p >= p_cut = max(p_min - c cot phi, -sigma_t), with
p_min = max(1e-6, pMinRatio p_ref). Before WP-285 the kernel had two cases. When p_cut was the
floored apex p_min - a (case a: sigma_t >= a - p_min, and the default whenever c cot phi <= p_min,
so every c' = 0 deck and the T5 deck, c' 0.02 phi 27.47: a = 0.0385 < 0.1), every trial with
p_tr <= p_cut returned sigma = p_cut I with C_alg = 1e-3 C_e. That branch never tested the tension
multiplier lambda_t that case (b), solve_tension_corner, applies, and the floored apex is not a
point: the failure cone admits the disc q <= M_c p_min / Theta there. With psi > 0 the update
jumped by O(q_tr) at p_tr = p_cut and Newton entered a period-3 cycle: the T5 associated Prandtl
strip walled at s/B ~ 0.001 with no material refusal, and -sigmat changed nothing. The fix deletes
case (a); every p_tr <= p_cut trial goes through solve_tension_corner (p = p_cut, q continuous at
p_hat = max(p_min, p_cut + a), and only while lambda_t >= 0).

Every deck names -cornerSens and runs fd and dual (the default stays fd: a dual default, WP-285 G15 B,
was reverted in review round 1).

The tension-tangent floor (owner decision 2026-12-10, landed before this file: "keep a 1e-3*C_e
tangent floor at a fully detached tension point, in both apex cases") applies here too: a
floored-apex return on the failure line or the cap (solve_tension_corner modes 2 and 3) ships its
consistent tangent + 1e-3 C_e. Stresses and history are those of the corner (the criteria below
judge stresses and convergence only, unchanged); WP-282's c' = 0 bare InitialStateAnalysis hold,
which the first G07 attempt broke (mode 2, C_yy 4.1e-13 without a floor), re-settles with it.

Measured on the build before the fix (ladrunoBuild 60e361f2c, source e86a8a3f8 = WP-285 G14),
2026-12-10, fd and dual alike:
  * (a) neighbour stress jump at p_tr = p_cut, (p0, q_tr) = (0.5, 20) / (2.0, 10): default 12.19 /
    5.985 kPa, sigmat 12.19 / 5.985, pmin5_sigmat 12.35 / 6.145, psi3 3.983 / 1.921, c0 12.19 /
    5.986. Controls: pmin5 (case b) passes; psi0 passes the jump criterion but q collapses from
    0.080 to 0 at the first tension point.
  * (b) the 96-element half strip walls at s = 0.975 mm (c' 0.02) and 0.972 mm (c' 0), 39 cut-backs,
    no refusal; psi0 and c' 0.0525 (case b) reach 6 mm with 0 cut-backs.
  * (c) the stress-free cohesionless guard: see test_g07_stress_free_cohesionless_guard.
Measured after the fix: see the commit body and the ledger fragment's G07 paragraph.
"""
import math

import numpy as np
import pytest

from _testbed import ops

pytestmark = [pytest.mark.zone_a]

# ---------------------------------------------------------------------------------------------
# Criteria, fixed 2026-12-10 before the first fork run, each with its reason.
# ---------------------------------------------------------------------------------------------
# apex_jump_sweep.py's criterion, fixed before the T5 probe (job 14337): a neighbour stress change
# is a JUMP when it is more than 100x the median neighbour change (two orders above the smooth
# rate of the sweep) AND more than 0.01 kPa (above any stress resolution that matters at
# p_ref = 100).
JUMP_FACTOR = 100.0
JUMP_MIN = 0.01
# Tension returns sit on p_cut: the kernel writes p = p_cut; 1e-9 relative leaves room for the
# Voigt reconstruction and the element's stress read-back only.
P_CUT_TOL = 1.0e-9
# psi = 0 control: the old collapse returned q = 0 exactly at the first tension point; a continuous
# map changes q by about one sweep step there, far less than half.
Q_KEEP = 0.5
# Half strip: the target is 6 mm (s/B 0.003), 6x the default wall on this mesh and 2.6x the T5 B/8
# wall. The criterion is reaching it; the cut-back count and census go in the message only.
S_TARGET = 6.0e-3

CORNERS = ["fd", "dual"]
PHI = 27.47
NU, EUR = 0.45, 135000.0
G_UR, K_UR = EUR / (2.0 * (1.0 + NU)), EUR / (3.0 * (1.0 - 2.0 * NU))
A_T5 = 0.02 / math.tan(math.radians(PHI))      # c cot phi of the T5 deck, 0.0385 < p_min = 0.1
CUBE = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]

# variant: (c, psi, options, kind). "gap": case (a) today, must have no jump; "control": no jump
# today by the criterion (pmin5 is case b and passes today; psi0 passes the jump criterion but
# fails today on Q_KEEP, its q collapsing to 0 at the first tension point).
SWEEP_VARIANTS = {
    "default":      (0.02, PHI, [], "gap"),
    "sigmat":       (0.02, PHI, ["-sigmat", A_T5], "gap"),
    "pmin5_sigmat": (0.02, PHI, ["-pMinRatio", 1.0e-5, "-sigmat", A_T5], "gap"),
    "psi3":         (0.02, 3.0, [], "gap"),
    "c0":           (0.0, PHI, [], "gap"),
    "pmin5":        (0.02, PHI, ["-pMinRatio", 1.0e-5], "control"),
    "psi0":         (0.02, 0.0, [], "control"),
}
SWEEP_CASES = [(0.5, 20.0), (2.0, 10.0)]      # (isotropic p0, q_tr) in kPa
N_SWEEP = 401


def _opt(extra, name, default):
    return float(extra[extra.index(name) + 1]) if name in extra else default


def _p_cut(c, extra):
    p_min = max(1.0e-6, _opt(extra, "-pMinRatio", 1.0e-3) * 100.0)
    return max(p_min - c / math.tan(math.radians(PHI)), -_opt(extra, "-sigmat", 0.0))


def _one_return(c, psi, p0, e, extra, corner):
    """ONE return from the isotropic -sig0 p0 start: a stdBrick unit cube with all 24 DOFs
    prescribed to the homogeneous strain e (kernel sign, compression positive), one step."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for i, xyz in enumerate(CUBE, 1):
        ops.node(i, *map(float, xyz))
    ops.nDMaterial("LadrunoHS", 1, 45000.0, 45000.0, EUR, 0.0, c, PHI, psi, "-nu", NU, "-pref", 100.0,
                   "-Rf", 0.9, "-lodeShape", "mc", "-pop", 1000.0, "-sig0", p0, "-stage", 1,
                   "-cornerSens", corner, *extra)
    ops.element("stdBrick", 1, *range(1, 9), 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for i, xyz in enumerate(CUBE, 1):
        for d in range(3):
            ops.sp(i, d + 1, -float(e[d]) * float(xyz[d]))
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Transformation")
    ops.test("NormDispIncr", 1.0e-12, 10, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    rc = ops.analyze(1)
    s = -np.array(ops.eleResponse(1, "material", 1, "stress"), float)   # compression positive
    reg = int(round(ops.eleResponse(1, "material", 1, "regime")[0]))
    ops.wipe()
    return rc, s, reg


def _q(s):
    pm = s[:3].mean()
    dev = np.array([s[0] - pm, s[1] - pm, s[2] - pm])
    return math.sqrt(1.5 * (float(dev @ dev) + 2.0 * float(s[3:] @ s[3:])))


@pytest.mark.parametrize("corner", CORNERS)
@pytest.mark.parametrize("variant", list(SWEEP_VARIANTS))
def test_g07_floored_apex_return_is_continuous(variant, corner):
    """The T5 f4 material, one return per point from isotropic -sig0 p0 along a plane-strain trial
    with the deviator fixed (q_tr) and p_tr swept linearly from p0 to -0.3 kPa (401 points): no
    neighbour jump, every point converges, every tension return sits on p_cut, and with psi = 0 q
    does not collapse at the first tension point."""
    c, psi, extra, _ = SWEEP_VARIANTS[variant]
    p_cut = _p_cut(c, extra)
    msgs = []
    for p0, q_target in SWEEP_CASES:
        g = q_target / (math.sqrt(3.0) * G_UR)
        sigs, regs, bad_rc, off_cut = [], [], 0, []
        for t in np.linspace(0.0, 1.0, N_SWEEP):
            ptr = p0 + t * (-0.3 - p0)
            ev = (ptr - p0) / K_UR
            rc, s, reg = _one_return(c, psi, p0, np.array([ev / 2 + g / 2, ev / 2 - g / 2, 0.0]), extra, corner)
            bad_rc += rc != 0
            if reg == 6 and abs(s[:3].mean() - p_cut) > P_CUT_TOL * max(1.0, abs(p_cut)):
                off_cut.append((round(ptr, 6), s[:3].mean()))
            sigs.append(s)
            regs.append(reg)
        d = np.linalg.norm(np.diff(np.array(sigs), axis=0), axis=1)
        med, i = float(np.median(d)), int(d.argmax())
        jump = d[i] > JUMP_FACTOR * max(med, 1.0e-15) and d[i] > JUMP_MIN
        line = (f"p0 {p0} q {q_target}: max {d[i]:.4g} kPa (median {med:.3g}) at regimes "
                f"{regs[i]} -> {regs[i + 1]}, rc != 0 at {bad_rc}, off p_cut {off_cut[:3]}, "
                f"regimes {sorted(set(regs))}")
        ok = not jump and bad_rc == 0 and not off_cut
        if psi == 0.0:
            # psi = 0: lambda_t >= 0, so the sweep must reach tension, and q must not collapse there
            # (with psi > 0 the dilatancy can keep every return on the cone, lambda_t < 0)
            k = regs.index(6) if 6 in regs else -1
            ok = ok and k > 0
            if k > 0:
                q_ten, q_cone = _q(sigs[k]), _q(sigs[k - 1])
                line += f", q {q_cone:.4g} -> {q_ten:.4g} at the first tension point"
                ok = ok and q_ten >= Q_KEEP * q_cone
        if not ok:
            msgs.append(line)
    assert not msgs, f"{variant} -cornerSens {corner}: " + " | ".join(msgs)


# ---------------------------------------------------------------------------------------------
# (b) a reduced BVP: the associated cap-off T5 wall on a 96-element half Prandtl strip
# ---------------------------------------------------------------------------------------------
# row: (c, psi, kind). "gap": walls today; "guard": reaches the target today (psi0; c' 0.0525 is
# case b today, c cot phi = 0.1008 > p_min, one step across the case boundary from 0.0515).
STRIP_ROWS = {
    "c002": (0.02, PHI, "gap"),
    "c0": (0.0, PHI, "gap"),
    "psi0": (0.02, 0.0, "guard"),
    "c00525": (0.0525, PHI, "guard"),
}


def _half_strip(c, psi, corner, h=0.5, W=6.0, H=4.0):
    """Half Prandtl strip, B = 2 m (half footing b = 1 m), domain W x H, h x h LadrunoQuad bbar
    PlaneStrain; base fixed, both sides ux fixed, weightless. Stage 0: a 10 kPa consistent nodal
    surcharge on the whole top in 4 steps; loadConst, stage 1 and a zero step. Rough rigid footing:
    footing nodes ux fixed and uy prescribed by sp (Linear series). Push with UmfPack, Newton,
    NormUnbalance 1e-6 25: ds0 1e-4 m, x1.5 after a success up to 3.5e-4, halved on a failure,
    floor ds0/64. Returns (reached, s, q_max, steps, cuts, census)."""
    b, q0 = 1.0, 10.0
    nx, ny = int(round(W / h)), int(round(H / h))
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)

    def nid(i, j):
        return j * (nx + 1) + i + 1

    for j in range(ny + 1):
        for i in range(nx + 1):
            ops.node(nid(i, j), i * h, -H + j * h)
    ops.nDMaterial("LadrunoHS", 1, 45000.0, 45000.0, EUR, 0.0, c, PHI, psi, "-nu", NU, "-pref", 100.0,
                   "-Rf", 0.9, "-lodeShape", "mc", "-stage", 0, "-pop", 1000.0, "-cornerSens", corner)
    ne = 0
    for j in range(ny):
        for i in range(nx):
            ne += 1
            ops.element("LadrunoQuad", ne, nid(i, j), nid(i + 1, j), nid(i + 1, j + 1), nid(i, j + 1), 1,
                        "-formulation", "bbar", "-type", "PlaneStrain", "-thick", 1.0)
    for i in range(nx + 1):
        ops.fix(nid(i, 0), 1, 1)
    for j in range(1, ny + 1):
        ops.fix(nid(0, j), 1, 0)
        ops.fix(nid(nx, j), 1, 0)
    foot = [nid(i, ny) for i in range(nx + 1) if i * h <= b + 1.0e-9]
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for i in range(nx + 1):
        ops.load(nid(i, ny), 0.0, -q0 * h * (0.5 if i in (0, nx) else 1.0))
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormDispIncr", 1.0e-12, 20, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.25)
    ops.analysis("Static")
    assert ops.analyze(4) == 0
    ops.loadConst("-time", 0.0)
    ops.updateMaterialStage("-material", 1, "-stage", 1)
    ops.integrator("LoadControl", 0.0)
    assert ops.analyze(1) == 0
    for n in foot:
        if n != nid(0, ny):
            ops.fix(n, 1, 0)
    ops.loadConst("-time", 0.0)
    ops.timeSeries("Linear", 2)
    ops.pattern("Plain", 2, 2)
    for n in foot:
        ops.sp(n, 2, -1.0)
    ops.integrator("LoadControl", 0.0)
    ops.analyze(1)
    ds0, dsmax, dsmin = 1.0e-4, 3.5e-4, 1.0e-4 / 64.0
    ds, s, steps, cuts, q_max = ds0, 0.0, 0, 0, 0.0
    ops.test("NormUnbalance", 1.0e-6, 25, 0)
    reached = True
    while s < S_TARGET - 1.0e-12:
        ops.integrator("LoadControl", ds)
        if ops.analyze(1) == 0:
            s += ds
            steps += 1
            ops.reactions()
            q_max = max(q_max, -sum(ops.nodeReaction(n)[1] for n in foot) / b)
            ds = min(dsmax, 1.5 * ds)
        else:
            cuts += 1
            ds *= 0.5
            if ds < dsmin:
                reached = False
                break
    census = {}
    for e in range(1, ne + 1):
        for gp in range(1, 5):
            r = int(round(ops.eleResponse(e, "material", gp, "regime")[0]))
            census[r] = census.get(r, 0) + 1
    ops.wipe()
    return reached, s, q_max, steps, cuts, dict(sorted(census.items()))


@pytest.mark.parametrize("corner", CORNERS)
@pytest.mark.parametrize("row", list(STRIP_ROWS))
def test_g07_associated_half_strip_reaches_target(row, corner):
    """The associated cap-off T5 material on a 96-element half Prandtl strip reaches s = 6 mm.
    Stop rule (spec): if a gap row still walls after the fix, report it; do not change the mesh,
    the step control or the criterion."""
    c, psi, _ = STRIP_ROWS[row]
    reached, s, q_max, steps, cuts, census = _half_strip(c, psi, corner)
    assert reached, (f"{row} -cornerSens {corner}: walls at s = {1000 * s:.3f} mm (s/B {s / 2.0:.5f}), "
                     f"q_max {q_max:.2f} kPa, {steps} steps, {cuts} cut-backs, census {census}")


# ---------------------------------------------------------------------------------------------
# (c) guard (critic 1): a stress-free cohesionless point. With case (a) gone its first trial (zero
# strain) is a tension-corner mode-0 return, whose consistent tangent is 2 G I_dev with ZERO bulk
# stiffness (before G07: 1e-3 C_e). On 14c6fa0cc a force-driven isotropic load on a stress-free
# c' = 0 cube therefore met a singular K: rc -3 with NormDispIncr 1.59e15 / 3.97e14 / 9.94e13 after
# 100 iterations at N = 1 / 4 / 16, where the pre-G07 build (b328fadf0) failed bounded, 292 / 73 / 18.
# Owner decision 2026-12-10 (WP-285 part 3): "Floor it: floor mode 0 only where q_lim = 0, the
# stress-free c' = 0 point. That keeps the old apex floor as 'keep' said." There the cap has collapsed
# to the apex at p_cut (q_lim = min(q_fail, q_cap) == 0.0 exactly, the solver's own value), q_tr == 0,
# and the tangent is now 2 G I_dev + 1e-3 C_e: the pre-G07 bulk part 1e-3 K_e is back. The isotropic
# start still fails, bounded as before G07 (issue #1271).
# Criteria, re-declared before the part-3 run (commit dbba1d893), replacing "rc != 0 or finite",
# which passed both a bounded non-convergence and a singular K:
#   iso:  converge with finite results, or fail BOUNDED: the last NormDispIncr norm of the failed
#         step is finite and <= T_BOUNDED. 1e6 is 3.5 decades above the largest bounded value (292)
#         and 7.9 below the smallest singular one (9.94e13); for a 1 m cube a 1e6 m displacement
#         increment only means "numerically singular" (|du| ~ |F| / (eps_mach |K|)).
#   oedo: converge (rc 0) with finite results: it does on 14c6fa0cc at N = 1, 4, 16 (u_z -0.141807 /
#         -0.045192 / -0.0209018); a return to non-convergence must fail here, not pass as "loud".
# The norm READER (not the criterion) was fixed after the first after-run: the declared read
# testNorm()[testIter() - 1] fell off the end after a failed step (testIter() is maxIter + 1 there)
# and returned nan, on both builds. It is now norms[min(testIter(), len(norms)) - 1], the last norm
# of the step; the criterion and T_BOUNDED (1e6) did not move, and the before build (14c6fa0cc) was
# re-run with the fixed reader: the iso rows fail on 1.59e15 / 3.97e14 / 9.94e13 > 1e6.
# ---------------------------------------------------------------------------------------------
SAND = [30000.0, 30000.0, 90000.0, 0.5, 0.0, 35.0, 5.0]
T_BOUNDED = 1.0e6


def _guard_cube(kind, corner, N):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for i, (x, y, z) in enumerate(CUBE, 1):
        ops.node(i, float(x), float(y), float(z))
        if kind == "oedo":           # the G14 sand oedometer: x and y fixed, z fixed at z = 0
            ops.fix(i, 1, 1, int(z == 0))
        else:                        # isotropic: symmetry rollers on the three coordinate planes
            ops.fix(i, int(x == 0), int(y == 0), int(z == 0))
    ops.nDMaterial("LadrunoHS", 1, *SAND, "-cornerSens", corner)
    ops.element("stdBrick", 1, *range(1, 9), 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for i, (x, y, z) in enumerate(CUBE, 1):
        fx = -0.25 * 400.0 if (kind == "iso" and x == 1) else 0.0
        fy = -0.25 * 400.0 if (kind == "iso" and y == 1) else 0.0
        fz = -0.25 * 400.0 if z == 1 else 0.0
        ops.load(i, fx, fy, fz)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-12, 100, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0 / N)
    ops.analysis("Static")
    rc = ops.analyze(N)
    u = [ops.nodeDisp(7, d) for d in (1, 2, 3)]
    sig = list(ops.eleResponse(1, "material", 1, "stress"))
    # The last NormDispIncr norm of the last (failed or converged) step. After a failed step
    # testIter() is maxIter + 1 (101) while testNorm() holds the step's 100 norms, hence the min.
    it = ops.testIter()
    norms = [float(v) for v in ops.testNorm()]
    last = norms[min(it, len(norms)) - 1] if it > 0 and norms else float("nan")
    ops.wipe()
    return rc, u, sig, last


@pytest.mark.parametrize("corner", CORNERS)
@pytest.mark.parametrize("N", [1, 4, 16])
@pytest.mark.parametrize("kind", ["iso", "oedo"])
def test_g07_stress_free_cohesionless_guard(kind, N, corner):
    """A stress-free c' = 0 sand cube (the G14 SAND, no -sig0, stage 1, option off) loaded to 400 kPa
    by forces in N steps, isotropically (three symmetry rollers) or in the G14 oedometer. iso:
    converge with finite results, or fail bounded (last NormDispIncr norm <= T_BOUNDED, not a
    singular K); oedo: converge with finite results. Before WP-285 part 3 (14c6fa0cc) the iso rows
    fail (1.59e15 / 3.97e14 / 9.94e13)."""
    rc, u, sig, last = _guard_cube(kind, corner, N)
    finite = all(math.isfinite(v) for v in u + sig)
    why = (kind, N, corner, rc, u, sig, last)
    if kind == "oedo":
        assert rc == 0 and finite, why
    elif rc == 0:
        assert finite, why
    else:
        assert math.isfinite(last) and last <= T_BOUNDED, why
