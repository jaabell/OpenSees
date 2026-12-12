"""WP-268 review m6: the HSsmall condensed stress paths that WP-268 can move, pinned.

WP-268 corrected HSsmall's dG_sec/deps after a partial Masing reset. That changes the
material tangent, and the sigma_33 condensation Newton of the condensed views
(PlaneStress, PlateFiber) takes its slope from that tangent (implicit), so those two
stress paths may move at tolerance level. Under -implex the slope is kept (d22Slope_),
so they should not move at all.

`paths(ops)` runs a cyclic, non-proportional membrane strain path (partial resets every
few steps) on a PlaneStress quad and on a PlateFiber ASDShellQ4 / LayeredShell, for
LadrunoHSSmall implicit and -implex, and returns two digests of all nodal reactions per
step: a fixed weighted sum and the Euclidean norm.

The fixture `tests/data/ladruno_hs_condensed_pin.json` was written by the PRE-WP-268
engine:

    python tests/ladruno_hs_condensed_paths.py --write tests/data/ladruno_hs_condensed_pin.json <dist\\bin>

The engine was the main checkout's dist built 2026-11-15, whose HS kernel and material
behave as abdcf1026's. `tests/test_ladrunoHS_tangent_gate.py::test_condensed_hssmall_paths_pinned`
compares against it.

WP-285 (G07 floor, owner decision 2026-12-10): the implicit PlaneStress paths at amp 1.5e-3
and 4e-3 DO cross the tension cutoff (regime 6 at steps 9-15 and 31-37, resp. 7-15 and 29-37;
the compression bias below keeps only amp 3e-4 out of it, so the pin's "stays out of tension"
premise is false at amp >= 1.5e-3: issue #1272). There the kernel's tension corner
can return fully detached (mode 2 or 3: q pinned on the failure line or the cap at p_cut), whose
consistent tangent is singular in the meridional plane; WP-285 adds 1e-3 C_e to it, which changes the sigma_33 condensation slope
d22Slope_ and so these two paths by 1.5e-11 and 3.0e-11 of their scale (measured A/B: the same
tree built with and without the floor; the pre-floor engine is within 1.8e-15 of the pre-WP-268
pin). The -implex paths do not move (the IMPL-EX trial forms no consistent tangent). Those two
paths are re-pinned under "repinned" with the floored engine:

    python tests/ladruno_hs_condensed_paths.py --repin tests/data/ladruno_hs_condensed_pin.json <dist\\bin> <key> ...

and the gate compares them with the re-pin at the unchanged 1e-12 and with the pre-WP-268 path
at the floor's declared bound (the condensation Newton's own tolerance, 1e-10).
"""
import json
import math
import os
import sys

MAT = ("LadrunoHSSmall", 1, 30000.0, 30000.0, 90000.0, 0.55, 5.0, 38.0, 10.0, 112500.0, 2.0e-4,
       "-K0nc", 0.45, "-OCR", 2.0, "-sig0", 60.0)
AMPS = (3.0e-4, 1.5e-3, 4.0e-3)
NSTEP = 40


def _strain(amp, k):
    """Compression-biased, non-proportional cycle (tension-positive OpenSees strains).

    Biased toward compression to keep the paths out of the tension cutoff, where the sigma_33
    condensation is nearly flat (sigma_33 hardly depends on eps_33), so eps_33 and the void
    ratio drift with the element and any tangent change. A quad and a shell already disagree
    from step 8 on one engine (pre-existing, issue #1202), and a pin through it would measure
    that, not WP-268. The bias keeps only amp 3e-4 out of it: the implicit PlaneStress paths at
    amp 1.5e-3 and 4e-3 reach the tension regime from steps 9 and 7 (found in WP-285, issue
    #1272; module docstring).
    """
    exx = -amp * (2.0 + math.sin(0.31 * k))
    eyy = -0.6 * amp * (2.0 + math.sin(0.23 * k + 1.0))
    gxy = 1.2 * amp * math.cos(0.17 * k + 0.4)
    return exx, eyy, gxy


def _digest(vals):
    w = [math.sin(1.3 * i + 0.7) for i in range(len(vals))]
    return [sum(a * b for a, b in zip(w, vals)), math.sqrt(sum(v * v for v in vals))]


def _run(ops, view, implex, amp):
    ops.wipe()
    shell = view == "PlateFiber"
    if shell:
        ops.model("basic", "-ndm", 3, "-ndf", 6)
    else:
        ops.model("basic", "-ndm", 2, "-ndf", 2)
    xy = {1: (0.0, 0.0), 2: (1.0, 0.0), 3: (1.0, 1.0), 4: (0.0, 1.0)}
    for n, (x, y) in xy.items():
        if shell:
            ops.node(n, x, y, 0.0)
            ops.fix(n, 1, 1, 1, 1, 1, 1)
        else:
            ops.node(n, x, y)
            ops.fix(n, 1, 1)
    ops.nDMaterial(*(MAT + (("-implex",) if implex else ())))
    if shell:
        ops.section("LayeredShell", 1, 3, 1, 0.1, 1, 0.1, 1, 0.1)
        ops.element("ASDShellQ4", 1, 1, 2, 3, 4, 1)
    else:
        ops.element("quad", 1, 1, 2, 3, 4, 1.0, "PlaneStress", 1)
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1e-10, 20, 0)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    out = []
    for k in range(1, NSTEP + 1):
        exx, eyy, gxy = _strain(amp, k)
        for n, (x, y) in xy.items():
            ops.setNodeDisp(n, 1, exx * x + 0.5 * gxy * y, "-commit")
            ops.setNodeDisp(n, 2, 0.5 * gxy * x + eyy * y, "-commit")
        if ops.analyze(1) != 0:
            # pinned too: some -implex legs refuse mid-path on the pre-WP engine as well
            out.append(["failed", k])
            break
        ops.reactions()
        ndf = 6 if shell else 2
        r = [ops.nodeReaction(n, d + 1) for n in xy for d in range(ndf)]
        out.append(_digest(r))
    ops.wipe()
    return out


def paths(ops):
    res = {}
    for view in ("PlaneStress", "PlateFiber"):
        for implex in (False, True):
            for amp in AMPS:
                res[f"{view}|implex={int(implex)}|amp={amp:g}"] = _run(ops, view, implex, amp)
    return res


if __name__ == "__main__":
    usage = ("usage: ladruno_hs_condensed_paths.py --write <fixture.json> <dist\\bin>\n"
             "       ladruno_hs_condensed_paths.py --repin <fixture.json> <dist\\bin> <key> [<key> ...]")
    if len(sys.argv) < 4 or sys.argv[1] not in ("--write", "--repin") or \
            (sys.argv[1] == "--write" and len(sys.argv) != 4) or (sys.argv[1] == "--repin" and len(sys.argv) < 5):
        sys.exit(usage)
    dist = sys.argv[3]
    os.add_dll_directory(dist)
    sys.path.insert(0, dist)
    import opensees as _ops  # noqa: E402
    if sys.argv[1] == "--write":
        data = {"engine": getattr(_ops, "__file__", ""), "paths": paths(_ops)}
        print("wrote", sys.argv[2], len(data["paths"]), "paths")
    else:
        # WP-285 (G07 floor): re-pin the named keys with this engine; "paths" (pre-WP-268) is kept
        with open(sys.argv[2], encoding="utf-8") as f:
            data = json.load(f)
        new = paths(_ops)
        keys = sys.argv[4:]
        if not set(keys) <= set(new):
            sys.exit("unknown key(s): %s" % sorted(set(keys) - set(new)))
        data.setdefault("repinned", {}).update({k: new[k] for k in keys})
        data["repinned_engine"] = {"engine": getattr(_ops, "__file__", ""),
                                   "ladrunoBuild": str(_ops.ladrunoBuild()) if hasattr(_ops, "ladrunoBuild") else ""}
        print("re-pinned", sorted(keys))
    with open(sys.argv[2], "w", encoding="utf-8") as f:
        json.dump(data, f, indent=0)
