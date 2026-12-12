"""WP-296 / ADR-296 C2: voxel cantilever study -- which hex formulation for voxel
models of printed PLA parts.

A staircase-free rectangular box beam, clamped at x = 0, tip shear P at x = L
(consistent nodal forces of a uniform traction on the tip face). Cubic voxels:
n elements through the depth H, n through the width B, n*L/H along the length.
Compared against Timoshenko: d = P L^3/(3 E I) + P L/(k G A), with the
rectangle shear factor k = 10(1+nu)/(12+11nu).

Also reported: a converged 3D reference with LadrunoBrick20 (the clamped root
restrains Poisson contraction, which beam theory does not see), so a
formulation's error can be split into "locking" and "beam theory vs 3D".

Usage:
    python voxel_cantilever.py [--slender 10] [--nmax 4] [--json out.json]
Needs only `import opensees` (the fork engine) and numpy.
"""
import argparse
import json
import os
import sys
import time

import numpy as np

os.environ.setdefault("LADRUNO_OPENSEES_QUIET", "1")
import opensees as ops  # noqa: E402

E, NU = 3500.0, 0.35     # PLA, MPa
P = 1.0                  # N

FORMS = [
    ("stdBrick", None),
    ("LadrunoBrick", "std"),
    ("LadrunoBrick", "bbar"),
    ("LadrunoBrick", "eas"),
    ("LadrunoBrick", "uri"),
    ("LadrunoBrick", "ssp"),
]


def timoshenko(L, B, H):
    I = B * H ** 3 / 12.0
    A = B * H
    G = E / (2.0 * (1.0 + NU))
    k = 10.0 * (1.0 + NU) / (12.0 + 11.0 * NU)
    return P * L ** 3 / (3.0 * E * I) + P * L / (k * G * A), P * L ** 3 / (3.0 * E * I)


def build_hex8(L, B, H, nx, ny, nz):
    xs, ys, zs = np.linspace(0, L, nx + 1), np.linspace(0, B, ny + 1), np.linspace(0, H, nz + 1)
    def nid(i, j, k):
        return 1 + i + (nx + 1) * (j + (ny + 1) * k)
    nodes = {nid(i, j, k): (xs[i], ys[j], zs[k])
             for k in range(nz + 1) for j in range(ny + 1) for i in range(nx + 1)}
    conn = []
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                conn.append((nid(i, j, k), nid(i + 1, j, k), nid(i + 1, j + 1, k), nid(i, j + 1, k),
                             nid(i, j, k + 1), nid(i + 1, j, k + 1), nid(i + 1, j + 1, k + 1),
                             nid(i, j + 1, k + 1)))
    # consistent tip loads for a uniform traction P/(B H) in -z on face x = L
    tip = {}
    wy = np.ones(ny + 1); wy[[0, -1]] = 0.5
    wz = np.ones(nz + 1); wz[[0, -1]] = 0.5
    wsum = wy.sum() * wz.sum()
    for k in range(nz + 1):
        for j in range(ny + 1):
            tip[nid(nx, j, k)] = wy[j] * wz[k] / wsum
    root = [nid(0, j, k) for k in range(nz + 1) for j in range(ny + 1)]
    return nodes, conn, tip, root


def solve(nodes, conn, tip, root, ele, form, hex20=False):
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 3)
    for t, x in nodes.items():
        ops.node(t, *map(float, x))
    ops.nDMaterial("ElasticIsotropic", 1, E, NU)
    for e, c in enumerate(conn, 1):
        if ele == "stdBrick":
            ops.element("stdBrick", e, *c, 1)
        else:
            ops.element(ele, e, *c, 1, "-formulation", form)
    for t in root:
        ops.fix(t, 1, 1, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    for t, w in tip.items():
        ops.load(t, 0.0, 0.0, -P * w)
    ops.constraints("Plain")
    ops.numberer("RCM")
    ops.system("Pardiso", "-matrixType", 2) if hasattr(ops, "ladrunoBuild") else ops.system("UmfPack")
    ops.test("NormDispIncr", 1e-10, 5)
    ops.algorithm("Linear")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")
    rc = ops.analyze(1)
    if rc != 0:
        raise RuntimeError(f"analyze failed rc={rc} for {ele} {form}")
    # mean tip deflection, load-weighted (work-conjugate)
    return -sum(w * ops.nodeDisp(t, 3) for t, w in tip.items())


def build_hex20(L, B, H, nx, ny, nz):
    """Serendipity H20 mesh, LadrunoBrick20 node order (8 corners, 12 mid-edges)."""
    # grid with half steps; keep corner and mid-edge nodes only
    gx, gy, gz = 2 * nx, 2 * ny, 2 * nz
    xs, ys, zs = np.linspace(0, L, gx + 1), np.linspace(0, B, gy + 1), np.linspace(0, H, gz + 1)
    def gid(i, j, k):
        return 1 + i + (gx + 1) * (j + (gy + 1) * k)
    used = set()
    conn = []
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                I, J, K = 2 * i, 2 * j, 2 * k
                c = [gid(I, J, K), gid(I + 2, J, K), gid(I + 2, J + 2, K), gid(I, J + 2, K),
                     gid(I, J, K + 2), gid(I + 2, J, K + 2), gid(I + 2, J + 2, K + 2), gid(I, J + 2, K + 2),
                     gid(I + 1, J, K), gid(I + 2, J + 1, K), gid(I + 1, J + 2, K), gid(I, J + 1, K),
                     gid(I + 1, J, K + 2), gid(I + 2, J + 1, K + 2), gid(I + 1, J + 2, K + 2), gid(I, J + 1, K + 2),
                     gid(I, J, K + 1), gid(I + 2, J, K + 1), gid(I + 2, J + 2, K + 1), gid(I, J + 2, K + 1)]
                conn.append(tuple(c)); used.update(c)
    nodes = {}
    for k in range(gz + 1):
        for j in range(gy + 1):
            for i in range(gx + 1):
                t = gid(i, j, k)
                if t in used:
                    nodes[t] = (xs[i], ys[j], zs[k])
    # consistent tip load of a serendipity Q8 face: corners -1/12, mid-edges 1/3 (per unit face)
    tip = {}
    for k in range(nz):
        for j in range(ny):
            J, K = 2 * j, 2 * k
            face_c = [gid(gx, J, K), gid(gx, J + 2, K), gid(gx, J + 2, K + 2), gid(gx, J, K + 2)]
            face_m = [gid(gx, J + 1, K), gid(gx, J + 2, K + 1), gid(gx, J + 1, K + 2), gid(gx, J, K + 1)]
            a = 1.0 / (ny * nz)
            for t in face_c:
                tip[t] = tip.get(t, 0.0) - a / 12.0
            for t in face_m:
                tip[t] = tip.get(t, 0.0) + a / 3.0
    root = [t for t, x in nodes.items() if x[0] == 0.0]
    return nodes, conn, tip, root


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--slender", type=float, default=10.0, help="L/H")
    ap.add_argument("--H", type=float, default=4.0)
    ap.add_argument("--nmax", type=int, default=4)
    ap.add_argument("--json", default=None)
    a = ap.parse_args()
    H = B = a.H
    L = a.slender * H
    dT, dEB = timoshenko(L, B, H)
    out = {"L": L, "B": B, "H": H, "E": E, "nu": NU, "timoshenko": dT, "euler_bernoulli": dEB,
           "build": ops.ladrunoBuild() if hasattr(ops, "ladrunoBuild") else "?", "rows": []}
    # 3D reference: H20 at 4 through depth
    t0 = time.time()
    n = 4
    ref = solve(*build_hex20(L, B, H, int(round(n * L / H)), n, n), "LadrunoBrick20", "std")
    out["h20_ref_n4"] = ref
    print(f"L/H={a.slender:g}  Timoshenko {dT:.6f}  E-B {dEB:.6f}  H20(n=4) {ref:.6f} mm/N "
          f"({100*(ref/dT-1):+.2f}% vs Timo)  [{time.time()-t0:.1f}s]")
    print(f"{'element':<26}" + "".join(f"  n={k:<8d}" for k in range(1, a.nmax + 1)) + "   (d/d_Timoshenko)")
    for ele, form in FORMS:
        row = {"element": ele, "formulation": form, "ratio_timo": {}, "ratio_h20": {}}
        for k in range(1, a.nmax + 1):
            nx = int(round(k * L / H))
            d = solve(*build_hex8(L, B, H, nx, k, k), ele, form)
            row["ratio_timo"][k] = d / dT
            row["ratio_h20"][k] = d / ref
        out["rows"].append(row)
        name = ele if form is None else f"{ele} -formulation {form}"
        print(f"{name:<26}" + "".join(f"  {row['ratio_timo'][k]:<10.4f}" for k in range(1, a.nmax + 1)))
    if a.json:
        with open(a.json, "w") as f:
            json.dump(out, f, indent=1)


if __name__ == "__main__":
    sys.exit(main())
