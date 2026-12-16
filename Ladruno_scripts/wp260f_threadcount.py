"""Untimed: how many OS threads does the process hold before/after a PARDISO solve and
after a threaded element loop, at a given OMP/MKL thread count? (WP-260f d1a finding)"""
import ctypes
import ctypes.wintypes as wt
import os
import sys

sys.path.insert(0, sys.argv[1])
n = int(sys.argv[2])
system = sys.argv[3] if len(sys.argv) > 3 else "Pardiso"

TH32CS_SNAPTHREAD = 0x4


class THREADENTRY32(ctypes.Structure):
    _fields_ = [("dwSize", wt.DWORD), ("cntUsage", wt.DWORD), ("th32ThreadID", wt.DWORD),
                ("th32OwnerProcessID", wt.DWORD), ("tpBasePri", ctypes.c_long),
                ("tpDeltaPri", ctypes.c_long), ("dwFlags", wt.DWORD)]


def nthreads():
    k = ctypes.windll.kernel32
    snap = k.CreateToolhelp32Snapshot(TH32CS_SNAPTHREAD, 0)
    te = THREADENTRY32()
    te.dwSize = ctypes.sizeof(THREADENTRY32)
    pid, c = os.getpid(), 0
    ok = k.Thread32First(snap, ctypes.byref(te))
    while ok:
        if te.th32OwnerProcessID == pid:
            c += 1
        ok = k.Thread32Next(snap, ctypes.byref(te))
    k.CloseHandle(snap)
    return c


import opensees as ops  # noqa: E402

print("after import", nthreads())
ops.wipe()
ops.model("basic", "-ndm", 3, "-ndf", 3)
nx = ny = 3
nz = 6


def nid(i, j, k):
    return 1 + i + (nx + 1) * (j + (ny + 1) * k)


for k in range(nz + 1):
    for j in range(ny + 1):
        for i in range(nx + 1):
            ops.node(nid(i, j, k), float(i), float(j), float(k))
            if k == 0:
                ops.fix(nid(i, j, k), 1, 1, 1)
ops.nDMaterial("ElasticIsotropic", 1, 1.0e8, 0.25, 2000.0)
e = 1
for k in range(nz):
    for j in range(ny):
        for i in range(nx):
            ops.element("LadrunoBrick", e, nid(i, j, k), nid(i + 1, j, k), nid(i + 1, j + 1, k),
                        nid(i, j + 1, k), nid(i, j, k + 1), nid(i + 1, j, k + 1),
                        nid(i + 1, j + 1, k + 1), nid(i, j + 1, k + 1), 1, "-formulation", "bbar")
            e += 1
ops.ladrunoThreads(n)
print("after ladrunoThreads", n, nthreads())
ops.timeSeries("Linear", 1)
ops.pattern("Plain", 1, 1)
ops.load(nid(nx, ny, nz), 1.0, 0.0, 0.0)
ops.constraints("Plain")
ops.numberer("RCM")
ops.system(system)
ops.test("NormDispIncr", 1e-10, 10)
ops.algorithm("Newton")
ops.integrator("LoadControl", 0.1)
ops.analysis("Static")
r = ops.analyze(2)
print("after analyze rc", r, "threads", nthreads())
