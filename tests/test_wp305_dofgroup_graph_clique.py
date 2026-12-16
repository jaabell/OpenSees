"""WP-305: the DOF graph must cover every DOF_Group's own ndf x ndf block.

The transient integrators assemble each DOF_Group's full nodal block
(``TransientIntegrator::formTangent`` -> ``addA(dofPtr->getTangent(), dofPtr->getID())``:
nodal mass and Rayleigh ``alphaM*M``), but stock ``AnalysisModel::getDOFGraph`` built its
edges from FE_Element IDs only. A node that no FE couples across all of its free DOFs
then has no sparsity-pattern slot for the off-diagonal entries of that block.

The deck here is the smallest instance of what the YOO S2 tower benchmark hit (Job 16789,
``constraints Penalty`` + ``system Pardiso``): a rigidDiaphragm master with
``fix 0 0 1 1 1 0`` and a ``mass``. Under Penalty (or Lagrange) its fixed DOFs 3/4/5 remain
equations tied only to a single-DOF PenaltySP_FE, while the PenaltyMP_FEs couple DOFs 1, 2
and 6 alone. Before WP-305, PARDISO and UmfPack each printed their once-per-SOE
"DISCARDED" warning from ``addA`` on the first transient tangent; static analysis was
clean (no DOF_Group tangent is assembled there), and so was Transformation (the fixed
DOFs are not equations).

With a diagonal ``mass`` the dropped values are exact zeros, so the displacements agree
with Transformation before and after the fix. The test therefore checks the contract
directly: no DISCARDED warning, and the master's (1,3) coupling present in the CSR
pattern. Both LADRUNO_BULK_GRAPH paths are exercised, because the fix lives in both.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

pytestmark = pytest.mark.zone_a

REPO = Path(__file__).resolve().parent.parent
BIN_DIR = Path(os.environ.get("LADRUNO_BIN", REPO / "dist" / "bin"))

_SCRIPT = r"""
import json, os, sys
import opensees as ops

handler = os.environ["T_HANDLER"]
system = os.environ["T_SYSTEM"]

ops.wipe()
ops.model("basic", "-ndm", 3, "-ndf", 6)
H = 3.0
for k, (x, y) in enumerate([(0, 0), (4, 0), (4, 4), (0, 4)], start=1):
    ops.node(k, float(x), float(y), 0.0)
    ops.fix(k, 1, 1, 1, 1, 1, 1)
    ops.node(k + 10, float(x), float(y), H)
ops.node(100, 2.0, 2.0, H)
ops.fix(100, 0, 0, 1, 1, 1, 0)
ops.mass(100, 10.0, 10.0, 0.0, 0.0, 0.0, 50.0)
ops.rigidDiaphragm(3, 100, 11, 12, 13, 14)
ops.geomTransf("Linear", 1, 1.0, 0.0, 0.0)
for i in range(1, 5):
    ops.element("elasticBeamColumn", i, i, i + 10,
                0.09, 2.5e7, 1.0e7, 1.0e-3, 6.75e-4, 6.75e-4, 1)
ops.timeSeries("Linear", 1)
ops.pattern("Plain", 1, 1)
ops.load(100, 1.0, 0.5, 0.0, 0.0, 0.0, 0.2)

if handler == "Penalty":
    ops.constraints("Penalty", 1.0e12, 1.0e12)
elif handler == "Lagrange":
    ops.constraints("Lagrange")
else:
    ops.constraints("Transformation")
ops.numberer("RCM")
ops.system(system)
ops.test("NormDispIncr", 1.0e-8, 20)
ops.algorithm("Newton")
ops.integrator("Newmark", 0.5, 0.25)
ops.analysis("Transient")
ok = ops.analyze(3, 0.01)

out = {
    "ok": ok,
    "u": [ops.nodeDisp(100, d) for d in (1, 2, 6)],
    "eqn": [int(e) for e in ops.nodeDOFs(100)],
}
if system == "Pardiso":
    sp = ops.printA("-sparse", "-ret")
    out["pairs"] = sorted({(int(r), int(c)) for r, c in zip(sp["rowIndices"], sp["colIndices"])})
sys.stdout.flush()
print("JSON " + json.dumps(out))
"""


def _has(system: str) -> bool:
    if not (BIN_DIR / "opensees.pyd").exists() and not list(BIN_DIR.glob("opensees*.so")):
        return False
    probe = (
        "import opensees as ops\n"
        "ops.model('basic','-ndm',1,'-ndf',1)\n"
        f"ops.system({system!r})\n"
    )
    return _child(probe, {}, check=False).returncode == 0


def _child(script: str, extra_env: dict[str, str], check: bool = True):
    env = dict(os.environ)
    env["LADRUNO_BIN"] = str(BIN_DIR)
    pp = env.get("PYTHONPATH", "")
    env["PYTHONPATH"] = f"{BIN_DIR}{os.pathsep}{pp}" if pp else str(BIN_DIR)
    env.update(extra_env)
    prefix = f"import sys\nsys.path.insert(0, {str(BIN_DIR)!r})\n"
    proc = subprocess.run(
        [sys.executable, "-c", prefix + script],
        capture_output=True, text=True, encoding="utf-8", errors="replace",
        env=env, timeout=120,
    )
    if check:
        assert proc.returncode == 0, (
            f"child failed ({proc.returncode}):\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}")
    return proc


def _run(handler: str, system: str, bulk: str) -> tuple[dict, str]:
    proc = _child(_SCRIPT, {"T_HANDLER": handler, "T_SYSTEM": system,
                            "LADRUNO_BULK_GRAPH": bulk})
    lines = [ln for ln in proc.stdout.splitlines() if ln.startswith("JSON ")]
    assert lines, f"no JSON line:\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
    return json.loads(lines[-1][5:]), proc.stdout + proc.stderr


_SYSTEMS = ["UmfPack", "Pardiso"]


@pytest.mark.parametrize("bulk", ["1", "0"])
@pytest.mark.parametrize("system", _SYSTEMS)
@pytest.mark.parametrize("handler", ["Penalty", "Lagrange"])
def test_nodal_block_has_pattern_slots(handler, system, bulk):
    if not _has(system):
        pytest.skip(f"engine at {BIN_DIR} has no `system {system}`")
    res, log = _run(handler, system, bulk)
    assert res["ok"] == 0, log
    assert "DISCARDED" not in log, (
        f"{handler} + {system} (LADRUNO_BULK_GRAPH={bulk}) dropped a nodal-block entry "
        f"that has no slot in the DOF graph:\n{log}")

    if system == "Pardiso":
        e1, _, e3 = res["eqn"][0], res["eqn"][1], res["eqn"][2]
        assert e1 >= 0 and e3 >= 0, res["eqn"]   # fixed DOFs stay equations here
        lo, hi = min(e1, e3), max(e1, e3)
        assert [lo, hi] in res["pairs"], (
            f"master node's (u1, u3) coupling missing from the CSR pattern; eqn={res['eqn']}")

    # Sanity: the nodal mass is diagonal, so Penalty/Lagrange must match Transformation.
    ref, _ = _run("Transformation", system, bulk)
    for a, b in zip(res["u"], ref["u"]):
        assert abs(a - b) <= 1e-6 * max(abs(b), 1e-12), (res["u"], ref["u"])
