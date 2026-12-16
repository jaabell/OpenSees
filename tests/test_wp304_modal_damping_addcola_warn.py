"""WP-304: modal damping on a sparse SOE warns once instead of dropping the tangent silently.

`IncrementalIntegrator::addModalDampingMatrix` adds the modal damping matrix
C = sum_i 2 zeta_i w_i M phi_i phi_i' M to the tangent column by column through
`LinearSOE::addColA`. Only the band, profile and full systems override
`addColA`; every sparse system (UmfPack, SparseGEN/SYM, Mumps, Pardiso) returns
-1, and the return value used to be ignored. The modal damping FORCES still
enter the residual, so converged results are right and only the Newton tangent
lacks the C term.

These cases pin the contract:
  * a sparse system prints the WP-304 warning exactly once per analysis
    (not per column, not per step), and again once for a new analysis;
  * band / profile / full systems never print it;
  * the converged response on the sparse system matches the band system.

Linear elastic cantilever, so with the full tangent Newton converges in one
iteration; without the C term it needs a few more, which the iteration count
shows. Runs in well under a second.
"""
import pytest

from _testbed import ops

pytestmark = [pytest.mark.zone_a]

WARN = "does not support adding the modal damping matrix to the tangent"
NSTEP = 40
DT = 0.01


def _build():
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    n_el, L = 10, 3.0
    for i in range(n_el + 1):
        ops.node(i + 1, 0.0, L * i / n_el)
    ops.fix(1, 1, 1, 1)
    for i in range(2, n_el + 2):
        ops.mass(i, 1.0, 1.0, 1.0e-3)
    ops.geomTransf("Linear", 1)
    for i in range(n_el):
        ops.element("elasticBeamColumn", i + 1, i + 1, i + 2, 0.05, 2.0e8, 4.0e-4, 1)
    ops.timeSeries("Trig", 1, 0.0, 10.0, 0.25)
    ops.pattern("Plain", 1, 1)
    ops.load(n_el + 1, 100.0, 0.0, 0.0)
    ops.eigen(3)
    ops.modalDamping(0.05)
    return n_el + 1


def _analysis(system):
    ops.wipeAnalysis()
    ops.constraints("Plain")
    ops.numberer("RCM")
    ops.system(system)
    ops.test("NormDispIncr", 1.0e-12, 50, 0)
    ops.algorithm("Newton")
    ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis("Transient")


def _run(system):
    """Return (tip x-displacement history, total Newton iterations)."""
    tip = _build()
    _analysis(system)
    hist, iters = [], 0
    for _ in range(NSTEP):
        assert ops.analyze(1, DT) == 0
        iters += ops.testIter()
        hist.append(ops.nodeDisp(tip, 1))
    return hist, iters


def _system_available(system):
    try:
        _build()
        _analysis(system)
        return True
    except Exception:
        return False
    finally:
        ops.wipe()


SPARSE = ["UmfPack", "SparseGeneral", "Pardiso", "Mumps"]
DENSE = ["BandGeneral", "BandSPD", "ProfileSPD", "FullGeneral"]


@pytest.fixture(scope="module")
def reference():
    return _run("BandGeneral")


@pytest.mark.parametrize("system", DENSE)
def test_dense_system_never_warns(system, capfd, reference):
    capfd.readouterr()
    hist, _ = _run(system)
    out = capfd.readouterr()
    assert WARN not in out.out + out.err
    ref, _ = reference
    assert hist == pytest.approx(ref, rel=1e-9, abs=1e-14)


@pytest.mark.parametrize("system", SPARSE)
def test_sparse_system_warns_once_and_keeps_results(system, capfd, reference):
    if not _system_available(system):
        pytest.skip(f"system {system} not in this build")
    capfd.readouterr()
    hist, iters = _run(system)
    out = capfd.readouterr()
    text = out.out + out.err
    assert text.count(WARN) == 1, text
    ref, ref_iters = reference
    # Residual still carries the modal damping forces: same converged response.
    assert hist == pytest.approx(ref, rel=1e-8, abs=1e-12)
    # The missing O(zeta) tangent term costs iterations, never fewer.
    assert iters >= ref_iters


def test_sparse_warns_again_for_a_new_analysis(capfd):
    capfd.readouterr()
    _build()
    _analysis("UmfPack")
    for _ in range(5):
        assert ops.analyze(1, DT) == 0
    _analysis("UmfPack")          # wipeAnalysis + new analysis -> setLinks
    for _ in range(5):
        assert ops.analyze(1, DT) == 0
    out = capfd.readouterr()
    assert (out.out + out.err).count(WARN) == 2
