"""Live OpenSeesPy verification suite for Contract 2 minor 4 (ADR 0142 Slice 5)
and Mode-F R4-9 removedEnergy_ continuity.

Covers:
  1. FE-only runs without `-active` stay byte-compatible at minor 1; `-active`
     bumps minor to 4 with shuffle+deflate ON_ELEMENTS/ACTIVE (C2-ELEM-ACTIVE).
  2. 2D Mode A static with synthesized geometry (GEOMETRY_SOURCE="synthesized")
     and with Contract 1 `-aemModel` sidecar (GEOMETRY_SOURCE="contract1",
     SOURCE_SET_ID, UNIT_SYSTEM, rebars, CRACK_WIDTH, FORCE [N,V,M], STATE_CODE).
  3. 2D Mode A transient auto-emits ON_DOMAIN/energyBalance (C2-AEM-ENERGY) and
     agrees with Mode F minor 3 (frozen parity reference).
  4. 3D Mode A refused without `-aemModel` (Round 14 Y2 / C2-AEM-GEOM) and
     passes with 3D `-aemModel`, verifying multi-interface Y1 qCommit_ agreement
     and 6-component resultant FORCE [N,V1,V2,T,M1,M2] equilibrium.
  5. Mixed FE + Mode A stage owned by one LadrunoRecorder (interfaces excluded
     from MODEL/ELEMENTS, shared int32 Node-tag IDs, auto ON_ELEMENTS/ACTIVE)
     plus live multi-stage minor 1 -> 4 upgrade.
  6. Mode F 2D & 3D round-off RES-continuity (|dRES| <= 1e-12 * E_ref) across
     both `removeInterface` and `removeBlock` (Round 13 X3 / R4-9).
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import h5py
import numpy as np
import pytest

pytestmark = pytest.mark.zone_a

REPO_ROOT = Path(__file__).resolve().parent.parent
DIST_BIN = REPO_ROOT / "dist" / "bin"
if DIST_BIN.exists():
    os.environ["LADRUNO_OPENSEES_QUIET"] = "1"
    if hasattr(os, "add_dll_directory"):
        os.add_dll_directory(str(DIST_BIN))
    if str(DIST_BIN) not in sys.path:
        sys.path.insert(0, str(DIST_BIN))

sys.path.insert(0, str(Path(__file__).resolve().parent))
import aem_contracts as ac  # noqa: E402
import opensees as ops  # noqa: E402

lf = ac.lf


def _filter_ids(ds: h5py.Dataset) -> set[int]:
    dcpl = ds.id.get_create_plist()
    return {dcpl.get_filter(i)[0] for i in range(dcpl.get_nfilters())}


def _stages(f: h5py.File) -> list[str]:
    return sorted([k for k in f if k.startswith("MODEL_STAGE[")], key=lf._stage_id)


def _setup_2d_single_quad():
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.node(1, 0.0, 0.0)
    ops.node(2, 1.0, 0.0)
    ops.node(3, 1.0, 1.0)
    ops.node(4, 0.0, 1.0)
    ops.fix(1, 1, 1)
    ops.fix(2, 1, 1)
    ops.nDMaterial("ElasticIsotropic", 1, 25.0e9, 0.2)
    ops.element("quad", 10, 1, 2, 3, 4, 0.3, "PlaneStress", 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(3, 1.0e3, 0.0)
    ops.load(4, 1.0e3, 0.0)


def test_fe_only_minor1_default_and_minor4_with_active(tmp_path):
    # Without -active -> FORMAT_MINOR_VERSION stays 1 (byte-compatible)
    p1 = tmp_path / "fe_m1.ladruno"
    _setup_2d_single_quad()
    ops.recorder("ladruno", str(p1), "-N", "displacement")
    ops.system("BandGeneral")
    ops.numberer("RCM")
    ops.constraints("Plain")
    ops.integrator("LoadControl", 0.5)
    ops.algorithm("Linear")
    ops.analysis("Static")
    assert ops.analyze(2) == 0
    ops.wipe()

    assert lf.validate(str(p1)) == []
    with h5py.File(p1, "r") as f:
        assert int(f["INFO"].attrs["FORMAT_MINOR_VERSION"][0]) == 1
        st = _stages(f)[0]
        assert "ACTIVE" not in f[f"{st}/RESULTS/ON_ELEMENTS"]

    # With -active -> FORMAT_MINOR_VERSION bumps to 4 and emits shuffle+deflate ACTIVE
    p4 = tmp_path / "fe_m4.ladruno"
    _setup_2d_single_quad()
    ops.recorder("ladruno", str(p4), "-active", "-N", "displacement")
    ops.system("BandGeneral")
    ops.numberer("RCM")
    ops.constraints("Plain")
    ops.integrator("LoadControl", 0.5)
    ops.algorithm("Linear")
    ops.analysis("Static")
    assert ops.analyze(2) == 0
    ops.wipe()

    assert lf.validate(str(p4)) == []
    with h5py.File(p4, "r") as f:
        assert int(f["INFO"].attrs["FORMAT_MINOR_VERSION"][0]) == 4
        st = _stages(f)[0]
        ea = f[f"{st}/RESULTS/ON_ELEMENTS/ACTIVE"]
        assert list(ea["ID"][...]) == [10]
        assert ea["DATA"].dtype == np.dtype("<u1")
        assert ea["DATA"].shape == (2, 1)
        assert np.all(ea["DATA"][...] == 1)
        assert {1, 2} <= _filter_ids(ea["DATA"])


def test_mode_a_2d_static_synthesized_and_contract1_sidecar(tmp_path):
    def run_case(out_path: Path, model_path: Path | None):
        ops.wipe()
        ops.model("basic", "-ndm", 2, "-ndf", 3)
        ops.node(101, 0.5, 0.5)
        ops.node(102, 0.5, 1.5)
        ops.mass(101, 720.0, 720.0, 120.0)
        ops.mass(102, 720.0, 720.0, 120.0)
        ops.fix(101, 1, 1, 1)
        ops.element(
            "LadrunoAEMInterface2D", 501, 101, 102,
            0.0, 1.0, 1.0, 1.0, 0.3, 10,
            "-E", 25.0e9, "-G", 10.4e9,
            "-concrete", 2.5e6, 30.0e6, 0.002, 0.006, 3.0e6, 0.7, 0.25, 0.10, 0.002,
            "-gf", 150.0,
            "-rebar", 0.1, 1.0, 3.14159265e-4, 0.0, 1.0, 200.0e9, 77.0e9, 420.0e6, 550.0e6, 0.01, 0.12, 0.2, 0.1,
            "-rebar", 0.9, 1.0, 3.14159265e-4, 0.0, 1.0, 200.0e9, 77.0e9, 420.0e6, 550.0e6, 0.01, 0.12, 0.2, 0.1,
        )
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(102, 0.0, 1.0, 0.0)

        rec_args = ["ladruno", str(out_path), "-N", "displacement"]
        if model_path is not None:
            rec_args.extend(["-aemModel", str(model_path)])
        ops.recorder(*rec_args)

        ops.system("FullGeneral")
        ops.numberer("Plain")
        ops.constraints("Plain")
        ops.test("NormDispIncr", 1.0e-10, 30)
        ops.algorithm("Newton")
        # Displacement control smoothly tracks pre-crack (0.05 mm) -> cracked softening (0.20 mm)
        ops.integrator("DisplacementControl", 102, 2, 5.0e-5)
        ops.analysis("Static")
        assert ops.analyze(4) == 0
        ops.wipe()

    # Case A: synthesized 2D polygon geometry (no -aemModel)
    p_synth = tmp_path / "mode_a_2d_synth.ladruno"
    run_case(p_synth, None)
    assert ac.validate_aem_results(str(p_synth)) == []
    with h5py.File(p_synth, "r") as f:
        assert int(f["INFO"].attrs["FORMAT_MINOR_VERSION"][0]) == 4
        st = _stages(f)[0]
        mb = f[f"{st}/MODEL/AEM_BLOCKS"]
        mi = f[f"{st}/MODEL/AEM_INTERFACES"]
        mr = f[f"{st}/MODEL/AEM_REBARS"]
        rb = f[f"{st}/RESULTS/ON_AEM_BLOCKS"]
        ri = f[f"{st}/RESULTS/ON_AEM_INTERFACES"]
        rr = f[f"{st}/RESULTS/ON_AEM_REBARS"]

        assert lf._attr(mb, "GEOMETRY_SOURCE") == "synthesized"
        assert "SOURCE_SET_ID" not in mb.attrs
        assert list(mb["ID"][...]) == [101, 102]
        assert mb["ID"].dtype == np.dtype("<i4")
        assert list(mi["ID"][...]) == [501]
        assert mi["BLOCK_PAIRS"].dtype == np.dtype("<i4")
        assert list(mi["BLOCK_PAIRS"][0]) == [0, 1]
        assert {1, 2} <= _filter_ids(rb["ACTIVE"])
        assert np.all(rb["ACTIVE"][...] == 1)

        # Step 1 (uy=0.05 mm < eps_cr*L=0.10 mm): intact elastic N = (E*A + Es*As)*eps
        forces = ri["FORCE"][...]
        assert forces.shape == (4, 1, 3)
        k_intact = 25.0e9 * 0.3 + 2.0 * 200.0e9 * 3.14159265e-4
        assert forces[0, 0, 0] == pytest.approx(k_intact * 5.0e-5, rel=1e-6)
        assert forces[-1, 0, 0] > 0.0
        assert ri["CRACK_WIDTH"][-1, 0] == pytest.approx(2.0e-4, rel=1e-6)
        assert int(ri["STATE_CODE"][0, 0]) == 0
        assert int(ri["STATE_CODE"][-1, 0]) == 1

        # Rebars present and carrying positive tensile stress (Es * 2e-4 = 40 MPa)
        assert mr["ID"].shape == (2,)
        assert rr["STRAIN"].shape == (4, 2)
        assert np.allclose(rr["STRAIN"][-1, :], 2.0e-4, rtol=1e-5)
        assert np.allclose(rr["STRESS"][-1, :], 200.0e9 * 2.0e-4, rtol=1e-5)

    # Case B: exact Contract 1 geometry via -aemModel
    c1_path = tmp_path / "blocks2d.aem.h5"
    ac.write_valid_aem_model(c1_path, ndm=2, block_ids=[101, 102], include_rebars=True)
    p_c1 = tmp_path / "mode_a_2d_c1.ladruno"
    run_case(p_c1, c1_path)
    assert ac.validate_aem_results(str(p_c1)) == []
    with h5py.File(p_c1, "r") as f:
        st = _stages(f)[0]
        mb = f[f"{st}/MODEL/AEM_BLOCKS"]
        assert lf._attr(mb, "GEOMETRY_SOURCE") == "contract1"
        assert lf._attr(mb, "SOURCE_SET_ID") == ac.DEFAULT_SET_ID
        assert lf._attr(mb, "UNIT_SYSTEM") == "N_m_s"


def test_mode_a_2d_transient_auto_energy_and_mode_f_minor3_parity(tmp_path):
    """Mode A transient auto-emits ON_DOMAIN/energyBalance (minor 4) and matches Mode F (minor 3)."""
    c1_path = tmp_path / "osc2d.aem.h5"
    ac.write_valid_aem_model(c1_path, ndm=2, block_ids=[1, 2], include_rebars=False)

    # Mode A transient (Newmark with fine dt = 2.5e-5 s over half period t = 1.0 ms)
    dt = 2.5e-5
    n_steps = 40
    p_a = tmp_path / "mode_a_osc.ladruno"
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.5, 0.5)
    ops.node(2, 0.5, 1.5)
    ops.mass(1, 720.0, 720.0, 120.0)
    ops.mass(2, 720.0, 720.0, 120.0)
    ops.fix(1, 1, 1, 1)
    ops.element(
        "LadrunoAEMInterface2D", 10, 1, 2,
        0.0, 1.0, 1.0, 1.0, 0.3, 10,
        "-E", 25.0e9, "-G", 10.4e9,
    )
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 0.0, -720.0 * 9.81, 0.0)

    # Note: NO -G energy passed — LadrunoRecorder must auto-emit ON_DOMAIN/energyBalance!
    ops.recorder("ladruno", str(p_a), "-aemModel", str(c1_path))
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-11, 20)
    ops.algorithm("Newton")
    ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis("Transient")
    assert ops.analyze(n_steps, dt) == 0
    ops.wipe()

    assert ac.validate_aem_results(str(p_a)) == []
    with h5py.File(p_a, "r") as fa:
        assert int(fa["INFO"].attrs["FORMAT_MINOR_VERSION"][0]) == 4
        st = _stages(fa)[0]
        assert "energyBalance" in fa[f"{st}/RESULTS/ON_DOMAIN"]
        assert "ENERGY" not in fa[f"{st}/RESULTS/ON_AEM_BLOCKS"]
        uy_a = fa[f"{st}/RESULTS/ON_AEM_BLOCKS/DISPLACEMENT"][-1, 1, 1]

    # Mode F minor-3 reference (same 2-block elastic column under gravity)
    p_f = tmp_path / "mode_f_osc.ladruno"
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.aem("init", 1, "-gravity", 0.0, -9.81)
    ops.aem("block", 0, 0.3, 2400.0, "-verts", 4, 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0, "-E", 25.0e9, "-G", 10.4e9)
    ops.aem("block", 1, 0.3, 2400.0, "-verts", 4, 0.0, 1.0, 1.0, 1.0, 1.0, 2.0, 0.0, 2.0, "-E", 25.0e9, "-G", 10.4e9)
    ops.aem("fix", 0, 1, 1, 1)
    ops.aem("interface", 0, 1, 0.0, 1.0, 1.0, 1.0, 10, "-E", 25.0e9, "-G", 10.4e9)
    ops.aem("output", "-file", str(p_f), "-every", 10)
    dt_f = 0.2 * ops.aem("criticalTimeStep")
    n_f = int(round((n_steps * dt) / dt_f))
    assert ops.aem("analyze", n_f, (n_steps * dt) / n_f) == 0
    ops.aem("output", "-close")
    ops.wipe()

    assert ac.validate_aem_results(str(p_f)) == []
    with h5py.File(p_f, "r") as ff:
        assert int(ff["INFO"].attrs["FORMAT_MINOR_VERSION"][0]) == 3
        st_f = _stages(ff)[0]
        uy_f = ff[f"{st_f}/RESULTS/ON_AEM_BLOCKS/DISPLACEMENT"][-1, 1, 1]

    # Both reach peak downward excursion at t = 1.0 ms (~T/2) with tight parity
    assert uy_a < 0.0 and uy_f < 0.0
    assert abs(uy_a - uy_f) / max(abs(uy_f), 1.0e-12) < 0.02


def _write_3block_3d_c1(path: Path) -> None:
    """Write a 3-block 3D Contract 1 file with Domain node tags [101, 102, 103]."""
    nb = 3
    centroids = np.array([[0.5, 0.0, 0.0], [1.5, 0.0, 0.0], [2.5, 0.0, 0.0]], dtype="<f8")
    lv = np.array(
        [
            [-0.5, -0.2, -0.2], [0.5, -0.2, -0.2], [0.5, 0.2, -0.2], [-0.5, 0.2, -0.2],
            [-0.5, -0.2,  0.2], [0.5, -0.2,  0.2], [0.5, 0.2,  0.2], [-0.5, 0.2,  0.2],
        ],
        dtype="<f8",
    )
    verts = np.vstack([lv + centroids[i] for i in range(nb)]).astype("<f8")
    voff = np.array([0, 8, 16, 24], dtype="<i8")
    with h5py.File(path, "w", track_order=True) as f:
        f.attrs["FORMAT"] = ac.FORMAT
        f.attrs["FORMAT_VERSION"] = np.int32(1)
        f.attrs["GENERATOR"] = "test"
        f.attrs["SET_ID"] = ac.DEFAULT_SET_ID
        f.attrs["UNIT_LENGTH"] = "m"
        f.attrs["UNIT_FORCE"] = "N"
        f.attrs["UNIT_TIME"] = "s"
        f.attrs["UNIT_SYSTEM"] = "N_m_s"
        f.attrs["NDM"] = np.int32(3)
        f.attrs["NUM_BLOCKS"] = np.int64(nb)
        f.attrs["NUM_INTERFACES"] = np.int64(0)
        b = f.create_group("BLOCKS")
        b.create_dataset("ID", data=np.array([101, 102, 103], dtype="<i4"))
        b.create_dataset("CENTROID", data=centroids)
        b.create_dataset("MASS", data=np.full(nb, 400.0, dtype="<f8"))
        b.create_dataset("INERTIA", data=np.tile(np.array([[20.0, 40.0, 40.0]], dtype="<f8"), (nb, 1)))
        b.create_dataset("FIXED_DOFS", data=np.array([[1, 1, 1, 1, 1, 1], [0] * 6, [0] * 6], dtype="<u1"))
        b.create_dataset("CONTACT_PROPS", data=np.tile(np.array([[25e9, 10e9, 0.7, 4.0]], dtype="<f8"), (nb, 1)))
        b.create_dataset("VERTEX_OFFSETS", data=voff)
        b.create_dataset("VERTICES", data=verts)
        i = f.create_group("INTERFACES")
        i.create_dataset("BLOCK_PAIRS", data=np.zeros((0, 2), dtype="<i4"))
        i.create_dataset("NUM_SPRINGS", data=np.zeros((0,), dtype="<i4"))
        i.create_dataset("MAT_KIND", data=np.zeros((0,), dtype="<i4"))
        i.create_dataset("MAT_PARAMS", data=np.zeros((0, 14), dtype="<f8"))
        i.create_dataset("FLAGS", data=np.zeros((0,), dtype="<u4"))
    assert ac.validate_aem_model(str(path)) == []


def test_mode_a_3d_refused_without_aem_model_and_y1_multi_interface(tmp_path):
    def build_3d_cantilever():
        ops.wipe()
        ops.model("basic", "-ndm", 3, "-ndf", 6)
        ops.node(101, 0.5, 0.0, 0.0)
        ops.node(102, 1.5, 0.0, 0.0)
        ops.node(103, 2.5, 0.0, 0.0)
        ops.fix(101, 1, 1, 1, 1, 1, 1)
        ops.element(
            "LadrunoAEMInterface3D", 501, 101, 102,
            1.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,
            0.4, 0.4, 3, 3, "-E", 25.0e9, "-G", 10.0e9,
        )
        ops.element(
            "LadrunoAEMInterface3D", 502, 102, 103,
            2.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,
            0.4, 0.4, 3, 3, "-E", 25.0e9, "-G", 10.0e9,
        )
        ops.timeSeries("Linear", 1)
        ops.pattern("Plain", 1, 1)
        ops.load(103, 1.0e5, 2.0e4, -3.0e4, 5.0e3, 0.0, 0.0)

    # Round 14 Y2: 3D without -aemModel MUST refuse cleanly (stage_failed -> no MODEL/AEM_BLOCKS)
    p_no_c1 = tmp_path / "mode_a_3d_no_c1.ladruno"
    build_3d_cantilever()
    ops.recorder("ladruno", str(p_no_c1))
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-10, 20)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.5)
    ops.analysis("Static")
    assert ops.analyze(2) == 0
    ops.wipe()
    with h5py.File(p_no_c1, "r") as f:
        st = _stages(f)[0]
        assert "AEM_BLOCKS" not in f[f"{st}/MODEL"]

    # Round 14 Y1 + Y2: 3D WITH -aemModel succeeds and passes all minor-4 rules
    c1_3d = tmp_path / "blocks3d.aem.h5"
    _write_3block_3d_c1(c1_3d)
    p_ok = tmp_path / "mode_a_3d_ok.ladruno"
    build_3d_cantilever()
    ops.recorder("ladruno", str(p_ok), "-aemModel", str(c1_3d))
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-10, 20)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.5)
    ops.analysis("Static")
    assert ops.analyze(2) == 0
    ops.wipe()

    assert ac.validate_aem_results(str(p_ok)) == []
    with h5py.File(p_ok, "r") as f:
        st = _stages(f)[0]
        mb = f[f"{st}/MODEL/AEM_BLOCKS"]
        mi = f[f"{st}/MODEL/AEM_INTERFACES"]
        rb = f[f"{st}/RESULTS/ON_AEM_BLOCKS"]
        ri = f[f"{st}/RESULTS/ON_AEM_INTERFACES"]

        assert lf._attr(mb, "GEOMETRY_SOURCE") == "contract1"
        assert list(mb["ID"][...]) == [101, 102, 103]
        assert list(mi["ID"][...]) == [501, 502]
        assert mi["FACE_QUADS"].shape == (2, 12)
        assert {1, 2} <= _filter_ids(rb["ACTIVE"])

        # Block 102 (index 1, incident to BOTH 501 and 502) has non-zero 3D rotation
        rot102 = rb["DISPLACEMENT"][-1, 1, 3:6]
        assert np.linalg.norm(rot102) > 1.0e-6

        # Interface 502 (at x=2.0) carries tip force rotated into deformed mid-plane frame Qmid
        f502 = ri["FORCE"][-1, 1, :]
        assert np.linalg.norm(f502[:3]) == pytest.approx(
            np.linalg.norm([1.0e5, 2.0e4, -3.0e4]), rel=1e-9
        )
        assert f502[0] == pytest.approx(1.0e5, rel=1e-2)
        assert f502[1] == pytest.approx(2.0e4, rel=1e-2)
        assert f502[2] == pytest.approx(-3.0e4, rel=1e-2)
        assert f502[3] == pytest.approx(5.0e3, rel=1e-2)


def test_mixed_fe_and_mode_a_and_stage_upgrade_1_to_4(tmp_path):
    """Stage 1: pure FE (minor 1). Stage 2: add Mode A AEM blocks -> in-place minor 1->4 upgrade."""
    p = tmp_path / "mixed_upgrade.ladruno"
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)

    ops.node(1, 0.0, 0.0)
    ops.node(2, 0.0, 2.0)
    ops.fix(1, 1, 1, 1)
    ops.geomTransf("Linear", 1)
    ops.element("elasticBeamColumn", 10, 1, 2, 0.1, 25.0e9, 1.0e-3, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 1.0e4, 0.0, 0.0)

    # Note: no -active and no AEM yet -> file starts at minor 1!
    ops.recorder("ladruno", str(p), "-N", "displacement")
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.integrator("LoadControl", 0.5)
    ops.algorithm("Linear")
    ops.analysis("Static")
    assert ops.analyze(2) == 0

    # Stage 2: add two Mode-A AEM blocks + interface (mixed FE + AEM stage)
    ops.node(101, 2.5, 0.5)
    ops.node(102, 2.5, 1.5)
    ops.fix(101, 1, 1, 1)
    ops.element(
        "LadrunoAEMInterface2D", 501, 101, 102,
        2.0, 1.0, 3.0, 1.0, 0.3, 6,
        "-E", 25.0e9, "-G", 10.4e9,
    )
    ops.load(102, 5.0e3, 0.0, 0.0)
    assert ops.analyze(2) == 0
    ops.wipe()

    assert ac.validate_aem_results(str(p)) == []
    with h5py.File(p, "r") as f:
        assert int(f["INFO"].attrs["FORMAT_MINOR_VERSION"][0]) == 4
        stages = _stages(f)
        assert len(stages) == 2
        s1, s2 = stages
        # Stage 1: pure FE (no AEM groups)
        assert "AEM_BLOCKS" not in f[f"{s1}/MODEL"]
        # Stage 2: mixed FE + AEM
        assert "AEM_BLOCKS" in f[f"{s2}/MODEL"]
        # Interface 501 MUST NOT leak into MODEL/ELEMENTS
        elem_groups = list(f[f"{s2}/MODEL/ELEMENTS"].keys())
        assert len(elem_groups) == 1
        assert "LadrunoAEMInterface" not in elem_groups[0]
        # Auto ON_ELEMENTS/ACTIVE with shuffle+deflate on the mixed stage
        ea = f[f"{s2}/RESULTS/ON_ELEMENTS/ACTIVE"]
        assert list(ea["ID"][...]) == [10]
        assert {1, 2} <= _filter_ids(ea["DATA"])
        # Shared int32 Node-tag ID space
        nids = set(int(x) for x in f[f"{s2}/MODEL/NODES/ID"][...].reshape(-1))
        bids = set(int(x) for x in f[f"{s2}/MODEL/AEM_BLOCKS/ID"][...].reshape(-1))
        assert bids == {101, 102}
        assert bids <= nids


def test_mode_f_2d_removed_energy_res_continuity():
    """Round 13 X3 / R4-9: 2D Mode F RES stays continuous to <= 1e-12 * E_ref across removal."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.aem("init", 1, "-gravity", 0.0, -9.81)
    for k in range(3):
        y0, y1 = float(k), float(k + 1)
        ops.aem(
            "block", k, 0.3, 2400.0,
            "-verts", 4, 0.0, y0, 1.0, y0, 1.0, y1, 0.0, y1,
            "-E", 25.0e9, "-G", 10.4e9,
        )
    ops.aem("fix", 0, 1, 1, 1)
    ops.aem("interface", 0, 1, 0.0, 1.0, 1.0, 1.0, 8, "-E", 25.0e9, "-G", 10.4e9)
    ops.aem("interface", 1, 2, 0.0, 2.0, 1.0, 2.0, 8, "-E", 25.0e9, "-G", 10.4e9)

    dt = 0.25 * float(ops.aem("criticalTimeStep"))
    assert ops.aem("analyze", 60, dt) == 0

    def snap():
        return (
            float(ops.aem("info", "energyResidual")),
            float(ops.aem("info", "internalEnergy")),
            float(ops.aem("info", "removedEnergy")),
            float(ops.aem("info", "kineticEnergy")),
        )

    res0, ie0, rem0, ke0 = snap()
    e_ref = max(abs(ie0) + abs(ke0) + abs(rem0), 1.0)
    assert ie0 > 0.0

    # 1. Remove stressed interface 1 -> elastic strain energy reclassified to removedEnergy_
    ops.aem("removeInterface", 1)
    res1, ie1, rem1, ke1 = snap()
    assert rem1 > rem0
    assert ie1 < ie0
    assert abs(res1 - res0) <= 1.0e-12 * e_ref

    # 2. Remove moving + stressed block 1 -> KE + incident interface U reclassified
    ops.aem("removeBlock", 1)
    res2, ie2, rem2, ke2 = snap()
    assert rem2 > rem1
    assert abs(res2 - res1) <= 1.0e-12 * e_ref
    ops.wipe()


def test_mode_f_3d_removed_energy_res_continuity():
    """Round 13 X3 / R4-9: 3D Mode F RES stays continuous to <= 1e-12 * E_ref across removal."""
    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.aem("init", 1, "-gravity", 0.0, 0.0, -9.81)
    for k in range(3):
        ops.aem(
            "block", k, 2400.0,
            "-boxMinMax", 0.0, 0.0, float(k), 1.0, 1.0, float(k + 1),
            "-E", 25.0e9, "-G", 10.4e9,
        )
    ops.aem("fix", 0, 1, 1, 1, 1, 1, 1)
    ops.aem("interface", 0, 1, 0.5, 0.5, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 1.0, 3, 3, "-E", 25.0e9, "-G", 10.4e9)
    ops.aem("interface", 1, 2, 0.5, 0.5, 2.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 1.0, 3, 3, "-E", 25.0e9, "-G", 10.4e9)

    dt = 0.25 * float(ops.aem("criticalTimeStep"))
    assert ops.aem("analyze", 60, dt) == 0

    def snap():
        return (
            float(ops.aem("info", "energyResidual")),
            float(ops.aem("info", "internalEnergy")),
            float(ops.aem("info", "removedEnergy")),
            float(ops.aem("info", "kineticEnergy")),
        )

    res0, ie0, rem0, ke0 = snap()
    e_ref = max(abs(ie0) + abs(ke0) + abs(rem0), 1.0)
    assert ie0 > 0.0

    # 1. Remove stressed 3D interface 1
    ops.aem("removeInterface", 1)
    res1, ie1, rem1, ke1 = snap()
    assert rem1 > rem0
    assert ie1 < ie0
    assert abs(res1 - res0) <= 1.0e-12 * e_ref

    # 2. Remove moving + stressed 3D block 1
    ops.aem("removeBlock", 1)
    res2, ie2, rem2, ke2 = snap()
    assert rem2 > rem1
    assert abs(res2 - res1) <= 1.0e-12 * e_ref
    ops.wipe()


def test_fe_element_active_mask_flips_1_0_1(tmp_path):
    """Live FE ON_ELEMENTS/ACTIVE tracks deactivateElements / activateElements (1 -> 0 -> 1)."""
    p = tmp_path / "fe_active_flip.ladruno"
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, 0.0, 2.0)
    ops.fix(1, 1, 1, 1)
    ops.geomTransf("Linear", 1)
    ops.element("elasticBeamColumn", 10, 1, 2, 0.1, 25.0e9, 1.0e-3, 1)
    ops.element("elasticBeamColumn", 11, 1, 2, 0.1, 25.0e9, 1.0e-3, 1)
    ops.timeSeries("Linear", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(2, 1.0e4, 0.0, 0.0)

    ops.recorder("ladruno", str(p), "-active", "-N", "displacement")
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.integrator("LoadControl", 0.25)
    ops.algorithm("Linear")
    ops.analysis("Static")

    assert ops.analyze(1) == 0
    ops.deactivateElements(11)
    assert ops.analyze(1) == 0
    ops.activateElements(11)
    assert ops.analyze(1) == 0
    ops.wipe()

    assert lf.validate(str(p)) == []
    with h5py.File(p, "r") as f:
        st = _stages(f)[0]
        ea = f[f"{st}/RESULTS/ON_ELEMENTS/ACTIVE"]
        assert list(ea["ID"][...]) == [10, 11]
        assert {1, 2} <= _filter_ids(ea["DATA"])
        expected = np.array([[1, 1], [1, 0], [1, 1]], dtype="<u1")
        assert np.array_equal(ea["DATA"][...], expected)


def test_mode_a_3d_y1_deactivation_flips_block_active_to_zero(tmp_path):
    """Round 14 Y1: deactivating all incident 3D interfaces flips ON_AEM_BLOCKS/ACTIVE to 0."""
    c1_3d = tmp_path / "blocks3d_deact.aem.h5"
    _write_3block_3d_c1(c1_3d)
    p = tmp_path / "mode_a_3d_deact.ladruno"

    ops.wipe()
    ops.model("basic", "-ndm", 3, "-ndf", 6)
    ops.node(101, 0.5, 0.0, 0.0)
    ops.node(102, 1.5, 0.0, 0.0)
    ops.node(103, 2.5, 0.0, 0.0)
    for tag in (101, 102, 103):
        ops.mass(tag, 400.0, 400.0, 400.0, 20.0, 40.0, 40.0)
    ops.fix(101, 1, 1, 1, 1, 1, 1)
    ops.element(
        "LadrunoAEMInterface3D", 501, 101, 102,
        1.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,
        0.4, 0.4, 3, 3, "-E", 25.0e9, "-G", 10.0e9,
    )
    ops.element(
        "LadrunoAEMInterface3D", 502, 102, 103,
        2.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0,
        0.4, 0.4, 3, 3, "-E", 25.0e9, "-G", 10.0e9,
    )
    ops.timeSeries("Constant", 1)
    ops.pattern("Plain", 1, 1)
    ops.load(103, 0.0, 1.0e4, -1.0e4, 0.0, 0.0, 0.0)

    ops.recorder("ladruno", str(p), "-aemModel", str(c1_3d))
    ops.system("FullGeneral")
    ops.numberer("Plain")
    ops.constraints("Plain")
    ops.test("NormDispIncr", 1.0e-10, 20)
    ops.algorithm("Newton")
    ops.integrator("Newmark", 0.5, 0.25)
    ops.analysis("Transient")

    # Step 1: all interfaces active -> ACTIVE = [1, 1, 1]
    assert ops.analyze(1, 1.0e-4) == 0
    # Step 2: deactivate 502 -> block 103 loses its only incident interface -> [1, 1, 0]
    ops.deactivateElements(502)
    assert ops.analyze(1, 1.0e-4) == 0
    # Step 3: deactivate 501 -> all incident interfaces deactivated -> [0, 0, 0]
    ops.deactivateElements(501)
    assert ops.analyze(1, 1.0e-4) == 0
    ops.wipe()

    assert ac.validate_aem_results(str(p)) == []
    with h5py.File(p, "r") as f:
        st = _stages(f)[0]
        rb = f[f"{st}/RESULTS/ON_AEM_BLOCKS"]
        expected = np.array([[1, 1, 1], [1, 1, 0], [0, 0, 0]], dtype="<u1")
        assert np.array_equal(rb["ACTIVE"][...], expected)
        assert {1, 2} <= _filter_ids(rb["ACTIVE"])
        assert "energyBalance" in f[f"{st}/RESULTS/ON_DOMAIN"]
