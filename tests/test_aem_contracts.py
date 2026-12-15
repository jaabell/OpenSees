"""Executable tests for Ladruno AEM Contract 1 (<stem>.aem.h5) & Contract 2 (.ladruno minor 3/4).

Pure h5py + numpy, no OpenSees build required. Mirrors ``tests/test_mpm_contracts.py``.
"""
from __future__ import annotations

import sys
from pathlib import Path

import h5py
import numpy as np
import pytest

pytestmark = pytest.mark.zone_a

sys.path.insert(0, str(Path(__file__).resolve().parent))
import aem_contracts as ac  # noqa: E402

lf = ac.lf
STAGE = "MODEL_STAGE[1]"
MB = f"{STAGE}/MODEL/AEM_BLOCKS"
MI = f"{STAGE}/MODEL/AEM_INTERFACES"
MR = f"{STAGE}/MODEL/AEM_REBARS"
RB = f"{STAGE}/RESULTS/ON_AEM_BLOCKS"
RI = f"{STAGE}/RESULTS/ON_AEM_INTERFACES"
RR = f"{STAGE}/RESULTS/ON_AEM_REBARS"
RC = f"{STAGE}/RESULTS/ON_AEM_CONTACTS"
EA = f"{STAGE}/RESULTS/ON_ELEMENTS/ACTIVE"
EB = f"{STAGE}/RESULTS/ON_DOMAIN/energyBalance"
CV = f"{STAGE}/RESULTS/ON_DOMAIN/CONVERSIONS"


def _codes(problems: list[str]) -> set[str]:
    return {p.split(":", 1)[0] for p in problems}


def _replace(path: str, data, **kw):
    def f(h: h5py.File) -> None:
        parent, leaf = path.rsplit("/", 1)
        attrs = dict(h[path].attrs) if path in h else {}
        if path in h:
            del h[path]
        ds = h[parent].create_dataset(leaf, data=data, **kw)
        for k, v in attrs.items():
            ds.attrs[k] = v

    return f


def _setattr(path: str, name: str, value):
    def f(h: h5py.File) -> None:
        target = h if path == "/" else h[path]
        target.attrs[name] = value

    return f


def _delattr(path: str, name: str):
    def f(h: h5py.File) -> None:
        target = h if path == "/" else h[path]
        del target.attrs[name]

    return f


def _delitem(path: str):
    def f(h: h5py.File) -> None:
        del h[path]

    return f


def _scaleoffset(path: str):
    """Apply scale-offset filter (outside shuffle/deflate/fletcher32; avoids h5py lzf
    stack-overflow bug on Windows Python 3.12)."""
    def f(h: h5py.File) -> None:
        parent, leaf = path.rsplit("/", 1)
        arr = h[path][...]
        attrs = dict(h[path].attrs)
        del h[path]
        ds = h[parent].create_dataset(leaf, data=arr, chunks=arr.shape, scaleoffset=6)
        for k, v in attrs.items():
            ds.attrs[k] = v

    return f


def _uncompressed(path: str):
    """Rewrite dataset without shuffle or deflate compression."""
    def f(h: h5py.File) -> None:
        parent, leaf = path.rsplit("/", 1)
        arr = h[path][...]
        attrs = dict(h[path].attrs)
        del h[path]
        ds = h[parent].create_dataset(leaf, data=arr)
        for k, v in attrs.items():
            ds.attrs[k] = v

    return f


def _deflate_only(path: str):
    """Rewrite dataset with deflate compression but without shuffle."""
    def f(h: h5py.File) -> None:
        parent, leaf = path.rsplit("/", 1)
        arr = h[path][...]
        attrs = dict(h[path].attrs)
        del h[path]
        ds = h[parent].create_dataset(
            leaf, data=arr, chunks=arr.shape, compression="gzip", compression_opts=1, shuffle=False
        )
        for k, v in attrs.items():
            ds.attrs[k] = v

    return f


# --------------------------------------------------------------------------- positive tests


def test_valid_2d_contract1_with_rebars(tmp_path):
    p = tmp_path / "model.aem.h5"
    ac.write_valid_aem_model(p, ndm=2, include_rebars=True, gf=150.0, w_sep=2.0e-3)
    assert ac.validate_aem_model(str(p)) == []
    with h5py.File(p, "r") as f:
        assert f["BLOCKS/ID"].dtype == np.dtype("<i4")
        assert f["INTERFACES/BLOCK_PAIRS"].dtype == np.dtype("<i4")
        assert f["INTERFACES/REBARS/IFACE_IDX"].dtype == np.dtype("<i4")
        mp = f["INTERFACES/MAT_PARAMS"][...]
        assert mp.shape == (1, 14)
        assert mp[0, 12] == pytest.approx(150.0)
        assert mp[0, 13] == pytest.approx(2.0e-3)


def test_valid_2d_contract1_legacy_12col_mat_params(tmp_path):
    """Legacy 12-column MAT_PARAMS files remain valid (Gf=0, w_sep=0 defaults)."""
    p = tmp_path / "model_12col.aem.h5"
    ac.write_valid_aem_model(p, ndm=2, include_rebars=False)
    with h5py.File(p, "r+") as f:
        arr12 = f["INTERFACES/MAT_PARAMS"][:, :12].copy()
        del f["INTERFACES/MAT_PARAMS"]
        f["INTERFACES"].create_dataset("MAT_PARAMS", data=arr12)
    assert ac.validate_aem_model(str(p)) == []


def test_valid_2d_contract1_without_rebars(tmp_path):
    p = tmp_path / "model_norebar.aem.h5"
    ac.write_valid_aem_model(p, ndm=2, include_rebars=False)
    assert ac.validate_aem_model(str(p)) == []


def test_valid_2d_contract1_zero_interfaces(tmp_path):
    p = tmp_path / "model_noiface.aem.h5"
    ac.write_valid_aem_model(p, ndm=2, num_interfaces=0, include_rebars=False)
    assert ac.validate_aem_model(str(p)) == []


def test_valid_3d_contract1(tmp_path):
    p = tmp_path / "model3d.aem.h5"
    ac.write_valid_aem_model(p, ndm=3, include_rebars=True)
    assert ac.validate_aem_model(str(p)) == []


def test_contract1_accepts_cpp_attribute_encodings(tmp_path):
    p = tmp_path / "model_cpp.aem.h5"
    ac.write_valid_aem_model(p)
    with h5py.File(p, "r+") as f:
        for k in list(f.attrs):
            v = f.attrs[k]
            del f.attrs[k]
            if isinstance(v, str):
                b = v.encode("utf-8")
                f.attrs[k] = np.array([b], dtype=f"S{len(b)}")
            else:
                f.attrs[k] = np.atleast_1d(v)
    assert ac.validate_aem_model(str(p)) == []


def test_valid_2d_contract2_minor3(tmp_path):
    p = tmp_path / "aem_v1m3.ladruno"
    ac.write_valid_aem_results(p, ndm=2, include_interfaces=True)
    assert lf.validate(str(p)) == []
    assert ac.validate_aem_results(str(p)) == []
    with lf.LadrunoReader(str(p)) as r:
        info = r.info()
        assert int(info["FORMAT_VERSION"]) == lf.FORMAT_VERSION == 1
        assert int(info["FORMAT_MINOR_VERSION"]) == lf.FORMAT_MINOR_VERSION_AEM == 3
        assert r.aem_stages() == [STAGE]


def test_valid_2d_contract2_without_interfaces(tmp_path):
    p = tmp_path / "aem_noiface.ladruno"
    ac.write_valid_aem_results(p, ndm=2, include_interfaces=False)
    assert lf.validate(str(p)) == []
    assert ac.validate_aem_results(str(p)) == []


def test_valid_3d_contract2(tmp_path):
    p = tmp_path / "aem3d_v1m3.ladruno"
    ac.write_valid_aem_results(p, ndm=3, include_interfaces=True)
    assert lf.validate(str(p)) == []
    assert ac.validate_aem_results(str(p)) == []


def test_valid_2d_contract2_minor4_full(tmp_path):
    p = tmp_path / "aem2d_v1m4.ladruno"
    ac.write_valid_aem_results_v4(
        p, ndm=2, kind="transient", include_fe=True, include_interfaces=True,
        include_rebars=True, include_contacts=True, include_conversions=True,
    )
    assert lf.validate(str(p)) == []
    assert ac.validate_aem_results(str(p)) == []
    with lf.LadrunoReader(str(p)) as r:
        assert int(r.info()["FORMAT_MINOR_VERSION"]) == lf.FORMAT_MINOR_VERSION_AEM_V4 == 4
        assert r.aem_stages() == [STAGE]
        assert lf.committed_steps(r.f[STAGE]) == 3


def test_valid_3d_contract2_minor4_full(tmp_path):
    p = tmp_path / "aem3d_v1m4.ladruno"
    ac.write_valid_aem_results_v4(
        p, ndm=3, kind="transient", include_fe=True, include_interfaces=True,
        include_rebars=True, include_contacts=True, include_conversions=False,
    )
    assert lf.validate(str(p)) == []
    assert ac.validate_aem_results(str(p)) == []


def test_valid_2d_contract2_minor4_static_synthesized(tmp_path):
    p = tmp_path / "aem2d_v1m4_static_synth.ladruno"
    ac.write_valid_aem_results_v4(
        p, ndm=2, kind="static", include_fe=False, include_interfaces=True,
        include_rebars=False, include_contacts=False, include_conversions=False,
        geometry_source="synthesized", source_set_id=None,
    )
    assert lf.validate(str(p)) == []
    assert ac.validate_aem_results(str(p)) == []


def test_non_aem_ladruno_passes_format_validate_but_fails_aem_results(tmp_path):
    lf_dir = Path(lf.__file__).parent
    if str(lf_dir) not in sys.path:
        sys.path.insert(0, str(lf_dir))
    import make_synthetic

    p = str(tmp_path / "fe_only.ladruno")
    make_synthetic.build(p)
    assert lf.validate(p) == []
    assert "C2-AEM-PAIR" in _codes(ac.validate_aem_results(p))


# --------------------------------------------------------------------------- Contract 1 refusals


def _c1(tmp_path, h5_mutate, **writer_kw) -> list[str]:
    p = tmp_path / "bad.aem.h5"
    ac.write_valid_aem_model(p, **writer_kw)
    with h5py.File(p, "r+") as f:
        h5_mutate(f)
    return ac.validate_aem_model(str(p))


def _mut_first(path: str, value, col=None):
    def f(h: h5py.File) -> None:
        arr = h[path][...].copy()
        if col is None:
            arr[0] = value
        else:
            arr[0, col] = value
        h[path][...] = arr

    return f


def _mut_rebar_zero_axis(h: h5py.File) -> None:
    arr = h["INTERFACES/REBARS/GEOM"][...].copy()
    arr[0, 3:5] = 0.0
    h["INTERFACES/REBARS/GEOM"][...] = arr


C1_CASES = {
    "missing SET_ID attr": (_delattr("/", "SET_ID"), {}, "C1-REQ"),
    "missing BLOCKS group": (_delitem("BLOCKS"), {}, "C1-REQ"),
    "missing BLOCKS/MASS": (_delitem("BLOCKS/MASS"), {}, "C1-REQ"),
    "missing INTERFACES/FLAGS": (_delitem("INTERFACES/FLAGS"), {}, "C1-REQ"),
    "wrong FORMAT": (_setattr("/", "FORMAT", "ladruno-aem"), {}, "C1-FMT"),
    "wrong FORMAT_VERSION": (_setattr("/", "FORMAT_VERSION", np.int32(2)), {}, "C1-VER"),
    "empty GENERATOR": (_setattr("/", "GENERATOR", ""), {}, "C1-GEN"),
    "bad SET_ID": (_setattr("/", "SET_ID", "not-a-uuid"), {}, "C1-SETID"),
    "bad PROVENANCE empty attr": (_setattr("PROVENANCE", "apegmsh_commit", ""), {}, "C1-PROV"),
    "empty UNIT_LENGTH": (_setattr("/", "UNIT_LENGTH", ""), {}, "C1-UNIT"),
    "NDM 1": (_setattr("/", "NDM", np.int32(1)), {}, "C1-NDM"),
    "2D missing PLANE_STRAIN_THICKNESS": (_delattr("/", "PLANE_STRAIN_THICKNESS"), {}, "C1-THK"),
    "2D zero PLANE_STRAIN_THICKNESS": (
        _setattr("/", "PLANE_STRAIN_THICKNESS", np.float64(0.0)), {}, "C1-THK"
    ),
    "3D with PLANE_STRAIN_THICKNESS": (
        _setattr("/", "PLANE_STRAIN_THICKNESS", np.float64(1.0)), {"ndm": 3}, "C1-THK"
    ),
    "NDM int64": (_setattr("/", "NDM", np.int64(2)), {}, "C1-DTYPE"),
    "BLOCKS/ID int64 rejected": (
        _replace("BLOCKS/ID", np.array([0, 1], dtype="<i8")), {}, "C1-DTYPE"
    ),
    "CENTROID float32": (
        _replace("BLOCKS/CENTROID", np.zeros((2, 2), dtype="<f4")), {}, "C1-DTYPE"
    ),
    "NUM_SPRINGS int64": (
        _replace("INTERFACES/NUM_SPRINGS", np.array([10], dtype="<i8")), {}, "C1-DTYPE"
    ),
    "CONTACT_PROPS 3 cols": (
        _replace("BLOCKS/CONTACT_PROPS", np.ones((2, 3), dtype="<f8")), {}, "C1-SHAPE"
    ),
    "MAT_PARAMS 6 cols": (
        _replace("INTERFACES/MAT_PARAMS", np.ones((1, 6), dtype="<f8")), {}, "C1-SHAPE"
    ),
    "MAT_PARAMS 13 cols": (
        _replace("INTERFACES/MAT_PARAMS", np.ones((1, 13), dtype="<f8")), {}, "C1-SHAPE"
    ),
    "MAT_PARAMS negative Gf": (
        _mut_first("INTERFACES/MAT_PARAMS", -10.0, col=12), {}, "C1-IFACE"
    ),
    "MAT_PARAMS negative w_sep": (
        _mut_first("INTERFACES/MAT_PARAMS", -1.0e-3, col=13), {}, "C1-IFACE"
    ),
    "NUM_BLOCKS 0": (_setattr("/", "NUM_BLOCKS", np.int64(0)), {}, "C1-N"),
    "NUM_BLOCKS mismatch": (_setattr("/", "NUM_BLOCKS", np.int64(3)), {}, "C1-N"),
    "NUM_INTERFACES -1": (_setattr("/", "NUM_INTERFACES", np.int64(-1)), {}, "C1-N"),
    "repeated block ID": (
        _replace("BLOCKS/ID", np.array([0, 0], dtype="<i4")), {}, "C1-ID"
    ),
    "negative block ID": (
        _replace("BLOCKS/ID", np.array([-1, 1], dtype="<i4")), {}, "C1-ID"
    ),
    "NaN in CENTROID": (_mut_first("BLOCKS/CENTROID", np.nan, col=0), {}, "C1-FINITE"),
    "Inf in MAT_PARAMS": (_mut_first("INTERFACES/MAT_PARAMS", np.inf, col=2), {}, "C1-FINITE"),
    "zero MASS": (_mut_first("BLOCKS/MASS", 0.0), {}, "C1-POS"),
    "negative INERTIA": (_mut_first("BLOCKS/INERTIA", -10.0), {}, "C1-POS"),
    "zero THICKNESS": (_mut_first("BLOCKS/THICKNESS", 0.0), {}, "C1-POS"),
    "CONTACT_PROPS E <= 0": (_mut_first("BLOCKS/CONTACT_PROPS", 0.0, col=0), {}, "C1-POS"),
    "CONTACT_PROPS rebound_n < 1": (
        _mut_first("BLOCKS/CONTACT_PROPS", 0.5, col=3), {}, "C1-POS"
    ),
    "FIXED_DOFS value 2": (_mut_first("BLOCKS/FIXED_DOFS", 2, col=0), {}, "C1-POS"),
    "VERTEX_OFFSETS nonzero start": (
        _replace("BLOCKS/VERTEX_OFFSETS", np.array([1, 4, 8], dtype="<i8")), {}, "C1-VERTS"
    ),
    "VERTEX_OFFSETS fewer than 3 verts": (
        _replace("BLOCKS/VERTEX_OFFSETS", np.array([0, 2, 8], dtype="<i8")), {}, "C1-VERTS"
    ),
    "VERTEX_OFFSETS bad end": (
        _replace("BLOCKS/VERTEX_OFFSETS", np.array([0, 4, 7], dtype="<i8")), {}, "C1-VERTS"
    ),
    "BLOCK_PAIRS out of range": (
        _replace("INTERFACES/BLOCK_PAIRS", np.array([[0, 5]], dtype="<i4")), {}, "C1-IFACE"
    ),
    "BLOCK_PAIRS self pair": (
        _replace("INTERFACES/BLOCK_PAIRS", np.array([[1, 1]], dtype="<i4")), {}, "C1-IFACE"
    ),
    "NUM_SPRINGS zero": (
        _replace("INTERFACES/NUM_SPRINGS", np.array([0], dtype="<i4")), {}, "C1-IFACE"
    ),
    "MAT_KIND invalid": (
        _replace("INTERFACES/MAT_KIND", np.array([2], dtype="<i4")), {}, "C1-IFACE"
    ),
    "MAT_PARAMS E <= 0": (_mut_first("INTERFACES/MAT_PARAMS", 0.0, col=0), {}, "C1-IFACE"),
    "MAT_PARAMS G < 0": (_mut_first("INTERFACES/MAT_PARAMS", -1.0, col=1), {}, "C1-IFACE"),
    "FLAGS bit 2 set": (
        _replace("INTERFACES/FLAGS", np.array([4], dtype="<u4")), {}, "C1-IFACE"
    ),
    "REBAR IFACE_IDX out of range": (
        _replace("INTERFACES/REBARS/IFACE_IDX", np.array([0, 2], dtype="<i4")), {}, "C1-REBAR"
    ),
    "REBAR area <= 0": (_mut_first("INTERFACES/REBARS/GEOM", 0.0, col=2), {}, "C1-REBAR"),
    "REBAR zero axis": (_mut_rebar_zero_axis, {}, "C1-REBAR"),
    "REBAR Es <= 0": (_mut_first("INTERFACES/REBARS/MAT_PARAMS", 0.0, col=0), {}, "C1-REBAR"),
    "REBAR missing MAT_PARAMS": (_delitem("INTERFACES/REBARS/MAT_PARAMS"), {}, "C1-REBAR"),
    "scale-offset filter on MASS": (_scaleoffset("BLOCKS/MASS"), {}, "C1-FILTER"),
}


@pytest.mark.parametrize("case", sorted(C1_CASES))
def test_contract1_refuses(tmp_path, case):
    mutate, writer_kw, code = C1_CASES[case]
    problems = _c1(tmp_path, mutate, **writer_kw)
    assert code in _codes(problems), (case, problems)


# --------------------------------------------------------------------------- Contract 2 minor 3 refusals


def _c2(tmp_path, h5_mutate=None, **writer_kw) -> list[str]:
    p = tmp_path / "bad.ladruno"
    ac.write_valid_aem_results(p, **writer_kw)
    if h5_mutate is not None:
        with h5py.File(p, "r+") as f:
            h5_mutate(f)
    return ac.validate_aem_results(str(p))


def _mut_disp_nan(h: h5py.File) -> None:
    arr = h[f"{RB}/DISPLACEMENT"][...].copy()
    arr[1, 0, 0] = np.nan
    h[f"{RB}/DISPLACEMENT"][...] = arr


def _mut_iface_short_step(h: h5py.File) -> None:
    for name, data in (
        ("STEP", np.array([0, 10], dtype="<i4")),
        ("TIME", np.array([0.0, 1e-3], dtype="<f8")),
        ("DAMAGE", np.zeros((2, 1), dtype="<f8")),
        ("SEPARATED", np.zeros((2, 1), dtype="<u1")),
    ):
        del h[f"{RI}/{name}"]
        h[RI].create_dataset(name, data=data)


def _add_minor4_active_on_minor3(h: h5py.File) -> None:
    h[RB].create_dataset(
        "ACTIVE",
        data=np.ones((3, 2), dtype="<u1"),
        chunks=(1, 2),
        compression="gzip",
        compression_opts=1,
        shuffle=True,
    )


C2_CASES = {
    "minor 2": (None, {"minor": 2}, "C2-AEM-MINOR"),
    "minor float": (_setattr("INFO", "FORMAT_MINOR_VERSION", np.array([3.0])), {}, "C2-AEM-MINOR"),
    "minor 3 with minor-4 ACTIVE": (_add_minor4_active_on_minor3, {}, "C2-AEM-MINOR"),
    "AEM_BLOCKS without ON_AEM_BLOCKS": (_delitem(RB), {}, "C2-AEM-PAIR"),
    "ON_AEM_BLOCKS without AEM_BLOCKS": (_delitem(MB), {}, "C2-AEM-PAIR"),
    "AEM_INTERFACES without ON_AEM_INTERFACES": (_delitem(RI), {}, "C2-AEM-PAIR"),
    "ON_AEM_INTERFACES without AEM_INTERFACES": (_delitem(MI), {}, "C2-AEM-PAIR"),
    "AEM_BLOCKS ID repeated": (
        _replace(f"{MB}/ID", np.array([0, 0], dtype="<i8")), {}, "C2-AEM-MODEL"
    ),
    "AEM_BLOCKS negative MASS": (
        _mut_first(f"{MB}/MASS", -1.0), {}, "C2-AEM-MODEL"
    ),
    "AEM_BLOCKS missing THICKNESS in 2D": (
        _delitem(f"{MB}/THICKNESS"), {}, "C2-AEM-MODEL"
    ),
    "AEM_BLOCKS bad VERTEX_OFFSETS": (
        _replace(f"{MB}/VERTEX_OFFSETS", np.array([0, 2, 8], dtype="<i8")), {}, "C2-AEM-MODEL"
    ),
    "AEM_INTERFACES self pair": (
        _replace(f"{MI}/BLOCK_PAIRS", np.array([[0, 0]], dtype="<i8")), {}, "C2-AEM-MODEL"
    ),
    "AEM_INTERFACES NUM_SPRINGS zero": (
        _replace(f"{MI}/NUM_SPRINGS", np.array([0], dtype="<i4")), {}, "C2-AEM-MODEL"
    ),
    "ON_AEM_BLOCKS PARTITION_REDUCTION SUM": (
        _setattr(RB, "PARTITION_REDUCTION", np.array([b"SUM"])), {}, "C2-AEM-RED"
    ),
    "ON_AEM_INTERFACES missing PARTITION_REDUCTION": (
        _delattr(RI, "PARTITION_REDUCTION"), {}, "C2-AEM-RED"
    ),
    "ON_AEM_BLOCKS STEP not increasing": (
        _replace(f"{RB}/STEP", np.array([0, 20, 10], dtype="<i4")), {}, "C2-AEM-RES"
    ),
    "ON_AEM_BLOCKS DISPLACEMENT NaN": (_mut_disp_nan, {}, "C2-AEM-RES"),
    "ON_AEM_BLOCKS DISPLACEMENT bad COMPONENTS": (
        _setattr(f"{RB}/DISPLACEMENT", "COMPONENTS", np.array([b"ux,uy"])), {}, "C2-AEM-RES"
    ),
    "ON_AEM_BLOCKS negative ACTIVE_CONTACTS": (
        _replace(f"{RB}/ACTIVE_CONTACTS", np.array([0, -1, 0], dtype="<i4")), {}, "C2-AEM-RES"
    ),
    "ON_AEM_INTERFACES DAMAGE > 1": (
        _replace(f"{RI}/DAMAGE", np.array([[0.0], [0.5], [1.2]], dtype="<f8")), {}, "C2-AEM-RES"
    ),
    "ON_AEM_INTERFACES SEPARATED == 2": (
        _replace(f"{RI}/SEPARATED", np.array([[0], [0], [2]], dtype="<u1")), {}, "C2-AEM-RES"
    ),
    "ON_AEM_INTERFACES STEP length mismatch": (_mut_iface_short_step, {}, "C2-AEM-RES"),
    "scale-offset filter on ENERGY": (_scaleoffset(f"{RB}/ENERGY"), {}, "C2-AEM-FILTER"),
    "scale-offset filter on AEM_BLOCKS/MASS": (_scaleoffset(f"{MB}/MASS"), {}, "C2-AEM-FILTER"),
}


@pytest.mark.parametrize("case", sorted(C2_CASES))
def test_contract2_refuses(tmp_path, case):
    mutate, writer_kw, code = C2_CASES[case]
    problems = _c2(tmp_path, mutate, **writer_kw)
    assert code in _codes(problems), (case, problems)


# --------------------------------------------------------------------------- Contract 2 minor 4 refusals


def _c2_v4(tmp_path, h5_mutate=None, **writer_kw) -> list[str]:
    p = tmp_path / "bad_v4.ladruno"
    defaults = dict(
        ndm=2,
        kind="transient",
        include_fe=True,
        include_interfaces=True,
        include_rebars=True,
        include_contacts=True,
        include_conversions=True,
    )
    defaults.update(writer_kw)
    ac.write_valid_aem_results_v4(p, **defaults)
    if h5_mutate is not None:
        with h5py.File(p, "r+") as f:
            h5_mutate(f)
    return ac.validate_aem_results(str(p))


C2_V4_CASES = {
    "v4 AEM_BLOCKS/ID int64 rejected": (
        _replace(f"{MB}/ID", np.array([101, 102], dtype="<i8")), {}, "C2-AEM-ID"
    ),
    "v4 AEM_INTERFACES/ID int64 rejected": (
        _replace(f"{MI}/ID", np.array([501], dtype="<i8")), {}, "C2-AEM-ID"
    ),
    "v4 BLOCK_PAIRS int64 rejected": (
        _replace(f"{MI}/BLOCK_PAIRS", np.array([[0, 1]], dtype="<i8")), {}, "C2-AEM-ID"
    ),
    "v4 block tag missing from MODEL/NODES/ID": (
        _replace(f"{MB}/ID", np.array([101, 999], dtype="<i4")), {}, "C2-AEM-NODETAG"
    ),
    "v4 missing UNIT_LENGTH": (_delattr(MB, "UNIT_LENGTH"), {}, "C2-AEM-UNIT"),
    "v4 missing GEOMETRY_SOURCE": (_delattr(MB, "GEOMETRY_SOURCE"), {}, "C2-AEM-GEOM"),
    "v4 bad GEOMETRY_SOURCE": (
        _setattr(MB, "GEOMETRY_SOURCE", np.array([b"guessed"])), {}, "C2-AEM-GEOM"
    ),
    "v4 3D synthesized GEOMETRY_SOURCE refused": (
        None, {"ndm": 3, "geometry_source": "synthesized"}, "C2-AEM-GEOM"
    ),
    "v4 bad SOURCE_SET_ID": (
        _setattr(MB, "SOURCE_SET_ID", np.array([b"not-a-uuid"])), {}, "C2-AEM-SRC"
    ),
    "v4 missing ON_AEM_BLOCKS/ACTIVE": (_delitem(f"{RB}/ACTIVE"), {}, "C2-AEM-ACTIVE"),
    "v4 ON_AEM_BLOCKS/ACTIVE value 2": (
        _replace(
            f"{RB}/ACTIVE",
            np.array([[1, 2], [1, 1], [1, 1]], dtype="<u1"),
            chunks=(1, 2),
            compression="gzip",
            compression_opts=1,
            shuffle=True,
        ),
        {},
        "C2-AEM-ACTIVE",
    ),
    "v4 ON_AEM_BLOCKS/ACTIVE missing compression": (
        _uncompressed(f"{RB}/ACTIVE"), {}, "C2-AEM-ACTIVE"
    ),
    "v4 ON_AEM_BLOCKS/ACTIVE deflate without shuffle": (
        _deflate_only(f"{RB}/ACTIVE"), {}, "C2-AEM-ACTIVE"
    ),
    "v4 missing CRACK_WIDTH": (_delitem(f"{RI}/CRACK_WIDTH"), {}, "C2-AEM-IFACE-DIAG"),
    "v4 negative CRACK_WIDTH": (
        _replace(f"{RI}/CRACK_WIDTH", np.array([[0.0], [-1e-4], [0.0]], dtype="<f8")),
        {},
        "C2-AEM-IFACE-DIAG",
    ),
    "v4 bad FORCE COMPONENTS": (
        _setattr(f"{RI}/FORCE", "COMPONENTS", np.array([b"Fx,Fy,Mz"])),
        {},
        "C2-AEM-IFACE-DIAG",
    ),
    "v4 STATE_CODE out of range": (
        _replace(f"{RI}/STATE_CODE", np.array([[0], [5], [4]], dtype="<u1")),
        {},
        "C2-AEM-STATE",
    ),
    "v4 STATE_CODE disagrees with SEPARATED": (
        _replace(f"{RI}/STATE_CODE", np.array([[0], [1], [3]], dtype="<u1")),
        {},
        "C2-AEM-STATE",
    ),
    "v4 AEM_REBARS without ON_AEM_REBARS": (_delitem(RR), {}, "C2-AEM-PAIR"),
    "v4 rebar STATE_CODE out of range": (
        _replace(f"{RR}/STATE_CODE", np.array([[0, 3], [0, 0], [0, 0]], dtype="<u1")),
        {},
        "C2-AEM-REBAR",
    ),
    "v4 rebar IFACE_INDEX out of range": (
        _replace(f"{MR}/IFACE_INDEX", np.array([0, 9], dtype="<i4")),
        {},
        "C2-AEM-REBAR",
    ),
    "v4 contacts OFFSETS disagrees with ACTIVE_CONTACTS": (
        _replace(f"{RC}/OFFSETS", np.array([0, 1, 1, 1], dtype="<i8")),
        {},
        "C2-AEM-CONTACTS",
    ),
    "v4 contacts PAIR_IDS bad block tag": (
        _replace(f"{RC}/PAIR_IDS", np.array([[999, -1]], dtype="<i4")),
        {},
        "C2-AEM-CONTACTS",
    ),
    "v4 transient missing ON_DOMAIN/energyBalance": (_delitem(EB), {}, "C2-AEM-ENERGY"),
    "v4 ON_AEM_BLOCKS/ENERGY forbidden on minor 4": (
        _replace(f"{RB}/ENERGY", np.zeros((3, 4), dtype="<f8")), {}, "C2-AEM-ENERGY"
    ),
    "v4 ON_DOMAIN/energyBalance bad COMPONENTS prefix": (
        _setattr(EB, "COMPONENTS", np.array([b"KE,IE,DW"])), {}, "C2-AEM-ENERGY"
    ),
    "v4 ON_ELEMENTS/ACTIVE missing shuffle+deflate": (
        _deflate_only(f"{EA}/DATA"), {}, "C2-ELEM-ACTIVE"
    ),
    "v4 ON_ELEMENTS/ACTIVE value 2": (
        _replace(
            f"{EA}/DATA",
            np.array([[2], [1], [0]], dtype="<u1"),
            chunks=(1, 1),
            compression="gzip",
            compression_opts=1,
            shuffle=True,
        ),
        {},
        "C2-ELEM-ACTIVE",
    ),
    "v4 ON_ELEMENTS/ACTIVE ID mismatch": (
        _replace(f"{EA}/ID", np.array([99], dtype="<i4")), {}, "C2-ELEM-ACTIVE"
    ),
    "v4 CONVERSIONS bad DIRECTION": (
        _replace(f"{CV}/DIRECTION", np.array([2], dtype="<u1")), {}, "C2-CONV"
    ),
    "v4 CONVERSIONS unknown FE_ELEMENT_IDS": (
        _replace(f"{CV}/FE_ELEMENT_IDS", np.array([999], dtype="<i4")), {}, "C2-CONV"
    ),
    "v4 CONVERSIONS unknown BLOCK_IDS": (
        _replace(f"{CV}/BLOCK_IDS", np.array([101, 999], dtype="<i4")), {}, "C2-CONV"
    ),
}


@pytest.mark.parametrize("case", sorted(C2_V4_CASES))
def test_contract2_v4_refuses(tmp_path, case):
    mutate, writer_kw, code = C2_V4_CASES[case]
    problems = _c2_v4(tmp_path, mutate, **writer_kw)
    assert code in _codes(problems), (case, problems)


def test_fe_only_minor4_with_element_active_valid(tmp_path):
    """FE-only stage written with -active bumps minor to 4 and passes lf.validate()."""
    p = tmp_path / "fe_active_v4.ladruno"
    ac.write_valid_aem_results_v4(
        p, ndm=2, kind="static", include_fe=True, include_interfaces=False,
        include_rebars=False, include_contacts=False, include_conversions=False,
    )
    with h5py.File(p, "r+") as f:
        del f[MB]
        del f[RB]
    assert lf.validate(str(p)) == []


def test_element_active_on_empty_elements_refused(tmp_path):
    p = tmp_path / "fe_empty_active_v4.ladruno"
    ac.write_valid_aem_results_v4(
        p, ndm=2, kind="static", include_fe=True, include_interfaces=False,
        include_rebars=False, include_contacts=False, include_conversions=False,
    )
    with h5py.File(p, "r+") as f:
        del f[f"{STAGE}/MODEL/ELEMENTS/26-FourNodeQuad[0]"]
    assert "C2-ELEM-ACTIVE" in _codes(lf.validate(str(p)))


def test_all_contract_rule_codes_have_refusal_cases():
    expected_c1 = {
        "C1-REQ", "C1-FMT", "C1-VER", "C1-GEN", "C1-SETID", "C1-PROV", "C1-UNIT", "C1-NDM",
        "C1-THK", "C1-DTYPE", "C1-SHAPE", "C1-N", "C1-ID", "C1-FINITE", "C1-POS",
        "C1-VERTS", "C1-IFACE", "C1-REBAR", "C1-FILTER",
    }
    expected_c2 = {
        "C2-AEM-MINOR", "C2-AEM-PAIR", "C2-AEM-MODEL", "C2-AEM-RED",
        "C2-AEM-RES", "C2-AEM-FILTER",
        "C2-AEM-ID", "C2-AEM-NODETAG", "C2-AEM-UNIT", "C2-AEM-GEOM", "C2-AEM-SRC",
        "C2-AEM-ACTIVE", "C2-AEM-IFACE-DIAG", "C2-AEM-STATE", "C2-AEM-REBAR",
        "C2-AEM-CONTACTS", "C2-AEM-ENERGY", "C2-ELEM-ACTIVE", "C2-CONV",
    }
    covered_c1 = {code for _, _, code in C1_CASES.values()}
    covered_c2 = (
        {code for _, _, code in C2_CASES.values()}
        | {code for _, _, code in C2_V4_CASES.values()}
    )
    assert expected_c1 <= covered_c1, sorted(expected_c1 - covered_c1)
    assert expected_c2 <= covered_c2, sorted(expected_c2 - covered_c2)
