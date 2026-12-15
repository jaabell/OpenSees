"""Executable spec for the two Ladruno AEM (Applied Element Method) HDF5 contracts.

* ``validate_aem_model(path)`` checks Contract 1 (``<stem>.aem.h5``, written by
  apeGmsh / Python builders and read by the AEM engine).
* ``validate_aem_results(path)`` checks Contract 2 (``MODEL/AEM_*`` and
  ``RESULTS/ON_AEM_*`` inside a ``.ladruno``, FORMAT_VERSION 1,
  FORMAT_MINOR_VERSION >= 3) through the fork's format validator,
  ``Ladruno_scripts/ladruno_recorder_tests/ladruno_format.py``.

Both return a list of problems; empty means conformant. Every problem message starts
with the rule code it breaks (``C1-...`` / ``C2-AEM-...``). Pure h5py + numpy; no
OpenSees binary required.
"""
from __future__ import annotations

import sys
from pathlib import Path

import h5py
import numpy as np

REPO = Path(__file__).resolve().parents[1]
_FMT_DIR = REPO / "Ladruno_scripts" / "ladruno_recorder_tests"
if str(_FMT_DIR) not in sys.path:
    sys.path.insert(0, str(_FMT_DIR))

import ladruno_format as lf  # noqa: E402  (the fork's .ladruno executable spec)

FORMAT = "ladruno-aem-model"
FORMAT_VERSION = 1

DEFAULT_SET_ID = "7a4e2b91-3c5d-4e8f-9a1b-6c7d8e9f0a1b"
DEFAULT_MODEL_ID = DEFAULT_SET_ID
ROOT_REQUIRED_ATTRS = (
    "FORMAT",
    "FORMAT_VERSION",
    "GENERATOR",
    "SET_ID",
    "UNIT_LENGTH",
    "UNIT_FORCE",
    "UNIT_TIME",
    "NDM",
    "NUM_BLOCKS",
    "NUM_INTERFACES",
)
# MatrixMat2D parameter vector (canonical 14 floats; legacy 12-float rows accepted):
#   [E, G, ft, fc, eps_c0, eps_cu, tau0, mu, res_shear_factor, eps_sep,
#    min_stiff_factor, tension_softening_eps, Gf, w_sep]
NUM_MATRIX_MAT_PARAMS = 14
ACCEPTED_MATRIX_MAT_PARAM_COLS = (12, 14)
# RebarMat2D parameter vector: [Es, Gs, fy, fu, hardening, eps_u, shear_weight,
# softening_factor]
NUM_REBAR_MAT_PARAMS = 8
# Contact properties per block: [E, G, mu, rebound_n]
NUM_CONTACT_PROPS = 4
# Interface FLAGS bits: bit 0 = shearLocking, bit 1 = cutRebarOnSep
ALLOWED_IFACE_FLAGS_MASK = np.uint32(0x3)


def _a(obj, name: str):
    """Read an attribute in any accepted encoding (scalar or 1-element array; fixed or
    variable-length UTF-8 string)."""
    return lf._attr(obj, name)


def _create_ds(grp: h5py.Group, name: str, data: np.ndarray, compress: int = 1):
    arr = np.asarray(data)
    if compress and arr.ndim >= 1 and arr.shape[0] > 0:
        return grp.create_dataset(
            name,
            data=arr,
            chunks=(arr.shape[0],) + arr.shape[1:],
            compression="gzip",
            compression_opts=compress,
            shuffle=True,
        )
    return grp.create_dataset(name, data=arr)


def _write_attr_i32(obj, name: str, value) -> None:
    arr = np.atleast_1d(np.asarray(value, dtype="<i4"))
    obj.attrs[name] = arr


def _write_attr_f64(obj, name: str, value) -> None:
    arr = np.atleast_1d(np.asarray(value, dtype="<f8"))
    obj.attrs[name] = arr


def _write_attr_str(obj, name: str, value: str) -> None:
    raw = value.encode("utf-8")
    obj.attrs[name] = np.array([raw], dtype=f"S{max(1, len(raw))}")


# ---------------------------------------------------------------------------
# Contract 1 validator (<stem>.aem.h5)
# ---------------------------------------------------------------------------


def validate_aem_model(path: str) -> list[str]:
    """Validate an AEM Contract 1 model file (``<stem>.aem.h5``).

    Returns a list of ``C1-*`` violations; empty list means conformant.
    """
    problems: list[str] = []
    err = problems.append

    with h5py.File(path, "r") as f:
        root = {k: _a(f, k) for k in f.attrs}

        for k in ROOT_REQUIRED_ATTRS:
            if k not in root:
                err(f"C1-REQ: root attribute {k} missing")

        if root.get("FORMAT") not in (None, FORMAT):
            err(f"C1-FMT: FORMAT {root.get('FORMAT')!r} != {FORMAT!r}")

        if "FORMAT_VERSION" in root:
            if not lf.int_attr_ok(f, "FORMAT_VERSION", 4):
                err("C1-DTYPE: root attribute FORMAT_VERSION must be int32")
            elif int(root["FORMAT_VERSION"]) != FORMAT_VERSION:
                err(f"C1-VER: FORMAT_VERSION {root['FORMAT_VERSION']} != {FORMAT_VERSION}")

        if "GENERATOR" in root and (not isinstance(root["GENERATOR"], str) or not root["GENERATOR"]):
            err("C1-GEN: GENERATOR is empty")

        if "SET_ID" in root and (
            not isinstance(root["SET_ID"], str) or not lf.UUID4.match(root["SET_ID"])
        ):
            err(f"C1-SETID: SET_ID {root['SET_ID']!r} is not a canonical uuid4")

        for u in ("UNIT_LENGTH", "UNIT_FORCE", "UNIT_TIME"):
            if u in root and (not isinstance(root[u], str) or not root[u]):
                err(f"C1-UNIT: {u} is empty")
        if "UNIT_SYSTEM" in root and (not isinstance(root["UNIT_SYSTEM"], str) or not root["UNIT_SYSTEM"]):
            err("C1-UNIT: UNIT_SYSTEM is empty")

        if root.get("GENERATOR") == "apeGmsh":
            if "PROVENANCE" not in f or not isinstance(f["PROVENANCE"], h5py.Group):
                err("C1-PROV: PROVENANCE group required when GENERATOR == 'apeGmsh'")
            else:
                pg = f["PROVENANCE"]
                pa = {k: _a(pg, k) for k in pg.attrs}
                for pk in ("apegmsh_version", "apegmsh_commit", "session_id"):
                    if not isinstance(pa.get(pk), str) or not pa[pk]:
                        err(f"C1-PROV: PROVENANCE/{pk} missing or empty")

        for k, width in (("NDM", 4), ("NUM_BLOCKS", 8), ("NUM_INTERFACES", 8)):
            if k in root and not lf.int_attr_ok(f, k, width):
                err(f"C1-DTYPE: root attribute {k} must be int{8 * width}")

        if "NDM" not in root:
            return problems
        ndm = int(root["NDM"])
        if ndm not in (2, 3):
            err(f"C1-NDM: NDM {root['NDM']!r} must be 2 or 3")
            return problems

        thk = root.get("PLANE_STRAIN_THICKNESS")
        if ndm == 2:
            if thk is None or not np.isfinite(thk) or float(thk) <= 0.0:
                err("C1-THK: PLANE_STRAIN_THICKNESS must be finite and > 0 when NDM = 2")
        else:
            if thk is not None:
                err("C1-THK: PLANE_STRAIN_THICKNESS must be absent when NDM = 3")

        nb = int(root.get("NUM_BLOCKS", -1))
        ni = int(root.get("NUM_INTERFACES", -1))
        if "NUM_BLOCKS" in root and nb < 1:
            err(f"C1-N: NUM_BLOCKS {nb} must be >= 1")
        if "NUM_INTERFACES" in root and ni < 0:
            err(f"C1-N: NUM_INTERFACES {ni} must be >= 0")

        # ---- BLOCKS ----
        if "BLOCKS" not in f or not isinstance(f["BLOCKS"], h5py.Group):
            err("C1-REQ: group BLOCKS missing")
        else:
            _validate_c1_blocks(f["BLOCKS"], ndm, nb, err)

        # ---- INTERFACES ----
        if "INTERFACES" not in f or not isinstance(f["INTERFACES"], h5py.Group):
            err("C1-REQ: group INTERFACES missing")
        else:
            _validate_c1_interfaces(f["INTERFACES"], ndm, nb, ni, err)

    return problems


def _validate_c1_blocks(B: h5py.Group, ndm: int, nb: int, err) -> None:
    ndof = 3 if ndm == 2 else 6
    specs: dict[str, tuple[str, tuple[int, ...] | None]] = {
        "ID": ("<i4", (nb,)),
        "CENTROID": ("<f8", (nb, ndm)),
        "MASS": ("<f8", (nb,)),
        "INERTIA": ("<f8", (nb,) if ndm == 2 else (nb, 3)),
        "FIXED_DOFS": ("<u1", (nb, ndof)),
        "CONTACT_PROPS": ("<f8", (nb, NUM_CONTACT_PROPS)),
        "VERTEX_OFFSETS": ("<i8", (nb + 1,)),
        "VERTICES": ("<f8", None),
    }
    if ndm == 2:
        specs["THICKNESS"] = ("<f8", (nb,))

    for name in B:
        if isinstance(B[name], h5py.Dataset):
            lf.check_filters(B[name], f"BLOCKS/{name}", err, "C1-FILTER")

    arrays: dict[str, np.ndarray] = {}
    for name, (dt, want_shape) in specs.items():
        if name not in B:
            err(f"C1-REQ: BLOCKS/{name} missing")
            continue
        ds = B[name]
        if not isinstance(ds, h5py.Dataset):
            err(f"C1-SHAPE: BLOCKS/{name} is not a dataset")
            continue
        if ds.dtype != np.dtype(dt):
            err(f"C1-DTYPE: BLOCKS/{name} dtype {ds.dtype} != {np.dtype(dt)}")
        if name == "VERTICES":
            if ds.ndim != 2 or ds.shape[1] != ndm:
                err(f"C1-SHAPE: BLOCKS/VERTICES shape {ds.shape} != (nVerts, {ndm})")
        elif name == "VERTEX_OFFSETS":
            if ds.ndim != 1:
                err(f"C1-SHAPE: BLOCKS/VERTEX_OFFSETS shape {ds.shape} must be 1-D")
            elif nb >= 1 and ds.shape != (nb + 1,):
                err(f"C1-VERTS: BLOCKS/VERTEX_OFFSETS length {ds.shape[0]} != NUM_BLOCKS+1 ({nb + 1})")
        else:
            assert want_shape is not None
            if ds.ndim != len(want_shape) or ds.shape[1:] != want_shape[1:]:
                err(f"C1-SHAPE: BLOCKS/{name} shape {ds.shape} != {want_shape}")
            elif nb >= 1 and ds.shape[0] != nb:
                err(f"C1-N: BLOCKS/{name} has {ds.shape[0]} rows, NUM_BLOCKS is {nb}")
        arrays[name] = np.asarray(ds[...])

    ids = arrays.get("ID")
    if ids is not None and ids.ndim == 1:
        if ids.size >= 2 and np.any(np.diff(ids) <= 0):
            err("C1-ID: BLOCKS/ID not strictly increasing (repeated or unsorted id)")
        if ids.size >= 1 and (ids.min() < 0 or ids.max() > lf.MAX_INT32_ID):
            err("C1-ID: BLOCKS/ID outside [0, 2^31 - 1]")

    for name in ("CENTROID", "MASS", "INERTIA", "THICKNESS", "CONTACT_PROPS", "VERTICES"):
        v = arrays.get(name)
        if v is not None and v.dtype.kind == "f" and not np.all(np.isfinite(v)):
            err(f"C1-FINITE: BLOCKS/{name} has non-finite values")

    for name in ("MASS", "INERTIA", "THICKNESS"):
        v = arrays.get(name)
        if v is not None and v.size > 0 and np.any(v <= 0.0):
            err(f"C1-POS: BLOCKS/{name} must be > 0")

    cp = arrays.get("CONTACT_PROPS")
    if cp is not None and cp.ndim == 2 and cp.shape[1] == NUM_CONTACT_PROPS and cp.shape[0] > 0:
        if (
            np.any(cp[:, 0] <= 0.0)
            or np.any(cp[:, 1] < 0.0)
            or np.any(cp[:, 2] < 0.0)
            or np.any(cp[:, 3] < 1.0)
        ):
            err("C1-POS: BLOCKS/CONTACT_PROPS must satisfy E > 0, G >= 0, mu >= 0, rebound_n >= 1")

    fd = arrays.get("FIXED_DOFS")
    if fd is not None and fd.size > 0 and not np.all((fd == 0) | (fd == 1)):
        err("C1-POS: BLOCKS/FIXED_DOFS values must be in {0, 1}")

    voff = arrays.get("VERTEX_OFFSETS")
    verts = arrays.get("VERTICES")
    if voff is not None and voff.ndim == 1 and nb >= 1 and voff.shape[0] == nb + 1:
        diffs = np.diff(voff)
        n_verts = verts.shape[0] if (verts is not None and verts.ndim == 2) else None
        if (
            voff[0] != 0
            or np.any(diffs < 0)
            or np.any(diffs < 3)
            or (n_verts is not None and voff[-1] != n_verts)
        ):
            err(
                "C1-VERTS: BLOCKS/VERTEX_OFFSETS must start at 0, be non-decreasing with "
                f">= 3 vertices per block, and end at len(VERTICES)={n_verts}"
            )


def _validate_c1_interfaces(I: h5py.Group, ndm: int, nb: int, ni: int, err) -> None:
    specs: dict[str, tuple[str, tuple[int, ...]]] = {
        "BLOCK_PAIRS": ("<i4", (ni, 2)),
        "NUM_SPRINGS": ("<i4", (ni,)),
        "MAT_KIND": ("<i4", (ni,)),
        "MAT_PARAMS": ("<f8", (ni, NUM_MATRIX_MAT_PARAMS)),
        "FLAGS": ("<u4", (ni,)),
    }
    if ndm == 2:
        specs["FACE_SEGMENTS"] = ("<f8", (ni, 4))
    if "ID" in I:
        specs["ID"] = ("<i4", (ni,))

    for name in I:
        if isinstance(I[name], h5py.Dataset):
            lf.check_filters(I[name], f"INTERFACES/{name}", err, "C1-FILTER")

    arrays: dict[str, np.ndarray] = {}
    for name, (dt, want_shape) in specs.items():
        if name not in I:
            err(f"C1-REQ: INTERFACES/{name} missing")
            continue
        ds = I[name]
        if not isinstance(ds, h5py.Dataset):
            err(f"C1-SHAPE: INTERFACES/{name} is not a dataset")
            continue
        if ds.dtype != np.dtype(dt):
            err(f"C1-DTYPE: INTERFACES/{name} dtype {ds.dtype} != {np.dtype(dt)}")
        if name == "MAT_PARAMS":
            if ds.ndim != 2 or ds.shape[1] not in ACCEPTED_MATRIX_MAT_PARAM_COLS:
                err(
                    f"C1-SHAPE: INTERFACES/MAT_PARAMS shape {ds.shape} "
                    f"(expected cols in {ACCEPTED_MATRIX_MAT_PARAM_COLS})"
                )
            elif ni >= 0 and ds.shape[0] != ni:
                err(f"C1-N: INTERFACES/{name} has {ds.shape[0]} rows, NUM_INTERFACES is {ni}")
        elif ds.ndim != len(want_shape) or ds.shape[1:] != want_shape[1:]:
            err(f"C1-SHAPE: INTERFACES/{name} shape {ds.shape} != {want_shape}")
        elif ni >= 0 and ds.shape[0] != ni:
            err(f"C1-N: INTERFACES/{name} has {ds.shape[0]} rows, NUM_INTERFACES is {ni}")
        arrays[name] = np.asarray(ds[...])

    for name in ("FACE_SEGMENTS", "MAT_PARAMS"):
        v = arrays.get(name)
        if v is not None and v.dtype.kind == "f" and v.size > 0 and not np.all(np.isfinite(v)):
            err(f"C1-FINITE: INTERFACES/{name} has non-finite values")

    if ni > 0:
        iids = arrays.get("ID")
        if iids is not None and iids.ndim == 1:
            if iids.size >= 2 and np.any(np.diff(iids) <= 0):
                err("C1-IFACE: INTERFACES/ID not strictly increasing")
            if iids.size >= 1 and (iids.min() < 0 or iids.max() > lf.MAX_INT32_ID):
                err("C1-IFACE: INTERFACES/ID outside [0, 2^31 - 1]")

        bp = arrays.get("BLOCK_PAIRS")
        if bp is not None and bp.ndim == 2 and bp.shape[1] == 2 and nb >= 1:
            if np.any(bp < 0) or np.any(bp >= nb) or np.any(bp[:, 0] == bp[:, 1]):
                err(f"C1-IFACE: INTERFACES/BLOCK_PAIRS must satisfy 0 <= b < {nb} and bi != bj")

        ns = arrays.get("NUM_SPRINGS")
        if ns is not None and ns.size > 0 and np.any(ns < 1):
            err("C1-IFACE: INTERFACES/NUM_SPRINGS must be >= 1")

        mk = arrays.get("MAT_KIND")
        if mk is not None and mk.size > 0 and not np.all((mk == 0) | (mk == 1)):
            err("C1-IFACE: INTERFACES/MAT_KIND values must be in {0, 1}")

        mp = arrays.get("MAT_PARAMS")
        if mp is not None and mp.ndim == 2 and mp.shape[1] >= 2 and mp.shape[0] > 0:
            if np.any(mp[:, 0] <= 0.0) or np.any(mp[:, 1] < 0.0):
                err("C1-IFACE: INTERFACES/MAT_PARAMS must satisfy E (col 0) > 0 and G (col 1) >= 0")
            if mp.shape[1] == 14 and (np.any(mp[:, 12] < 0.0) or np.any(mp[:, 13] < 0.0)):
                err("C1-IFACE: INTERFACES/MAT_PARAMS must satisfy Gf (col 12) >= 0 and w_sep (col 13) >= 0")

        fl = arrays.get("FLAGS")
        if fl is not None and fl.size > 0 and np.any((fl & ~ALLOWED_IFACE_FLAGS_MASK) != 0):
            err("C1-IFACE: INTERFACES/FLAGS has bits outside 0..1 set")

    if "REBARS" in I:
        _validate_c1_rebars(I["REBARS"], ndm, ni, err)


def _validate_c1_rebars(R, ndm: int, ni: int, err) -> None:
    if not isinstance(R, h5py.Group):
        err("C1-REBAR: INTERFACES/REBARS must be a group")
        return

    for name in R:
        if isinstance(R[name], h5py.Dataset):
            lf.check_filters(R[name], f"INTERFACES/REBARS/{name}", err, "C1-FILTER")

    req = ("IFACE_IDX", "GEOM", "MAT_PARAMS")
    missing = [k for k in req if k not in R or not isinstance(R[k], h5py.Dataset)]
    if missing:
        err(f"C1-REBAR: INTERFACES/REBARS missing datasets {missing}")
        return

    ds_idx = R["IFACE_IDX"]
    ds_geom = R["GEOM"]
    ds_mat = R["MAT_PARAMS"]

    if ds_idx.dtype != np.dtype("<i4"):
        err(f"C1-DTYPE: INTERFACES/REBARS/IFACE_IDX dtype {ds_idx.dtype} != int32")
    if ds_geom.dtype != np.dtype("<f8"):
        err(f"C1-DTYPE: INTERFACES/REBARS/GEOM dtype {ds_geom.dtype} != float64")
    if ds_mat.dtype != np.dtype("<f8"):
        err(f"C1-DTYPE: INTERFACES/REBARS/MAT_PARAMS dtype {ds_mat.dtype} != float64")

    geom_cols = 5 if ndm == 2 else 7
    if ds_idx.ndim != 1:
        err(f"C1-SHAPE: INTERFACES/REBARS/IFACE_IDX must be 1-D, got {ds_idx.shape}")
        return
    nr = int(ds_idx.shape[0])
    if ds_geom.shape != (nr, geom_cols):
        err(f"C1-SHAPE: INTERFACES/REBARS/GEOM shape {ds_geom.shape} != ({nr}, {geom_cols})")
    if ds_mat.shape != (nr, NUM_REBAR_MAT_PARAMS):
        err(
            f"C1-SHAPE: INTERFACES/REBARS/MAT_PARAMS shape {ds_mat.shape} "
            f"!= ({nr}, {NUM_REBAR_MAT_PARAMS})"
        )

    if ds_geom.ndim == 2 and ds_geom.shape[0] != nr:
        err(f"C1-REBAR: INTERFACES/REBARS/GEOM rows {ds_geom.shape[0]} != nr={nr}")
    if ds_mat.ndim == 2 and ds_mat.shape[0] != nr:
        err(f"C1-REBAR: INTERFACES/REBARS/MAT_PARAMS rows {ds_mat.shape[0]} != nr={nr}")

    idx = np.asarray(ds_idx[...])
    geom = np.asarray(ds_geom[...])
    mat = np.asarray(ds_mat[...])

    if geom.dtype.kind == "f" and geom.size > 0 and not np.all(np.isfinite(geom)):
        err("C1-FINITE: INTERFACES/REBARS/GEOM has non-finite values")
    if mat.dtype.kind == "f" and mat.size > 0 and not np.all(np.isfinite(mat)):
        err("C1-FINITE: INTERFACES/REBARS/MAT_PARAMS has non-finite values")

    if nr > 0:
        if ni <= 0 or np.any(idx < 0) or np.any(idx >= ni):
            err(f"C1-REBAR: INTERFACES/REBARS/IFACE_IDX must be in [0, {ni})")

        if geom.ndim == 2 and geom.shape[1] == geom_cols:
            area_col = 2 if ndm == 2 else 3
            axis_slice = slice(3, 5) if ndm == 2 else slice(4, 7)
            if np.any(geom[:, area_col] <= 0.0):
                err("C1-REBAR: INTERFACES/REBARS/GEOM area must be > 0")
            axis_norm2 = np.sum(geom[:, axis_slice] ** 2, axis=1)
            if np.any(axis_norm2 <= 0.0):
                err("C1-REBAR: INTERFACES/REBARS/GEOM axis vector must be non-zero")

        if mat.ndim == 2 and mat.shape[1] >= 1 and np.any(mat[:, 0] <= 0.0):
            err("C1-REBAR: INTERFACES/REBARS/MAT_PARAMS Es (col 0) must be > 0")


# ---------------------------------------------------------------------------
# Contract 2 validator (.ladruno minor >= 3)
# ---------------------------------------------------------------------------


def validate_aem_results(path: str) -> list[str]:
    """Contract 2: full ``.ladruno`` validation (v1 invariants + AEM minor-3 rules),
    and at least one ``MODEL_STAGE`` must carry AEM groups."""
    problems = lf.validate(path)
    with lf.LadrunoReader(path) as r:
        if not r.aem_stages():
            problems.append("C2-AEM-PAIR: no MODEL_STAGE holds AEM groups")
    return problems


# ---------------------------------------------------------------------------
# Canonical writers for tests & downstream tooling
# ---------------------------------------------------------------------------


def _unit_square_local_verts() -> np.ndarray:
    return np.array(
        [[-0.5, -0.5], [0.5, -0.5], [0.5, 0.5], [-0.5, 0.5]],
        dtype="<f8",
    )


def _unit_cube_local_verts() -> np.ndarray:
    return np.array(
        [
            [-0.5, -0.5, -0.5],
            [0.5, -0.5, -0.5],
            [0.5, 0.5, -0.5],
            [-0.5, 0.5, -0.5],
            [-0.5, -0.5, 0.5],
            [0.5, -0.5, 0.5],
            [0.5, 0.5, 0.5],
            [-0.5, 0.5, 0.5],
        ],
        dtype="<f8",
    )


def write_valid_aem_model(
    path: str | Path,
    *,
    ndm: int = 2,
    include_rebars: bool = True,
    num_interfaces: int | None = None,
    compress: int = 1,
    set_id: str = DEFAULT_SET_ID,
    model_id: str | None = None,
    block_ids: list[int] | None = None,
    unit_system: str | None = "N_m_s",
    gf: float = 150.0,
    w_sep: float = 0.0,
) -> None:
    """Write a canonical, conformant Contract 1 ``<stem>.aem.h5`` file (reconciled int32 IDs)."""
    if model_id is not None:
        set_id = model_id
    if ndm not in (2, 3):
        raise ValueError(f"ndm must be 2 or 3, got {ndm}")

    nb = 2
    ni = 1 if num_interfaces is None else int(num_interfaces)
    ndof = 3 if ndm == 2 else 6

    if ndm == 2:
        centroids = np.array([[0.5, 0.5], [0.5, 1.5]], dtype="<f8")
        thickness = np.array([0.3, 0.3], dtype="<f8")
        mass = np.array([720.0, 720.0], dtype="<f8")
        inertia = np.array([120.0, 120.0], dtype="<f8")
        lv = _unit_square_local_verts()
        verts = np.vstack([lv + centroids[0], lv + centroids[1]]).astype("<f8")
        voff = np.array([0, 4, 8], dtype="<i8")
        fixed = np.array([[1, 1, 1], [0, 0, 0]], dtype="<u1")
    else:
        centroids = np.array([[0.5, 0.5, 0.5], [0.5, 1.5, 0.5]], dtype="<f8")
        thickness = None
        mass = np.array([2400.0, 2400.0], dtype="<f8")
        inertia = np.array([[400.0, 400.0, 400.0], [400.0, 400.0, 400.0]], dtype="<f8")
        lv = _unit_cube_local_verts()
        verts = np.vstack([lv + centroids[0], lv + centroids[1]]).astype("<f8")
        voff = np.array([0, 8, 16], dtype="<i8")
        fixed = np.array([[1, 1, 1, 1, 1, 1], [0, 0, 0, 0, 0, 0]], dtype="<u1")

    contact_props = np.array(
        [[25.0e9, 10.4e9, 0.7, 4.0], [25.0e9, 10.4e9, 0.7, 4.0]],
        dtype="<f8",
    )

    if ni > 0:
        block_pairs = np.tile(np.array([[0, 1]], dtype="<i4"), (ni, 1))
        face_segments = np.tile(np.array([[0.0, 1.0, 1.0, 1.0]], dtype="<f8"), (ni, 1))
        num_springs = np.full(ni, 10, dtype="<i4")
        mat_kind = np.full(ni, 1, dtype="<i4")
        mat_row = np.array(
            [
                25.0e9, 10.4e9, 2.5e6, 30.0e6, 0.002, 0.006, 3.0e6, 0.7,
                0.25, 0.10, 1.0e-4, 0.002, float(gf), float(w_sep),
            ],
            dtype="<f8",
        )
        mat_params = np.tile(mat_row, (ni, 1))
        flags = np.full(ni, 2, dtype="<u4")  # bit 1 = cutRebarOnSep
    else:
        block_pairs = np.zeros((0, 2), dtype="<i4")
        face_segments = np.zeros((0, 4), dtype="<f8")
        num_springs = np.zeros((0,), dtype="<i4")
        mat_kind = np.zeros((0,), dtype="<i4")
        mat_params = np.zeros((0, NUM_MATRIX_MAT_PARAMS), dtype="<f8")
        flags = np.zeros((0,), dtype="<u4")

    b_ids_arr = (
        np.asarray(block_ids, dtype="<i4")
        if block_ids is not None
        else np.arange(nb, dtype="<i4")
    )

    with h5py.File(path, "w", track_order=True) as f:
        f.attrs["FORMAT"] = FORMAT
        f.attrs["FORMAT_VERSION"] = np.int32(FORMAT_VERSION)
        f.attrs["GENERATOR"] = "apeGmsh"
        f.attrs["SET_ID"] = set_id
        f.attrs["UNIT_LENGTH"] = "m"
        f.attrs["UNIT_FORCE"] = "N"
        f.attrs["UNIT_TIME"] = "s"
        if unit_system:
            f.attrs["UNIT_SYSTEM"] = unit_system
        f.attrs["NDM"] = np.int32(ndm)
        f.attrs["NUM_BLOCKS"] = np.int64(nb)
        f.attrs["NUM_INTERFACES"] = np.int64(ni)
        if ndm == 2:
            f.attrs["PLANE_STRAIN_THICKNESS"] = np.float64(0.3)

        prov = f.create_group("PROVENANCE")
        prov.attrs["apegmsh_version"] = "0.1.0-test"
        prov.attrs["apegmsh_commit"] = "0" * 40
        prov.attrs["session_id"] = DEFAULT_SET_ID

        B = f.create_group("BLOCKS")
        _create_ds(B, "ID", b_ids_arr, compress=compress)
        _create_ds(B, "CENTROID", centroids, compress=compress)
        _create_ds(B, "MASS", mass, compress=compress)
        _create_ds(B, "INERTIA", inertia, compress=compress)
        if thickness is not None:
            _create_ds(B, "THICKNESS", thickness, compress=compress)
        _create_ds(B, "FIXED_DOFS", fixed, compress=compress)
        _create_ds(B, "CONTACT_PROPS", contact_props, compress=compress)
        _create_ds(B, "VERTEX_OFFSETS", voff, compress=compress)
        _create_ds(B, "VERTICES", verts, compress=compress)

        I = f.create_group("INTERFACES")
        _create_ds(I, "BLOCK_PAIRS", block_pairs, compress=compress)
        if ndm == 2:
            _create_ds(I, "FACE_SEGMENTS", face_segments, compress=compress)
        _create_ds(I, "NUM_SPRINGS", num_springs, compress=compress)
        _create_ds(I, "MAT_KIND", mat_kind, compress=compress)
        _create_ds(I, "MAT_PARAMS", mat_params, compress=compress)
        _create_ds(I, "FLAGS", flags, compress=compress)

        if include_rebars and ni > 0:
            R = I.create_group("REBARS")
            _create_ds(R, "IFACE_IDX", np.array([0, 0], dtype="<i4"), compress=compress)
            if ndm == 2:
                rgeom = np.array(
                    [
                        [0.1, 1.0, 3.14159265e-4, 0.0, 1.0],
                        [0.9, 1.0, 3.14159265e-4, 0.0, 1.0],
                    ],
                    dtype="<f8",
                )
            else:
                rgeom = np.array(
                    [
                        [0.1, 1.0, 0.5, 3.14159265e-4, 0.0, 1.0, 0.0],
                        [0.9, 1.0, 0.5, 3.14159265e-4, 0.0, 1.0, 0.0],
                    ],
                    dtype="<f8",
                )
            rmat_row = np.array(
                [200.0e9, 77.0e9, 420.0e6, 550.0e6, 0.01, 0.12, 0.2, 0.1],
                dtype="<f8",
            )
            rmat = np.tile(rmat_row, (2, 1))
            _create_ds(R, "GEOM", rgeom, compress=compress)
            _create_ds(R, "MAT_PARAMS", rmat, compress=compress)


def write_valid_aem_results(
    path: str | Path,
    *,
    ndm: int = 2,
    include_interfaces: bool = True,
    minor: int = lf.FORMAT_MINOR_VERSION_AEM,
    n_steps: int = 3,
    compress: int = 1,
) -> None:
    """Write a canonical, conformant Contract 2 ``.ladruno`` file (v1, minor 3)."""
    if ndm not in (2, 3):
        raise ValueError(f"ndm must be 2 or 3, got {ndm}")

    nb = 2
    ni = 1
    ndof = 3 if ndm == 2 else 6
    T = int(n_steps)

    if ndm == 2:
        centroids = np.array([[0.5, 0.5], [0.5, 1.5]], dtype="<f8")
        mass = np.array([720.0, 720.0], dtype="<f8")
        inertia = np.array([120.0, 120.0], dtype="<f8")
        thickness = np.array([0.3, 0.3], dtype="<f8")
        lv = _unit_square_local_verts()
        local_verts = np.vstack([lv, lv]).astype("<f8")
        voff = np.array([0, 4, 8], dtype="<i8")
        disp_comps = "ux,uy,rz"
        vel_comps = "vx,vy,wz"
    else:
        centroids = np.array([[0.5, 0.5, 0.5], [0.5, 1.5, 0.5]], dtype="<f8")
        mass = np.array([2400.0, 2400.0], dtype="<f8")
        inertia = np.array([[400.0, 400.0, 400.0], [400.0, 400.0, 400.0]], dtype="<f8")
        thickness = None
        lv = _unit_cube_local_verts()
        local_verts = np.vstack([lv, lv]).astype("<f8")
        voff = np.array([0, 8, 16], dtype="<i8")
        disp_comps = "ux,uy,uz,rx,ry,rz"
        vel_comps = "vx,vy,vz,wx,wy,wz"

    steps = np.arange(T, dtype="<i4") * 10
    times = np.arange(T, dtype="<f8") * 1.0e-3
    disp = np.zeros((T, nb, ndof), dtype="<f8")
    vel = np.zeros((T, nb, ndof), dtype="<f8")
    for t in range(T):
        disp[t, 1, 1] = -0.5 * 9.81 * times[t] ** 2
        vel[t, 1, 1] = -9.81 * times[t]
    energy = np.zeros((T, 4), dtype="<f8")
    active_contacts = np.zeros((T,), dtype="<i4")

    with h5py.File(path, "w", track_order=True) as f:
        info = f.create_group("INFO")
        _write_attr_str(info, "GENERATOR", lf.GENERATOR)
        _write_attr_i32(info, "FORMAT_VERSION", lf.FORMAT_VERSION)
        _write_attr_i32(info, "FORMAT_MINOR_VERSION", minor)
        _write_attr_str(info, "SOLVER_NAME", "OpenSees")
        _write_attr_i32(info, "SOLVER_VERSION", [3, 5, 1])
        _write_attr_i32(info, "SPATIAL_DIM", ndm)
        _write_attr_str(info, "STORED_PRECISION", "f64")
        _write_attr_i32(info, "PARTITION_ID", 0)
        _write_attr_i32(info, "PARTITIONED", 0)
        _write_attr_i32(info, "NUM_PARTITIONS", 1)
        info.create_group("PROVENANCE")

        st = f.create_group("MODEL_STAGE[1]")
        _write_attr_i32(st, "STEP", 0)
        _write_attr_f64(st, "TIME", 0.0)
        _write_attr_str(st, "KIND", "transient")
        _write_attr_i32(st, "EMPTY_PARTITION", 1)

        model = st.create_group("MODEL")
        nodes = model.create_group("NODES")
        nodes.create_dataset("ID", data=np.zeros((0, 1), dtype="<i4"))
        nodes.create_dataset("COORDINATES", data=np.zeros((0, ndm), dtype="<f8"))
        model.create_group("ELEMENTS")

        mb = model.create_group("AEM_BLOCKS")
        _create_ds(mb, "ID", np.arange(nb, dtype="<i8"), compress=compress)
        _create_ds(mb, "CENTROID0", centroids, compress=compress)
        _create_ds(mb, "MASS", mass, compress=compress)
        _create_ds(mb, "INERTIA", inertia, compress=compress)
        if thickness is not None:
            _create_ds(mb, "THICKNESS", thickness, compress=compress)
        _create_ds(mb, "VERTEX_OFFSETS", voff, compress=compress)
        _create_ds(mb, "LOCAL_VERTICES", local_verts, compress=compress)

        res = st.create_group("RESULTS")
        for g in lf.EMPTY_RESULT_GROUPS:
            res.create_group(g)

        rb = res.create_group("ON_AEM_BLOCKS")
        _write_attr_str(rb, "PARTITION_REDUCTION", "NONE")
        _create_ds(rb, "STEP", steps, compress=compress)
        _create_ds(rb, "TIME", times, compress=compress)
        ds_d = _create_ds(rb, "DISPLACEMENT", disp, compress=compress)
        _write_attr_str(ds_d, "COMPONENTS", disp_comps)
        ds_v = _create_ds(rb, "VELOCITY", vel, compress=compress)
        _write_attr_str(ds_v, "COMPONENTS", vel_comps)
        _create_ds(rb, "ENERGY", energy, compress=compress)
        _create_ds(rb, "ACTIVE_CONTACTS", active_contacts, compress=compress)

        if include_interfaces:
            mi = model.create_group("AEM_INTERFACES")
            _create_ds(mi, "ID", np.arange(ni, dtype="<i8"), compress=compress)
            _create_ds(mi, "BLOCK_PAIRS", np.array([[0, 1]], dtype="<i8"), compress=compress)
            if ndm == 2:
                _create_ds(
                    mi, "FACE_SEGMENTS", np.array([[0.0, 1.0, 1.0, 1.0]], dtype="<f8"),
                    compress=compress
                )
            _create_ds(mi, "NUM_SPRINGS", np.array([10], dtype="<i4"), compress=compress)

            ri = res.create_group("ON_AEM_INTERFACES")
            _write_attr_str(ri, "PARTITION_REDUCTION", "NONE")
            _create_ds(ri, "STEP", steps, compress=compress)
            _create_ds(ri, "TIME", times, compress=compress)
            damage = np.linspace(0.0, 1.0, T, dtype="<f8").reshape(T, ni)
            separated = np.zeros((T, ni), dtype="<u1")
            separated[-1, 0] = 1
            _create_ds(ri, "DAMAGE", damage, compress=compress)
            _create_ds(ri, "SEPARATED", separated, compress=compress)


def write_valid_aem_results_v4(
    path: str | Path,
    *,
    ndm: int = 2,
    kind: str = "transient",
    include_fe: bool = True,
    include_interfaces: bool = True,
    include_rebars: bool = True,
    include_contacts: bool = True,
    include_conversions: bool = False,
    geometry_source: str = "contract1",
    source_set_id: str | None = DEFAULT_SET_ID,
    n_steps: int = 3,
    compress: int = 1,
) -> None:
    """Write a canonical, conformant Contract 2 minor-4 ``.ladruno`` file (Domain-native Mode A / mixed)."""
    if ndm not in (2, 3):
        raise ValueError(f"ndm must be 2 or 3, got {ndm}")

    nb = 2
    ni = 1
    nr = 2
    ndof = 3 if ndm == 2 else 6
    T = int(n_steps)
    # Domain node tags for blocks: 101, 102 (shared int32 space with MODEL/NODES/ID)
    block_tags = np.array([101, 102], dtype="<i4")
    iface_tags = np.array([501], dtype="<i4")

    if ndm == 2:
        centroids = np.array([[0.5, 0.5], [0.5, 1.5]], dtype="<f8")
        mass = np.array([720.0, 720.0], dtype="<f8")
        inertia = np.array([120.0, 120.0], dtype="<f8")
        thickness = np.array([0.3, 0.3], dtype="<f8")
        lv = _unit_square_local_verts()
        local_verts = np.vstack([lv, lv]).astype("<f8")
        voff = np.array([0, 4, 8], dtype="<i8")
        disp_comps = "ux,uy,rz"
        vel_comps = "vx,vy,wz"
        force_comps = "N,V,M"
        con_comps = "Fx,Fy"
        fe_nodes = np.array([[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]], dtype="<f8")
    else:
        centroids = np.array([[0.5, 0.5, 0.5], [0.5, 1.5, 0.5]], dtype="<f8")
        mass = np.array([2400.0, 2400.0], dtype="<f8")
        inertia = np.array([[400.0, 400.0, 400.0], [400.0, 400.0, 400.0]], dtype="<f8")
        thickness = None
        lv = _unit_cube_local_verts()
        local_verts = np.vstack([lv, lv]).astype("<f8")
        voff = np.array([0, 8, 16], dtype="<i8")
        disp_comps = "ux,uy,uz,rx,ry,rz"
        vel_comps = "vx,vy,vz,wx,wy,wz"
        force_comps = "N,V1,V2,T,M1,M2"
        con_comps = "Fx,Fy,Fz"
        fe_nodes = np.array(
            [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]],
            dtype="<f8",
        )

    steps = np.arange(T, dtype="<i4") * 10
    times = np.arange(T, dtype="<f8") * 1.0e-3
    disp = np.zeros((T, nb, ndof), dtype="<f8")
    vel = np.zeros((T, nb, ndof), dtype="<f8")
    for t in range(T):
        disp[t, 1, 1] = -0.5 * 9.81 * times[t] ** 2
        vel[t, 1, 1] = -9.81 * times[t]
    active_blk = np.ones((T, nb), dtype="<u1")
    active_contacts = np.zeros((T,), dtype="<i4")
    if include_contacts and T >= 2:
        active_contacts[-1] = 1

    with h5py.File(path, "w", track_order=True) as f:
        info = f.create_group("INFO")
        _write_attr_str(info, "GENERATOR", lf.GENERATOR)
        _write_attr_i32(info, "FORMAT_VERSION", lf.FORMAT_VERSION)
        _write_attr_i32(info, "FORMAT_MINOR_VERSION", lf.FORMAT_MINOR_VERSION_AEM_V4)
        _write_attr_str(info, "SOLVER_NAME", "OpenSees")
        _write_attr_i32(info, "SOLVER_VERSION", [3, 5, 1])
        _write_attr_i32(info, "SPATIAL_DIM", ndm)
        _write_attr_str(info, "STORED_PRECISION", "f64")
        _write_attr_i32(info, "PARTITION_ID", 0)
        _write_attr_i32(info, "PARTITIONED", 0)
        _write_attr_i32(info, "NUM_PARTITIONS", 1)
        info.create_group("PROVENANCE")

        st = f.create_group("MODEL_STAGE[1]")
        _write_attr_i32(st, "STEP", 0)
        _write_attr_f64(st, "TIME", 0.0)
        _write_attr_str(st, "KIND", kind)

        model = st.create_group("MODEL")
        nodes = model.create_group("NODES")
        if include_fe:
            all_nids = np.array([1, 2, 3, 4, 101, 102], dtype="<i4").reshape(-1, 1)
            all_crds = np.vstack([fe_nodes, centroids])
        else:
            all_nids = block_tags.reshape(-1, 1)
            all_crds = centroids
        nodes.create_dataset("ID", data=all_nids)
        nodes.create_dataset("COORDINATES", data=all_crds)

        elems = model.create_group("ELEMENTS")
        if include_fe:
            eg = elems.create_group("26-FourNodeQuad[0]")
            eg.create_dataset("CONNECTIVITY", data=np.array([[10, 1, 2, 3, 4]], dtype="<i4"))
            _write_attr_str(eg, "TOPOLOGY", "quad")
            _write_attr_str(eg, "FAMILY", "lagrange")
            _write_attr_i32(eg, "ORDER", [1, 1])
            _write_attr_str(eg, "PARAM_DOMAIN", "[-1,1]")
            _write_attr_i32(eg, "RATIONAL", 0)
            _write_attr_i32(eg, "NUM_CTRL", 4)
            _write_attr_i32(eg, "NUM_GP", 1)
            _write_attr_i32(eg, "NDIR", 2)
            qg = eg.create_group("QUADRATURE")
            qg.create_dataset("GP_PARAM", data=np.array([[0.0, 0.0]], dtype="<f8"))
            qg.create_dataset("GP_WEIGHT", data=np.array([4.0], dtype="<f8"))

        mb = model.create_group("AEM_BLOCKS")
        _write_attr_str(mb, "UNIT_LENGTH", "m")
        _write_attr_str(mb, "UNIT_FORCE", "N")
        _write_attr_str(mb, "UNIT_TIME", "s")
        _write_attr_str(mb, "UNIT_SYSTEM", "N_m_s")
        _write_attr_str(mb, "GEOMETRY_SOURCE", geometry_source)
        if source_set_id:
            _write_attr_str(mb, "SOURCE_SET_ID", source_set_id)
        _create_ds(mb, "ID", block_tags, compress=compress)
        _create_ds(mb, "CENTROID0", centroids, compress=compress)
        _create_ds(mb, "MASS", mass, compress=compress)
        _create_ds(mb, "INERTIA", inertia, compress=compress)
        if thickness is not None:
            _create_ds(mb, "THICKNESS", thickness, compress=compress)
        _create_ds(mb, "VERTEX_OFFSETS", voff, compress=compress)
        _create_ds(mb, "LOCAL_VERTICES", local_verts, compress=compress)

        res = st.create_group("RESULTS")
        for g in lf.EMPTY_RESULT_GROUPS:
            res.create_group(g)

        if include_fe:
            ea = res["ON_ELEMENTS"].create_group("ACTIVE")
            _write_attr_str(ea, "PARTITION_REDUCTION", "NONE")
            ea.create_dataset("ID", data=np.array([10], dtype="<i4"))
            ea.create_dataset("STEP", data=steps)
            ea.create_dataset("TIME", data=times)
            fe_act = np.ones((T, 1), dtype="<u1")
            if include_conversions and T >= 2:
                fe_act[-1, 0] = 0
            ea.create_dataset(
                "DATA",
                data=fe_act,
                chunks=(1, 1),
                compression="gzip",
                compression_opts=max(1, compress),
                shuffle=True,
            )

        rb = res.create_group("ON_AEM_BLOCKS")
        _write_attr_str(rb, "PARTITION_REDUCTION", "NONE")
        _create_ds(rb, "STEP", steps, compress=compress)
        _create_ds(rb, "TIME", times, compress=compress)
        ds_d = _create_ds(rb, "DISPLACEMENT", disp, compress=compress)
        _write_attr_str(ds_d, "COMPONENTS", disp_comps)
        ds_v = _create_ds(rb, "VELOCITY", vel, compress=compress)
        _write_attr_str(ds_v, "COMPONENTS", vel_comps)
        _create_ds(rb, "ACTIVE_CONTACTS", active_contacts, compress=compress)
        rb.create_dataset(
            "ACTIVE",
            data=active_blk,
            chunks=(1, nb),
            compression="gzip",
            compression_opts=max(1, compress),
            shuffle=True,
        )

        if include_interfaces:
            mi = model.create_group("AEM_INTERFACES")
            _create_ds(mi, "ID", iface_tags, compress=compress)
            _create_ds(mi, "BLOCK_PAIRS", np.array([[0, 1]], dtype="<i4"), compress=compress)
            if ndm == 2:
                _create_ds(
                    mi, "FACE_SEGMENTS", np.array([[0.0, 1.0, 1.0, 1.0]], dtype="<f8"),
                    compress=compress,
                )
            else:
                _create_ds(
                    mi, "FACE_QUADS",
                    np.array([[0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0]], dtype="<f8"),
                    compress=compress,
                )
            _create_ds(mi, "NUM_SPRINGS", np.array([10], dtype="<i4"), compress=compress)

            ri = res.create_group("ON_AEM_INTERFACES")
            _write_attr_str(ri, "PARTITION_REDUCTION", "NONE")
            _create_ds(ri, "STEP", steps, compress=compress)
            _create_ds(ri, "TIME", times, compress=compress)
            damage = np.linspace(0.0, 1.0, T, dtype="<f8").reshape(T, ni)
            separated = np.zeros((T, ni), dtype="<u1")
            separated[-1, 0] = 1
            crack_w = np.linspace(0.0, 2.0e-3, T, dtype="<f8").reshape(T, ni)
            nf = 3 if ndm == 2 else 6
            forces = np.zeros((T, ni, nf), dtype="<f8")
            state_code = np.zeros((T, ni), dtype="<u1")
            if T >= 2:
                state_code[1, 0] = 1
            state_code[-1, 0] = 4
            _create_ds(ri, "DAMAGE", damage, compress=compress)
            _create_ds(ri, "SEPARATED", separated, compress=compress)
            _create_ds(ri, "CRACK_WIDTH", crack_w, compress=compress)
            ds_f = _create_ds(ri, "FORCE", forces, compress=compress)
            _write_attr_str(ds_f, "COMPONENTS", force_comps)
            _create_ds(ri, "STATE_CODE", state_code, compress=compress)

            if include_rebars:
                mr = model.create_group("AEM_REBARS")
                _create_ds(mr, "ID", np.arange(nr, dtype="<i4"), compress=compress)
                _create_ds(mr, "IFACE_INDEX", np.zeros((nr,), dtype="<i4"), compress=compress)
                anc = (
                    np.array([[0.1, 1.0], [0.9, 1.0]], dtype="<f8")
                    if ndm == 2
                    else np.array([[0.1, 1.0, 0.5], [0.9, 1.0, 0.5]], dtype="<f8")
                )
                ax = (
                    np.array([[0.0, 1.0], [0.0, 1.0]], dtype="<f8")
                    if ndm == 2
                    else np.array([[0.0, 1.0, 0.0], [0.0, 1.0, 0.0]], dtype="<f8")
                )
                _create_ds(mr, "ANCHOR0", anc, compress=compress)
                _create_ds(mr, "AXIS0", ax, compress=compress)
                _create_ds(mr, "AREA", np.full((nr,), 3.14159265e-4, dtype="<f8"), compress=compress)

                rr = res.create_group("ON_AEM_REBARS")
                _write_attr_str(rr, "PARTITION_REDUCTION", "NONE")
                _create_ds(rr, "STEP", steps, compress=compress)
                _create_ds(rr, "TIME", times, compress=compress)
                _create_ds(rr, "STRAIN", np.zeros((T, nr), dtype="<f8"), compress=compress)
                _create_ds(rr, "STRESS", np.zeros((T, nr), dtype="<f8"), compress=compress)
                _create_ds(rr, "STATE_CODE", np.zeros((T, nr), dtype="<u1"), compress=compress)

        if include_contacts:
            rc = res.create_group("ON_AEM_CONTACTS")
            _write_attr_str(rc, "PARTITION_REDUCTION", "NONE")
            _create_ds(rc, "STEP", steps, compress=compress)
            _create_ds(rc, "TIME", times, compress=compress)
            offs = np.concatenate([[0], np.cumsum(active_contacts, dtype="<i8")])
            C = int(offs[-1])
            _create_ds(rc, "OFFSETS", offs, compress=compress)
            pts = np.zeros((C, ndm), dtype="<f8")
            frc = np.zeros((C, ndm), dtype="<f8")
            pids = np.array([[101, -1]], dtype="<i4") if C == 1 else np.zeros((C, 2), dtype="<i4")
            _create_ds(rc, "POINTS", pts, compress=compress)
            ds_cf = _create_ds(rc, "FORCE", frc, compress=compress)
            _write_attr_str(ds_cf, "COMPONENTS", con_comps)
            _create_ds(rc, "PAIR_IDS", pids, compress=compress)

        if kind == "transient":
            eb = res["ON_DOMAIN"].create_group("energyBalance")
            _write_attr_str(eb, "DISPLAY_NAME", "Energy Balance")
            comps = "KE,IE,DW,ULW,RES,ERR,contact_work,removed_energy,initial_ke"
            if include_conversions:
                comps += ",conversion_loss"
            _write_attr_str(eb, "COMPONENTS", comps)
            _write_attr_str(eb, "DIMENSION", "F*L")
            _write_attr_str(eb, "PARTITION_REDUCTION", "NONE")
            eb.create_dataset("ID", data=np.array([[0]], dtype="<i4"))
            _create_ds(eb, "STEP", steps, compress=compress)
            _create_ds(eb, "TIME", times, compress=compress)
            ncomp = len(comps.split(","))
            _create_ds(eb, "DATA", np.zeros((T, 1, ncomp), dtype="<f8"), compress=compress)

        if include_conversions and include_fe and include_interfaces:
            cg = res["ON_DOMAIN"].create_group("CONVERSIONS")
            _write_attr_str(cg, "PARTITION_REDUCTION", "NONE")
            _create_ds(cg, "EVENT_STEP", np.array([int(steps[-1])], dtype="<i4"), compress=compress)
            _create_ds(cg, "EVENT_TIME", np.array([float(times[-1])], dtype="<f8"), compress=compress)
            _create_ds(cg, "DIRECTION", np.array([0], dtype="<u1"), compress=compress)
            _create_ds(cg, "FE_OFFSETS", np.array([0, 1], dtype="<i8"), compress=compress)
            _create_ds(cg, "FE_ELEMENT_IDS", np.array([10], dtype="<i4"), compress=compress)
            _create_ds(cg, "BLOCK_OFFSETS", np.array([0, 2], dtype="<i8"), compress=compress)
            _create_ds(cg, "BLOCK_IDS", block_tags, compress=compress)
            _create_ds(cg, "IFACE_OFFSETS", np.array([0, 1], dtype="<i8"), compress=compress)
            _create_ds(cg, "IFACE_IDS", iface_tags, compress=compress)
            _create_ds(cg, "ENERGY_DELTA", np.array([0.0], dtype="<f8"), compress=compress)
