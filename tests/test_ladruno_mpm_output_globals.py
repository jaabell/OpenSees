"""WP-309: the particle stage's RESULTS/ON_DOMAIN global series (FORMAT_MINOR_VERSION 5) and
the units warning of `mpm output` (Ladruno_implementation/309_mpm_output_gaps.md).

The gates were registered before code (note §3) and are not widened:

* G1 round trip: every series row k is bit-equal to the engine query at output k
  (`mpm info summary`, `mpm condForce`, `mpm debug contact`), on a mode-F contact deck and a
  mode-A gridvel deck; series STEP / TIME equal ON_PARTICLES's;
* G2 old-file read: the minor-2 fixtures still validate; a minor-5 file reads through the
  unchanged particle reader paths (committed_outputs, particle_output);
* G3 bit-identical: the same deck with and without `mpm output`, state byte-equal every step;
* G4 mutants: a one-ulp value mutant per series fails G1's check; a removed series fails G1's
  check or the validator; every C2-GLOB rule refuses its malformed copy, by code;
* G5 units: no `mpm units` warns once per stage; `mpm units ... -system` writes UNIT_SYSTEM.
"""
from __future__ import annotations

import os
import shutil
import sys
from pathlib import Path

import numpy as np
import pytest

h5py = pytest.importorskip("h5py")

sys.path.insert(0, os.path.dirname(__file__))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "Ladruno_scripts" / "ladruno_recorder_tests"))
import ladruno_format as lf  # noqa: E402
import mpm_contracts as mc  # noqa: E402

pytestmark = pytest.mark.zone_a

REPO = Path(__file__).resolve().parents[1]
FIXTURES = REPO / "tests" / "data" / "mpm"
STAGE = "MODEL_STAGE[0]"
ALWAYS = ("kineticEnergy", "momentum", "maxSpeed")
CONTACT = ("contactCounts", "contactImpulse", "contactWork")
UNITS_WARNING = "no units declared"


def _ops():
    try:
        from _testbed import ops
    except Exception as exc:  # pragma: no cover - environment
        pytest.skip(f"opensees module not importable: {exc}")
    if not hasattr(ops, "mpm"):
        pytest.skip("this opensees build has no `mpm` command")
    return ops


def _l(x):
    return [float(v) for v in x] if isinstance(x, (list, tuple)) else [float(x)]


# --------------------------------------------------------------------------- #
#  The two decks                                                               #
# --------------------------------------------------------------------------- #
def _contact_deck(ops, units=True):
    """Mode F: two 2D blocks moving toward each other with a contact row (the contact engine
    tests' `blocks()`), so the tallies count approaches within the run."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.nDMaterial("ElasticIsotropic", 1, 2.0e7, 0.3)
    ops.mpm("grid", 309, "-origin", 0.0, 0.0, "-h", 0.125, "-cells", 32, 16, "-basis", "linear")
    if units:
        ops.mpm("units", "m", "kN", "s", "-system", "kN_m_s")
    ops.mpm("body", 1, "box", 0.5, 0.5, 1.5, 1.5, "-ppc", 2, "-mat", 1, "-rho", 2000.0)
    ops.mpm("body", 2, "box", 1.5625, 0.625, 2.5625, 1.625, "-ppc", 2, "-mat", 1, "-rho", 2000.0)
    ops.mpm("velocity", 1, "uniform", 3.0, 0.4)
    ops.mpm("velocity", 2, "uniform", -2.0, -0.3)
    ops.mpm("contact", 1, 2, "-mu", 0.3)


def _gridvel_deck(ops, units=True):
    """Mode A quasi-static: an elastic block on a fixed base pushed by a tracked footing gridvel
    (WP-244's footing deck), so condForce grows from 0."""
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.nDMaterial("ElasticIsotropic", 1, 1.0e5, 0.3)
    h = 0.25
    ops.mpm("grid", 309, "-origin", 0.0, -2.0, "-h", h, "-cells", 8, 12, "-basis", "gimp")
    if units:
        ops.mpm("units", "m", "kN", "s", "-system", "kN_m_s")
    ops.mpm("mode", "quasiStatic")
    ops.mpm("body", 1, "box", 0.0, -2.0, 2.0, 0.0, "-ppc", 2, "-mat", 1, "-rho", 2.0)
    ops.mpm("fix", "xmin", "x")
    ops.mpm("fix", "xmax", "x")
    ops.mpm("fix", "ymin", "xy")
    ops.mpm("gridvel", "footing", "box", -h, -h, 0.5, 1.0e9, "v", 0.0, -h / 10.0,
            "start", 0.0, "track", "y")
    ops.constraints("Transformation")
    ops.numberer("RCM")
    ops.system("UmfPack")
    ops.test("NormDispIncr", 1e-12, 25)
    ops.algorithm("Newton")
    ops.integrator("LoadControl", 1.0)
    ops.analysis("Static")


DECKS = {
    "contact": (_contact_deck, 120, 2.0e-4),
    "gridvel": (_gridvel_deck, 8, 1.0),
}


def _queries(ops, deck):
    """The engine's answers the series must equal, as the series lay them out."""
    sm = _l(ops.mpm("info", "summary"))
    nd = 2
    q = {"kineticEnergy": [sm[nd + 2]], "momentum": sm[1:1 + nd], "maxSpeed": [sm[nd + 1]]}
    if deck == "gridvel":
        q["gridvelForce"] = _l(ops.mpm("condForce", "footing"))
    if deck == "contact":
        t = _l(ops.mpm("debug", "contact"))
        q["contactCounts"] = [t[i] for i in (0, 1, 2, 3, 4, 5, 6, 10, 14, 15)]
        q["contactImpulse"] = [t[i] for i in (7, 8, 11, 12)]
        q["contactWork"] = [t[i] for i in (9, 13)]
    return q


def _state(ops):
    return {f: _l(ops.mpm("particleData", f)) for f in ("id", "x", "v", "sig")} | {
        "summary": _l(ops.mpm("info", "summary"))}


def _run(deck, out=None, units=True):
    """Run a deck one step per `mpm analyze`, -every 1. Returns the queries per output and
    the state per step."""
    ops = _ops()
    build, steps, dt = DECKS[deck]
    build(ops, units=units)
    if out is not None:
        ops.mpm("output", str(out), "-every", 1, "-fields", "POSITION", "VELOCITY")
    queries = [_queries(ops, deck)]          # output 0: the state before the first step
    states = []
    for _ in range(steps):
        assert int(ops.mpm("analyze", 1, dt)) == 0
        queries.append(_queries(ops, deck))
        states.append(_state(ops))
    if out is not None:
        ops.mpm("output", "-close")
    return queries, states


@pytest.fixture(scope="module")
def runs(tmp_path_factory):
    d = tmp_path_factory.mktemp("wp309")
    out = {}
    for deck in DECKS:
        path = d / f"{deck}.ladruno"
        q, s = _run(deck, path)
        out[deck] = (path, q, s)
    return out


def _series_check(path, queries):
    """G1's check: list of mismatches (empty = pass)."""
    bad = []
    with h5py.File(path, "r") as f:
        op = f[f"{STAGE}/RESULTS/ON_PARTICLES"]
        steps, times = op["STEP"][...], op["TIME"][...]
        od = f[f"{STAGE}/RESULTS/ON_DOMAIN"]
        for name in queries[0]:
            if name not in od:
                bad.append(f"{name}: missing")
                continue
            data = od[name]["DATA"][...]
            if data.shape[0] != len(queries):
                bad.append(f"{name}: {data.shape[0]} rows, {len(queries)} outputs")
                continue
            for k, q in enumerate(queries):
                if data[k, 0].tobytes() != np.asarray(q[name], dtype=np.float64).tobytes():
                    bad.append(f"{name}: output {k}: {data[k, 0].tolist()} != {q[name]}")
            if not np.array_equal(od[name]["STEP"][...], steps) or \
                    od[name]["TIME"][...].tobytes() != times.tobytes():
                bad.append(f"{name}: STEP / TIME differ from ON_PARTICLES")
        extra = sorted(set(od) - set(queries[0]))
        if extra:
            bad.append(f"series the deck does not query: {extra}")
    return bad


# --------------------------------------------------------------------------- #
#  G1 round trip                                                               #
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("deck", list(DECKS))
def test_g1_round_trip(runs, deck):
    path, queries, _ = runs[deck]
    assert lf.validate(str(path)) == []
    assert mc.validate_particle_results(str(path)) == []
    assert _series_check(path, queries) == []
    with h5py.File(path, "r") as f:
        assert int(np.atleast_1d(f["INFO"].attrs["FORMAT_MINOR_VERSION"])[0]) == 5
        od = f[f"{STAGE}/RESULTS/ON_DOMAIN"]
        want = set(ALWAYS) | ({"gridvelForce"} if deck == "gridvel" else set(CONTACT))
        assert set(od) == want
        if deck == "gridvel":
            assert lf._attr(od["gridvelForce"], "COMPONENTS") == "footing.Fx,footing.Fy"
            assert np.any(od["gridvelForce/DATA"][...] != 0.0)     # the footing took load
        else:
            counts = od["contactCounts/DATA"][...]
            assert counts[-1, 0, 7] > 0                              # nSteps: contact steps ran
            assert np.any(counts[:, 0, 3] > 0)                       # nApproach: it engaged


# --------------------------------------------------------------------------- #
#  G2 old-file read                                                            #
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("name", ["particles_v1m2", "particles_mixed_v1m2"])
def test_g2_minor2_fixtures_still_validate(name):
    assert lf.validate(str(FIXTURES / f"{name}.ladruno")) == []


def test_g2_torn_fixture_still_reads():
    assert mc.committed_outputs(str(FIXTURES / "particles_torn_v1m2.ladruno")) == 3


@pytest.mark.parametrize("deck", list(DECKS))
def test_g2_minor5_reads_through_the_particle_reader(runs, deck):
    path, queries, states = runs[deck]
    n = mc.committed_outputs(str(path))
    assert n == len(queries)
    r = lf.LadrunoReader(str(path))
    try:
        ids0, _ = r.particle_output(STAGE, "POSITION", 0)
        for k in range(1, n):
            ids, x = r.particle_output(STAGE, "POSITION", k)
            assert np.array_equal(ids, ids0)
            st = states[k - 1]
            order = np.argsort(np.asarray(st["id"]))
            want = np.asarray(st["x"]).reshape(-1, 2)[order]
            assert x.tobytes() == want.tobytes(), k              # the committed positions
    finally:
        r.f.close()


def test_g2_minor2_file_with_series_is_refused(runs, tmp_path):
    """Below minor 5 a particle-only stage's ON_DOMAIN stays empty (C2-EMPTY unchanged)."""
    path = tmp_path / "m2.ladruno"
    shutil.copy(runs["contact"][0], path)
    with h5py.File(path, "r+") as f:
        f["INFO"].attrs["FORMAT_MINOR_VERSION"] = np.array([2], dtype="<i4")
    assert any(p.startswith("C2-EMPTY") for p in lf.validate(str(path)))


# --------------------------------------------------------------------------- #
#  G3 bit-identical with and without output                                    #
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("deck", list(DECKS))
def test_g3_output_changes_no_result(runs, deck):
    _, q_with, s_with = runs[deck]
    q_without, s_without = _run(deck, None)
    assert len(s_with) == len(s_without)
    for k, (a, b) in enumerate(zip(s_with, s_without)):
        for key in a:
            assert np.asarray(a[key]).tobytes() == np.asarray(b[key]).tobytes(), (deck, k, key)
    assert q_with == q_without


# --------------------------------------------------------------------------- #
#  G4 mutants                                                                  #
# --------------------------------------------------------------------------- #
def _mutant(src, dst, fn):
    shutil.copy(src, dst)
    with h5py.File(dst, "r+") as f:
        fn(f)
    return dst


def _series_names():
    return [(d, s) for d in DECKS for s in ALWAYS + (("gridvelForce",) if d == "gridvel" else CONTACT)]


@pytest.mark.parametrize("deck,series", _series_names())
def test_g4_value_mutant_fails_the_round_trip(runs, tmp_path, deck, series):
    path, queries, _ = runs[deck]

    def ulp(f):
        ds = f[f"{STAGE}/RESULTS/ON_DOMAIN/{series}/DATA"]
        a = ds[...]
        k = a.shape[0] - 1
        a[k, 0, 0] = np.nextafter(a[k, 0, 0], np.inf)
        ds[...] = a
    m = _mutant(path, tmp_path / "ulp.ladruno", ulp)
    bad = _series_check(m, queries)
    assert any(b.startswith(f"{series}: output") for b in bad), bad


@pytest.mark.parametrize("deck,series", _series_names())
def test_g4_removed_series_is_caught(runs, tmp_path, deck, series):
    path, queries, _ = runs[deck]
    m = _mutant(path, tmp_path / "rm.ladruno",
                lambda f: f[f"{STAGE}/RESULTS/ON_DOMAIN"].__delitem__(series))
    assert f"{series}: missing" in _series_check(m, queries)
    if series in ALWAYS or series in CONTACT:
        assert any(p.startswith("C2-GLOB") for p in lf.validate(str(m)))


def _set_attr(path, name, value):
    def fn(f):
        g = f[f"{STAGE}/RESULTS/ON_DOMAIN/{path}"]
        if value is None:
            del g.attrs[name]
        else:
            g.attrs[name] = np.bytes_(value)
    return fn


def _replace(name, data):
    def fn(f):
        g = f[f"{STAGE}/RESULTS/ON_DOMAIN/momentum"]
        new = data(f, g)
        del g[name]
        g.create_dataset(name, data=new)
    return fn


def _nonfinite(f):
    ds = f[f"{STAGE}/RESULTS/ON_DOMAIN/kineticEnergy/DATA"]
    a = ds[...]
    a[0, 0, 0] = np.nan
    ds[...] = a


def _set_int_attr(path, name, value):
    def fn(f):
        f[f"{STAGE}/RESULTS/ON_DOMAIN/{path}"].attrs[name] = np.array([value], dtype="<i4")
    return fn


def _retype(name, dtype):
    def fn(f):
        g = f[f"{STAGE}/RESULTS/ON_DOMAIN/kineticEnergy"]
        new = g[name][...].astype(dtype)
        del g[name]
        g.create_dataset(name, data=new)
    return fn


def _not_a_group(f):
    od = f[f"{STAGE}/RESULTS/ON_DOMAIN"]
    del od["maxSpeed"]
    od.create_dataset("maxSpeed", data=np.zeros(3))


def _unknown(f):
    f.copy(f[f"{STAGE}/RESULTS/ON_DOMAIN/maxSpeed"], f[f"{STAGE}/RESULTS/ON_DOMAIN"], "strainEnergy")


C2_GLOB_MUTANTS = {
    "missing attr": _set_attr("momentum", "DISPLAY_NAME", None),
    "wrong dimension": _set_attr("momentum", "DIMENSION", "F"),
    "wrong components": _set_attr("momentum", "COMPONENTS", "Px,Pz"),
    "id not [[0]]": _replace("ID", lambda f, g: np.array([[1]], dtype="<i4")),
    "data shape": _replace("DATA", lambda f, g: g["DATA"][...][:-1]),
    "step mismatch": _replace("STEP", lambda f, g: (g["STEP"][...] + 1).astype("<i4")),
    "time mismatch": _replace("TIME", lambda f, g: g["TIME"][...] * 2.0 + 1.0),
    "non-finite": _nonfinite,
    "unknown series": _unknown,
    "partial contact set": lambda f: f[f"{STAGE}/RESULTS/ON_DOMAIN"].__delitem__("contactWork"),
    "reduction not NONE": _set_attr("momentum", "PARTITION_REDUCTION", "SUM"),
    "TYPE not 0": _set_int_attr("momentum", "TYPE", 1),
    "DATA_TYPE wrong": _set_int_attr("momentum", "DATA_TYPE", 0),
    "empty DISPLAY_NAME": _set_attr("momentum", "DISPLAY_NAME", ""),
    "repeated label": _set_attr("momentum", "COMPONENTS", "Px,Px"),
    "missing dataset": lambda f: f[f"{STAGE}/RESULTS/ON_DOMAIN/momentum"].__delitem__("TIME"),
    "not a group": _not_a_group,
    "DATA dtype": _retype("DATA", "<f4"),
    "STEP dtype": _retype("STEP", "<i8"),
    "TIME dtype": _retype("TIME", "<f4"),
    "ID dtype": _retype("ID", "<i8"),
}


@pytest.mark.parametrize("what", list(C2_GLOB_MUTANTS))
def test_g4_c2_glob_rule_mutants(runs, tmp_path, what):
    m = _mutant(runs["contact"][0], tmp_path / "glob.ladruno", C2_GLOB_MUTANTS[what])
    probs = lf.validate(str(m))
    assert any(p.startswith("C2-GLOB") for p in probs), (what, probs)


def test_g4_gridvel_labels_rule(runs, tmp_path):
    m = _mutant(runs["gridvel"][0], tmp_path / "gv.ladruno",
                _set_attr("gridvelForce", "COMPONENTS", "footing.Fx,other.Fy"))
    assert any(p.startswith("C2-GLOB") for p in lf.validate(str(m)))


# --------------------------------------------------------------------------- #
#  G5 units                                                                    #
# --------------------------------------------------------------------------- #
def test_g5_units_warning_and_system(tmp_path, capfd):
    capfd.readouterr()
    ops = _ops()
    _contact_deck(ops, units=False)
    ops.mpm("output", str(tmp_path / "nounits.ladruno"), "-every", 5)
    ops.mpm("analyze", 2, 2.0e-4)
    ops.mpm("reset")                                   # a new stage: warned again
    ops.mpm("analyze", 2, 2.0e-4)
    ops.mpm("output", "-close")
    err = capfd.readouterr().err
    assert err.count(UNITS_WARNING) == 2, err

    _contact_deck(ops, units=True)
    path = tmp_path / "units.ladruno"
    ops.mpm("output", str(path), "-every", 5)
    ops.mpm("analyze", 2, 2.0e-4)
    ops.mpm("output", "-close")
    assert UNITS_WARNING not in capfd.readouterr().err
    with h5py.File(path, "r") as f:
        mp = f[f"{STAGE}/MODEL/PARTICLES"]
        assert (lf._attr(mp, "UNIT_LENGTH"), lf._attr(mp, "UNIT_FORCE"),
                lf._attr(mp, "UNIT_TIME"), lf._attr(mp, "UNIT_SYSTEM")) == ("m", "kN", "s", "kN_m_s")


# --------------------------------------------------------------------------- #
#  Review round 1: two gridvels and the label fallback; the matrix-free stage   #
#  rule; a row added after the stage opened                                    #
# --------------------------------------------------------------------------- #
def _two_gridvel_deck(ops, names):
    _gridvel_deck(ops)                       # its gridvel is "footing"
    h = 0.25
    ops.mpm("gridvel", names[1], "box", 1.5, -h, 2.0 + h, 1.0e9, "v", 0.0, -h / 20.0,
            "start", 0.0, "track", "y")
    return ops


@pytest.mark.parametrize("second,labels", [
    ("edge", "footing.Fx,footing.Fy,edge.Fx,edge.Fy"),
    ("a,b", "gridvel0.Fx,gridvel0.Fy,gridvel1.Fx,gridvel1.Fy"),
])
def test_two_gridvels_round_trip_and_labels(tmp_path, capfd, second, labels):
    ops = _ops()
    _two_gridvel_deck(ops, ("footing", second))
    path = tmp_path / "two.ladruno"
    ops.mpm("output", str(path), "-every", 1, "-fields", "POSITION")
    rows = [[*_l(ops.mpm("condForce", "footing")), *_l(ops.mpm("condForce", second))]]
    for _ in range(4):
        assert int(ops.mpm("analyze", 1, 1.0)) == 0
        rows.append([*_l(ops.mpm("condForce", "footing")), *_l(ops.mpm("condForce", second))])
    ops.mpm("output", "-close")
    assert lf.validate(str(path)) == []
    with h5py.File(path, "r") as f:
        g = f[f"{STAGE}/RESULTS/ON_DOMAIN/gridvelForce"]
        assert lf._attr(g, "COMPONENTS") == labels
        assert g["DATA"][:, 0, :].tobytes() == np.asarray(rows, dtype=np.float64).tobytes()
    assert ("gridvel<i>" in capfd.readouterr().err) == ("," in second)


def test_matrix_free_opens_output0_and_a_stage_per_epoch(tmp_path):
    """The matrix-free path opens a stage as the others do: output 0 before the first step,
    and a new stage (PARTICLE_EPOCH + 1) after `mpm reset`."""
    ops = _ops()
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 2)
    ops.nDMaterial("ElasticIsotropic", 1, 1.0e5, 0.3)
    h = 0.25
    ops.mpm("grid", 309, "-origin", 0.0, -2.0, "-h", h, "-cells", 8, 12, "-basis", "gimp")
    ops.mpm("units", "m", "kN", "s", "-system", "kN_m_s")
    ops.mpm("body", 1, "box", 0.0, -2.0, 2.0, 0.0, "-ppc", 2, "-mat", 1, "-rho", 2.0)
    ops.mpm("fix", "xmin", "x")
    ops.mpm("fix", "xmax", "x")
    ops.mpm("fix", "ymin", "xy")
    ops.mpm("gridvel", "footing", "box", -h, -h, 0.5, 1.0e9, "v", 0.0, -h / 10.0,
            "start", 0.0, "track", "y")
    ops.mpm("mode", "quasiStatic", "-matrixFree")
    ops.mpm("solver", "matrixFree", "-tol", 1e-10)
    path = tmp_path / "mf.ladruno"
    ops.mpm("output", str(path), "-every", 1, "-fields", "POSITION")
    f0 = [_l(ops.mpm("condForce", "footing"))]
    ops.mpm("analyze", 2, 1.0)
    ops.mpm("reset")
    ops.mpm("analyze", 2, 1.0)
    ops.mpm("output", "-close")
    assert lf.validate(str(path)) == []
    with h5py.File(path, "r") as f:
        stages = sorted(k for k in f if k.startswith("MODEL_STAGE["))
        assert len(stages) == 2, stages
        for i, st in enumerate(stages):
            assert int(lf._attr(f[st], "PARTICLE_EPOCH")) == i
            assert f[f"{st}/RESULTS/ON_PARTICLES/STEP"].shape[0] == 3     # output 0 + 2 steps
        assert f[f"{stages[0]}/RESULTS/ON_DOMAIN/gridvelForce/DATA"][0, 0].tolist() == f0[0]


def test_a_row_added_after_the_stage_opened_warns_once(tmp_path, capfd):
    ops = _ops()
    _contact_deck(ops)
    ops.mpm("contact", "-clear")
    ops.mpm("output", str(tmp_path / "late.ladruno"), "-every", 1, "-fields", "POSITION")
    ops.mpm("analyze", 2, 2.0e-4)
    capfd.readouterr()
    ops.mpm("contact", 1, 2, "-mu", 0.3)
    ops.mpm("analyze", 3, 2.0e-4)
    ops.mpm("output", "-close")
    assert capfd.readouterr().err.count("added after this output stage opened") == 1
