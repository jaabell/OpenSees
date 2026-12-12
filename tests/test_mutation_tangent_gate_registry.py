"""WP-265: the mutation gate's IDENT registry cannot silently fall back to "no floor".

Pure Python, no binary. IDENT runs are manual (no workflow builds an IDENT mutant),
so this file is what keeps the WP-265 registry from rotting between runs. It pins:

  * the measured IDENT floors (2026-11-29): no gated family may drop below them;
  * the IDENT suite of CONTINUUM and SHELLMOD is the ordinary suite PLUS its
    tangent-vs-FD gate file, the gate file stays OUT of ZERO/SCALE, and the gate
    file holds real FD legs (not a stub that passes trivially);
  * every gated family names must-kill tests for IDENT, and `score` FAILS when one
    of them survives or matches nothing, and warns about mutant-only tests (checked
    on synthetic result files);
  * the CPML suite still holds the K-vs-FD tests behind its must-kill patterns.
"""
import ast
import importlib.util
import json
import os
import subprocess
import sys

import pytest

pytestmark = [pytest.mark.zone_a]

_HERE = os.path.dirname(os.path.abspath(__file__))
_GATE = os.path.normpath(os.path.join(_HERE, "..", "Ladruno_scripts", "mutation_gate.py"))

# measured score -> floor (orchestrator, 2026-11-29; mutation_gate.py comment)
MEASURED_FLOORS = {"CONTINUUM": 0.40, "SHELLMOD": 0.55, "CPML": 0.65, "MPM": 0.90}
GATE_FILES = {"CONTINUUM": ("test_continuum_tangent_gate.py", 14),   # min. passing legs
              "SHELLMOD": ("test_shellmod_tangent_gate.py", 1)}
CPML_FD_TESTS = {"test_ladruno_cpml_waveguide_mms.py": "def test_group1_opensees_finite_difference_tangent",
                 "test_ladruno_cpml_up.py": "def test_up_gate0_oracle_14_cases_and_fd_tangent"}


@pytest.fixture(scope="module")
def mg():
    spec = importlib.util.spec_from_file_location("mutation_gate", _GATE)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_ident_floors_hold_the_measured_values(mg):
    assert set(MEASURED_FLOORS) == set(mg.GATED_FAMILIES)
    for fam, floor in MEASURED_FLOORS.items():
        got = mg.FAMILIES[fam]["min_score"].get("IDENT", 0.0)
        assert got >= floor, f"{fam}: IDENT floor {got} is below the measured {floor} (ratchet)"


def test_every_gated_family_names_must_kill_tests(mg):
    for fam in sorted(mg.GATED_FAMILIES):
        pats = mg.FAMILIES[fam].get("must_kill", {}).get("IDENT", [])
        assert pats, f"{fam}: no IDENT must-kill tests; the floor alone can be met indirectly"
    for fam, (gate, _) in GATE_FILES.items():
        stem = gate[:-3] + "::"
        assert stem in mg.FAMILIES[fam]["must_kill"]["IDENT"], f"{fam}: {gate} is not must-kill"


def _count(tree, name, default=None):
    """Number of entries of a module-level dict / set literal (keys, not values)."""
    for node in tree.body:
        if isinstance(node, ast.Assign) and any(getattr(t, "id", None) == name for t in node.targets):
            v = node.value
            return len(v.keys) if isinstance(v, ast.Dict) else len(v.elts)
    if default is None:
        raise AssertionError(f"module-level {name} not found")
    return default


@pytest.mark.parametrize("fam", sorted(GATE_FILES))
def test_ident_suite_is_the_family_suite_plus_a_real_tangent_gate(mg, fam):
    gate, min_legs = GATE_FILES[fam]
    path = os.path.join(_HERE, gate)
    base = set(mg.resolve_paths(fam))
    ident = set(mg.resolve_paths(fam, "IDENT"))
    assert gate in ident, f"{fam}: {gate} is not in the IDENT suite"
    assert base <= ident, f"{fam}: the IDENT suite dropped ordinary tests: {sorted(base - ident)}"
    for mode in ("ZERO", "SCALE"):
        assert gate not in set(mg.resolve_paths(fam, mode)), f"{fam}: {gate} leaked into {mode}"
    # the gate file is a real FD gate, not a stub
    src = open(path, encoding="utf-8").read()
    tree = ast.parse(src)
    tests = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name.startswith("test_")]
    assert tests, f"{gate}: no test functions"
    for token in ("FD_H", "eleForce", "ident_err", "sym_err", "asym_fd"):
        assert token in src, f"{gate}: '{token}' missing -- not the WP-265 K-vs-FD gate any more"
    legs = _count(tree, "CASES") * _count(tree, "MATS", 1) - _count(tree, "XFAIL", 0)
    assert legs >= min_legs, f"{gate}: {legs} passing legs, expected >= {min_legs}"


def test_cpml_suite_keeps_its_fd_tangent_tests(mg):
    paths = set(mg.resolve_paths("CPML", "IDENT"))
    for fname, marker in CPML_FD_TESTS.items():
        assert fname in paths
        with open(os.path.join(_HERE, fname), encoding="utf-8") as fh:
            assert marker in fh.read(), f"{fname}: '{marker}' is gone (CPML IDENT warrant)"


def _score(tmp_path, base_results, mut_results):
    b = tmp_path / "b.json"
    m = tmp_path / "m.json"
    b.write_text(json.dumps({"family": "CONTINUUM", "mutation": "none", "results": base_results}))
    m.write_text(json.dumps({"family": "CONTINUUM", "mutation": "CONTINUUM=IDENT",
                             "results": mut_results}))
    return subprocess.run([sys.executable, _GATE, "score", "--baseline", str(b), "--mutant", str(m),
                           "--min-score", "0.0"], capture_output=True, text=True)


G = "test_continuum_tangent_gate::test_continuum_tangent_matches_fd_at_a_plastic_state[brick_std-j2]"
O = "test_ladrunoBrick_element::test_other"


def test_score_fails_when_a_must_kill_test_survives(tmp_path):
    ok = _score(tmp_path, {G: "passed", O: "passed"}, {G: "failed", O: "passed"})
    assert ok.returncode == 0, ok.stdout
    bad = _score(tmp_path, {G: "passed", O: "passed"}, {G: "passed", O: "failed"})
    assert bad.returncode == 1 and "must-kill" in bad.stdout, bad.stdout


def test_score_fails_when_a_must_kill_pattern_matches_nothing(tmp_path):
    r = _score(tmp_path, {O: "passed"}, {O: "failed"})
    assert r.returncode == 1 and "no baseline-passing test matches" in r.stdout, r.stdout


def test_score_warns_on_mutant_only_tests(tmp_path):
    r = _score(tmp_path, {G: "passed"}, {G: "failed", O: "failed"})
    assert r.returncode == 0 and "WARNING" in r.stdout and O in r.stdout, r.stdout
