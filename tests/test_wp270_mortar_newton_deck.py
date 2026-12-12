"""WP-270: the curved, sliding mortar Newton deck (tests/_testbed/mortar_geomtan_newton.py) as a gate.

The same deck twice, the shipped penalty-Gram tangent vs `-mortar -geomtan`: both must finish, the
converged curves must be the same to the convergence tolerance (compare curves BEFORE iterations),
and the consistent tangent must take at most 0.6x the Newton iterations. The default path's digest
is pinned per platform (the default tangent must stay byte-identical). The counts and wall times
themselves are the orchestrator's measurement (run the deck's main()).
"""
import hashlib
import sys

import pytest

from _testbed import ops
from _testbed import mortar_geomtan_newton as deck

pytestmark = [pytest.mark.zone_a]

TOL = 1.0e-10

# sha256 of deck.digest_lines() joined by "\n" plus a final "\n". (NOT the sha of a Windows
# `--digest | sha256sum`: text-mode stdout writes CRLF there, which gives 2a19c898…3121 for the
# same lines; both are recorded on the PR.)
# The trajectory is bit-exact only per platform toolchain (MSVC/UCRT libm here; glibc's sin/cos and
# the GCC build may differ in the last bit), so it is pinned under a platform key; a platform with
# no recorded value skips with the command that records it. win32: pre-WP f0b9a1df and WP-270
# 9ffc945a5 (MSVC) both give this value.
DEFAULT_DIGEST = {
    "win32": "fbf0360ebf5769612c0d73f93d9e8b150062fc50486cc0f428b5969722c4a690",
}


def test_wp270_deck_same_curves_and_fewer_iterations():
    its_d, curve_d, fail_d, _, _ = deck.run(ops, False, TOL, 60)
    its_g, curve_g, fail_g, _, _ = deck.run(ops, True, TOL, 60)
    assert fail_d == 0 and fail_g == 0, (its_d, its_g)
    assert len(curve_d) == len(curve_g) == deck.NPRESS + deck.NSLIDE
    worst = 0.0
    for a, b in zip(curve_d, curve_g):
        for x, y in zip(a, b):
            worst = max(worst, abs(x - y))
    # displacements in length units ~1; NormDispIncr 1e-10 bounds each converged point well below
    # 1e-8 holds here with margin (measured 8.0e-13). On other meshes a pair sitting on a clip event
    # stalls BOTH tangents at a NormDispIncr floor (quirk WP-270-mortar-clip-topology-kinks), and
    # this gate could then flake at the 5e-7 level: tie it to the tolerance, not to the mesh.
    assert worst <= 1e-8, f"the two tangents converged to different curves ({worst:.3e})"
    # measured 135 / 311 = 0.43 on 9ffc945a5; a -geomtan that silently assembled the Gram would
    # take the same count, so the gate is a real reduction (review m8)
    assert sum(its_g) <= 0.6 * sum(its_d), (sum(its_g), sum(its_d))


def test_wp270_default_path_digest_is_pinned():
    want = DEFAULT_DIGEST.get(sys.platform)
    if want is None:
        pytest.skip("no recorded default-path digest for %s; record one from "
                    "deck.digest_lines (sha256 of the LF-joined lines)" % sys.platform)
    text = "\n".join(deck.digest_lines(ops, TOL, 60)) + "\n"
    got = hashlib.sha256(text.encode("ascii")).hexdigest()
    assert got == want, "the default mortar tangent path changed: digest %s" % got
