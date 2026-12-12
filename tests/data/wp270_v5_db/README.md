# WP-270 v5 definitions-stream fixture

A `database File` written by a pre-WP-270 binary (`ladrunoBuild` =
`f0b9a1df699f9634fd89c5942d69d90fe5ad27c4`, 2026-11-14), whose contact
definitions stream is version 5 (66 slots for this model; `db.VECs.66.1`).
WP-270 bumped it to 6 (67 slots, `geomTan` tail-appended) and kept the v5 and
v4 reads.

The model is `_v5_model()` in `tests/test_wp270_mortar_geomtan.py`: the
inclined slave quad on the master quad, every node on ground springs,
`-mortar -epsN 1e4 -augment never`, no `-geomtan`, the vertical push pattern.
`test_wp270_restores_a_v5_stream` restores it on the current binary and
requires the analysis (displacements, iteration counts, printA) to equal a
freshly built twin bit for bit.

Regenerate only on a v5 binary, from `tests/`:

    python -c "import test_wp270_mortar_geomtan as t; t.write_v5_fixture('data/wp270_v5_db')"

The files are binary (`.gitattributes`); never let git normalise them.
