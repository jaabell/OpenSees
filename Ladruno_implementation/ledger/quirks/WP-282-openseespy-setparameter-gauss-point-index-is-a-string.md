---
wp: WP-282
title: "OpenSeesPy setParameter ... material <k> <name> aborts with Invalid String Input! when the Gauss-point index is an int"
pr: "#1237"
date: 2026-12-09
status: "open (vanilla interpreter behaviour; documented)"
---
### OpenSeesPy `setParameter ... '-ele', e, 'material', 1, name` aborts with "Invalid String Input!"
- **Symptom:** `ops.setParameter('-val', -100.0, '-ele', 1, 'material', 1, 'initStress22')` prints
  "Invalid String Input!" and raises `OpenSeesError`; nothing is written. The same call with the
  Gauss-point index as a string, `'material', '1'`, works (WP-282 G04 probe on a `quad` with
  LadrunoHS: the int form leaves the point's stress at 0, the string form writes -100).
- **Why:** `OPS_setParameter` (`SRC/interpreter/OpenSeesParameterCommands.cpp`) reads every word
  after the element selector with `OPS_GetString()`, and the Python argument reader returns the
  literal text "Invalid String Input!" for a non-string object, which the command then refuses.
  `eleResponse(e, 'material', 1, ...)` reads the index with its own int-tolerant path, so the two
  commands disagree on the same argument.
- **Also on this route:** without an element selector (`-ele` / `-eleRange`) the DL engines consume
  the first word as a selector and drop the name: `setParameter -val 0.5 K0y` is a silent no-op
  (quirk "`setParameter -val ... <name>` returns OK although the object refused the value",
  WP-274, #1204; only the WP-274 switch tokens are put back).
- **Rule:** in OpenSeesPy pass the Gauss-point index of `setParameter ... material <k>` as a string,
  and always give an element selector. Tests: `tests/test_wp282_hs_initial_state.py` (`_write`).
