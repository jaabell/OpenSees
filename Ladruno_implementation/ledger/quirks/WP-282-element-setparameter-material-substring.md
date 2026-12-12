---
wp: WP-282
title: "Vanilla quad and stdBrick send any parameter name CONTAINING 'material' (or 'damp') to the Gauss-point selector: materialState aimed at the element reaches no material"
pr: "#1237"
date: 2026-12-09
status: "open (vanilla element behaviour; documented, LadrunoHS names avoid the substrings)"
---
### `parameter ... element <e> materialState` is claimed by nobody on a vanilla quad or stdBrick
- **Symptom:** `ops.parameter(7, 'element', 1, 'materialState')` on a `quad` or `stdBrick` with
  LadrunoHS prints "Parameter::addComponent 7 -- no objects were able to identify parameter" and
  the following `updateParameter` is a silent no-op; the same call with `'stage'` reaches all
  Gauss points (WP-282 G19 probe on the G04 build: `materialState` refused on both elements,
  `stage` accepted). `parameter` itself does not raise.
- **Why:** `FourNodeQuad::setParameter` (`SRC/element/fourNodeQuad/FourNodeQuad.cpp`, "specific
  material point") and `Brick::setParameter` (`SRC/element/brick/Brick.cpp`) test
  `strstr(argv[0], "material")` and `strstr(argv[0], "damp")`, not equality: any name that CONTAINS
  them is taken as `material <gp> <name...>` (needs argc >= 3, else -1) or as a damping parameter,
  and never reaches the "all material points" loop. `materialState` (the PDMY / DruckerPrager /
  LadrunoSANISAND / LadrunoHS stage name) contains "material"; with a trailing word, e.g.
  `materialState 3`, `atoi` even picks Gauss point 3. `updateMaterialStage` is safe: strstr is
  case-sensitive and it holds "Material".
- **Rule:** a material parameter name must not contain "material" or "damp" if it is to be aimed at
  an element; use `stage` for LadrunoHS, or address the point (`material <gp> materialState`).
  LadrunoHS's runtime names (WP-282 G19, `kRuntimeParamTokens`) follow this.
