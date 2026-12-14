---
wp: WP-289
title: "WP-289 -- 1 vanilla row(s)"
pr: "#1273"
date: 2026-12-11
files: ["`SRC/material/nD/NDMaterial.h`"]
table: "main"
---
| `SRC/material/nD/NDMaterial.h` | WP-289 (#1257, ADR-31 R3): `// Ladruno` additive base virtual `virtual int getElasticStrainStress(Vector &s) {return -1;}`: the committed stress that is elastic with respect to the material's elastic strain (eps_e = C_e^-1 : s). Default -1 = "use getStress()", so every existing material is unchanged. LadrunoConcrete3D overrides it with its committed effective stress; LogStrainNDMaterial::commitState reads it after the inner commit to recover b^e. Same pattern as the #525 `getStressZZ` virtual. | #1273 |
