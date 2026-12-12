---
wp: WP-282
title: "LadrunoHS phi-c strength reduction: Msf must reach every element at each step, and a database restore ends the reduction"
pr: "#1237"
date: 2026-12-09
status: "open (by design: documented limits of the WP-282 G06 strength-reduction mode)"
---
### LadrunoHS strength reduction with `Msf` reduces only the Gauss points it reaches, and a restore ends it
- **What it is (WP-282 G06):** `Msf` (aliases `SRF`, `strengthReductionFactor`; setParameter id 30)
  is PLAXIS SumMsf: at the first update the point captures phi, c, psi and sigma_t as references,
  then tan(phi) = tan(phi_ref)/F, c = c_ref/F, sigma_t = sigma_t_ref/F, psi = min(psi_ref, phi);
  the cap (alpha, beta) and K0nc stay frozen (no recalibration, no fail-closed), and the kernel's
  nil-step shortcut is off at that point (`HSParams::zero_step_return`), so the next `analyze`
  returns a committed stress the reduction made inadmissible even at a zero strain increment.
  Plain `phi` / `c` updates are not this: they redefine the material (Jaky K0nc, cap
  recalibrated) and keep the nil-step shortcut (quirk "A zero-increment step keeps a LadrunoHS
  initial stress").
- **Trap 1, reach:** `parameter <k> element <e> Msf` binds the Gauss points of element `e` only.
  A BVP needs every element at each step, e.g. `setParameter -val $F -eleRange 1 $nEle Msf` (add the
  material tag to filter a mixed mesh), or one `parameter` per element. Elements that do not
  forward setParameter (bbarQuad, 20NodeBrick, NineNodeMixedQuad, LadrunoSolidShell until WP-281 /
  G01) are not reduced, and `strengthReduction` reads state 0 there. Elements created during the
  reduction copy the unreduced prototype, as for phi today.
- **Trap 2, refusals are silent to the script:** while the reduction is on, `c`, `phi`, `psi`,
  `sigmat` ("is reduced through Msf during strength reduction") and `Eoed`, `K0nc` ("is frozen
  during strength reduction") are refused, and `updateParameter` / plain `setParameter` still return
  normally (#1204). Read `updateRefusals` ([count, last refused id], per Gauss point; every
  recognised refusal of every id is counted) to see it.
- **Trap 3, restore:** the factor and the references are NOT on the database wire (77 doubles kept;
  slot 30 bit 3 only says "reduction active"). A point restored from a database written during the
  reduction keeps the reduced strengths, the frozen cap and K0nc and the zero-step return, reads
  `strengthReduction` state -1, and refuses `Msf` ("Msf cannot continue after a restore"): restart
  the reduction from the unreduced material. The refusal counters reset on a restore.
- **Not PLAXIS Safety:** HS shear and cap hardening and the stress-dependent stiffness stay on
  during the reduction; PLAXIS runs advanced models as Mohr-Coulomb in a Safety phase. The factor of
  safety is set by the reduced failure surface, but with non-associated flow the collapse path (and
  the F at which it is reached) can differ. There is no way to leave the mode: `Msf 1` restores the
  reference strengths with the cap still frozen. IMPL-EX sees the reduced strength one step late.
