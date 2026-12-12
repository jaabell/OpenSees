---
wp: WP-265
title: "A 0.0 mutation-gate IDENT floor meant 'never measured', not 'the suite cannot see the tangent'"
pr: "#1179"
date: 2026-11-29
status: "open"
---
### Mutation gate IDENT score / floor is 0 for every family: does nothing test the tangent?

- **Bites:** two opposite misreadings.
  - Reading `"IDENT": 0.0` in `Ladruno_scripts/mutation_gate.py` as "no test
    pins the tangent".
  - Reading a high IDENT kill rate as "the tangent is verified".
- **Why:** before WP-265 no IDENT mutant was ever scored for CONTINUUM,
  SHELLMOD or CPML. `ladruno_mutation.yml` builds ZERO and SCALE only, and the
  floors were declared from the header's claim that Newton "usually still
  converges".
- **What IDENT actually kills:** measured scores 0.449 / 0.636 / 0.750. The
  review classified the kills for CONTINUUM / CPML / SHELLMOD:
  - the wrong response of a K = I solve, mostly algorithm `Linear` (u = F):
    36 / 79 / 43 %;
  - K read at an ELASTIC state (eigen, printA, criticalTimeStep):
    25 / 19 / 50 %;
  - non-convergence: 35 / 2 / 0 %;
  - K-vs-FD at a nonlinear state: 5 / 0 / 7 %.

  Divergence is not the main mechanism. None of the first three needs the
  tangent to be RIGHT. A subtly wrong tangent at a nonlinear state (symmetrized,
  or a dropped history or damage term) is caught only by K-vs-FD gates
  (`tests/*tangent_gate*`).
- **Side paths.** IDENT also moves things built from K:
  - Rayleigh betaK / betaK0 / betaKc;
  - CPML's damping matrix;
  - shell drilling stiffness taken from the section initial tangent
    (ShellMITC4, ASDShellQ4);
  - ASDShellQ4's EAS residual;
  - `CriticalTimeStep`, which reads getTangentStiff or getInitialStiff (by
    useTangent) and so changes the time step, not a residual.
- **Fix (WP-265):**
  - Each gated family's IDENT suite (`paths_by_mode`) is its own suite plus a
    K-vs-FD gate file.
  - `score` requires every `must_kill` test to die, because the floor alone was
    met without the gates (CONTINUUM 0.436 >= 0.40 without them).
  - IDENT floors are measured (2026-11-29): 0.40 / 0.55 / 0.65 / 0.90 for
    CONTINUUM / SHELLMOD / CPML / MPM.
  - `tests/test_mutation_tangent_gate_registry.py` pins the floors, the
    must-kill lists and real gate files.
  - IDENT runs are manual and dispatch-only (CONTINUUM about 4 h 47 min). Re-run
    one after touching a family's tangent path.
