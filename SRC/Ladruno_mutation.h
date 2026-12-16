/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
** ****************************************************************** */

// LADRUNO-HEADER-START
// ==========================================================================
//
//   ▄█          ▄████████ ████████▄     ▄████████ ███    █▄  ███▄▄▄▄    ▄██████▄
//  ███         ███    ███ ███   ▀███   ███    ███ ███    ███ ███▀▀▀██▄ ███    ███
//  ███         ███    ███ ███    ███   ███    ███ ███    ███ ███   ███ ███    ███
//  ███         ███    ███ ███    ███  ▄███▄▄▄▄██▀ ███    ███ ███   ███ ███    ███
//  ███       ▀███████████ ███    ███ ▀▀███▀▀▀▀▀   ███    ███ ███   ███ ███    ███
//  ███         ███    ███ ███    ███ ▀███████████ ███    ███ ███   ███ ███    ███
//  ███▌    ▄   ███    ███ ███   ▄███   ███    ███ ███    ███ ███   ███ ███    ███
//  █████▄▄██   ███    █▀  ████████▀    ███    ███ ████████▀   ▀█   █▀   ▀██████▀
//  ▀                                   ███    ███
//
//  Ladruno — a research fork of OpenSees
//  Created by:  Nicolas Mora Bowen  ·  Patricio Palacios  ·  José Abell  ·  Guppi
//
// Header auto-stamped by Ladruno_scripts/stamp_headers.py (art: banner_ASCII.txt).
// Do not hand-edit between the markers; edit the script/art and re-run instead.
// ==========================================================================
// LADRUNO-HEADER-END

// Ladruno (ADR-87 D2) — mutation gates: making "the tests are green" falsifiable.
//
// WHAT
//   A mutation build deliberately sabotages ONE family's physics. CI then runs
//   that family's test suite and requires it to turn RED. A suite that stays
//   green while the physics is deleted is not testing the physics — that is a
//   defect of the same severity as a wrong stress, and this header is the
//   machinery that proves it either way.
//
// WHY THIS SHAPE (three deliberate choices)
//
//   1. ALWAYS COMPILED, never #ifdef'd out. The mutation call sites are real
//      C++ in every build; only the *mode constant* changes. So a refactor
//      that renames the vector a gate reads breaks the build immediately,
//      instead of silently disabling the gate and leaving a green CI lane that
//      proves nothing. Scaffolding that can rot into a no-op is worse than no
//      scaffolding: it reports safety it is not delivering.
//
//   2. ZERO COST WHEN OFF. With mode == LADRUNO_MUT_NONE every branch below is
//      `if (0 == k)`, which every optimizer folds away. The default build
//      carries no mutation code in its object files, so this cannot change a
//      shipped answer. (Verify, don't assume: `tests/test_mutation_framework.py`
//      pins that a default build reports no active mutation at runtime.)
//
//   3. MUTATE THE ELEMENT<->SOLVER CONTRACT, NOT THE INTERNALS. Gates are
//      placed in the Element API accessors (getTangentStiff, getInitialStiff,
//      getResistingForce, getResistingForceIncInertia), which is everything an
//      analysis can observe about an element. That makes a gate
//      formulation-agnostic — LadrunoBrick's six assembly paths (std/bbar,
//      URI, physical-hourglass, SSP, EAS, finite, hypo) are covered by four
//      call sites, and a NEW formulation is covered the day it is added,
//      because it cannot reach the solver except through these functions.
//
// MODES
//   ZERO   internal force -> 0. The canonical "replace the physics with
//          return 0". Any test that checks equilibrium, a reaction, or a
//          displacement must fail.
//   SCALE  internal force *= 1.5. The DIAGNOSTIC mode: it yields a
//          plausible-but-wrong answer rather than an obviously broken one, so
//          it separates suites that check values from suites that only check
//          "it ran without throwing" — precisely the failure mode ADR-87 was
//          written about. A suite green under SCALE is a smoke test.
//   IDENT  tangent -> identity, residual untouched. It asks whether anything
//          pins the tangent. WP-265 corrected the old reading here ("Newton
//          usually still converges, so most tests stay green"): with K = I a
//          static Newton step is dU = R, which DIVERGES on any model whose
//          stiffness eigenvalues leave (0, 2) -- every structural model -- and
//          a `Linear` step lands at u = F. Implicit dynamics survives only where
//          a0*M dominates the effective tangent; explicit integrators never
//          read K. Measured (WP-265 review, 2026-11-29), the IDENT kills are
//          mostly the wrong response of a K = I solve (CONTINUUM 36 %, CPML
//          79 %, SHELLMOD 43 %, mostly `Linear`), K read at an ELASTIC state
//          (25 / 19 / 50 %) and non-convergence (35 / 2 / 0 %). All of that is
//          coverage of "a tangent exists", not of "the tangent is right": a
//          subtly wrong tangent at a nonlinear state (symmetrized, a dropped
//          history or damage term) is caught only by the K-vs-FD gates at a
//          nonlinear state (tests/test_*tangent_gate*.py, 5 / 0 / 7 % of the
//          kills), which mutation_gate.py adds to each IDENT suite and
//          requires to die (must_kill).
//          IDENT is NOT a pure tangent mutation wherever something else is
//          built from a tangent: Rayleigh damping (betaK, betaK0 and betaKc
//          terms of the damping matrix and forces), CPML's damping matrix Cmat_
//          (replaced too), shell drilling stiffness taken from the section's
//          initial tangent (ShellMITC4, ASDShellQ4) and ASDShellQ4's EAS
//          residual. CriticalTimeStep reads getTangentStiff or getInitialStiff
//          (by useTangent) and so changes the TIME STEP, not a residual. Read a
//          kill on such a path as a residual or step change, not as tangent
//          coverage.
//
// USAGE (one line per accessor; FAMILY is a bare token, e.g. CONTINUUM)
//   const Vector &Foo::getResistingForce(void) {
//     formResidAndTangent(0);
//     LADRUNO_MUTATE_FORCE(CONTINUUM, resid);   // ADR-87 D2 gate
//     ...
//   }
//
// ADDING A FAMILY: add its LADRUNO_MUTATE_<FAMILY> default below, add it to
// anyActive(), add it to BOTH `ladrunoMutation` reporting tables (the twins in
// SRC/interpreter/OpenSeesOutputCommands.cpp and SRC/tcl/commands.cpp), add it
// to _ladruno_valid_families AND the cache STRINGS property in the root
// CMakeLists.txt, put the two macros in its accessors, register it in
// Ladruno_scripts/mutation_gate.py, and record the score in the family's
// verification manifest (ADR-87 D1). All of it, or the family is not `shipped`.
//
// The reporting tables and the CMake allow-list are the two that bite. Omit the
// CMake entry and the mutant configure dies loudly (fine). Omit the reporting
// tables and the mutant builds PERFECTLY, sabotages the physics exactly as
// asked, and then tells you it is `none` -- so mutation_gate refuses to run and,
// had it not asked, would have scored a mutant as a baseline and reported that
// the suite cannot detect deleted physics. Measured during ADR 91; the loop
// bounds in both tables were also hardcoded `i < 5` and are now derived from
// sizeof, so a table entry can never again be silently ignored.
//
// Grep the live gate list with:  grep -rn "LADRUNO_MUTATE_" SRC/

#ifndef Ladruno_mutation_h
#define Ladruno_mutation_h

#include <Vector.h>
#include <Matrix.h>

// ---- modes ---------------------------------------------------------------
#define LADRUNO_MUT_NONE  0
#define LADRUNO_MUT_ZERO  1
#define LADRUNO_MUT_SCALE 2
#define LADRUNO_MUT_IDENT 3
// WP-232m (C10): family MPM only (the root CMakeLists refuses them elsewhere) -- the
// contact mutants of the multi-velocity step (LadrunoMPMContact.h): NOAPPROACH drops the
// approach test, NORMALFLIP flips the contact normal, NOFRICTION drops the friction.
#define LADRUNO_MUT_NOAPPROACH 4
#define LADRUNO_MUT_NORMALFLIP 5
#define LADRUNO_MUT_NOFRICTION 6
// WP-301 (G1m): family MPM only -- the mode-F restart mutants. RSTFRESH gives every restored
// particle material a fresh history (recvSelf, then revertToStart), RSTNOTALLY drops the restored
// contact tallies, RSTNOROWS the restored contact rows (LadrunoMPMPattern.cpp, LadrunoMPMImplicit.cpp).
#define LADRUNO_MUT_RSTFRESH   7
#define LADRUNO_MUT_RSTNOTALLY 8
#define LADRUNO_MUT_RSTNOROWS  9
// WP-303 (G-MUT): family MPM only -- RSTNOMF drops the restored matrix-free solver record (the
// flag and MFConfig) after a clean restore, so the run resumes on the assembled solver (#1299).
#define LADRUNO_MUT_RSTNOMF    10
// WP-306 (H5): family MPM only -- GVSTARTLESS makes GridVel::startless() false, so `mpm gridvel`
// accepts a `track` / `translate` box with no `start` or `profile` and `mpm analyze` runs a
// restored one, and drops cmdGridVel's refusal of a non-finite or sentinel (<= -1e299)
// explicit `start` (#1128); RSTSILENT skips Domain::recvSelf's warning that a rebuilding restore
// deletes the Domain's Parameters and recorders (#1301, SRC/domain/domain/Domain.cpp).
#define LADRUNO_MUT_GVSTARTLESS 11
#define LADRUNO_MUT_RSTSILENT   12

// ---- per-family selector --------------------------------------------------
// Set by the build system, e.g. -DLADRUNO_MUTATE_CONTINUUM=1. Anything not
// set by the build defaults to NONE, so a default build is unmutated.
#ifndef LADRUNO_MUTATE_CONTINUUM
#  define LADRUNO_MUTATE_CONTINUUM LADRUNO_MUT_NONE
#endif
#ifndef LADRUNO_MUTATE_UP
#  define LADRUNO_MUTATE_UP LADRUNO_MUT_NONE
#endif
#ifndef LADRUNO_MUTATE_CONTACT
#  define LADRUNO_MUTATE_CONTACT LADRUNO_MUT_NONE
#endif
#ifndef LADRUNO_MUTATE_EXPLICIT
#  define LADRUNO_MUTATE_EXPLICIT LADRUNO_MUT_NONE
#endif
#ifndef LADRUNO_MUTATE_SANISAND
#  define LADRUNO_MUTATE_SANISAND LADRUNO_MUT_NONE
#endif
// ADR 91: the shell section stiffness-modifier decorator. Gated at the SECTION
// resultant/tangent, not at an element -- the whole feature IS a constitutive
// transform, so the section accessors are its only physics surface.
#ifndef LADRUNO_MUTATE_SHELLMOD
#  define LADRUNO_MUTATE_SHELLMOD LADRUNO_MUT_NONE
#endif
#ifndef LADRUNO_MUTATE_CPML
#  define LADRUNO_MUTATE_CPML LADRUNO_MUT_NONE
#endif
// WP-232: the explicit MPM engine (SRC/domain/pattern/ladrunoMPM). It has no
// Element accessor, so its gates sit in the engine step itself
// (LadrunoMPMCore.h, which repeats this default to stay OpenSees-free): ZERO
// drops the P2G internal force, SCALE multiplies the G2P position increment by
// SCALE_FACTOR (ADR 232 §8). WP-232l (T11): IDENT cuts the two-phase u-p coupling (Q
// never assembled, the P5a pressure projection skipped), so the two-phase oracles go red.
// WP-232m (C10): NOAPPROACH / NORMALFLIP / NOFRICTION (4-6) sabotage the contact step.
// WP-301 (G1m): RSTFRESH / RSTNOTALLY / RSTNOROWS (7-9) sabotage the mode-F database restore.
// WP-303 (G-MUT): RSTNOMF (10) drops the restored matrix-free solver record.
// WP-306 (H5): GVSTARTLESS (11) lets a startless `track` / `translate` gridvel and a sentinel
// explicit `start` through (#1128);
// RSTSILENT (12) silences Domain::recvSelf's rebuild warning (#1301) -- the one MPM-family gate
// outside the MPM sources (Domain.cpp includes this header for it).
#ifndef LADRUNO_MUTATE_MPM
#  define LADRUNO_MUTATE_MPM LADRUNO_MUT_NONE
#endif

namespace LadrunoMutation {

// The SCALE factor is deliberately NOT near 1.0: a 50% error must be caught by
// any test that checks a value to engineering tolerance, so a green result
// under SCALE means the value is unchecked, never "the tolerance was tight".
const double SCALE_FACTOR = 1.5;

// True iff any family is mutated. Reported by the `ladrunoMutation` verb so a
// harness can refuse to interpret results from a mutant binary as physics.
inline bool anyActive(void)
{
  return (LADRUNO_MUTATE_CONTINUUM != LADRUNO_MUT_NONE) ||
         (LADRUNO_MUTATE_UP        != LADRUNO_MUT_NONE) ||
         (LADRUNO_MUTATE_CONTACT   != LADRUNO_MUT_NONE) ||
         (LADRUNO_MUTATE_EXPLICIT  != LADRUNO_MUT_NONE) ||
         (LADRUNO_MUTATE_SANISAND  != LADRUNO_MUT_NONE) ||
         (LADRUNO_MUTATE_SHELLMOD  != LADRUNO_MUT_NONE) ||
         (LADRUNO_MUTATE_CPML      != LADRUNO_MUT_NONE) ||
         (LADRUNO_MUTATE_MPM       != LADRUNO_MUT_NONE);
}

// Sabotage an internal-force vector. Placed AFTER the force is formed and
// BEFORE element loads/inertia are folded in, so the mutation hits the
// constitutive path only — an inertia- or load-driven test that survives is
// telling the truth about what it covers.
inline void force(int mode, Vector &v)
{
  if (mode == LADRUNO_MUT_ZERO)
    v.Zero();
  else if (mode == LADRUNO_MUT_SCALE)
    v *= SCALE_FACTOR;
  // IDENT is a tangent-only mode: the residual is deliberately left exact so
  // the run still converges and the gate measures tangent coverage alone.
}

// Sabotage a stiffness matrix. IDENT replaces K with the identity, which keeps
// the matrix non-singular (the solve proceeds; whether Newton then reaches the
// root depends on the model -- see IDENT above) so the gate measures whether
// anything CHECKS the tangent rather than merely whether the solve survives.
inline void tangent(int mode, Matrix &m)
{
  if (mode == LADRUNO_MUT_ZERO)
    m.Zero();
  else if (mode == LADRUNO_MUT_SCALE)
    m *= SCALE_FACTOR;
  else if (mode == LADRUNO_MUT_IDENT) {
    m.Zero();
    const int n = (m.noRows() < m.noCols()) ? m.noRows() : m.noCols();
    for (int i = 0; i < n; i++)
      m(i, i) = 1.0;
  }
}

} // namespace LadrunoMutation

// ---- call-site macros -----------------------------------------------------
// FAMILY is a bare token (CONTINUUM, UP, ...). Token-pasting resolves it to
// that family's mode constant, so an unknown family is a COMPILE error rather
// than a silently inactive gate.
#define LADRUNO_MUTATE_FORCE(FAMILY, VEC) \
  LadrunoMutation::force(LADRUNO_MUTATE_##FAMILY, (VEC))

#define LADRUNO_MUTATE_TANGENT(FAMILY, MAT) \
  LadrunoMutation::tangent(LADRUNO_MUTATE_##FAMILY, (MAT))

#endif // Ladruno_mutation_h
