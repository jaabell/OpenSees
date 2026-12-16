// File: ~/system_of_eqn/pardiso/PARDISOGenLinSolver.h
//
// Written: M. Salehi opensees.net@gmail.com
// website : http://opensees.net
// Created: 02/19
// Revision: A
//
// Description: This file contains the class definition for 
// PARDISOLinSolver. It solves the Sparse General SOE by calling
// some "C" functions. The solver used here is generalized sparse
// solver. The user can choose three different ordering schema.
//
// What: "@(#) PARDISOGenLinSolver.h, revA"


#ifndef PARDISOGenLinSolver_h
#define PARDISOGenLinSolver_h

#include <LinearSOESolver.h>
#include <PARDISOGenLinSOE.h>

//https://software.intel.com/en-us/articles/pardiso-parameter-table

class PARDISOGenLinSolver : public LinearSOESolver
{
  public:
	  PARDISOGenLinSolver();
    ~PARDISOGenLinSolver();

    int solve(void);
    int setSize(void);

    int setLinearSOE(PARDISOGenLinSOE &theSOE);

    // Ladruno ADR-75 P1k: `system Pardiso -stats` (alias `-pardisoStats`,
    // matching the MUMPS `-stats`/`-mumpsStats` pair) — dump PARDISO's own
    // fill/memory/flop counters after EVERY numeric factorization (phase 22:
    // the first factorization and every refactorization), in the same
    // labelled-block shape as the shipped MUMPS `-stats`
    // (MumpsParallelSolver.cpp, INFOG/RINFOG). Without it the desktop leg of a
    // run has no factorization-memory/fill number to log at all (TIMs PM-01
    // D26) — the serial MumpsSolver this fork ships is never compiled in, so
    // PARDISO is the only desktop route.
    void setStats(int on);

    // Ladruno ADR-75 P1e: `system Pardiso -krylov <digits>` — factorization-
    // preconditioned CGS (iparm[3]). `digits` is Intel's L: the iteration stops
    // at ||dx_i||/||dx_0|| < 10^-digits. 0 disables (the default). This is the
    // ONE reuse lever the `factored` flag cannot reach: it reuses a retained
    // L/U across a tangent that HAS changed, i.e. it pays under full Newton.
    void setKrylov(int digits);

    // Ladruno WP-260a: `system Pardiso -refine <k>` — maximum steps of
    // iterative refinement (iparm(8) / iparm[7]). Default is 2 (unchanged from
    // stock; byte-identical when omitted). Setting -refine 0 skips refinement
    // when no pivots were perturbed (iparm[13] == 0) for ~3-4x faster
    // triangular solves under factor reuse, while forcing 2 steps if
    // iparm[13] > 0 (perturbed pivots). IMPORTANT (R14-1): the perturbed-pivot
    // guard does NOT cover an ill-conditioned matrix without perturbed pivots
    // (iparm[13] == 0, e.g. 3C); -refine 0 trades linear-solve accuracy for
    // triangular-solve time and relies on the outer Newton test to absorb it.
    // The perturbed-pivot guard applies to the direct solve path (phase 33)
    // only, not to the `-krylov` phase-23 CGS path.
    void setRefine(int steps);

    // Ladruno WP-132 (TIMs F22): `system Pardiso -deterministic` /
    // `-cbwr <BRANCH>` — MKL Conditional Numerical Reproducibility for the
    // implicit static path. `branch` is an MKL_CBWR_* code (see
    // cbwrBranchFromName); the call does mkl_cbwr_set() NOW (at `system` time,
    // before PARDISO has run) and arms iparm(34) = the MKL thread count at
    // every symbolic phase. Returns 0 when CNR is in force afterwards, <0 when
    // MKL refused (the mode is PROCESS-WIDE; MKL refuses a change once its
    // BLAS/LAPACK dispatch is initialized, e.g. by an earlier eigen solve —
    // relaunch with the environment variable MKL_CBWR set).
    // `keepEnv` = 1 for the bare -deterministic flag: a branch already fixed by
    // the MKL_CBWR environment variable is kept rather than overridden.
    int setDeterministic(int branch, int keepEnv);
    // Name -> MKL_CBWR_* code (case-insensitive; "AVX2", "AVX2,STRICT", ...).
    // Returns -1 for an unknown name. Static and in this header so the Tcl /
    // Python parsers stay free of MKL headers.
    static int cbwrBranchFromName(const char *name);

    int sendSelf(int cTag, Channel &theChannel);
    int recvSelf(int cTag,
		 Channel &theChannel,
		 FEM_ObjectBroker &theBroker);
  protected:

  private:
	  PARDISOGenLinSOE *theSOE;

	  // Ladruno ADR-75 P1: factorization reuse. The stock prototype declared
	  // pt[64]/iparm as LOCALS of solve() and ran phases 11->22->33->-1 on EVERY
	  // call, so it re-did the METIS symbolic reorder + numeric factorization and
	  // then freed everything, every solve. The handle must persist across calls
	  // for reuse to be possible at all, so it lives here now.
	  void *pt[64];        // PARDISO internal handle — OPAQUE, never touch/copy
	  int   iparm[64];     // control array (was leaked via `new` each solve)
	  // Ladruno ADR-75 P1d: `mtype` is DERIVED from the SOE's matType at the
	  // symbolic phase (11 unsym / 2 SPD / -2 symmetric indefinite) and then
	  // cached here, so the storage format and the factorization mode cannot
	  // disagree — there is deliberately no setter. It must survive into the
	  // destructor for the phase -1 release, which is why it is a member.
	  int   mtype;         // 11 = real unsymmetric (matches the SOE's full CSR)
	  bool  init;          // true once phase 11 has run (=> phase -1 owed)
	  bool  needsSymbolic; // sparsity changed => redo the reorder
	  // Ladruno ADR-75 P1: the destructor MUST NOT dereference theSOE.
	  // ~LinearSOE() deletes theSolver, so by the time ~PARDISOGenLinSolver runs
	  // the SOE's derived destructor has ALREADY freed A/B/X/rowStartA/colA and
	  // the object is partially destroyed — reading it is use-after-free. Cache
	  // the order here and hand PARDISO dummy arrays for the release phase.
	  int   cachedN;       // matrix order, captured at the symbolic phase
	  int   reportStats;   // Ladruno ADR-75 P1k: -stats/-pardisoStats requested
	                       // -- printed after every phase-22 call, not latched
	                       // to "once per pattern" (a Newton run refactorizes
	                       // the SAME pattern repeatedly and TIMs PM-01 D26
	                       // wants every one of those logged).
	  int   maxRefinementSteps; // Ladruno WP-260a: iparm[7] (-refine <k>, default 2)

	  // ---- Ladruno ADR-75 P1e: factorization-preconditioned CGS ------------
	  int   krylovL;       // -krylov <digits>; 0 = off (eps_CGS = 10^-krylovL)
	  int   krylovK;       // Intel's K: 1 = LU-CGS (mtype 11), 2 = LL^T-CG
	                       // (mtype 2 ONLY — K=2 is documented for symmetric
	                       // POSITIVE DEFINITE). 0 = disabled for this mtype.
	  // haveFactors/factorsCurrent are NOT the same question, and conflating
	  // them is the silent-wrong-answer in this feature:
	  //   haveFactors    - some L/U exists in the handle (a preconditioner is
	  //                    available at all).
	  //   factorsCurrent - that L/U is of exactly the A now in the SOE.
	  // A CGS *win* returns a correct solution while leaving the STALE factors
	  // in place, so a later phase-33-only call would solve the previous
	  // tangent. factorsCurrent is what forbids that shortcut.
	  bool  haveFactors;
	  bool  factorsCurrent;
	  int   cgsCalls;      // phase-23 calls made
	  int   cgsWins;       // ...that were answered by CGS (no refactorization)
	  bool  cgsAdviceDone; // cgs_error 5 ("turn this off") reported once

	  // ---- Ladruno WP-132: deterministic (CNR) mode ------------------------
	  int   cnrBranch;     // -1 = off (default, byte-identical to before);
	                       // otherwise the MKL_CBWR_* code that was REQUESTED
	  bool  cnrInForce;    // mkl_cbwr_get() read back a CNR branch
	  bool  cnrNoticeDone; // the one-time runtime notice, per solver object
};

#endif

