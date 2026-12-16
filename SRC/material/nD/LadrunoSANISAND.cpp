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

// Ladruno: LadrunoSANISAND -- Manzari-Dafalias with settable, wired and echoed
// low-stress constants (p_residual, p_min). See LadrunoSANISAND.h for the design
// note and Ladruno_implementation/86_ladruno_sanisand_adr.md for the audit that
// motivated it.
//
// The underlying constitutive model is that of Alborz Ghofrani and Pedro Arduino
// (U. Washington), after Dafalias & Manzari (2004). Nothing in that model is
// changed here.
//
// Written: N. Mora-Bowen (Ladruno), 2026.

#include "LadrunoSANISAND.h"
#include "LadrunoSANISAND3D.h"            // Ladruno: written by stage S2
#include "LadrunoSANISANDPlaneStrain.h"   // Ladruno: written by stage S2
#include "LadrunoSANISANDKernelGlue.h"    // Ladruno WP-272: the extracted IntScheme-1 kernel

#include <Channel.h>
#include <FEM_ObjectBroker.h>
#include <OPS_Globals.h>                  // ops_InitialStateAnalysis (declared at OPS_Globals.h:75)
#include <classTags.h>                    // ND_TAG_LadrunoSANISAND{,3D,PlaneStrain} -- added by stage S3
#include <elementAPI.h>
#include <MaterialResponse.h>             // Ladruno (ADR-86b): the -maxSubsteps diagnostic response
#include <Information.h>
#include <Parameter.h>                   // Ladruno (ADR-92 P1): setParameter/updateParameter
#include <LadrunoMaterialStatus.h>        // Ladruno (ADR-86b): LADRUNO_MATERIAL_REFUSED
#include <LadrunoThreads.h>               // Ladruno WP-258: LadrunoOutputGuard, ladruno_inThreadedRegion
#include <atomic>                         // Ladruno WP-258
#include <mutex>                          // Ladruno WP-258

#include <string.h>
#include <math.h>
#include <cmath>                          // Ladruno WP-129: std::isfinite
#include <cstdio>                         // Ladruno WP-129: snprintf
#include <vector>                         // Ladruno WP-127: replay output
#include <string>                         // Ladruno WP-127
#include <limits>                         // Ladruno WP-127
#include <cctype>                         // Ladruno WP-151: tolower
#include <map>                            // Ladruno WP-278
#include <cstdlib>                        // Ladruno WP-279: std::getenv

// ===========================================================================
//  OPS parser
//
//    nDMaterial LadrunoSANISAND $tag $G0 $nu $e_init $Mc $c $lambda_c $e0 $ksi \
//        $P_atm $m $h0 $ch $nb $A0 $nd $z_max $cz $Rho                         \
//        <$IntScheme $TanType $JacoType $TolF $TolR>                           \
//        <-Presidual $pr> <-Pmin $pmin> <-honorTolR 0|1> <-maxSubsteps $n>     \
//        <-implex> <-implexControl $tol $reductionLimit> <-implexAlpha $a>      \
//        <-implexDt pseudo|strain|user <$dt>>                                   \
//        <-implexFloor implicit|accept|refuse> <-implexGuard on|off>            \
//        <-implexTrialGuard on|off> <-implexFlipAbsorb on|off>                  \
//        <-implexFactor fixed|control>                                          \
//        <-reversalTol $tol> <-reversalRel $ratio> <-flipAlphaIn init|vanilla>
//        <-cppmOnFail explicit|refuse> <-cppmHalvings $n> <-cppmLineSearch on|off>
//        <-cppmStart trial|explicit> <-cppmTangent vanilla|fixed> <-meFallback cppm|off>
//        (-flipAlphaIn default: init, since WP-112)
//
//  Ladruno WP-130 (TIMs F18(c)/(d)): BackwardEuler_CPPM (IntScheme 2) under a
//  global Newton. -cppmOnFail refuse makes a local Newton that cannot return
//  the increment REFUSE the update (LADRUNO_MATERIAL_REFUSED, so the element
//  cuts the step) instead of vanilla's silent explicit integration;
//  -cppmHalvings n (0..9, vanilla 9) bounds the recursive half-increment ladder
//  tried first (0 = refuse at once); -cppmLineSearch on backtracks the local
//  Newton on ||R||; -cppmStart explicit retries a failed local Newton once
//  from a 50-substep ForwardEuler guess before halving; -cppmTangent fixed (the
//  DEFAULT, owner decision) hands the element +d sigma/d eps under TanType 2 --
//  vanilla ManzariDafalias hands out its NEGATIVE; `-cppmTangent vanilla`
//  reproduces that, for reproduction only. -meFallback cppm (IntScheme 1 + -maxSubsteps > 0): when
//  ModifiedEuler hits the cap, the same increment goes to the CPPM, which
//  refuses rather than integrate explicitly; the update is refused only if both
//  fail. All default to vanilla (byte-identical); none is qualified with -implex.
//
//  Ladruno ADR-92 P2-9: -implexFactor picks HOW f is chosen. `fixed` (the
//  DEFAULT) is the clock ratio alpha*dt_{n+1}/dt_n and reaches no new
//  arithmetic at all; `control` keeps that as an upper bound and takes the
//  closed-form minimiser of ||sigma~(f) - sigma_impl|| at the first trial of
//  the step. It IS an -implex option and additionally REQUIRES -implexControl
//  (without a companion at the trial there is no sigma_impl to aim at).
//
//  Ladruno ADR-92 P2-7c / WP-112 (F14): -flipAlphaIn is NOT an -implex option.
//  `init` (the DEFAULT since WP-112) sets mAlpha_in := mAlpha_n
//  deterministically at the elastic->plastic stage flip; `vanilla` (opt-in
//  since WP-112; it was the P2-7c default) leaves mAlpha_in to
//  ManzariDafalias::integrate()'s own loading-reversal sign test. WP-112 moved
//  the default because that sign test reads the SIGN of
//  (alpha_n - alpha_in_n):Ce:d_eps with no magnitude guard, and after
//  elastic-stage holds the first factor is at round-off at most points, so the
//  direction of a round-off perturbation (e.g. MKL's thread count) picks the
//  branch -- TIMs F14 measured 1.511/1.824/1.824/1.489 kPa on the first push
//  step at 1/2/4/8 threads under `vanilla`, 1.824 on every count under `init`.
//  Live with -implex off exactly as on. -implexFlipAbsorb IS an -implex
//  option (refused without -implex, like -implexGuard): `off` (the DEFAULT)
//  leaves the flip committing nothing beyond mElastFlag's own effect on the
//  next real step; `on` additionally commits a zero-pseudo-time-increment
//  companion return AT the flip, absorbing whatever stress/back-stress drift
//  the flip itself introduces (measured up to implexError 0.239 on step 1
//  under OFF) into the committed state immediately rather than letting the
//  first real step absorb it.
//
//  Ladruno ADR-92 P2-5 / P2-5b: -reversalTol / -reversalRel are NOT IMPL-EX
//  options (neither has an "-implex" gate or sawImplexToken involvement) --
//  they repair a defect in ManzariDafalias::integrate() itself, so both are
//  active with -implex OFF exactly as with it ON. -reversalTol default
//  1.0e-10 (absolute strain; 0 disables it). -reversalRel default 0.05: a
//  SECOND, RELATIVE threshold scaled off the norm of the last COMMITTED
//  strain increment (mDEpsNormCommit), because a fixed absolute threshold
//  cannot separate a hold's noise from a real step when the noise floor
//  tracks the solver tolerance rather than machine round-off (0 disables the
//  relative part). The guard predicate is
//  ||d_eps|| < max(reversalTol, reversalRel * mDEpsNormCommit).
//
//  Ladruno ADR-92 P2: the P2-1 floor fallback, the P2-2 softening/reversal
//  guard, and the P2-6 trial-time graded fallback (-implexTrialGuard) all
//  DEFAULT ON (`implicit`, `on`, `on`) -- they are corrections to a measured
//  defect, not opt-in experiments -- and all three are reachable only under
//  -implex, so a deck without it stays byte-identical.
//
//  The first 18 positional doubles and the 5 positional optionals occupy the
//  SAME SLOTS as `nDMaterial ManzariDafalias`, so a deck migrates by renaming
//  the command. ONE default differs, deliberately, as of ADR-86b:
//
//      TanType  vanilla parser 0 (ELASTIC tangent) -> here 2 (CONSISTENT)
//
//  Rationale (ADR-90 GATE U, LEDGER_quirks): `ManzariDafalias3D::getTangent()`
//  returns `mCe` for TanType 0, so a deck that emits only the 18 positional
//  parameters hands `algorithm Newton` an elastic tangent -- modified Newton
//  with linear convergence, dressed as full Newton. It is invisible on a
//  zero-free-DOF material-point deck (there are no equations to iterate) and
//  cost ~7x of wall time on the first boundary-value problem this fork put the
//  material into. Vanilla `OPS_ManzariDafaliasMaterial` KEEPS its own default
//  of 0 (`ManzariDafalias.cpp:93`) -- it is not changed, because every existing
//  vanilla deck and golden file depends on it. So the two parsers now disagree
//  on this one slot, ON PURPOSE, and both say so.
//  `mCep_Consistent` is UNSYMMETRIC under non-associated flow: pair TanType 2
//  with an unsymmetric solver (`system Pardiso -matrixType 0`, UmfPack, ...).
//
//  ARGUMENT ARITHMETIC -- this parser deliberately does NOT compute
//  `numArgs - k` to decide how many optionals to read. `OPS_SAniSandMSMaterial`
//  (UANDESmaterials/SAniSandMS.cpp ~:134, ~:143) does, and its arithmetic is off
//  by one in two places, which SILENTLY DROPS TolF and TolR (ADR 86 section 7.1).
//  Instead every remaining token is consumed one at a time and classified, so the
//  count never has to be right. Hand-checked for 19..25 total args:
//    19 -> tag + 18 doubles,      0 positional optionals, all 5 defaulted
//    20 -> + IntScheme
//    21 -> + TanType
//    22 -> + JacoType
//    23 -> + TolF      (the leg SAniSandMS drops)
//    24 -> + TolR      (the leg SAniSandMS drops)
//    25 -> hard error: more than 5 positional optionals
//  and with flags mixed in, e.g. 22 = tag + 18 + IntScheme + "-Pmin" + $pmin.
// ===========================================================================

static int numLadrunoSANISANDMaterials = 0;

// Ladruno (ADR-86 PR-3): IntScheme numbers, re-declared here because
// ManzariDafalias's own INT_* macros are defined in ManzariDafalias.cpp (:38-49)
// and are therefore not visible outside that TU. Prefixed so they can never
// collide with the base's if that ever changes. Only the four this file needs.
// KEEP IN SYNC with ManzariDafalias.cpp:38-49 -- there is no compile-time link
// between the two, which is why schemeReachesModifiedEuler() spells out the
// dispatch it is asserting rather than trusting the names.
#define INT_LSANISAND_MAXENE_MFE      0    // ManzariDafalias INT_MAXENE_MFE
#define INT_LSANISAND_ModifiedEuler   1    // ManzariDafalias INT_ModifiedEuler
#define INT_LSANISAND_BackwardEuler   2    // ManzariDafalias INT_BackwardEuler -- Ladruno (WP-108)
#define INT_LSANISAND_RungeKutta45   45    // ManzariDafalias INT_RungeKutta45

void *
OPS_LadrunoSANISAND(void)
{
    // One-time authorship credit (this is NOT the parameter echo -- that one is
    // per construction and lives in the constructors; see ADR 86 section 4.4).
    if (numLadrunoSANISANDMaterials == 0)
        opserr << "LadrunoSANISAND nDMaterial - Ladruno subclass of ManzariDafalias "
               << "(model: A.Ghofrani, P.Arduino, U.Washington); settable p_residual/p_min. ADR 86.\n";
    numLadrunoSANISANDMaterials++;

    // Counted BEFORE the tag is consumed, and used ONLY for the minimum check.
    int numArgs = OPS_GetNumRemainingInputArgs();

    if (numArgs < 19) {
        opserr << "Want: nDMaterial LadrunoSANISAND tag? G0? nu? e_init? Mc? c? lambda_c? e0? ksi?"
               << " P_atm? m? h0? Ch? nb? A0? nd? z_max? cz? Rho?"
               << " <IntScheme? TanType? JacoType? TolF? TolR?>"
               << " <-Presidual pr?> <-pRe pre?> <-Pmin pmin?> <-honorTolR 0|1>"
               << " <-maxSubsteps n?>"
               << " <-implex> <-implexControl tol? reductionLimit?>"
               << " <-implexAlpha a?> <-implexDt pseudo|strain|user <dt?>>"     // Ladruno (ADR-92)
               << " <-implexFloor implicit|accept|refuse> <-implexGuard on|off>" // Ladruno ADR-92 P2
               << " <-implexTrialGuard on|off> <-implexFlipAbsorb on|off>"      // Ladruno ADR-92 P2-6/P2-7c
               << " <-implexFactor fixed|control|controlIter>"                              // Ladruno ADR-92 P2-9
               << " <-reversalTol tol?> <-reversalRel ratio?>"                  // Ladruno ADR-92 P2-5/P2-5b
               << " <-flipAlphaIn init|vanilla (default init)>"                 // Ladruno WP-112 (F14)
               << " <-cppmOnFail explicit|refuse> <-cppmHalvings 0..9>"          // Ladruno WP-130
               << " <-cppmLineSearch on|off> <-cppmStart trial|explicit>"       // Ladruno WP-130
               << " <-cppmTangent fixed|vanilla>"                                // Ladruno WP-130
               << " <-meFallback cppm|off>"                                      // Ladruno WP-130
               << " <-dualTangent [on|off] (default: on, with a safe first step, where it can act; off accepted anywhere, WP-278)>"  // Ladruno WP-272, WP-278
               << " <-errFloor sigRef?> <-alphaBoundTol kappa?> <-alphaEntryTol kappaEntry?> <-alphaProject 0|1>"  // Ladruno WP-129
               << " <-sasAlphaIn reseat|bracket|stale> <-sasErrorVars full|stress>"   // Ladruno WP-129
               << " <-sasHFloor cA?> <-sasReseatHyst cRev?> <-sasSoftCap kappa?>"     // Ladruno WP-151
               << " (-errFloor .. -sasSoftCap: IntScheme 129 = SAS-ME only)"         // Ladruno WP-129/151
               << endln;
        return 0;
    }

    int    tag;
    double dData[18];
    double oData[5];

    oData[0] = 1;          // IntScheme   ) slots identical to
    // Ladruno (ADR-86b): TanType default 0 -> 2. This is the ONE positional
    // default that differs from OPS_ManzariDafaliasMaterial, and it differs on
    // purpose -- see the long note at the head of this parser. 0 = mCe
    // (ELASTIC), 1 = mCep, 2 = mCep_Consistent.
    oData[1] = 2;          // TanType     ) OPS_ManzariDafaliasMaterial's,
    oData[2] = 1;          // JacoType    ) and all but TanType carry the
    oData[3] = 1.0e-7;     // TolF        ) same DEFAULT too
    oData[4] = 1.0e-7;     // TolR        )

    double presidual = 0.0;    // Ladruno: default -- a cohesionless sand has no cohesion
    double preElastic = 0.0;   // Ladruno (ADR-93 II.1): default OFF -- no stiffness floor,
                               //          so every pre-ADR-93 deck is byte-identical
    bool   sawPreElastic = false;   // Ladruno (ADR-93 II.1): a REPEATED -pRe is REFUSED,
                               //          not silently last-wins -- the echo prints ONE
                               //          value and a reader could not see which won
    double pmin      = -1.0;   // Ladruno: sentinel -- resolve to 1.0e-3 * P_atm in the ctor
    int    honorTolR = 0;      // Ladruno: default = vanilla's hardcoded ModifiedEuler
                               //          substep tolerance 1e-4 (ADR-86 PR-3)
    int    maxSubsteps = 0;    // Ladruno (ADR-86b): 0 = UNCAPPED = vanilla, so every
                               //          existing deck is byte-identical
    double reversalTol = 1.0e-10;   // Ladruno ADR-92 P2-5: default catches only
                               //          round-off noise (1e-12..1e-16); 0 disables
    double reversalRel  = 0.05;     // Ladruno ADR-92 P2-5b: default relative floor,
                               //          scaled off the last COMMITTED strain
                               //          increment; 0 disables the relative part
    int    flipAlphaInMode = 0;     // Ladruno WP-112 (F14): 0 = init (DEFAULT), 1 = vanilla
                               //          (opt-in; the P2-7c default). Matches
                               //          LadrunoSANISAND::FLIP_ALPHA_IN_*, which is
                               //          `protected` and therefore not nameable here.
    // Ladruno WP-130 (TIMs F18(c)/(d)): every default reproduces vanilla's
    // BackwardEuler_CPPM control flow, so an existing deck is byte-identical.
    int    cppmOnFail    = 0;       // 0 = explicit (vanilla), 1 = refuse
    int    cppmHalvings  = 9;       // vanilla: mMaxSubStep 10 -> up to 9 halvings
    int    cppmLineSearch = 0;      // 0 = off (vanilla full Newton step)
    int    meFallback    = 0;       // 0 = off, 1 = cppm
    int    cppmStart     = 0;       // 0 = trial (vanilla), 1 = explicit guess
    int    cppmTangent   = 1;       // 1 = fixed, the DEFAULT (owner decision, WP-130);
                                    // 0 = vanilla (sign-flipped), explicit opt-out
    bool   sawCppmTangent = false;  // given explicitly (only then validated)
    int    dualTangent   = 0;       // Ladruno WP-272: -dualTangent [on|off] as GIVEN; WP-278: when not
                                    // given, on where it can act (decided after construction)
    bool   sawDualTangent = false;  // Ladruno WP-272
    // Review round 1 (#868): EVERY WP-130 flag is validated on having been
    // GIVEN, not on its value -- an explicitly given default ("-cppmOnFail
    // explicit" on IntScheme 1) is still a flag that cannot act, and is refused.
    bool   sawOnFail = false, sawHalvings = false, sawLS = false, sawStart = false,
           sawMEFallback = false;
    bool   sawCPPMToken  = false;   // any of the four given explicitly

    // Ladruno (ADR-92 P1): every default here is "IMPL-EX off", which is what
    // makes an existing SANISAND deck byte-identical.
    LadrunoImplexOptions implexOpt;                                             // Ladruno (ADR-92)
    // Tracked explicitly rather than inferred from "is any field non-default":
    // `-implexAlpha 1.0` and `-implexDt pseudo` written WITHOUT -implex are
    // default-valued, and inferring would let exactly those two slip past the
    // check that refuses an option nothing will read.
    bool sawImplexToken = false;                                                // Ladruno (ADR-92)
    LadrunoSasOptions sasOpt;                                                   // Ladruno WP-129
    bool sawSasToken = false;                                                   // Ladruno WP-129
    bool sawReversalToken = false;                                              // Ladruno WP-129

    int numData = 1;
    if (OPS_GetIntInput(&numData, &tag) != 0) {
        opserr << "WARNING invalid nDMaterial LadrunoSANISAND material tag" << endln;
        return 0;
    }

    numData = 18;
    if (OPS_GetDoubleInput(&numData, dData) != 0) {
        opserr << "WARNING invalid material data for nDMaterial LadrunoSANISAND material with tag: "
               << tag << endln;
        return 0;
    }

    // --- remaining tokens: positional optionals first, then `-flag` keywords ---
    int  nPos     = 0;
    bool seenFlag = false;

    while (OPS_GetNumRemainingInputArgs() > 0) {

        const char *rawArg = OPS_GetString();   // consumes exactly one token in every backend
        if (rawArg == 0)                        // classic-Tcl backend returns 0 when exhausted
            break;

        // Copy immediately: the openseespy backend returns a pointer into a
        // temporary that it has already Py_DECREF'd, and it returns the literal
        // "Invalid String Input!" (having still consumed the token) whenever the
        // argument is a number rather than a string.
        char argTok[64];
        int  ic = 0;
        while (ic < 63 && rawArg[ic] != '\0') { argTok[ic] = rawArg[ic]; ic++; }
        argTok[ic] = '\0';

        if (strcmp(argTok, "-Presidual") == 0 || strcmp(argTok, "-presidual") == 0) {
            seenFlag = true;
            numData  = 1;
            if (OPS_GetDoubleInput(&numData, &presidual) != 0) {
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                       << ": -Presidual wants one value" << endln;
                return 0;
            }
            if (presidual < 0.0) {
                // A negative would collide with the -Pmin sentinel convention and
                // is physically meaningless (it is an apparent cohesion).
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                       << ": -Presidual must be >= 0 (got " << presidual
                       << "). p_residual is an apparent cohesion c = p_r*tan(phi)." << endln;
                return 0;
            }
        }
        // Ladruno (ADR-93 II.1): the ELASTIC-ONLY confinement floor.
        // `-Pelastic` is accepted as a synonym because that is the spelling the
        // ADR-93 decision memo (_adr93_decision_2026-09-07.md, D2) wrote down
        // before the flag was built; `-pRe` is the name the parameter carries in
        // the ADR text itself (`p_r,e`) and in the numpy oracle, and is the one
        // the echo, Print and the guide use.
        else if (strcmp(argTok, "-pRe") == 0 || strcmp(argTok, "-pre") == 0 ||
                 strcmp(argTok, "-Pre") == 0 || strcmp(argTok, "-PRe") == 0 ||
                 strcmp(argTok, "-Pelastic") == 0 || strcmp(argTok, "-pelastic") == 0) {
            seenFlag = true;
            // Ladruno (ADR-93 II.1, blue-team SHOULD-4): a SECOND -pRe is refused.
            // Every other flag in this parser silently last-wins, which is
            // survivable for a diagnostic switch; it is not for a constitutive
            // constant, because the echo prints exactly one value and a deck that
            // says `-pRe 1 ... -pRe 5` reads as if it asked for 1.
            if (sawPreElastic) {
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                       << ": -pRe (or a synonym) given more than once. It is a"
                          " constitutive constant, not a switch -- the echo can only"
                          " report one value, so a silent last-wins would misreport"
                          " the material. Give it once." << endln;
                return 0;
            }
            sawPreElastic = true;
            numData  = 1;
            if (OPS_GetDoubleInput(&numData, &preElastic) != 0) {
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                       << ": -pRe wants one value (the elastic-only confinement floor,"
                          " in this deck's stress units)" << endln;
                return 0;
            }
            if (preElastic < 0.0) {
                // A stiffness floor below zero is not "a smaller floor": it lowers
                // the modulus argument below the stress and, past -p, pins the whole
                // model at m_Pmin. Refuse, the same way -Presidual refuses.
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                       << ": -pRe must be >= 0 (got " << preElastic
                       << "). It is a STIFFNESS floor: G, K ~ sqrt(max(p + pRe, p_min)/P_atm)."
                          " It adds NO strength -- use -Presidual for that." << endln;
                return 0;
            }
            // Ladruno (ADR-93 II.1, blue-team SHOULD-4): an UPPER sanity bound, as a
            // warning and not a refusal. Unlike -Presidual (which the yield surface
            // bounds), the floor perturbs G at EVERY confinement by
            // sqrt((p + pRe)/p), so a large value does not "floor the ring" -- it
            // stiffens the whole model. WP-106 measured 1 kPa (= 0.01*P_atm) as
            // already a 7 % move on G at the live ring; 0.1*P_atm is an order of
            // magnitude above anything it measured, so that is where the warning
            // starts. dData[8] is P_atm (positional 9).
            if (preElastic > 0.1 * dData[8]) {
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                       << ": -pRe = " << preElastic << " is above 0.1*P_atm = "
                       << 0.1 * dData[8] << ". The floor is NOT local to the"
                          " free-surface ring -- it multiplies G, K by"
                          " sqrt((p + pRe)/p) at every Gauss point (a factor "
                       << sqrt((dData[8] + preElastic) / dData[8])
                       << " at p = P_atm itself), and it shortens the explicit"
                          " critical dt in the same proportion. Accepted; declare it."
                       << endln;
            }
        }
        else if (strcmp(argTok, "-Pmin") == 0 || strcmp(argTok, "-pmin") == 0) {
            seenFlag = true;
            numData  = 1;
            if (OPS_GetDoubleInput(&numData, &pmin) != 0) {
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                       << ": -Pmin wants one value" << endln;
                return 0;
            }
            if (pmin <= 0.0) {
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                       << ": -Pmin must be > 0 (got " << pmin
                       << "). Omit the flag to get the default 1.0e-3*P_atm." << endln;
                return 0;
            }
        }
        else if (strcmp(argTok, "-honorTolR") == 0 || strcmp(argTok, "-honortolr") == 0) {
            seenFlag = true;
            numData  = 1;
            if (OPS_GetIntInput(&numData, &honorTolR) != 0) {
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                       << ": -honorTolR wants 0 or 1" << endln;
                return 0;
            }
            if (honorTolR != 0 && honorTolR != 1) {
                // Ladruno (ADR-86 PR-3): the seam is wired now, but it is a BOOLEAN
                // seam -- the base member it drives is a `bool`, so 2 and -1 would
                // both silently mean 1. Refuse them rather than quietly widening.
                // (PR-1 refused every value but 0, because the seam did not exist
                // yet and a flag that claims to have done something it did not do is
                // the exact defect class this ADR exists to fix. PR-2 opened the seam
                // in vanilla; PR-3 connects it, so 1 is now a real request.)
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                       << ": -honorTolR wants 0 or 1 (got " << honorTolR
                       << "). 0 = vanilla's hardcoded ModifiedEuler substep tolerance"
                       << " 1e-4; 1 = honour this deck's TolR." << endln;
                return 0;
            }
        }
        else if (strcmp(argTok, "-maxSubsteps") == 0 || strcmp(argTok, "-maxsubsteps") == 0) {
            // Ladruno (ADR-86b): the substep-COUNT cap on ModifiedEuler.
            seenFlag = true;
            numData  = 1;
            if (OPS_GetIntInput(&numData, &maxSubsteps) != 0) {
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                       << ": -maxSubsteps wants one non-negative integer" << endln;
                return 0;
            }
            if (maxSubsteps < 0) {
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                       << ": -maxSubsteps must be >= 0 (got " << maxSubsteps
                       << "). 0 means UNCAPPED, which is vanilla's behaviour." << endln;
                return 0;
            }
        }
        // Ladruno ADR-92 P2-5: NOT an IMPL-EX option -- no sawImplexToken, no
        // -implex gate. It repairs ManzariDafalias::integrate() itself (the
        // unconditional loading-reversal reset on a strain increment whose
        // sign is round-off noise), so it is live with -implex off exactly as
        // with it on.
        else if (strcmp(argTok, "-reversalTol") == 0 || strcmp(argTok, "-reversaltol") == 0) {
            seenFlag = true;
            sawReversalToken = true;   // Ladruno WP-129
            numData  = 1;
            if (OPS_GetDoubleInput(&numData, &reversalTol) != 0) {
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                       << ": -reversalTol wants one value" << endln;
                return 0;
            }
            if (reversalTol < 0.0) {
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                       << ": -reversalTol must be >= 0 (got " << reversalTol
                       << "). It is an absolute strain threshold below which"
                          " integrate()'s loading-reversal reset is treated as round-off"
                          " noise and undone; 0 disables the guard." << endln;
                return 0;
            }
        }
        // Ladruno ADR-92 P2-5b: same non-gated rule as -reversalTol above --
        // this is the RELATIVE half of the same guard, not an IMPL-EX option.
        else if (strcmp(argTok, "-reversalRel") == 0 || strcmp(argTok, "-reversalrel") == 0) {
            seenFlag = true;
            sawReversalToken = true;   // Ladruno WP-129
            numData  = 1;
            if (OPS_GetDoubleInput(&numData, &reversalRel) != 0) {
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                       << ": -reversalRel wants one value" << endln;
                return 0;
            }
            if (reversalRel < 0.0) {
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                       << ": -reversalRel must be >= 0 (got " << reversalRel
                       << "). It scales a SECOND, relative reversal-noise threshold off"
                          " the norm of the last COMMITTED strain increment (a fixed"
                          " absolute threshold cannot separate a hold's noise from a real"
                          " step once the noise floor tracks the solver tolerance); 0"
                          " disables the relative part and leaves -reversalTol's absolute"
                          " test unchanged." << endln;
                return 0;
            }
        }
        // Ladruno ADR-92 P2-7c / WP-112: NOT an -implex option either -- see
        // the parser comment block above. `init` (the DEFAULT since WP-112)
        // sets mAlpha_in := mAlpha_n deterministically at the elastic->plastic
        // stage flip; `vanilla` (opt-in) leaves the base's own
        // loading-reversal sign test alone.
        // Ladruno WP-130 (TIMs F18(c)/(d)): BackwardEuler_CPPM under a global
        // Newton, and the ModifiedEuler -> CPPM per-point fallback. Validated
        // against IntScheme / -maxSubsteps / -implex after the loop.
        else if (strcmp(argTok, "-cppmOnFail") == 0 || strcmp(argTok, "-cppmonfail") == 0 ||
                 strcmp(argTok, "-cppmLineSearch") == 0 || strcmp(argTok, "-cppmlinesearch") == 0 ||
                 strcmp(argTok, "-meFallback") == 0 || strcmp(argTok, "-mefallback") == 0 ||
                 strcmp(argTok, "-cppmStart") == 0 || strcmp(argTok, "-cppmstart") == 0 ||
                 strcmp(argTok, "-cppmTangent") == 0 || strcmp(argTok, "-cppmtangent") == 0) {
            seenFlag = true;
            sawCPPMToken = true;
            const char *rawMode = OPS_GetString();
            char modeTok[32];
            int  mc = 0;
            while (rawMode != 0 && mc < 31 && rawMode[mc] != '\0') { modeTok[mc] = rawMode[mc]; mc++; }
            modeTok[mc] = '\0';
            bool ok = true;
            const bool isOnFail = (strcmp(argTok, "-cppmOnFail") == 0 || strcmp(argTok, "-cppmonfail") == 0);
            const bool isLS     = (strcmp(argTok, "-cppmLineSearch") == 0 || strcmp(argTok, "-cppmlinesearch") == 0);
            const bool isStart  = (strcmp(argTok, "-cppmStart") == 0 || strcmp(argTok, "-cppmstart") == 0);
            const bool isTan    = (strcmp(argTok, "-cppmTangent") == 0 || strcmp(argTok, "-cppmtangent") == 0);
            if (isOnFail) {                                                            // -cppmOnFail
                sawOnFail = true;
                if (strcmp(modeTok, "explicit") == 0)     cppmOnFail = 0;
                else if (strcmp(modeTok, "refuse") == 0)  cppmOnFail = 1;
                else ok = false;
                if (!ok)
                    opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                           << ": -cppmOnFail wants explicit|refuse, got '" << modeTok
                           << "'. explicit (the DEFAULT, vanilla) integrates an increment"
                              " the CPPM's local Newton cannot return EXPLICITLY, after up"
                              " to 2^(cppmHalvings) recursive halvings, and reports success;"
                              " refuse returns LADRUNO_MATERIAL_REFUSED instead, so the"
                              " element forwards it and the global step is cut." << endln;
            } else if (isTan) {                                                        // -cppmTangent
                sawCppmTangent = true;
                if (strcmp(modeTok, "fixed") == 0)        cppmTangent = 1;
                else if (strcmp(modeTok, "vanilla") == 0) cppmTangent = 0;
                else ok = false;
                if (!ok)
                    opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                           << ": -cppmTangent wants vanilla|fixed, got '" << modeTok
                           << "'. fixed (the DEFAULT since WP-130) hands the element the"
                              " sign-corrected CPPM tangent +CSigma under TanType 2 (right"
                              " sign, not the fully consistent tangent);"
                              " vanilla reproduces ManzariDafalias' WRONG SIGN (opt-out,"
                              " for reproduction only)." << endln;
            } else if (isStart) {                                                      // -cppmStart
                sawStart = true;
                if (strcmp(modeTok, "explicit") == 0)   cppmStart = 1;
                else if (strcmp(modeTok, "trial") == 0) cppmStart = 0;
                else ok = false;
                if (!ok)
                    opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                           << ": -cppmStart wants trial|explicit, got '" << modeTok
                           << "'. trial (the DEFAULT, vanilla) starts the CPPM's local Newton"
                              " from the elastic trial only; explicit retries it once from a"
                              " 50-substep ForwardEuler guess before halving." << endln;
            } else if (isLS) {                                                         // -cppmLineSearch
                sawLS = true;
                if (strcmp(modeTok, "on") == 0)       cppmLineSearch = 1;
                else if (strcmp(modeTok, "off") == 0) cppmLineSearch = 0;
                else ok = false;
                if (!ok)
                    opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                           << ": -cppmLineSearch wants on|off, got '" << modeTok << "'" << endln;
            } else {                                                                   // -meFallback
                sawMEFallback = true;
                if (strcmp(modeTok, "cppm") == 0)     meFallback = 1;
                else if (strcmp(modeTok, "off") == 0) meFallback = 0;
                else ok = false;
                if (!ok)
                    opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                           << ": -meFallback wants cppm|off, got '" << modeTok
                           << "'. cppm hands an increment on which ModifiedEuler hit"
                              " -maxSubsteps to BackwardEuler_CPPM and refuses only if"
                              " that fails too (TIMs F10b(b))." << endln;
            }
            if (!ok)
                return 0;
        }
        // Ladruno WP-272: -dualTangent [on|off] (a bare flag means on). Validated
        // after the loop: IntScheme 1, TanType 2, not with -implex.
        else if (strcmp(argTok, "-dualTangent") == 0 || strcmp(argTok, "-dualtangent") == 0) {
            seenFlag = true;
            if (sawDualTangent) {
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                       << ": -dualTangent given more than once. Give it once." << endln;
                return 0;
            }
            sawDualTangent = true;
            dualTangent = 1;
            if (OPS_GetNumRemainingInputArgs() > 0) {
                const char *rawMode = OPS_GetString();
                // 32, not 16: openseespy hands a NUMBER back as the 21-character
                // "Invalid String Input!", which a 16-byte copy truncated, so
                // `-dualTangent 1` from Python fell through to the positional check
                char modeTok[32];
                int  mc = 0;
                while (rawMode != 0 && mc < 31 && rawMode[mc] != '\0') { modeTok[mc] = rawMode[mc]; mc++; }
                modeTok[mc] = '\0';
                if (strcmp(modeTok, "on") == 0 || strcmp(modeTok, "1") == 0)       dualTangent = 1;
                else if (strcmp(modeTok, "off") == 0 || strcmp(modeTok, "0") == 0) dualTangent = 0;
                else if (strcmp(modeTok, "Invalid String Input!") == 0) {
                    // openseespy hands a NUMBER back as this literal (token consumed):
                    // `-dualTangent 1` / `0` from Python
                    OPS_ResetCurrentInputArg(-1);
                    int v = 1, one = 1;
                    if (OPS_GetIntInput(&one, &v) != 0 || (v != 0 && v != 1)) {
                        opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                               << ": -dualTangent wants on|off (or 1|0)" << endln;
                        return 0;
                    }
                    dualTangent = v;
                }
                else OPS_ResetCurrentInputArg(-1);   // not ours: the next flag
            }
        }
        else if (strcmp(argTok, "-cppmHalvings") == 0 || strcmp(argTok, "-cppmhalvings") == 0) {
            seenFlag = true;
            sawCPPMToken = true;
            sawHalvings = true;
            numData  = 1;
            if (OPS_GetIntInput(&numData, &cppmHalvings) != 0 || cppmHalvings < 0 || cppmHalvings > 9) {
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                       << ": -cppmHalvings wants an integer in 0..9 (9 = vanilla: up to"
                          " 2^9 = 512 recursive half-increments, each a 19-unknown Newton;"
                          " 0 = no halving, the local Newton gets ONE try)" << endln;
                return 0;
            }
        }
        else if (strcmp(argTok, "-flipAlphaIn") == 0 || strcmp(argTok, "-flipalphain") == 0) {
            seenFlag = true;
            const char *rawMode = OPS_GetString();
            if (rawMode == 0) {
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                       << ": -flipAlphaIn wants init|vanilla" << endln;
                return 0;
            }
            char modeTok[32];
            int  mc = 0;
            while (mc < 31 && rawMode[mc] != '\0') { modeTok[mc] = rawMode[mc]; mc++; }
            modeTok[mc] = '\0';

            if (strcmp(modeTok, "init") == 0)
                flipAlphaInMode = 0;   // LadrunoSANISAND::FLIP_ALPHA_IN_INIT
            else if (strcmp(modeTok, "vanilla") == 0)
                flipAlphaInMode = 1;   // LadrunoSANISAND::FLIP_ALPHA_IN_VANILLA
            else {
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                       << ": -flipAlphaIn wants init|vanilla, got '" << modeTok
                       << "'. init (the DEFAULT, WP-112) sets mAlpha_in := mAlpha_n"
                          " deterministically at the elastic->plastic stage flip (the"
                          " reference IS the current back-stress; h -> infinity"
                          " initially); vanilla leaves ManzariDafalias's own"
                          " loading-reversal sign test to decide mAlpha_in, which"
                          " reads the SIGN of (alpha - alpha_in):Ce:d_eps and so is"
                          " decided by round-off wherever that difference is at"
                          " round-off (e.g. after elastic-stage holds) -- the first"
                          " plastic step then depends on the MKL thread count"
                          " (TIMs F14). Pass vanilla only to reproduce real"
                          " ManzariDafalias." << endln;
                return 0;
            }
        }
        // Ladruno ADR-92 P2-7c: the flip's own drift-absorption toggle. IS an
        // -implex option (refused without -implex, like -implexGuard).
        else if (strcmp(argTok, "-implexFlipAbsorb") == 0 || strcmp(argTok, "-implexflipabsorb") == 0) {
            seenFlag = true;
            sawImplexToken = true;
            const char *rawMode = OPS_GetString();
            if (rawMode == 0) {
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                       << ": -implexFlipAbsorb wants on|off" << endln;
                return 0;
            }
            char modeTok[32];
            int  mc = 0;
            while (mc < 31 && rawMode[mc] != '\0') { modeTok[mc] = rawMode[mc]; mc++; }
            modeTok[mc] = '\0';

            if (strcmp(modeTok, "on") == 0)
                implexOpt.flipAbsorb = true;
            else if (strcmp(modeTok, "off") == 0)
                implexOpt.flipAbsorb = false;
            else {
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                       << ": -implexFlipAbsorb wants on|off, got '" << modeTok
                       << "'. OFF (the DEFAULT) leaves the elastic->plastic stage"
                          " flip committing nothing beyond mElastFlag's own effect"
                          " on the next real step; ON additionally commits a"
                          " zero-pseudo-time-increment companion return AT the"
                          " flip, absorbing whatever drift the flip itself"
                          " introduces into the committed state immediately." << endln;
                return 0;
            }
        }
        // Ladruno ADR-92 P2-9: how f is CHOSEN. IS an -implex option (refused
        // without -implex, like -implexGuard) and additionally requires
        // -implexControl, which setLadrunoImplexOptions() enforces -- the
        // parser cannot, because -implexControl may legally follow this token
        // on the same command line.
        else if (strcmp(argTok, "-implexFactor") == 0 || strcmp(argTok, "-implexfactor") == 0) {
            seenFlag = true;
            sawImplexToken = true;
            const char *rawMode = OPS_GetString();
            if (rawMode == 0) {
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                       << ": -implexFactor wants fixed|control|controlIter" << endln;
                return 0;
            }
            char modeTok[32];
            int  mc = 0;
            while (mc < 31 && rawMode[mc] != '\0') { modeTok[mc] = rawMode[mc]; mc++; }
            modeTok[mc] = '\0';

            if (strcmp(modeTok, "fixed") == 0)
                implexOpt.factorMode = LadrunoImplexOptions::FACTOR_FIXED;
            else if (strcmp(modeTok, "control") == 0)
                implexOpt.factorMode = LadrunoImplexOptions::FACTOR_CONTROL;
            else if (strcmp(modeTok, "controlIter") == 0 || strcmp(modeTok, "controliter") == 0)
                implexOpt.factorMode = LadrunoImplexOptions::FACTOR_CONTROL_ITER;   // the priced alternative
            else {
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                       << ": -implexFactor wants fixed|control|controlIter, got '" << modeTok
                       << "'. fixed (the DEFAULT) takes f = alpha*dt_{n+1}/dt_n, the"
                          " clock ratio, with the P2-2 guard knocking it to zero on a"
                          " bad committed predecessor -- byte-identical to every build"
                          " before ADR-92 P2-9; control keeps that value as an UPPER"
                          " BOUND and picks, at the first trial of the step, the f that"
                          " minimises ||sigma~(f) - sigma_impl|| in closed form"
                          " (f* = clamp((A:B)/(B:B), 0, f_max), A = sigma_n + Ce:d_eps -"
                          " sigma_impl, B = Ce:d_eps_p(n)) -- it needs -implexControl,"
                          " which is what supplies sigma_impl at the trial." << endln;
                return 0;
            }
        }
        // ------------------------------------------------------------------
        //  Ladruno (ADR-92 P1): the IMPL-EX flags.
        //
        //  Parsed here, VALIDATED in setLadrunoImplexOptions() -- the checks
        //  need mScheme and mMaxSubsteps, which only exist once the material is
        //  built, and a clone must not be able to smuggle past a rule the deck
        //  was refused (the sanitiseLadrunoInputs argument, one level up).
        // ------------------------------------------------------------------
        else if (strcmp(argTok, "-implex") == 0 || strcmp(argTok, "-implEx") == 0 ||
                 strcmp(argTok, "-implEX") == 0) {
            seenFlag = true;
            sawImplexToken    = true;
            implexOpt.enabled = true;
        }
        else if (strcmp(argTok, "-implexControl") == 0 || strcmp(argTok, "-implexcontrol") == 0) {
            seenFlag = true;
            sawImplexToken    = true;
            implexOpt.control = true;
            numData = 1;
            if (OPS_GetDoubleInput(&numData, &implexOpt.errorTol) != 0) {
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                       << ": -implexControl wants two values: $tol $reductionLimit" << endln;
                return 0;
            }
            numData = 1;
            if (OPS_GetDoubleInput(&numData, &implexOpt.reductionLimit) != 0) {
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                       << ": -implexControl wants two values: $tol $reductionLimit" << endln;
                return 0;
            }
            if (implexOpt.errorTol <= 0.0) {
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                       << ": -implexControl tolerance must be > 0 (got " << implexOpt.errorTol
                       << "). P0 measured the extrapolation error at 5e-4 (nominal increment)"
                       << " to 1.26 (p0 = 5 kPa at 5e-4); measured 2026-09-06"
                       << " (_adr92_p1_bvp_gate_rerun.md sweep) -- 0.05 fails on reach, 0.1 is"
                       << " the tightest tolerance that beats the implicit control's depth"
                       << " under 5% mean deviation, and is now the default."
                       << endln;
                return 0;
            }
            if (implexOpt.reductionLimit <= 0.0 || implexOpt.reductionLimit > 1.0) {
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                       << ": -implexControl reductionLimit must be in (0, 1] (got "
                       << implexOpt.reductionLimit
                       << "). It is the floor below which the material stops refusing,"
                          " as a fraction of the MAGNITUDE of the first non-zero dt seen"
                          " (Ladruno ADR-92 fix, red/blue B2: it is a magnitude on both"
                          " sides of the test now, so a settlement-driven deck arms it)."
                       << endln;
                return 0;
            }
        }
        else if (strcmp(argTok, "-implexAlpha") == 0 || strcmp(argTok, "-implexalpha") == 0) {
            seenFlag = true;
            sawImplexToken = true;
            numData  = 1;
            if (OPS_GetDoubleInput(&numData, &implexOpt.alpha) != 0) {
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                       << ": -implexAlpha wants one value" << endln;
                return 0;
            }
            if (implexOpt.alpha < 0.0) {
                // A negative alpha extrapolates BACKWARDS along the plastic flow.
                // There is no reading of IMPL-EX in which that is what the deck
                // meant, and it would silently manufacture an unloading history.
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                       << ": -implexAlpha must be >= 0 (got " << implexOpt.alpha
                       << "). It scales the extrapolation of the committed plastic-strain"
                          " increment; 1.0 is the standard IMPL-EX, 0.0 disables the"
                          " extrapolation and leaves a purely elastic predictor." << endln;
                return 0;
            }
        }
        else if (strcmp(argTok, "-implexDt") == 0 || strcmp(argTok, "-implexdt") == 0) {
            seenFlag = true;
            sawImplexToken = true;
            const char *rawMode = OPS_GetString();
            if (rawMode == 0) {
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                       << ": -implexDt wants one of pseudo|strain|user" << endln;
                return 0;
            }
            char modeTok[32];
            int  mc = 0;
            while (mc < 31 && rawMode[mc] != '\0') { modeTok[mc] = rawMode[mc]; mc++; }
            modeTok[mc] = '\0';

            if (strcmp(modeTok, "pseudo") == 0) {
                implexOpt.dtSource = LadrunoImplexOptions::DT_PSEUDO;
            }
            else if (strcmp(modeTok, "strain") == 0) {
                implexOpt.dtSource = LadrunoImplexOptions::DT_STRAIN;
            }
            else if (strcmp(modeTok, "user") == 0) {
                implexOpt.dtSource = LadrunoImplexOptions::DT_USER;
                numData = 1;
                if (OPS_GetDoubleInput(&numData, &implexOpt.dtUser) != 0) {
                    opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                           << ": -implexDt user wants the value after it: -implexDt user $dt"
                           << endln;
                    return 0;
                }
                if (implexOpt.dtUser < 0.0) {
                    opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                           << ": -implexDt user $dt must be >= 0 (got " << implexOpt.dtUser
                           << ")." << endln;
                    return 0;
                }
            }
            else {
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                       << ": -implexDt wants pseudo|strain|user, got '" << modeTok << "'."
                       << " pseudo = ops_Dt (the default); strain = the norm of the strain"
                          " increment; user = a fixed value given after the keyword." << endln;
                return 0;
            }
        }
        // Ladruno ADR-92 P2-1: what -implexControl does at the reduction floor.
        else if (strcmp(argTok, "-implexFloor") == 0 || strcmp(argTok, "-implexfloor") == 0) {
            seenFlag = true;
            sawImplexToken = true;
            const char *rawMode = OPS_GetString();
            if (rawMode == 0) {
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                       << ": -implexFloor wants one of implicit|accept|refuse" << endln;
                return 0;
            }
            char modeTok[32];
            int  mc = 0;
            while (mc < 31 && rawMode[mc] != '\0') { modeTok[mc] = rawMode[mc]; mc++; }
            modeTok[mc] = '\0';

            if (strcmp(modeTok, "implicit") == 0)
                implexOpt.floorMode = LadrunoImplexOptions::FLOOR_IMPLICIT;
            else if (strcmp(modeTok, "accept") == 0)
                implexOpt.floorMode = LadrunoImplexOptions::FLOOR_ACCEPT;
            else if (strcmp(modeTok, "refuse") == 0)
                implexOpt.floorMode = LadrunoImplexOptions::FLOOR_REFUSE;
            else {
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                       << ": -implexFloor wants implicit|accept|refuse, got '" << modeTok
                       << "'. implicit (the DEFAULT) delivers the COMPANION's stress at that"
                          " Gauss point for that step under the frozen Ce, so the committed"
                          " state cannot carry an O(1) error; accept is the pre-P2 behaviour"
                          " (commit the extrapolation whatever its error, which ADR 93's"
                          " 2026-09-07 census measured feeding a self-sustaining"
                          " gap-closing loop); refuse returns LADRUNO_MATERIAL_REFUSED at"
                          " the floor too -- an honest wall." << endln;
                return 0;
            }
        }
        // Ladruno ADR-92 P2-2: the softening / reversal guard.
        else if (strcmp(argTok, "-implexGuard") == 0 || strcmp(argTok, "-implexguard") == 0) {
            seenFlag = true;
            sawImplexToken = true;
            const char *rawMode = OPS_GetString();
            if (rawMode == 0) {
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                       << ": -implexGuard wants on|off" << endln;
                return 0;
            }
            char modeTok[32];
            int  mc = 0;
            while (mc < 31 && rawMode[mc] != '\0') { modeTok[mc] = rawMode[mc]; mc++; }
            modeTok[mc] = '\0';

            if (strcmp(modeTok, "on") == 0)
                implexOpt.guard = true;
            else if (strcmp(modeTok, "off") == 0)
                implexOpt.guard = false;
            else {
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                       << ": -implexGuard wants on|off, got '" << modeTok
                       << "'. ON (the DEFAULT) takes f = 0 -- a pure elastic predictor --"
                          " on any step whose committed predecessor showed a loading"
                          " reversal (alpha_in moved) or a plastic modulus Kp <= 0, where"
                          " the previous plastic increment is the wrong thing to"
                          " extrapolate (_adr93_seat_replay.md: err 0.4625 -> 0.029)."
                       << endln;
                return 0;
            }
        }
        // Ladruno ADR-92 P2-6: the trial-time graded fallback.
        else if (strcmp(argTok, "-implexTrialGuard") == 0 || strcmp(argTok, "-implextrialguard") == 0) {
            seenFlag = true;
            sawImplexToken = true;
            const char *rawMode = OPS_GetString();
            if (rawMode == 0) {
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                       << ": -implexTrialGuard wants on|off" << endln;
                return 0;
            }
            char modeTok[32];
            int  mc = 0;
            while (mc < 31 && rawMode[mc] != '\0') { modeTok[mc] = rawMode[mc]; mc++; }
            modeTok[mc] = '\0';

            if (strcmp(modeTok, "on") == 0)
                implexOpt.trialGuard = true;
            else if (strcmp(modeTok, "off") == 0)
                implexOpt.trialGuard = false;
            else {
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                       << ": -implexTrialGuard wants on|off, got '" << modeTok
                       << "'. ON (the DEFAULT) retries a trial whose extrapolation error"
                          " is past -implexControl's tol, BEFORE refusing it and BEFORE"
                          " the reduction floor, with f = 0 (a pure elastic predictor)"
                          " re-measured against the SAME companion; OFF reproduces the"
                          " pre-P2-6 behaviour (refuse immediately)."
                       << endln;
                return 0;
            }
        }
        // Ladruno WP-129: the SAS-ME (IntScheme 129) options. Refused below on
        // any other scheme -- a flag nothing reads must not be accepted.
        else if (strcmp(argTok, "-errFloor") == 0 || strcmp(argTok, "-errfloor") == 0 ||
                 strcmp(argTok, "-alphaBoundTol") == 0 || strcmp(argTok, "-alphaboundtol") == 0 ||
                 strcmp(argTok, "-alphaEntryTol") == 0 || strcmp(argTok, "-alphaentrytol") == 0) {
            seenFlag = true;
            sawSasToken = true;
            const bool isFloor = (argTok[1] == 'e');
            const bool isEntry = (argTok[6] == 'E' || argTok[6] == 'e');
            double v = 0.0;
            numData = 1;
            if (OPS_GetDoubleInput(&numData, &v) != 0) {
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag << ": " << argTok
                       << " wants one value" << endln;
                return 0;
            }
            if (!std::isfinite(v) || (isFloor ? !(v > 0.0) : !(v >= 0.0))) {
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag << ": " << argTok
                       << (isFloor ? " must be > 0 (sigma_ref of SAS-ME's stress error, in this"
                                     " deck's stress units; omit it for P_atm/101 = 1 kPa)"
                                   : " must be >= 0 (kappa: alpha/alpha^b > 1 + kappa is"
                                     " inadmissible)")
                       << " (got " << v << ")" << endln;
                return 0;
            }
            if (isFloor) sasOpt.errFloor = v;
            else if (isEntry) sasOpt.alphaEntryTol = v;
            else sasOpt.alphaBoundTol = v;
        }
        else if (strcmp(argTok, "-alphaProject") == 0 || strcmp(argTok, "-alphaproject") == 0) {
            seenFlag = true;
            sawSasToken = true;
            numData = 1;
            if (OPS_GetIntInput(&numData, &sasOpt.alphaProject) != 0 ||
                (sasOpt.alphaProject != 0 && sasOpt.alphaProject != 1)) {
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                       << ": -alphaProject wants 0 (DEFAULT: an alpha outside the bounding"
                          " surface is rejected / refused) or 1 (radial projection, counted)" << endln;
                return 0;
            }
        }
        else if (strcmp(argTok, "-sasAlphaIn") == 0 || strcmp(argTok, "-sasalphain") == 0 ||
                 strcmp(argTok, "-sasErrorVars") == 0 || strcmp(argTok, "-saserrorvars") == 0) {
            seenFlag = true;
            sawSasToken = true;
            const bool isAin = (argTok[4] == 'A' || argTok[4] == 'a');
            const char *rawMode = OPS_GetString();
            char modeTok[32];
            int  mc = 0;
            while (rawMode != 0 && mc < 31 && rawMode[mc] != '\0') { modeTok[mc] = rawMode[mc]; mc++; }
            modeTok[mc] = '\0';
            int mode = -1;
            if (isAin) {
                if (strcmp(modeTok, "reseat") == 0) mode = 0;
                else if (strcmp(modeTok, "bracket") == 0) mode = 1;
                else if (strcmp(modeTok, "stale") == 0) mode = 2;
            } else {
                if (strcmp(modeTok, "full") == 0) mode = 0;
                else if (strcmp(modeTok, "stress") == 0) mode = 1;
            }
            if (mode < 0) {
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag << ": " << argTok
                       << (isAin ? " wants reseat (DEFAULT) | bracket | stale (attribution only:"
                                   " ModifiedEuler's once-per-increment alpha_in, WP-128 finding G)"
                                 : " wants full (DEFAULT: stress, alpha and fabric) | stress"
                                   " (attribution only: ModifiedEuler's stress-only error,"
                                   " WP-128 finding E)")
                       << ", got '" << modeTok << "'" << endln;
                return 0;
            }
            if (isAin) sasOpt.alphaInMode = mode; else sasOpt.errorVars = mode;
        }
        // Ladruno WP-151 (R1): opt-in regularization of DM04's alpha_in re-seat
        // singularity, SAS-ME only. All OFF by default (DM04, byte-identical).
        else if (strcmp(argTok, "-sasHFloor") == 0 || strcmp(argTok, "-sashfloor") == 0 ||
                 strcmp(argTok, "-sasReseatHyst") == 0 || strcmp(argTok, "-sasreseathyst") == 0 ||
                 strcmp(argTok, "-sasSoftCap") == 0 || strcmp(argTok, "-sassoftcap") == 0) {
            seenFlag = true;
            sawSasToken = true;
            const char k = (char)tolower((unsigned char)argTok[4]);   // h | r | s
            double v = 0.0;
            numData = 1;
            if (OPS_GetDoubleInput(&numData, &v) != 0) {
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag << ": " << argTok
                       << " wants one value" << endln;
                return 0;
            }
            const bool okV = std::isfinite(v) && v >= 0.0 && (k != 's' || v < 1.0);
            if (!okV) {
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag << ": " << argTok
                       << (k == 'h' ? " wants c_A >= 0 (h = b0/max((alpha-alpha_in):n, c_A sqrt(2/3) m);"
                                      " 0 = OFF, the DM04 default; 1 = one yield-cone radius)"
                           : k == 'r' ? " wants c_rev >= 0 (alpha_in re-seats only when"
                                        " (alpha-alpha_in):n < -c_rev sqrt(2/3) m; 0 = OFF)"
                                      : " wants 0 <= kappa < 1 (softening cap: H >= kappa X; 0 = OFF)")
                       << " (got " << v << ")" << endln;
                return 0;
            }
            if (k == 'h') sasOpt.hFloor = v;
            else if (k == 'r') sasOpt.reseatHyst = v;
            else sasOpt.softCap = v;
        }
        // Ladruno WP-152: the tension cutoff (separation), SAS-ME only, OFF by
        // default: -sasTensionCutoff p_sep p_contact (model stress units).
        else if (strcmp(argTok, "-sasTensionCutoff") == 0 || strcmp(argTok, "-sastensioncutoff") == 0) {
            seenFlag = true;
            sawSasToken = true;
            double v2[2] = {0.0, 0.0};
            numData = 2;
            if (OPS_GetDoubleInput(&numData, v2) != 0) {
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                       << ": -sasTensionCutoff wants two values: p_sep p_contact" << endln;
                return 0;
            }
            if (!(std::isfinite(v2[0]) && std::isfinite(v2[1]) && v2[0] >= 0.0 && v2[1] > v2[0])) {
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                       << ": -sasTensionCutoff wants 0 <= p_sep < p_contact (got " << v2[0] << " "
                       << v2[1] << "): p_sep is the committed p below which a low-confinement"
                          " accuracy/cost refusal separates (0 = tension only), p_contact the"
                          " re-contact pressure" << endln;
                return 0;
            }
            sasOpt.tcPsep = v2[0];
            sasOpt.tcPcontact = v2[1];
        }
        // Ladruno WP-152 (review #2): the committed p above which a TENSION refusal
        // (code 6 / a p <= 0 start) refuses instead of separating. Default 5 p_contact.
        else if (strcmp(argTok, "-sasSepMaxP0") == 0 || strcmp(argTok, "-sassepmaxp0") == 0) {
            seenFlag = true;
            sawSasToken = true;
            numData = 1;
            double v = 0.0;
            if (OPS_GetDoubleInput(&numData, &v) != 0 || !(std::isfinite(v) && v > 0.0)) {
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                       << ": -sasSepMaxP0 wants one value > 0: the committed p above which a"
                          " tension refusal refuses instead of separating" << endln;
                return 0;
            }
            sasOpt.tcP0Max = v;
        }
        else {
            // Not one of our flags, so it must be a positional optional.
            if (seenFlag) {
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                       << ": positional optional '" << argTok << "' may not follow a -flag."
                       << " Order is: <IntScheme TanType JacoType TolF TolR> then -flags." << endln;
                return 0;
            }
            if (nPos >= 5) {
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                       << ": too many positional optional arguments (max 5:"
                       << " IntScheme TanType JacoType TolF TolR), at '" << argTok << "'" << endln;
                return 0;
            }
            OPS_ResetCurrentInputArg(-1);   // rewind the token we just consumed
            numData = 1;
            if (OPS_GetDoubleInput(&numData, &oData[nPos]) != 0) {
                opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                       << ": unrecognized option '" << argTok << "'."
                       << " Expected a numeric positional optional or one of"
                       << " -Presidual / -pRe / -Pmin / -honorTolR / -maxSubsteps /"
                       << " -implex / -implexControl / -implexAlpha / -implexDt /"
                       << " -implexFloor / -implexGuard / -implexTrialGuard /"       // Ladruno ADR-92 P2-6
                       << " -implexFlipAbsorb / -implexFactor /"                     // Ladruno ADR-92 P2-7c / P2-9
                       << " -reversalTol / -reversalRel /"
                       << " -flipAlphaIn / -errFloor / -alphaBoundTol / -alphaProject /"   // Ladruno WP-129
                       << " -sasAlphaIn / -sasErrorVars /"                                 // Ladruno WP-129
                       << " -sasHFloor / -sasReseatHyst / -sasSoftCap /"                   // Ladruno WP-151
                       << " -sasTensionCutoff / -sasSepMaxP0 /"                            // Ladruno WP-152
                       << " -cppmOnFail / -cppmHalvings / -cppmLineSearch / -cppmStart /" // Ladruno WP-130
                       << " -cppmTangent / -meFallback / -dualTangent" << endln;   // Ladruno WP-130, WP-272
                return 0;
            }
            nPos++;
        }
    }

    // Ladruno ADR-92 fix (Zone-A red, 2026-09-06): D3's scheme refusal must fire
    // BEFORE the material is constructed, not only inside
    // setLadrunoImplexOptions() afterwards.
    //
    // ManzariDafalias' constructor carries a once-per-PROCESS latch that prints
    // the "IntScheme 3 (RungeKutta4) / 5 (ForwardEuler): no error estimate, no
    // yield-drift correction" warning (ManzariDafalias.cpp:200-214, a Ladruno
    // ADR-86b addition). Refusing `-implex` on scheme 3/5 only AFTER
    // construction still runs that constructor, burns the latch, and then throws
    // the material away -- so a later, unrelated deck (or test) that legitimately
    // builds a scheme-3 ManzariDafalias gets NO warning at all. Zone-A caught it:
    // tests/test_ladruno_sanisand_implex.py::test_implex_refuses_unsupported_schemes[3]
    // sorts before tests/test_manzari_safety_pack.py::test_scheme3_warns_no_error_control
    // in the same pytest process, and the latter saw an empty stderr.
    //
    // IntScheme is oData[0], a positional the parser has already read, so the
    // refusal costs nothing here. The check inside setLadrunoImplexOptions()
    // STAYS -- it is the one that guards getCopy(const char*) and recvSelf(),
    // which the parser never sees. Vanilla footprint remains ZERO.
    if (implexOpt.enabled) {
        const int schemeReq = (int)oData[0];
        if (schemeReq != 1 && schemeReq != 2) {
            opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                   << ": -implex REFUSES IntScheme " << schemeReq << ".";
            if (schemeReq == 3 || schemeReq == 5 || schemeReq == 7 ||
                schemeReq == 8 || schemeReq == 9)
                opserr << " ADR 92 D3: schemes 3/5/7/8/9 carry no error control on"
                          " the substep, so the IMPL-EX companion could not report a"
                          " failed return and -implexControl would have nothing to"
                          " refuse.";
            else
                opserr << " ADR 92 qualified only IntScheme 1 (ModifiedEuler, the"
                          " deck default) and IntScheme 2 (BackwardEuler_CPPM) as"
                          " IMPL-EX companions; an unqualified companion is a wrong"
                          " answer that passes every gate.";
            opserr << " Use IntScheme 1 with -maxSubsteps." << endln;
            return 0;
        }
    }

    // Ladruno WP-129 (review #871, item 9): mScheme is an unsigned char, so an
    // out-of-range IntScheme would wrap silently (385 -> 129).
    if (!(oData[0] >= 0.0 && oData[0] <= 255.0) || oData[0] != (double)(int)oData[0]) {
        opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag << ": IntScheme "
               << oData[0] << " is not an integer in [0, 255]" << endln;
        return 0;
    }
    // Ladruno WP-129 (review item 5): under SAS-ME's paper alpha_in rule the P2-5
    // reversal-noise guard does not run, so -reversalTol/-reversalRel would be
    // read by nothing: refused, on the fork's "a flag nothing reads" rule.
    if (sawReversalToken && (int)oData[0] == LADRUNO_INT_SAS_ME && sasOpt.alphaInMode == 0) {
        opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
               << ": -reversalTol / -reversalRel are INERT under IntScheme 129 with"
                  " -sasAlphaIn reseat (the paper's alpha_in rule decides alpha_in inside"
                  " the increment and the P2-5 guard does not run). Refused." << endln;
        return 0;
    }
    // Ladruno WP-129: the SAS-ME options are read by IntScheme 129 only.
    if (sawSasToken && (int)oData[0] != LADRUNO_INT_SAS_ME) {
        opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
               << ": -errFloor / -alphaBoundTol / -alphaProject / -sasAlphaIn / -sasErrorVars"
                  " / -sasHFloor / -sasReseatHyst / -sasSoftCap"   // Ladruno WP-151
                  " / -sasTensionCutoff / -sasSepMaxP0"             // Ladruno WP-152
                  " are SAS-ME options and are read ONLY by IntScheme " << LADRUNO_INT_SAS_ME
               << " (this deck asks for IntScheme " << (int)oData[0] << "). Refused rather than"
                  " accepted and ignored." << endln;
        return 0;
    }
    // Ladruno WP-151: the same rule inside SAS-ME. The re-seat threshold acts
    // only where alpha_in re-seats (-sasAlphaIn reseat, the paper rule), and the
    // h floor does nothing under -sasAlphaIn stale (ladrunoSasBracketH hands
    // ModifiedEuler's h back untouched). -sasSoftCap acts in every mode, and
    // -sasHFloor under bracket replaces the 1e10 bracket.
    if (sasOpt.reseatHyst > 0.0 && sasOpt.alphaInMode != 0) {
        opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
               << ": -sasReseatHyst acts only where alpha_in re-seats, i.e. under -sasAlphaIn"
                  " reseat (the DEFAULT); this deck asks for -sasAlphaIn "
               << (sasOpt.alphaInMode == 1 ? "bracket" : "stale")
               << ". Refused rather than accepted and ignored." << endln;
        return 0;
    }
    if (sasOpt.hFloor > 0.0 && sasOpt.alphaInMode == 2) {
        opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
               << ": -sasHFloor does nothing under -sasAlphaIn stale (ModifiedEuler's h is"
                  " kept as it is). Refused rather than accepted and ignored." << endln;
        return 0;
    }
    // Ladruno WP-152: the separated state sits at p_min, so re-contact must be
    // above it; and the cutoff is not qualified with -implex (the IMPL-EX
    // companion has its own refusal ledger and never reaches this state).
    if (sasOpt.tcP0Max > 0.0 && !(sasOpt.tcPcontact > 0.0)) {
        opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
               << ": -sasSepMaxP0 does nothing without -sasTensionCutoff. Refused rather than"
                  " accepted and ignored." << endln;
        return 0;
    }
    if (sasOpt.tcPcontact > 0.0) {
        // the default bound is p_contact (re-review MED-2: it bounds the entry jump to
        // the re-contact scale; every footing entry measured was at p0 < 0.5 kPa), and a
        // bound below p_contact would stop a just-re-contacted point from separating
        // until it unloads below it (re-review LOW-6)
        if (!(sasOpt.tcP0Max > 0.0))
            sasOpt.tcP0Max = sasOpt.tcPcontact;
        if (!(sasOpt.tcP0Max >= sasOpt.tcPcontact)) {
            opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                   << ": -sasSepMaxP0 = " << sasOpt.tcP0Max << " must be >= p_contact = "
                   << sasOpt.tcPcontact << ". Refused." << endln;
            return 0;
        }
        // re-review LOW-7: with -pRe the moduli read tr(sigma)/3 + p_Re, so K(p_contact)
        // would be K(p_contact + p_Re): not the documented law. Refused, as -Presidual.
        if (preElastic != 0.0) {
            opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                   << ": -sasTensionCutoff is defined for -pRe 0 only (got " << preElastic
                   << "). Refused." << endln;
            return 0;
        }
        // review #4: with p_r != 0 the separated sigma = (p_min - p_r) I is a real
        // TENSION, and the elastic moduli read tr(sigma)/3 + p_Re, not p + p_r, so
        // g_c and p_re would be taken at the wrong pressure. Not defined: refused.
        if (presidual != 0.0) {
            opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                   << ": -sasTensionCutoff is defined for -Presidual 0 only (got " << presidual
                   << "): with p_r != 0 the separated state would carry tension. Refused." << endln;
            return 0;
        }
        // review #7: re-contact lands on alpha = alpha_in = 0, where DM04's h is
        // the 1e10 sentinel (the WP-151 Zeno singularity) unless the h floor is on.
        if (!(sasOpt.hFloor > 0.0)) {
            opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                   << ": -sasTensionCutoff needs -sasHFloor c_A > 0: re-contact lands on"
                      " alpha = alpha_in = 0, where h is otherwise the 1e10 sentinel. Refused." << endln;
            return 0;
        }
        const double pminEff = (pmin < 0.0) ? 1.0e-3 * dData[8] : pmin;
        if (!(sasOpt.tcPcontact > pminEff)) {
            opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                   << ": -sasTensionCutoff p_contact = " << sasOpt.tcPcontact
                   << " must be above p_min = " << pminEff
                   << " (a separated point sits at p_min). Refused." << endln;
            return 0;
        }
        if (implexOpt.enabled) {
            opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                   << ": -sasTensionCutoff is NOT qualified with -implex. Refused." << endln;
            return 0;
        }
    }
    // Ladruno WP-130 (TIMs F18(c)/(d)): a flag that would do nothing is REFUSED
    // (ADR 86's rule), and the -implex combinations are refused as unqualified:
    // the IMPL-EX companion reads mSubstepCapHitInME, not the CPPM refusal.
    if (sawCPPMToken) {
        const int schemeReq = (int)oData[0];
        const int tanReq    = (int)oData[1];
        const bool reachesCPPM = (schemeReq == INT_LSANISAND_BackwardEuler) ||
                                 (schemeReq == INT_LSANISAND_ModifiedEuler && meFallback != 0);
        if (implexOpt.enabled) {
            opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                   << ": -cppmOnFail / -cppmHalvings / -cppmLineSearch / -cppmStart / -cppmTangent /"
                      " -meFallback are NOT qualified with -implex (WP-130): the IMPL-EX companion"
                      " and its refusal ledger read the ModifiedEuler cap flag, not a CPPM refusal,"
                      " and TanType is inert under -implex. Drop -implex or these flags." << endln;
            return 0;
        }
        if (sawMEFallback && (schemeReq != INT_LSANISAND_ModifiedEuler || maxSubsteps <= 0)) {
            opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                   << ": -meFallback needs IntScheme 1 (ModifiedEuler) AND -maxSubsteps > 0"
                      " (got IntScheme " << schemeReq << ", -maxSubsteps " << maxSubsteps
                   << "): the fallback fires exactly when ModifiedEuler hits that cap, so"
                      " without both the flag -- whatever its value -- can never act." << endln;
            return 0;
        }
        if (sawOnFail && schemeReq != INT_LSANISAND_BackwardEuler) {
            opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                   << ": -cppmOnFail needs IntScheme 2 (BackwardEuler_CPPM); on IntScheme "
                   << schemeReq << " it cannot act. (Inside -meFallback cppm the CPPM always"
                      " refuses rather than integrate explicitly.)" << endln;
            return 0;
        }
        if ((sawHalvings || sawLS || sawStart || sawCppmTangent) && !reachesCPPM) {
            opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                   << ": -cppmHalvings / -cppmLineSearch / -cppmStart / -cppmTangent act on"
                      " BackwardEuler_CPPM, which IntScheme " << schemeReq << " reaches only"
                      " through -meFallback cppm. Use IntScheme 2, or add -meFallback cppm." << endln;
            return 0;
        }
        if (sawCppmTangent && tanReq != 2) {
            opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                   << ": -cppmTangent acts only on the TanType 2 (consistent) tangent; this deck"
                      " asks for TanType " << tanReq << ", which never reads it." << endln;
            return 0;
        }
        // Review round 1 (#868), bounded work: `refuse` exists to cut a step in
        // milliseconds, but with the vanilla ladder (9 halvings) a refused
        // update can still cost up to 2^10 - 1 local Newtons (measured 1.1 s
        // worst). If the deck did not choose, bound the ladder at 3 and say so.
        if (cppmOnFail != 0 && !sawHalvings) {
            cppmHalvings = 3;
            opserr << "LadrunoSANISAND tag " << tag << ": -cppmOnFail refuse without"
                      " -cppmHalvings: the halving ladder is bounded at 3 (<= 15 local Newtons"
                      " per refused update). Give -cppmHalvings explicitly to change it." << endln;
        }
    }

    // Ladruno WP-272: -dualTangent acts on ONE tangent (TanType 2) of TWO
    // integrators (IntScheme 1, the extracted ModifiedEuler kernel; IntScheme 2,
    // the IFT tangent at the CPPM root); anywhere else it could not act, so it is
    // refused (ADR 86's rule), as is -implex (whose tangent is Ce(p_n) whatever
    // TanType says).
    // Ladruno WP-278 (owner, 2026-12-01): an explicit `-dualTangent off` is
    // ACCEPTED everywhere -- where the dual cannot act it is a no-op (the
    // startup line says so), so a deck can name `off` unconditionally to
    // reproduce pre-WP-278 behaviour. Only `on` is validated (WP-272's rule).
    if (sawDualTangent && dualTangent != 0) {
        if ((int)oData[0] != INT_LSANISAND_ModifiedEuler && (int)oData[0] != INT_LSANISAND_BackwardEuler) {
            opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                   << ": -dualTangent needs IntScheme 1 (ModifiedEuler: the dual of the executed"
                      " substep chain) or 2 (BackwardEuler_CPPM: the implicit-function tangent at"
                      " the root; WP-272); IntScheme " << (int)oData[0] << " has no dual tangent." << endln;
            return 0;
        }
        if ((int)oData[1] != 2) {
            opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                   << ": -dualTangent replaces the TanType 2 (consistent) tangent; this deck"
                      " asks for TanType " << (int)oData[1] << ", which never reads it." << endln;
            return 0;
        }
        if (implexOpt.enabled) {
            opserr << "WARNING nDMaterial LadrunoSANISAND tag " << tag
                   << ": -dualTangent is not qualified with -implex (the IMPL-EX tangent is"
                      " Ce(p_n) whatever TanType says). Drop one of them." << endln;
            return 0;
        }
    }

    NDMaterial *theMaterial =
        new LadrunoSANISAND(tag, ND_TAG_LadrunoSANISAND,
                            dData[0],  dData[1],  dData[2],  dData[3],  dData[4],  dData[5],
                            dData[6],  dData[7],  dData[8],  dData[9],  dData[10], dData[11],
                            dData[12], dData[13], dData[14], dData[15], dData[16], dData[17],
                            (int)oData[0], (int)oData[1], (int)oData[2], oData[3], oData[4],
                            presidual, pmin, honorTolR, maxSubsteps, reversalTol,
                            reversalRel,     // Ladruno ADR-92 P2-5b
                            flipAlphaInMode, // Ladruno ADR-92 P2-7
                            preElastic);     // Ladruno (ADR-93 II.1)

    if (theMaterial == 0) {
        opserr << "WARNING ran out of memory for nDMaterial LadrunoSANISAND material with tag: "
               << tag << endln;
        return 0;
    }

    ((LadrunoSANISAND *)theMaterial)->setLadrunoSasOptions(sasOpt);   // Ladruno WP-129

    // Ladruno (ADR-92 P1): the IMPL-EX request, applied after construction (see
    // the LadrunoImplexOptions note in the header for why it is not a
    // constructor argument). setLadrunoImplexOptions() is where D3's scheme
    // refusals live; a refusal there means the deck asked for something ADR 92
    // does not qualify, and the material must NOT quietly run implicit under a
    // flag that says otherwise -- so the parser fails the command.
    if (sawImplexToken) {
        if (((LadrunoSANISAND *)theMaterial)->setLadrunoImplexOptions(implexOpt) != 0) {
            delete theMaterial;
            return 0;
        }
    }

    // Ladruno WP-130: validated above; applied after construction on the same
    // rule as the IMPL-EX set (not a constructor argument, so the wrappers'
    // signatures do not move). Echoed once, here, per deck command.
    if (sawCPPMToken)
        ((LadrunoSANISAND *)theMaterial)->setLadrunoCPPMOptions(cppmOnFail, cppmHalvings,
                                                                cppmLineSearch, meFallback,
                                                                cppmStart, cppmTangent, true);
    // Ladruno WP-278 (owner, 2026-12-01 and 2026-12-03): without -dualTangent the
    // dual tangent, with a safe first step (mode 2), runs wherever it can act
    // (IntScheme 1 or 2, TanType 2, no -implex, and not IntScheme 2 under
    // -cppmTangent vanilla) and is quietly OFF elsewhere -- no refusal: the deck
    // asked for nothing. Decided HERE, once, on the constructed material, never in
    // a constructor: getCopy, recvSelf and the wire carry the value they are
    // handed, so a database saved before WP-278 (which carries 0 or 1) restores it
    // unchanged, and a later runtime IntegrationScheme change keeps the mode. Why a
    // default at all: on the SFIM model (9,248 SANISAND elements) a run on TanType
    // 2's mCep_Consistent reached a DIFFERENT load path (-29 % settlement at step
    // 20 against a 1e-8 reference, #1215); the dual and TanType 1 agreed with it.
    // #1215's cause is NOT proven. Why the safe step: a staged footing fails on
    // its first push after the flip under explicit `on`, and runs under `off`.
    // `-dualTangent off` restores the pre-WP-278 tangent bit for bit.
    if (sawDualTangent)                                                         // Ladruno WP-272
        ((LadrunoSANISAND *)theMaterial)->setLadrunoDualTangent(dualTangent, true);
    else {                                                                      // Ladruno WP-278
        LadrunoSANISAND *san = (LadrunoSANISAND *)theMaterial;
        san->setLadrunoDualTangent(san->ladrunoDualDefaultOff() == 0 ? 2 : 0, true, true);
    }

    return theMaterial;
}

// ===========================================================================
//  constructors / destructor
//
//  In every one of them the base constructor runs first and calls the BASE
//  `initialize()` (correct -- the base must run its own init), which sets
//  m_Pmin = 1.0e-4*P_atm and m_Presidual = 1.0e-2*P_atm. applyLadrunoConstants()
//  then wins the last write.
// ===========================================================================

LadrunoSANISAND::LadrunoSANISAND(int tag, int classTag, double G0, double nu, double e_init, double Mc,
    double c, double lambda_c, double e0, double ksi, double P_atm, double m, double h0, double ch,
    double nb, double A0, double nd, double z_max, double cz, double mDen,
    int integrationScheme, int tangentType, int JacoType, double TolF, double TolR,
    double Presidual, double Pmin, int honorTolR, int maxSubsteps, double reversalTol,
    double reversalRel, int flipAlphaInMode, double PreElastic)
  : ManzariDafalias(tag, classTag, G0, nu, e_init, Mc, c, lambda_c, e0, ksi, P_atm, m, h0, ch,
                    nb, A0, nd, z_max, cz, mDen, integrationScheme, tangentType, JacoType, TolF, TolR),
    mPresidualInput(Presidual),
    mPreElasticInput(PreElastic),                                                     // Ladruno (ADR-93 II.1)
    mPminInput(Pmin),
    mHonorTolR(honorTolR),
    mMaxSubsteps(maxSubsteps),                                                        // Ladruno
    mCPPMOnFail(0), mCPPMHalvings(9), mCPPMLineSearch(0), mMEFallback(0), mCPPMStart(0), mCPPMTangentFix(1), mLadrunoLatchCause(0), // Ladruno WP-130: fixed is the DEFAULT (owner decision)
    mReversalTol(reversalTol),                                                        // Ladruno ADR-92 P2-5
    mReversalRel(reversalRel),                                                        // Ladruno ADR-92 P2-5b
    mDEpsNormCommit(0.0),                                                             // Ladruno ADR-92 P2-5b
    mFlipAlphaInMode(flipAlphaInMode),                                                // Ladruno ADR-92 P2-7c
    mFlipSeen(false),                                                                 // Ladruno ADR-92 P2-7c
    mPrimed(false),                                                                   // Ladruno ADR-92 P2-7
    mImplexCommitRefusedLatch(false),                                                 // Ladruno WP-99 (F7)
    mLadrunoCommits(0.0), mLadrunoCommitReseats(0.0), mLadrunoCommitDAlphaIn(0.0),   // Ladruno WP-153
    mRoundoffAlphaInWarned(false)                                                     // Ladruno WP-112 (F14)
{
    // Defensive input sanitising -- the parser already rejects these, but the
    // wrappers and getCopy() also reach this constructor.
    this->sanitiseLadrunoInputs(tag);   // Ladruno (ADR-86 PR-3)

    this->ladrunoDualInit();            // Ladruno WP-272
    this->ladrunoImplexInitState();     // Ladruno (ADR-92 P1)
    this->applyLadrunoConstants();
    this->echoLadrunoConstants();
}

LadrunoSANISAND::LadrunoSANISAND(int tag, double G0, double nu, double e_init, double Mc,
    double c, double lambda_c, double e0, double ksi, double P_atm, double m, double h0, double ch,
    double nb, double A0, double nd, double z_max, double cz, double mDen,
    int integrationScheme, int tangentType, int JacoType, double TolF, double TolR,
    double Presidual, double Pmin, int honorTolR, int maxSubsteps, double reversalTol,
    double reversalRel, int flipAlphaInMode, double PreElastic)
  : ManzariDafalias(tag, ND_TAG_LadrunoSANISAND, G0, nu, e_init, Mc, c, lambda_c, e0, ksi, P_atm,
                    m, h0, ch, nb, A0, nd, z_max, cz, mDen, integrationScheme, tangentType,
                    JacoType, TolF, TolR),
    mPresidualInput(Presidual),
    mPreElasticInput(PreElastic),                                                     // Ladruno (ADR-93 II.1)
    mPminInput(Pmin),
    mHonorTolR(honorTolR),
    mMaxSubsteps(maxSubsteps),                                                        // Ladruno
    mCPPMOnFail(0), mCPPMHalvings(9), mCPPMLineSearch(0), mMEFallback(0), mCPPMStart(0), mCPPMTangentFix(1), mLadrunoLatchCause(0), // Ladruno WP-130: fixed is the DEFAULT (owner decision)
    mReversalTol(reversalTol),                                                        // Ladruno ADR-92 P2-5
    mReversalRel(reversalRel),                                                        // Ladruno ADR-92 P2-5b
    mDEpsNormCommit(0.0),                                                             // Ladruno ADR-92 P2-5b
    mFlipAlphaInMode(flipAlphaInMode),                                                // Ladruno ADR-92 P2-7c
    mFlipSeen(false),                                                                 // Ladruno ADR-92 P2-7c
    mPrimed(false),                                                                   // Ladruno ADR-92 P2-7
    mImplexCommitRefusedLatch(false),                                                 // Ladruno WP-99 (F7)
    mLadrunoCommits(0.0), mLadrunoCommitReseats(0.0), mLadrunoCommitDAlphaIn(0.0),   // Ladruno WP-153
    mRoundoffAlphaInWarned(false)                                                     // Ladruno WP-112 (F14)
{
    this->sanitiseLadrunoInputs(tag);   // Ladruno (ADR-86 PR-3)

    this->ladrunoDualInit();            // Ladruno WP-272
    this->ladrunoImplexInitState();     // Ladruno (ADR-92 P1)
    this->applyLadrunoConstants();
    this->echoLadrunoConstants();
}

// specific-type null constructor -- used by the wrappers' null constructors and,
// through them, by FEM_ObjectBrokerAllClasses. P_atm is 0 here, so there is
// nothing meaningful to echo; recvSelf restores the real values.
LadrunoSANISAND::LadrunoSANISAND(int classTag)
  : ManzariDafalias(classTag),
    mPresidualInput(0.0),
    mPreElasticInput(0.0),                                                            // Ladruno (ADR-93 II.1)
    mPminInput(-1.0),
    mHonorTolR(0),
    mMaxSubsteps(0),                                                                  // Ladruno
    mCPPMOnFail(0), mCPPMHalvings(9), mCPPMLineSearch(0), mMEFallback(0), mCPPMStart(0), mCPPMTangentFix(1), mLadrunoLatchCause(0), // Ladruno WP-130: fixed is the DEFAULT (owner decision)
    mReversalTol(1.0e-10),                                                            // Ladruno ADR-92 P2-5
    mReversalRel(0.05),                                                               // Ladruno ADR-92 P2-5b
    mDEpsNormCommit(0.0),                                                             // Ladruno ADR-92 P2-5b
    mFlipAlphaInMode(0),                                                              // Ladruno WP-112 (F14): init (was vanilla)
    mFlipSeen(false),                                                                 // Ladruno ADR-92 P2-7c
    mPrimed(false),                                                                   // Ladruno ADR-92 P2-7
    mImplexCommitRefusedLatch(false),                                                 // Ladruno WP-99 (F7)
    mLadrunoCommits(0.0), mLadrunoCommitReseats(0.0), mLadrunoCommitDAlphaIn(0.0),   // Ladruno WP-153
    mRoundoffAlphaInWarned(false)                                                     // Ladruno WP-112 (F14)
{
    this->ladrunoDualInit();            // Ladruno WP-272
    this->ladrunoImplexInitState();     // Ladruno (ADR-92 P1)
    this->applyLadrunoConstants();
}

// null constructor (FEM_ObjectBroker)
LadrunoSANISAND::LadrunoSANISAND()
  : ManzariDafalias(ND_TAG_LadrunoSANISAND),
    mPresidualInput(0.0),
    mPreElasticInput(0.0),                                                            // Ladruno (ADR-93 II.1)
    mPminInput(-1.0),
    mHonorTolR(0),
    mMaxSubsteps(0),                                                                  // Ladruno
    mCPPMOnFail(0), mCPPMHalvings(9), mCPPMLineSearch(0), mMEFallback(0), mCPPMStart(0), mCPPMTangentFix(1), mLadrunoLatchCause(0), // Ladruno WP-130: fixed is the DEFAULT (owner decision)
    mReversalTol(1.0e-10),                                                            // Ladruno ADR-92 P2-5
    mReversalRel(0.05),                                                               // Ladruno ADR-92 P2-5b
    mDEpsNormCommit(0.0),                                                             // Ladruno ADR-92 P2-5b
    mFlipAlphaInMode(0),                                                              // Ladruno WP-112 (F14): init (was vanilla)
    mFlipSeen(false),                                                                 // Ladruno ADR-92 P2-7c
    mPrimed(false),                                                                   // Ladruno ADR-92 P2-7
    mImplexCommitRefusedLatch(false),                                                 // Ladruno WP-99 (F7)
    mLadrunoCommits(0.0), mLadrunoCommitReseats(0.0), mLadrunoCommitDAlphaIn(0.0),   // Ladruno WP-153
    mRoundoffAlphaInWarned(false)                                                     // Ladruno WP-112 (F14)
{
    this->ladrunoDualInit();            // Ladruno WP-272
    this->ladrunoImplexInitState();     // Ladruno (ADR-92 P1)
    this->applyLadrunoConstants();
}

LadrunoSANISAND::~LadrunoSANISAND()
{
}

// Ladruno (ADR-86 PR-3): input sanitising, in ONE place.
//
// Both full constructors used to carry byte-identical copies of these three
// checks, and PR-3 made that worse before it made it better -- adding the
// honorTolR check took the count from four duplicated blocks to six. The header's
// own design note praises "one place" for the base-side WRITES
// (applyLadrunoConstants); this is the same rule applied to the input side, which
// is where a future rule change would otherwise have to be made twice.
//
// The parser already rejects all three cases with a hard error, so nothing a DECK
// can write reaches these. They exist because the wrappers and getCopy(const
// char*) also reach this constructor, and a clone must not be able to smuggle in a
// value the parser would have refused.
void
LadrunoSANISAND::sanitiseLadrunoInputs(int tag)
{
    if (mPresidualInput < 0.0) {
        opserr << "WARNING LadrunoSANISAND tag " << tag << ": p_residual = " << mPresidualInput
               << " < 0 is meaningless; using 0." << endln;
        mPresidualInput = 0.0;
    }
    // Ladruno (ADR-93 II.1): same rule as p_residual just above. A NEGATIVE
    // elastic floor would LOWER the moduli below what the stress says -- and
    // below `-p` it would drive the argument of the sqrt through the m_Pmin
    // clamp from the wrong side, i.e. silently pin every Gauss point in the model
    // at the floor stiffness. Refuse rather than widen.
    if (mPreElasticInput < 0.0) {
        opserr << "WARNING LadrunoSANISAND tag " << tag << ": pRe = " << mPreElasticInput
               << " < 0 is meaningless (it is a STIFFNESS floor); using 0." << endln;
        mPreElasticInput = 0.0;
    }
    if (mPminInput == 0.0) {
        opserr << "WARNING LadrunoSANISAND tag " << tag
               << ": p_min = 0 disables the low-stress clamp; using the default 1.0e-3*P_atm." << endln;
        mPminInput = -1.0;   // back to the sentinel
    }
    if (mHonorTolR != 0 && mHonorTolR != 1) {
        // The base member this drives is a `bool`, so any nonzero would collapse to
        // 1 silently. Refuse rather than widen.
        opserr << "WARNING LadrunoSANISAND tag " << tag << ": honorTolR = " << mHonorTolR
               << " is not 0 or 1; using 0 (vanilla's hardcoded ModifiedEuler"
               << " substep tolerance 1e-4)." << endln;
        mHonorTolR = 0;
    }
    // Ladruno (ADR-86b): the base seam is an `int` substep COUNT, so a negative
    // value is not "a different cap", it is a nonsense one -- and because the
    // guard tests `> 0`, a negative would silently mean "uncapped" instead of
    // being refused. Refuse it here for the same reason the parser does.
    if (mMaxSubsteps < 0) {
        opserr << "WARNING LadrunoSANISAND tag " << tag << ": maxSubsteps = " << mMaxSubsteps
               << " < 0 is meaningless; using 0 (UNCAPPED, vanilla's behaviour)." << endln;
        mMaxSubsteps = 0;
    }
    // Ladruno ADR-92 P2-5: same rule as the parser's own check -- refuse rather
    // than let a negative threshold silently disable a guard that was asked for.
    if (mReversalTol < 0.0) {
        opserr << "WARNING LadrunoSANISAND tag " << tag << ": reversalTol = " << mReversalTol
               << " < 0 is meaningless; using the default 1.0e-10." << endln;
        mReversalTol = 1.0e-10;
    }
    // Ladruno ADR-92 P2-5b: same rule, for the relative half of the same guard.
    if (mReversalRel < 0.0) {
        opserr << "WARNING LadrunoSANISAND tag " << tag << ": reversalRel = " << mReversalRel
               << " < 0 is meaningless; using the default 0.05." << endln;
        mReversalRel = 0.05;
    }
    // Ladruno ADR-92 P2-7c: the base member this drives is compared by value
    // (0 / 1), so any other integer would silently collapse to "init" through
    // the `== FLIP_ALPHA_IN_INIT` idiom used elsewhere -- refuse rather than
    // let that happen unannounced.
    if (mFlipAlphaInMode != FLIP_ALPHA_IN_INIT && mFlipAlphaInMode != FLIP_ALPHA_IN_VANILLA) {
        opserr << "WARNING LadrunoSANISAND tag " << tag << ": flipAlphaInMode = " << mFlipAlphaInMode
               << " is not init(0) or vanilla(1); using the default init(0)." << endln;   // Ladruno WP-112
        mFlipAlphaInMode = FLIP_ALPHA_IN_INIT;                                               // Ladruno WP-112
    }
}

// ===========================================================================
//  the "win the last write" helper + the echo
// ===========================================================================

// Ladruno: the whole class, in four lines. Every base integrator reads
// m_Presidual / m_Pmin as protected data at run time, so re-asserting them after
// anything that may have recomputed them is sufficient -- no integrator override
// is needed, and none is wanted.
//
// PR-3 adds the third line. `mHonorTolRInME` is the flag seam PR-2 opened in
// vanilla (ManzariDafalias.h, read once in ModifiedEuler() as
// `TolE = mHonorTolRInME ? mTolR : 1e-4`); it is a protected base member set
// `false` in all four ManzariDafalias constructors and written nowhere else in
// that class, so vanilla stays bit-identical and THIS is the only writer. It
// belongs here rather than in the constructor bodies for the same reason the
// other two do: applyLadrunoConstants() is also reached from initialize() (hence
// revertToStart) and from recvSelf, and a seam re-asserted in only some of those
// places is a seam that silently reverts -- which is the exact failure mode the
// `revertToStart` override exists to prevent for m_Presidual.
//
// NOT set here, deliberately: the sibling seam `mUseCurrentVoidRatioInG`
// (ADR 86 sec.7.3). Wiring it moves a CALIBRATED quantity -- Gorini's
// G0 = 264.32 was fitted against the frozen m_e_init form -- so it stays open
// pending the decision recorded in 86_ladruno_sanisand_pr3_tripwire_memo.md.
void
LadrunoSANISAND::applyLadrunoConstants(void)
{
    m_Presidual     = mPresidualInput;
    // Ladruno (ADR-93 II.1): the elastic-only floor, on the SAME "win the last
    // write" rule as the two lines around it -- the base's initialize() resets it
    // to 0.0 (and revertToStart routes through initialize), so a seam asserted
    // anywhere else would silently revert mid-analysis.
    m_PreElastic    = mPreElasticInput;    // Ladruno (ADR-93 II.1)
    m_Pmin          = (mPminInput < 0.0) ? 1.0e-3 * m_P_atm : mPminInput;
    mHonorTolRInME  = (mHonorTolR != 0);   // Ladruno (ADR-86 PR-3): the seam, wired
    mMaxSubstepsInME = mMaxSubsteps;       // Ladruno (ADR-86b): the substep-count cap
    // Ladruno WP-130: the CPPM seams. At the defaults (0, 9, 0, 0) these are
    // exactly the values every ManzariDafalias constructor sets (0, 10, 0, 0).
    mLadrunoCPPMOnFail     = mCPPMOnFail;
    mLadrunoCPPMMaxLevel   = mCPPMHalvings + 1;
    mLadrunoCPPMLineSearch = mCPPMLineSearch;
    mLadrunoMEFallback     = mMEFallback;
    mLadrunoCPPMStart      = mCPPMStart;
    mLadrunoCPPMTangentFix = mCPPMTangentFix;
    // Ladruno WP-129: SAS-ME is reachable from THIS class only -- its wrappers
    // forward the refusal (ladrunoUpdateStatus). Inert unless IntScheme 129.
    mLadrunoSas.allowed = true;            // Ladruno WP-129
}

// Ladruno WP-130 (TIMs F18(c)/(d)). The parser has already refused every
// combination that would be inert or unqualified; this clamps only what a
// clone or a wire could smuggle in (same rule as sanitiseLadrunoInputs).
// ===========================================================================
//  Ladruno WP-272 (D-SAN, dual-number program #1174): integrate() through the
//  extracted kernel, and -dualTangent.
//
//  integrate() hides ManzariDafalias::integrate() (non-virtual; ladrunoTrialUpdate,
//  the -implex companion, the stage-flip companion and the replay all call it as
//  this->integrate(), from this class). On the plastic stage with IntScheme 1
//  (ModifiedEuler) it runs ladruno_sanisand_kernel::Glue::integrateME, which is
//  ManzariDafalias::integrate()'s IntScheme-1 path -- resets, the alpha_in
//  loading-reversal test, explicit_integrator -> ModifiedEuler -> Stress_Correction,
//  the WP-130 ME -> CPPM fallback -- with the integrator written once for any
//  scalar (LadrunoSANISANDKernel.h). In double it is bit-identical to the vanilla
//  code it replaces (every written field, the census and the substep trace: tests/
//  test_ladruno_sanisand_kernel_cpp.py compiles the vanilla bodies verbatim). Every
//  other stage and scheme calls the base unchanged.
//
//  -dualTangent on runs the SAME update in Dual<6> instead (one pass: the value
//  path is the same bits, pinned by the same test), seeding the trial strain, and
//  TanType 2 then hands the element d sigma / d eps of the map the material
//  executed -- the elastic trial, the intersection, every substep of the adaptive
//  chain including the step-size controller, the drift correction -- in place of
//  the substep-chained continuum product mCep_Consistent (which the drift
//  correction resets to ~(1 + T) Cep: quirk WP-272-tantype2-chain-reset-by-drift-
//  correction). Fallbacks, counted in mLadrunoDualStats: a non-finite derivative,
//  or an update the ME -> CPPM fallback rescued (the CPPM's own tangent stands), or
//  an update off the kernel path (elastic stage: Ce is exact there) all hand out
//  mCep_Consistent exactly as without the flag. `-dualTangent off` is byte-identical
//  to the pre-WP-272 build; WP-278 made the dual, with a safe first step after a
//  stage flip (mode 2), the parser default where it can act.
// ===========================================================================
void
LadrunoSANISAND::ladrunoDualInit(void)   // Ladruno WP-272
{
    mLadrunoDualTangent = 0;
    mLadrunoDualArmed   = false;                                               // Ladruno WP-278
    mLadrunoDualValid   = false;
    mLadrunoDualCapped  = false;
    mCepDual = Matrix(6, 6);
    for (int i = 0; i < LDUAL_STATS_N; i++)                                    // Ladruno WP-278: 5 -> 7; WP-279: 12
        mLadrunoDualStats[i] = 0.0;
    mLadrunoDualPending = 0;                                                   // Ladruno WP-279
    mLadrunoDualStrategy = ladrunoDualStrategyFromEnv();                       // Ladruno WP-279
    mLadrunoDualReadSinceUpdate = false;                                       // Ladruno WP-279
    mLadrunoDualReadThisStep = false;                                          // Ladruno WP-279
    mLadrunoDualEagerUnread = false;                                           // Ladruno WP-279
}

// Ladruno WP-279: the diagnostic strategy switch's construction default. Read per
// construction (not cached in a static, so nothing here outlives a `wipe`).
// Ladruno WP-280: unset or unknown = lazy (was adaptive). Lazy hands out the same bits
// and never computes more duals than adaptive: it skips the converged update's dual
// under full Newton and the eager pass under ModifiedNewton (note 09 sec. 9.5).
int
LadrunoSANISAND::ladrunoDualStrategyFromEnv(void)
{
    const char *s = std::getenv("LADRUNO_SANISAND_DUAL_STRATEGY");
    if (s == 0)
        return 2;                                                              // Ladruno WP-280
    if (strcmp(s, "adaptive") == 0 || strcmp(s, "0") == 0)                     // Ladruno WP-280
        return 0;
    if (strcmp(s, "eager") == 0 || strcmp(s, "1") == 0)
        return 1;
    return 2;                                                                  // Ladruno WP-280
}

// Ladruno WP-279: retire a pending record nobody read (census [9]).
void
LadrunoSANISAND::ladrunoDualDrop(void)
{
    if (mLadrunoDualPending != 0) {
        mLadrunoDualStats[9] += 1.0;
        mLadrunoDualPending = 0;
    }
}

// Ladruno WP-279: opens every integrate(). Retires what the previous update left
// unread, decides whether THIS update runs the dual eagerly, and clears the read
// flag. The decision only moves cost: eager and lazy hand out the same bits.
bool
LadrunoSANISAND::ladrunoDualBeginUpdate(void)
{
    this->ladrunoDualDrop();
    if (mLadrunoDualEagerUnread) {
        mLadrunoDualStats[11] += 1.0;
        mLadrunoDualEagerUnread = false;
    }
    const bool eager = (mLadrunoDualStrategy == 1) ||
                       (mLadrunoDualStrategy == 0 && mLadrunoDualReadSinceUpdate);
    mLadrunoDualReadSinceUpdate = false;
    return eager;
}

// Ladruno WP-279: the gate in front of every reader (see the header). Computes an
// owed dual tangent ONCE, from the record alone, and accepts it as the eager pass
// would have. Nothing of the material's state is written but the tangent cache
// (mCepDual, Valid, Capped) and the census.
void
LadrunoSANISAND::ladrunoDualEnsure(void)
{
    mLadrunoDualReadSinceUpdate = true;
    mLadrunoDualReadThisStep = true;
    mLadrunoDualEagerUnread = false;
    const int kind = mLadrunoDualPending;
    if (kind == 0)
        return;
    mLadrunoDualPending = 0;
    mLadrunoDualStats[8] += 1.0;
    if (kind == 2) {
        this->ladrunoCPPMDualCompute();
        return;
    }
    typedef ladruno_sanisand_kernel::Glue<LadrunoSANISAND> KGlue;
    double D[36], Ce[36];
    if (!KGlue::replayME(mLadrunoDualRec, D, Ce))
        mLadrunoDualStats[10] += 1.0;
    this->ladrunoDualAccept(D, Ce);
}

// Ladruno WP-278: which mode the user last READ for a material tag (bit m = mode
// m), so that a restore which changes it says so once. The parser overwrites the
// entry, so a new deck starts clean.
// Survives wipe on purpose: a stale entry can only suppress a line already printed
// for that tag and mode.
static std::map<int, int> ladrunoDualShown;

// Ladruno WP-278: the safe-first-step threshold, on ||eps - eps_n|| (GetNorm_Cov):
// reversalTol's default, the round-off limit, as a fixed constant because
// reversalTol itself may be 0.
static const double kLadrunoDualRealStep = 1.0e-10;

// Ladruno WP-278 (the member note): called on an ACCEPTED commit, before
// ManzariDafalias::commitState() overwrites mEpsilon_n.
void
LadrunoSANISAND::ladrunoDualWindowCommit(void)
{
    if (mElastFlag == 0) {
        mLadrunoDualArmed = true;
        return;
    }
    if (!mLadrunoDualArmed)
        return;
    Vector d(mEpsilon);
    d.addVector(1.0, mEpsilon_n, -1.0);
    if (this->GetNorm_Cov(d) > kLadrunoDualRealStep)
        mLadrunoDualArmed = false;
}

// Ladruno WP-278: the one place the modes are named (startup line, Print, restore).
const char *
LadrunoSANISAND::ladrunoDualModeWords(int mode)
{
    return (mode == 0) ? "off" : (mode == 1) ? "on" : "default (dual with a safe first step)";
}

void
LadrunoSANISAND::setLadrunoDualTangent(int mode, bool verbose, bool byDefault)   // Ladruno WP-272, WP-278
{
    mLadrunoDualTangent = (mode == 2) ? 2 : ((mode != 0) ? 1 : 0);
    mLadrunoDualValid = false;
    mLadrunoDualCapped = false;
    this->ladrunoDualDrop();                                                   // Ladruno WP-279: with Valid
    if (!verbose)
        return;
    ladrunoDualShown[this->getTag()] = 1 << mLadrunoDualTangent;               // Ladruno WP-278
    // Ladruno WP-278: one line per deck command (the parser's object only; copies
    // pass verbose = false), whichever way the tangent was chosen. No WARNING:
    // a default that cannot act is quietly off, and the line only names it.
    if (mLadrunoDualTangent)
        opserr << "LadrunoSANISAND tag " << this->getTag()
               << ": -dualTangent " << ladrunoDualModeWords(mLadrunoDualTangent)
               << (byDefault ? " (WP-278: in each point's first real plastic step after a stage"
                               " flip TanType 2 hands out mCep_Consistent, as -dualTangent off does;"
                               " off restores the pre-WP-278 tangent bit for bit)" : " (user)")
               << " -- TanType 2 hands out "
               << ((int)mScheme == INT_LSANISAND_BackwardEuler
                   ? "the implicit-function tangent at the CPPM root (Dual<19> Jacobian, WP-272;"
                     " exact for the map only with a tight TolR)"
                   : "the algorithmic tangent of the executed ModifiedEuler substep chain (Dual<6>, WP-272)")
               << ", UNSYMMETRIC and possibly indefinite; pair it with an unsymmetric solver." << endln;
    else if (byDefault) {
        const char *why = this->ladrunoDualDefaultOff();
        opserr << "LadrunoSANISAND tag " << this->getTag()
               << ": -dualTangent off (default for this deck: the dual tangent "
               << (why != 0 ? why : "cannot act here") << ")" << endln;
    }
    else {
        // Ladruno WP-278: `off` is accepted where the dual cannot act; say it is a no-op
        const char *why = this->ladrunoDualUnqualified();
        if (why != 0)
            opserr << "LadrunoSANISAND tag " << this->getTag()
                   << ": -dualTangent off (user; a no-op on this deck: the dual tangent "
                   << why << ")" << endln;
        else
            opserr << "LadrunoSANISAND tag " << this->getTag()
                   << ": -dualTangent off (user) -- TanType 2 hands out mCep_Consistent,"
                      " the pre-WP-278 default" << endln;
    }
}

// Ladruno WP-278: the parser's default (see the header). 0 = on.
const char *
LadrunoSANISAND::ladrunoDualDefaultOff(void) const
{
    const char *why = this->ladrunoDualUnqualified();
    if (why != 0)
        return why;
    if ((int)mScheme == INT_LSANISAND_BackwardEuler && mCPPMTangentFix == 0)
        return "would replace the -cppmTangent vanilla reproduction this deck asks for";
    return 0;
}

// Ladruno WP-279 (the lazy dual, WP-278 review MAJOR-2): WP-272 ran the dual pass in
// EVERY integrate(), read or not -- 1.4-4x the wall time where nobody reads the
// tangent (ModifiedNewton -initial, Linear, explicit, the replay command). Now:
//   * an update whose previous update's tangent was READ (full Newton) runs the
//     Dual<6> pass as before (eager: one pass, no double pass);
//   * any other update runs in double and records its inputs (Glue::record); the
//     first read (ladrunoDualEnsure) replays it in Dual<6> from the record, into
//     scratch, and accepts the D exactly as the eager pass would have.
// The value path is the double kernel either way (the Dual pass's value lanes ARE
// those bits, WP-272), so the state never depends on the choice, and the tangent
// handed out is the same D through the same cap. Everything the window (WP-278),
// the fallbacks and census slots [0] and [3]-[6] decide is decided here, at the
// update, under every strategy.
void
LadrunoSANISAND::integrate()   // Ladruno WP-272
{
    const bool eager = this->ladrunoDualBeginUpdate();                         // Ladruno WP-279
    mLadrunoDualCapped = false;
    if (mElastFlag == 0 || (int)mScheme != INT_LSANISAND_ModifiedEuler) {
        // IntScheme 2 (BackwardEuler_CPPM) with -dualTangent: the census before the
        // update tells whether the return was a PLAIN converged one (no halving, no
        // explicit fallback, no refusal); only then is the implicit-function
        // tangent at the root the derivative of what ran.
        double before[LMS_COUNT];
        const bool onCPPM = (mElastFlag != 0 && (int)mScheme == INT_LSANISAND_BackwardEuler);
        const bool window = (onCPPM && mLadrunoDualTangent == 2 && mLadrunoDualArmed);   // Ladruno WP-278
        const bool cppmDual = (onCPPM && mLadrunoDualTangent != 0 && !window);
        if (cppmDual)
            for (int i = 0; i < LMS_COUNT; i++)
                before[i] = mLadrunoMEStats[i];
        ManzariDafalias::integrate();
        mLadrunoDualValid = false;
        if (cppmDual)
            this->ladrunoCPPMDualTangent(before, eager);                       // Ladruno WP-279: eager
        else if (window)
            mLadrunoDualStats[5] += 1.0;                                       // Ladruno WP-278
        else if (mLadrunoDualTangent != 0)
            mLadrunoDualStats[4] += 1.0;
        return;
    }
    typedef ladruno_sanisand_kernel::Glue<LadrunoSANISAND> KGlue;
    const bool window = (mLadrunoDualTangent == 2 && mLadrunoDualArmed);       // Ladruno WP-278
    if (mLadrunoDualTangent == 0 || window) {
        KGlue::integrateME<double>(*this, 0);
        mLadrunoDualValid = false;
        if (window)
            mLadrunoDualStats[5] += 1.0;                                       // Ladruno WP-278
        return;
    }
    double D[36];
    // Ladruno WP-279: lazy -- the double kernel, and mFabric / mDGamma as they were
    // before it (the two outputs some path leaves untouched; DualRecord)
    double preZ[6];
    const double preDG = mDGamma;
    if (!eager)
        for (int i = 0; i < 6; i++)
            preZ[i] = mFabric(i);
    const bool stands = eager ? KGlue::integrateME<ladruno_dual::Dual<6> >(*this, D)
                              : KGlue::integrateME<double>(*this, 0);           // Ladruno WP-279
    mLadrunoDualStats[0] += 1.0;
    if (eager) {                                                               // Ladruno WP-279
        mLadrunoDualStats[7] += 1.0;
        mLadrunoDualEagerUnread = true;
    }
    mLadrunoDualValid = false;
    // Another path produced the state, or the increment was not integrated to
    // T = 1: the ME -> CPPM rescue, the -maxSubsteps cap (a refused update), a
    // low-p abandon at dT_min (ModifiedEuler returns at T < 1). No dual tangent.
    if (!stands || mSubstepCapHitInME ||
        (mLadrunoMEEnteredThisUpdate && mLadrunoMEStats[LMS_LAST_ABANDON] > 0.0)) {
        mLadrunoDualStats[3] += 1.0;
        return;
    }
    if (!eager) {                                                              // Ladruno WP-279: owe it
        KGlue::record(*this, preZ, preDG, mLadrunoDualRec);
        mLadrunoDualPending = 1;
        return;
    }
    this->ladrunoDualAccept(D);
}

// Ladruno WP-272: the conditioning cap of the dual tangent (the D1 lesson of the
// program). The derivative of the EXECUTED map is exact (the FD reproduces it)
// but not always a good Newton operator: its norm can run far past ||Ce||.
//   * One identified source: a step that STARTS with alpha_in == alpha (the
//     first plastic step after the stage flip under -flipAlphaIn init; a loading
//     reversal) has (alpha - alpha_in):n = 0 at its first substep and a hair above
//     GetStateDependent's 1e-10 sentinel at the next, where d h / d eps ~
//     b0 / dot^2 (measured 5e4 .. 1e15 ||Ce||).
//   * It is NOT the only one, and the rest is not identified: on random
//     non-proportional paths (out-of-family review of #1195) the cap fires on
//     ~1-2.5 % of plastic updates, most of them far from any reset, and stripping
//     d h / d eps for |dot| < 1e-2 leaves 393 of 401 still above the cap.
// The threshold is where the dual stops paying (the same review, secant error at
// |v| = 1e-6, median, binned by ||D||/||Ce||): <= 1.5: dual 3.1e-3 vs TanType 2
// 1.1; (1.5, 3]: 0.25 vs 1.0; (3, 5]: 1.3 vs 1.0; (5, 20]: 7.8 vs 1.2 -- the
// dual is worse than TanType 2 past ~3 ||Ce||. Above it the material hands out
// the CONTINUUM tangent mCep (TanType 1), which beats TanType 2 in 72-93 % of
// the capped states (median secant error 0.67-0.99 vs 1.1-1.2) and in 91 % of
// all plastic updates. In the g++ battery's 1,803 smooth states the dual sits
// at median 0.64, p99 1.7, max 9.4 ||Ce|| (Frobenius).
static const double kLadrunoDualNormCap = 3.0;   // Ladruno WP-272: x ||Ce||, Frobenius

// Ladruno WP-272: store D, and decide what TanType 2 hands out. mCepDual always
// receives a finite D (the `dualTangent` response reads it, capped or not).
void
LadrunoSANISAND::ladrunoDualAccept(const double *D, const double *Ce)   // Ladruno WP-272; WP-279: Ce
{
    double nd = 0.0, nc = 0.0;
    for (int i = 0; i < 6; i++)
        for (int j = 0; j < 6; j++) {
            const double d = D[i*6 + j];
            if (!std::isfinite(d)) {
                mLadrunoDualStats[1] += 1.0;
                return;
            }
            nd += d * d;
            // Ladruno WP-279: a replay brings the operator its update left in mCe
            // (the same bits); the eager passes read mCe right after the update.
            const double c = (Ce != 0) ? Ce[i*6 + j] : mCe(i, j);
            nc += c * c;
        }
    for (int i = 0; i < 6; i++)
        for (int j = 0; j < 6; j++)
            mCepDual(i, j) = D[i*6 + j];
    if (nd > kLadrunoDualNormCap * kLadrunoDualNormCap * nc) {
        mLadrunoDualCapped = true;       // getTangent: mCep (TanType 1)
        mLadrunoDualStats[2] += 1.0;
        return;
    }
    mLadrunoDualValid = true;
}

// Ladruno WP-272 P3: -dualTangent on IntScheme 2. After a plain converged
// plastic CPPM return, the implicit-function tangent of NewtonRes at the root:
// dx/deps = -J^-1 dR/deps with J the exact 19x19 Jacobian (Dual<19>) and dR/deps
// exact (Dual<6>, the void ratio's dependence on eps included) -- at the
// CONVERGED point, where the CPPM's own +CSigma is one iterate stale and misses
// the void-ratio and D_factor terms (quirk WP-130-the-sign-corrected-cppm-
// tangent-is-still-not). It is the derivative of the exact root: with the default
// local TolR (1e-7) the executed map stops short of it, and the two differ by up
// to ~4e-3 (measured; the stale CSigma does no better there), so tighten TolR
// (1e-10 .. 1e-12) for a tangent that is exact for the map that ran.
// A halved, explicit or refused return keeps mCep_Consistent (counted in [3]):
// measured by the review on a random 3D brick, 126 of 360 dual attempts; an
// elastic return keeps it too, where it is Ce exactly. The same cap applies.
//
// Ladruno WP-279: split in two. HERE, at the update, everything that decides
// (the plain-return census, the elastic return) and the record; the IFT itself
// (ladrunoCPPMDualCompute) runs here when `eager`, else at the first read.
void
LadrunoSANISAND::ladrunoCPPMDualTangent(const double *b, bool eager)   // Ladruno WP-272; WP-279: eager
{
    mLadrunoDualStats[0] += 1.0;
    const double *a = mLadrunoMEStats;
    const bool converged = (a[LMS_CPPM_NEWTON_FAIL] == b[LMS_CPPM_NEWTON_FAIL]) ||
                           (a[LMS_CPPM_GUESS_OK] > b[LMS_CPPM_GUESS_OK]);
    const bool plain = converged && !mLadrunoCPPMRefused &&
                       a[LMS_CPPM_HALVINGS]  == b[LMS_CPPM_HALVINGS] &&
                       a[LMS_CPPM_EXPL_FAIL] == b[LMS_CPPM_EXPL_FAIL] &&
                       a[LMS_CPPM_EXPL_LOWP] == b[LMS_CPPM_EXPL_LOWP] &&
                       a[LMS_CPPM_REFUSALS]  == b[LMS_CPPM_REFUSALS];
    if (!plain) {
        mLadrunoDualStats[3] += 1.0;
        return;
    }
    if (!(mDGamma > 0.0))                // an elastic return: mCep_Consistent = Ce, exact
        return;
    // Ladruno WP-279: the IFT's inputs, recorded at the update (the commit moves the
    // committed state and recomputes mK, mG; the P2-5 guard may move mAlpha_in).
    typedef ladruno_sanisand_kernel::Glue<LadrunoSANISAND> KGlue;
    double z[6];
    for (int i = 0; i < 6; i++)
        z[i] = mFabric(i);
    KGlue::record(*this, z, mDGamma, mLadrunoDualRec);
    if (!eager) {
        mLadrunoDualPending = 2;
        return;
    }
    mLadrunoDualStats[7] += 1.0;
    mLadrunoDualEagerUnread = true;
    this->ladrunoCPPMDualCompute();
}

// Ladruno WP-279: IntScheme 2's implicit-function tangent from mLadrunoDualRec
// (the same call, the same arguments as WP-272's eager code read off the members
// right after the return), then the same acceptance. The cap reads the RECORDED Ce
// (mCe as the return left it, the very values WP-272 read at that moment), so every
// input of a replay comes from the record, as on IntScheme 1 (review of #1223).
void
LadrunoSANISAND::ladrunoCPPMDualCompute(void)
{
    typedef ladruno_sanisand_kernel::Glue<LadrunoSANISAND> KGlue;
    double D[36];
    if (!KGlue::cppmTangent(mLadrunoDualRec, D)) {
        mLadrunoDualStats[1] += 1.0;     // singular J or a non-finite entry
        return;
    }
    this->ladrunoDualAccept(D, mLadrunoDualRec.Ce);
}

void
LadrunoSANISAND::setLadrunoCPPMOptions(int onFail, int halvings, int lineSearch,
                                       int meFallback, int start, int tangentFix,
                                       bool verbose)
{
    mCPPMOnFail     = (onFail != 0) ? 1 : 0;
    mCPPMHalvings   = (halvings < 0) ? 0 : ((halvings > 9) ? 9 : halvings);
    mCPPMLineSearch = (lineSearch != 0) ? 1 : 0;
    mMEFallback     = (meFallback != 0) ? 1 : 0;
    mCPPMStart      = (start != 0) ? 1 : 0;
    mCPPMTangentFix = (tangentFix != 0) ? 1 : 0;
    this->applyLadrunoConstants();

    if (!verbose || this->getClassTag() != ND_TAG_LadrunoSANISAND)
        return;
    opserr << "LadrunoSANISAND tag " << this->getTag()
           << " (WP-130): -cppmOnFail " << (mCPPMOnFail ? "refuse" : "explicit")
           << (mCPPMOnFail ? " (a CPPM increment the local Newton cannot return REFUSES"
                             " the update -> LADRUNO_MATERIAL_REFUSED -> the step is cut)"
                           : " (vanilla: silent explicit integration after the ladder)")
           << ", -cppmHalvings " << mCPPMHalvings
           << " (up to " << (1 << mCPPMHalvings) << " half-increments before that)"
           << ", -cppmLineSearch " << (mCPPMLineSearch ? "on" : "off")
           << ", -cppmStart " << (mCPPMStart ? "explicit" : "trial")
           << ", -cppmTangent " << (mCPPMTangentFix ? "fixed (default)" : "vanilla (opt-out: sign-flipped under TanType 2)")
           << ", -meFallback " << (mMEFallback ? "cppm (a ModifiedEuler -maxSubsteps hit is"
                                                 " retried by the CPPM; refused only if both fail)"
                                               : "off")
           << endln;
}

// Ladruno WP-129: the SAS-ME options (see the parser and LadrunoSANISANDSasME.cpp).
void
LadrunoSANISAND::setLadrunoSasOptions(const LadrunoSasOptions &opt, bool verbose)
{
    mLadrunoSas.opt = opt;
    if (!verbose || this->getClassTag() != ND_TAG_LadrunoSANISAND)
        return;
    if ((int)mScheme == LADRUNO_INT_SAS_ME) {
        opserr << "LadrunoSANISAND tag " << this->getTag()
               << ": IntScheme 129 = SAS-ME (WP-129): substep error on stress, alpha"
               << (opt.errorVars == 0 ? " and fabric" : " -- STRESS ONLY (attribution switch, NOT for production)")
               << " <= TolR = " << mTolR << " (always honoured; ~1e-4 is ModifiedEuler's scale),"
               << " sigma_ref = " << (opt.errFloor < 0.0 ? m_P_atm / 101.0 : opt.errFloor)
               << (opt.errFloor < 0.0 ? " (default P_atm/101 = 1 kPa at P_atm 101)" : " (-errFloor)")
               << ", alpha_in " << (opt.alphaInMode == 0 ? "reseat (DEFAULT)"
                                    : opt.alphaInMode == 1 ? "bracket"
                                    : "STALE (attribution switch, NOT for production)")
               << ", rho_alpha: flow bound 1 + " << opt.alphaBoundTol
               << ", entry refusal above 1 + " << opt.alphaEntryTol
               << (opt.alphaProject ? " PROJECTED (counted)" : " (outside: reject, refuse at dT_min)")
               << "; TanType 1 and 2 both return the continuum tangent at the end state."
               << " Refusals reach the element as " << LADRUNO_MATERIAL_REFUSED
               << "; census: the `sasStats` response." << endln;
        if (opt.hFloor > 0.0 || opt.reseatHyst > 0.0 || opt.softCap > 0.0) {   // Ladruno WP-151
            opserr << "LadrunoSANISAND tag " << this->getTag()
                   << ": WP-151 R1, an OPT-IN DM04 variant (the alpha_in re-seat singularity):"
                   << " h floor c_A = " << opt.hFloor << (opt.hFloor > 0.0 ? "" : " (OFF)")
                   << ", re-seat hysteresis c_rev = " << opt.reseatHyst << (opt.reseatHyst > 0.0 ? "" : " (OFF)")
                   << ", softening cap kappa = " << opt.softCap << (opt.softCap > 0.0 ? "" : " (OFF)")
                   << " (lengths in yield-cone radii sqrt(2/3) m = " << root23 * m_m << ")." << endln;
            // Ladruno WP-151 (review #893 NIT; footing evidence): a partial set is
            // an ablation, not a lighter fix -- not refused (none of it is inert).
            if (!(opt.hFloor > 0.0 && opt.reseatHyst > 0.0 && opt.softCap > 0.0))
                opserr << "WARNING LadrunoSANISAND tag " << this->getTag()
                       << ": WP-151 R1 is validated only as the FULL set (-sasHFloor 1 -sasReseatHyst 1"
                          " -sasSoftCap 0.5). On the TIMs footing the floor alone and the hysteresis"
                          " alone wall EARLIER than DM04, and floor + hysteresis without the cap walls"
                          " past the old wall (b:n < 0 states near a reversal)." << endln;
            if (opt.reseatHyst > 1.0)
                opserr << "WARNING LadrunoSANISAND tag " << this->getTag()
                       << ": -sasReseatHyst " << opt.reseatHyst << " > 1: a cycle whose back stress"
                          " travels less than c_rev cone radii never starts a new loading process"
                          " (small-strain cycles stay on one h branch). Validated for cyclic work"
                          " only at c_rev <= 1." << endln;
        }
        if (opt.tcPcontact > 0.0)   // Ladruno WP-152
            opserr << "LadrunoSANISAND tag " << this->getTag()
                   << ": WP-152 tension cutoff (separation), an OPT-IN constitutive choice: a point whose"
                      " update fails its accuracy/cost limit (code 4/9) at committed p < p_sep = " << opt.tcPsep
                   << " -- the operative trigger at a free surface -- or refuses on tension (code 6, or a start"
                      " at p <= 0) at committed p <= " << opt.tcP0Max
                   << ", in both cases under a non-compressing increment, SEPARATES -- no tension, no shear (model p ="
                      " p_min = " << m_Pmin
                   << "), weight and place kept -- and re-contacts at p_contact = " << opt.tcPcontact
                   << " once its volumetric opening has closed (volumetric only: isochoric shear never"
                      " re-contacts). Every other refusal (loadingNonPosH included) still refuses."
                      " Counted: sasStats sepEntriesTension, sepEntriesLowP, sepExits, sepActive,"
                      " sepLastCode, sepMaxP0, sepHeldHighP, sepHeldCompressing." << endln;
        if (mHonorTolR != 0)
            opserr << "WARNING LadrunoSANISAND tag " << this->getTag()
                   << ": -honorTolR has NO EFFECT under SAS-ME, which always uses TolR." << endln;
    }
}

// Ladruno (ADR-93 II.1): re-derive the INITIAL elastic operator with the floor in
// place.
//
// `ManzariDafalias::initialize()` computes mK, mG, mCe (= mCep =
// mCep_Consistent) at p = P_atm at the foot of its body -- BEFORE
// applyLadrunoConstants() has restored `m_PreElastic`, because the base
// constructor runs first by language rule. With `-pRe` on, that operator is the
// UNFLOORED one, and anything that reads the tangent before the first
// setTrialStrain (getInitialTangent, an eigenvalue analysis, a Gauss point that
// is never strained) would read a stiffness the deck did not ask for. This redoes
// the base's own three lines, from the same p = P_atm diagonal, so mCe is the
// operator GetElasticModuli itself would return at sigma = P_atm*I.
//
// WHEN IT IS OBSERVABLE, exactly (blue-team BLOCK-1, measured -- do NOT re-derive
// this by reading GetElasticModuli alone):
//
//   `mElastFlag` is a STATIC on the base, 0 by default and after `wipe`, flipped to 1
//   by `updateMaterialStage ... 1`. In the mElastFlag == 0 branch of all three
//   GetElasticModuli overloads the `sqrt(pn / P_atm)` factor is DROPPED
//   (ManzariDafalias.cpp :4922 / :4951 / :4980) -- the gravity stage runs a
//   pressure-INDEPENDENT G = G0*P_atm*(2.97-e)^2/(1+e). So `pn` is computed and
//   not used there, and neither this function nor -pRe nor -Pmin can move the
//   stage-0 answer by one bit. That is correct, not a defect: there is no
//   confinement dependence at stage 0 for a confinement floor to floor, and the
//   stage-0 value happens to coincide with G(p = P_atm), which is the reference
//   point this function uses.
//
//   With mElastFlag == 1 the factor is live and so is this function: after
//   `updateMaterialStage ... 1` + `revertToStart` (ops.reset()), the initial
//   tangent -- and any `eigen` formed from it -- scales by exactly
//   sqrt((P_atm + pRe)/P_atm). Measured 2.000000000 at pRe = 3*P_atm and pinned
//   in tests/test_ladruno_sanisand_pre_floor.py
//   (test_pre_floor_scales_the_initial_elastic_operator).
//
//   The remaining window -- stage flipped to 1 but nothing re-initialised and no
//   strain seen yet -- still reports the stage-0 operator. That is vanilla's own
//   behaviour (vanilla leaves the same stale mCe there) and -pRe neither creates
//   nor widens it.
//
// Guarded on the REQUEST (`mPreElasticInput`), not on `m_PreElastic`, so that at
// the default 0.0 not one floating-point operation is re-executed: the
// byte-identity of an existing deck is then a property of the control flow, not
// an argument about `x + 0.0`.
void
LadrunoSANISAND::refreshInitialElasticOperator(void)
{
    if (mPreElasticInput == 0.0)
        return;

    Vector mSigAtm(6);
    mSigAtm(0) = m_P_atm;
    mSigAtm(1) = m_P_atm;
    mSigAtm(2) = m_P_atm;
    this->GetElasticModuli(mSigAtm, mVoidRatio, mK, mG);
    mCe             = this->GetStiffness(mK, mG);
    mCep            = mCe;
    mCep_Consistent = mCe;
}

// Ladruno (ADR-86 PR-3): does this deck's IntScheme actually reach the code that
// reads the seam?
//
// `mHonorTolRInME` is read at EXACTLY ONE site: ManzariDafalias::ModifiedEuler().
// So on a scheme that never calls ModifiedEuler, `-honorTolR 1` is accepted,
// stored, echoed, wired -- and inert. That is the "a flag claims to have done
// something it did not do" defect this ADR was written about, so it is warned
// about rather than left for the user to discover.
//
// Traced through the dispatch in ManzariDafalias.cpp, and the answer is NOT the
// obvious one:
//   scheme  1  INT_ModifiedEuler  explicit_integrator -> ModifiedEuler      REACHES
//   scheme  0  INT_MAXENE_MFE     MaxEnergyInc        -> ModifiedEuler      REACHES
//   anything not in {0..9, 45}    explicit_integrator -> default:           REACHES
//   scheme  2  INT_BackwardEuler  integrate() tries BackwardEuler_CPPM first;    REACHES,
//              on non-convergence its own retry ladder (ManzariDafalias.cpp     conditionally
//              ~2472-2588) falls back to explicit_integrator, whose switch does
//              not enumerate INT_BackwardEuler, so THAT call hits `default:` ->
//              ModifiedEuler. Ladruno (WP-108): this row used to say "no" -- it
//              was wrong. WP-105/F12 measured it directly: a `-maxSubsteps 100`
//              cap on scheme 2 turned a run that completed 40 of 40 uncapped
//              into one that refuses at step 18 (Ladruno_files/testbed/
//              hypo_bearing/adr92_f12/F12_intscheme2_verdict.md, section 6).
//              Unlike schemes 0/1 (which call ModifiedEuler unconditionally,
//              every step), scheme 2 only routes there on the fallback path --
//              but "sometimes reaches it" is not "never reaches it", and the
//              warning below claimed the latter.
//   scheme  3  INT_RungeKutta                         -> RungeKutta4          no
//   scheme  5  INT_ForwardEuler                       -> ForwardEuler         no
//   scheme 45  INT_RungeKutta45                       -> RungeKutta45         no  (it
//              already uses `TolE = mTolR` unconditionally -- the seam exists
//              because ModifiedEuler was the outlier that did NOT)
//   schemes 4, 6                  MaxEnergyInc -> ForwardEuler / RungeKutta4  no
//   schemes 7, 8, 9               MaxStrainInc -> ForwardEuler in BOTH switch
//              branches, including `case INT_MAXSTR_MFE` -- so 7 does NOT reach
//              ModifiedEuler despite its name. Read the switch, not the name.
bool
LadrunoSANISAND::schemeReachesModifiedEuler(void) const
{
    // mScheme is `char unsigned` in the base, so s is in [0, 255] -- there is no
    // negative case to test for, and writing one would be dead code that reads as
    // a guard.
    const int s = (int)mScheme;
    if (s == INT_LSANISAND_ModifiedEuler || s == INT_LSANISAND_MAXENE_MFE)
        return true;
    // Ladruno (WP-108): scheme 2's implicit retry ladder (BackwardEuler_CPPM,
    // ManzariDafalias.cpp ~2472-2588) falls back to explicit_integrator on
    // non-convergence or ladder exhaustion, and that switch does not enumerate
    // INT_BackwardEuler, so it hits `default:` -> ModifiedEuler -- the same
    // seam -maxSubsteps/-honorTolR read. schemeReachesModifiedEuler() answers
    // "can this deck's cap ever bind", not "does every step of this scheme
    // call ModifiedEuler", so scheme 2's conditional (fallback-only) routing
    // still earns `true`: measured on WP-105/F12, a `-maxSubsteps 100` cap
    // turned a completing 40/40 run into a refusal at step 18. Returning
    // `false` here made the constructor and print() warnings below claim the
    // cap has NO EFFECT on scheme 2, which is false -- see LEDGER_quirks.md.
    if (s == INT_LSANISAND_BackwardEuler)
        return true;
    // Scheme numbers the base's switch does not enumerate fall through
    // explicit_integrator's `default:`, which is ModifiedEuler.
    if (s > 9 && s != INT_LSANISAND_RungeKutta45)
        return true;
    return false;
}

// Ladruno: PER-DECK-MATERIAL echo (ADR 86 section 4.4).
//
// Deliberately NOT latched behind a `static bool printedOnce` -- a latched
// message is observable only by whichever test in a session runs first, which is
// exactly how the p_residual defect stayed invisible. Every `nDMaterial
// LadrunoSANISAND ...` command echoes, every time, in every process.
//
// But NOT once per Gauss point either. `getCopy(const char*)` runs a full
// constructor for EVERY integration point, so echoing unconditionally put one
// 207-byte line per Gauss point on stderr: measured at 10 lines for a single
// stdBrick and 514 for 64 of them, i.e. ~400k lines (~83 MB) before the first
// analysis step on a 50k-element model. That is not what section 4.4 asks for --
// its requirement is that the message not be LATCHED, and echoing once per deck
// command satisfies that in full.
//
// The discriminator is the class tag, which needs no signature change: the
// object the parser builds carries ND_TAG_LadrunoSANISAND, while every
// Gauss-point copy is a wrapper (ND_TAG_LadrunoSANISAND{3D,PlaneStrain}). So the
// deck-level material announces itself and its copies stay quiet. `Print()` is
// unguarded and still reports the constants for ANY instance on demand, so a
// per-Gauss-point record is still obtainable when someone actually wants one.
void
LadrunoSANISAND::echoLadrunoConstants(void)
{
    if (this->getClassTag() != ND_TAG_LadrunoSANISAND)   // Ladruno: copies stay quiet
        return;

    opserr << "LadrunoSANISAND tag " << this->getTag()
           << ": p_residual = " << m_Presidual;
    if (mPresidualInput == 0.0)
        opserr << " (default, cohesionless)";
    else
        opserr << " (user)";

    // Ladruno (ADR-93 II.1): echoed next to p_residual because the pair is the
    // whole point -- p_residual floors STRENGTH and never the moduli, pRe floors
    // STIFFNESS and never the strength. Named with what it does, so a reader
    // cannot mistake it for a second cohesion.
    opserr << ", pRe = " << m_PreElastic;
    if (mPreElasticInput == 0.0)
        opserr << " (default, OFF: G, K ~ sqrt(max(p, p_min)/P_atm), no stiffness floor)";
    else
        opserr << " (user, ELASTIC-ONLY floor: G, K ~ sqrt(max(p + pRe, p_min)/P_atm);"
                  " yield surface, psi, M^b, M^d, D and p_min UNCHANGED -- ADR 93 II.1)";

    // Ladruno (ADR-93 II.1, blue-team SHOULD-4): the one interaction between the
    // two low-stress constants that a deck cannot see from either value alone.
    // Unfloored the moduli argument is max(p, p_min); floored it is
    // max(p + pRe, p_min). At the free-surface ring, p -> 0, so the floored
    // argument tends to max(pRe, p_min): if pRe <= p_min the m_Pmin STRESS clamp
    // already supplies the larger number and the floor buys NOTHING exactly where
    // it was asked to buy something -- while still perturbing G by
    // sqrt((p + pRe)/p) everywhere p is finite. That is the worst of both and it
    // is silent, so say it.
    if (mPreElasticInput > 0.0 && mPreElasticInput <= m_Pmin)
        opserr << " [NOTE: pRe <= p_min = " << m_Pmin
               << ", so as p -> 0 the p_min stress clamp already dominates the floor"
                  " and the ring gains NO stiffness; the floor still perturbs G, K"
                  " wherever p is comparable to pRe. Raise pRe above p_min, or drop it]";

    opserr << ", p_min = " << m_Pmin;
    if (mPminInput < 0.0)
        opserr << " (default = 1e-3*P_atm, P_atm = " << m_P_atm << ")";
    else
        opserr << " (user)";

    // Ladruno (ADR-86 PR-3): the honoured ModifiedEuler substep error tolerance.
    // Named as a NUMBER, not as a flag state -- "honorTolR = 1" tells the reader
    // what was asked for, "TolE = 1e-06" tells them what the integrator ran.
    if ((int)mScheme == LADRUNO_INT_SAS_ME)                          // Ladruno WP-129
        opserr << ", honorTolR = " << mHonorTolR
               << " (INERT: IntScheme 129 = SAS-ME uses TolR = " << mTolR
               << " as its substep tolerance)";
    else
    opserr << ", honorTolR = " << mHonorTolR
           << " (ModifiedEuler substep TolE = "
           << (mHonorTolR ? mTolR : 1.0e-4)
           << (mHonorTolR ? ", this deck's TolR" : ", vanilla's hardcoded value")
           << ")";

    // Ladruno (ADR-86b): the TANGENT the deck will actually run. This is echoed
    // because the parser default MOVED (0 -> 2) and a silent default change is
    // exactly the defect class this class exists to make impossible. Named as a
    // tangent, not as a number, so the reader does not have to remember the map.
    opserr << ", TanType = " << (int)mTangType << " ("
           << ((int)mTangType == 0 ? "ELASTIC mCe -- Newton degrades to modified Newton"
              : ((int)mTangType == 1 ? "continuum mCep" : "consistent mCep_Consistent (unsymmetric)"))
           << ")";
    // Ladruno WP-130: the one place the CPPM tangent sign reaches an element.
    if ((int)mTangType == 2 && (int)mScheme == INT_LSANISAND_BackwardEuler)
        opserr << (mCPPMTangentFix
                     ? " [IntScheme 2: CPPM tangent sign FIXED (WP-130 default; ManzariDafalias"
                       " hands out its negative -- -cppmTangent vanilla reproduces that)]"
                     : " [IntScheme 2: -cppmTangent vanilla -- the CPPM tangent is handed out"
                       " with ManzariDafalias' WRONG SIGN (negative definite); reproduction only]");

    // Ladruno (ADR-86b): the substep-count cap. Say the NUMBER and say what
    // happens when it fires -- "0" alone reads like "no substeps".
    opserr << ", maxSubsteps = " << mMaxSubsteps;
    if (mMaxSubsteps == 0)
        opserr << " (UNCAPPED, vanilla: dT_min = 1e-6 is the only bound)";
    else
        opserr << " (ModifiedEuler FAILS the update past this many substeps,"
                  " so the step can be cut)";

    // Ladruno ADR-92 P2-5: reported unconditionally (not gated on -implex) --
    // the defect it repairs is in the base's integrate(), not in ADR-92's own
    // code, so this guard is active on every LadrunoSANISAND deck.
    opserr << ", reversalTol " << mReversalTol;
    if (mReversalTol == 0.0)
        opserr << " (DISABLED: integrate()'s loading-reversal reset is never undone)";
    else
        opserr << " (undoes integrate()'s mAlpha_in loading-reversal reset when"
                  " ||eps - eps_n|| falls below this, i.e. treats it as round-off noise)";

    // Ladruno ADR-92 P2-5b: the relative half of the same guard, echoed on the
    // same unconditional rule.
    opserr << ", reversalRel " << mReversalRel;
    if (mReversalRel == 0.0)
        opserr << " (relative part DISABLED: only reversalTol's absolute test applies)";
    else
        opserr << " (SECOND threshold = reversalRel * ||last committed d_eps||;"
                  " a hold's noise tracks the solver tolerance, not round-off, so the"
                  " absolute test alone under-catches it)";

    // Ladruno ADR-92 P2-5c: unconditional, not gated on reversalTol/reversalRel
    // (or on -implex) -- ops_Dt == 0.0 is checked ahead of both.
    opserr << "; reversal test skipped on dt == 0 (ops_Dt, unconditionally --"
              " a hold has no loading to test for a reversal in); hold-skip"
              " commits counted in implexGuards[5]";

    // ADR 86 D5a (still open) / D5b (repaired in vanilla by PR-2).
    // The PR-1 text here read "D_factor ... ships UNCHANGED and is still
    // kPa-dimensional in this PR". PR-2 non-dimensionalised the sigmoid at all
    // four sites, so that sentence became FALSE the moment PR-2 merged and stayed
    // in the echo -- a stale claim in exactly the channel this class exists to
    // make trustworthy. Corrected in PR-3.
    // NB the wording avoids the literal token `p_residual = <value>`: the battery
    // counts echo LINES by that signature to prove the echo is not latched, and
    // an earlier draft of this sentence containing "once p_residual = 0" doubled
    // that count. Prose in a machine-read stream has to stay out of the machine's
    // way.
    opserr << " [D5b: D_factor sigmoid non-dimensionalised in vanilla (PR-2),"
              " an exact no-op at P_atm = 101; D5a: whether it should exist at all"
              " once the residual pressure is zero is still OPEN]";

    opserr << endln;

    // Ladruno ADR-92 P2-7c: unconditional, like the P2-5c line above -- the
    // mAlpha_in mode fires on EITHER path (not gated on -implex), and the
    // synthetic companion return only under -implex AND -implexFlipAbsorb,
    // but the deck-level echo is one cheap line and this is the channel
    // section 4.4 asks for.
    opserr << "LadrunoSANISAND tag " << this->getTag()
           << ": -flipAlphaIn " << (mFlipAlphaInMode == FLIP_ALPHA_IN_INIT ? "init" : "vanilla")
           << " (flip: alpha_in := alpha "
           << (mFlipAlphaInMode == FLIP_ALPHA_IN_INIT                                       // Ladruno WP-112 (F14)
                 ? "(init, the DEFAULT since WP-112: deterministic at every point,"
                   " independent of round-off and of the MKL thread count)"
                 : "(vanilla, opt-in: unchanged -- the base's own loading-reversal"
                   " sign test decides; where alpha - alpha_in is at round-off (e.g."
                   " after elastic-stage holds) its SIGN, and so the first plastic"
                   " step, is decided by round-off -- TIMs F14. A once-per-point"
                   " warning names such a state)")
           << "), -implexFlipAbsorb "
           << (mImplexOpt.flipAbsorb
                 ? "on (the flip commits a zero-pseudo-time-increment companion return,"
                   " absorbing flip drift into the committed state immediately)"
                 : "OFF (the DEFAULT: the flip commits nothing beyond mElastFlag's own"
                   " effect on the next real step -- required for the ADR-92 gate-5"
                   " -implex ON-vs-OFF byte-identity on a zero-free-DOF deck)")
           << endln;

    // Ladruno (ADR-86 PR-3): -honorTolR 1 on a scheme that never calls
    // ModifiedEuler() is accepted, stored and wired -- and does nothing. Say so
    // at construction rather than letting the deck's author infer it from a
    // runtime that did not change.
    if (mHonorTolR != 0 && !this->schemeReachesModifiedEuler()) {
        opserr << "WARNING LadrunoSANISAND tag " << this->getTag()
               << ": -honorTolR 1 has NO EFFECT with IntScheme " << (int)mScheme
               << ". The seam it sets (ManzariDafalias mHonorTolRInME) is read at"
               << " exactly one site, inside ModifiedEuler(), and this scheme does"
               << " not route there."
               << (((int)mScheme == INT_LSANISAND_RungeKutta45)
                     ? " IntScheme 45 (RungeKutta45) already honours TolR"
                       " unconditionally -- ModifiedEuler was the outlier that did"
                       " not, which is why the seam exists."
                     : " Use IntScheme 1 (ModifiedEuler) if you want it.")
               << endln;
    }

    // Ladruno (ADR-86b): -maxSubsteps reads the SAME single site as -honorTolR
    // (inside ModifiedEuler), so it has exactly the same inertness hazard and
    // gets exactly the same warning. Kept as a separate `if` rather than folded
    // into the one above so that a deck setting only one of the two flags is
    // told about the one it set.
    if (mMaxSubsteps != 0 && !this->schemeReachesModifiedEuler()) {
        opserr << "WARNING LadrunoSANISAND tag " << this->getTag()
               << ": -maxSubsteps " << mMaxSubsteps << " has NO EFFECT with IntScheme "
               << (int)mScheme << ". The seam it sets (ManzariDafalias mMaxSubstepsInME)"
               << " is read at exactly one site, inside ModifiedEuler(), and this scheme"
               << " does not route there. Use IntScheme 1 (ModifiedEuler) if you want it."
               << endln;
    }
}

// SHADOW of ManzariDafalias::initialize() -- non-virtual, same signature, on
// purpose. See the DESIGN NOTE in LadrunoSANISAND.h. This is what stops the base
// recomputing p_r from P_atm anywhere the derived type is statically known.
void
LadrunoSANISAND::initialize()
{
    ManzariDafalias::initialize();   // the base must still run its own init
    this->applyLadrunoConstants();   // Ladruno: and we take the last write

    this->refreshInitialElasticOperator();   // Ladruno (ADR-93 II.1)

    // Ladruno (ADR-92 P1): a revertToStart puts the material back at step 0, so
    // the extrapolation history has to go with it -- d_eps_p(n) from a discarded
    // load path is the single most misleading thing this class could carry
    // forward. The OPTION SET survives, exactly as p_residual does.
    this->ladrunoImplexInitState();
}

// ===========================================================================
//  revertToStart -- replicates ManzariDafalias::revertToStart (:465-476) but
//  routes through THIS class's initialize().
//
//  Without this override the base version runs, and its `this->initialize()`
//  binds statically to ManzariDafalias::initialize() inside the base TU, which
//  restores m_Presidual = 1.0e-2*P_atm MID-ANALYSIS. It looks like the most
//  skippable of the six overrides. It is not.
// ===========================================================================
int
LadrunoSANISAND::revertToStart(void)
{
    // added: C.McGann, U.Washington for InitialStateAnalysis
    if (ops_InitialStateAnalysis) {
        // do nothing, keep state variables from last step
    } else {
        // normal call for revertToStart (not initialStateAnalysis)
        this->initialize();          // Ladruno: LadrunoSANISAND::initialize(), not the base's

        // Ladruno WP-99 (F7): the ONE place the commit-time refusal latch is
        // cleared. revertToStart puts the material back at step 0, so the
        // corrupt commit the latch was protecting against no longer exists --
        // unlike revertToLastCommit, where it IS the state being returned to.
        // Deliberately NOT in ladrunoImplexInitState(): that function also runs
        // at the elastoplastic stage flip (ladrunoImplexInitState's own comment),
        // and a flip must not silently un-latch a material that has already
        // refused a commit.
        mImplexCommitRefusedLatch = false;   // Ladruno WP-99 (F7)
    }

    // Ladruno WP-127 (F20a): the per-instance ModifiedEuler census counts
    // "since revertToStart" -- in both branches, because an initial-state
    // analysis that keeps its state still starts a new count here. NOT reset by
    // revertToLastCommit (a failed step's cost must survive for the post-mortem).
    this->ladrunoResetMEStats();          // Ladruno WP-127
    this->ladrunoResetSasStats();         // Ladruno WP-129: sasStats, same rule
    // Ladruno WP-152 (review #5): the separation state is state, not census --
    // an InitialStateAnalysis revert keeps the stress, so it keeps the separation
    // that produced it (and the census column that reports it).
    if (ops_InitialStateAnalysis)
        mLadrunoSas.stats[LSAS_SEP_ACTIVE] = mLadrunoSas.sep_n ? 1.0 : 0.0;
    else
        this->ladrunoResetSasSep();
    mLadrunoCommits = mLadrunoCommitReseats = mLadrunoCommitDAlphaIn = 0.0;   // Ladruno WP-153
    if (!ops_InitialStateAnalysis)                                             // Ladruno WP-278: a kept state keeps its window
        mLadrunoDualArmed = false;
    for (int i = 0; i < LDUAL_STATS_N; i++)                                    // Ladruno WP-272; WP-279: 12
        mLadrunoDualStats[i] = 0.0;
    mLadrunoDualValid = false;                                                 // Ladruno WP-272
    mLadrunoDualCapped = false;                                                // Ladruno WP-272
    mLadrunoDualPending = 0;                                                   // Ladruno WP-279: with Valid
    mLadrunoDualReadSinceUpdate = mLadrunoDualReadThisStep = false;            // Ladruno WP-279
    mLadrunoDualEagerUnread = false;                                           // Ladruno WP-279

    return 0;
}

// ===========================================================================
//  getCopy
// ===========================================================================

NDMaterial *
LadrunoSANISAND::getCopy(void)
{
    // Mirrors ManzariDafalias::getCopy(void): the dimension-specific subclass is
    // responsible. LadrunoSANISAND3D / LadrunoSANISANDPlaneStrain override this.
    opserr << "LadrunoSANISAND::getCopy -- subclass responsibility\n";
    exit(-1);
    return 0;
}

NDMaterial *
LadrunoSANISAND::getCopy(const char *type)
{
    // Ladruno: the base version hardcodes `new ManzariDafaliasPlaneStrain(...)`
    // and `new ManzariDafalias3D(...)` (ManzariDafalias.cpp:392-410), so
    // inheriting it would silently strip p_residual/p_min at EVERY Gauss point --
    // the deck would echo the settings once and then run vanilla everywhere.
    if (strcmp(type, "PlaneStrain2D") == 0 || strcmp(type, "PlaneStrain") == 0) {
        LadrunoSANISANDPlaneStrain *clone;
        clone = new LadrunoSANISANDPlaneStrain(this->getTag(), m_G0, m_nu, m_e_init, m_Mc,
                       m_c, m_lambda_c, m_e0, m_ksi, m_P_atm, m_m, m_h0, m_ch, m_nb, m_A0,
                       m_nd, m_z_max, m_cz, massDen, mScheme, mTangType, mJacoType, mTolF, mTolR,
                       mPresidualInput, mPminInput, mHonorTolR, mMaxSubsteps);        // Ladruno
        // Ladruno (ADR-92 P1): the IMPL-EX request is not a constructor argument
        // (header note), so it is transferred here. Quietly -- this runs once per
        // Gauss point. The HISTORY is deliberately NOT transferred: a fresh
        // integration point starts with d_eps_p = 0, which makes its first
        // plastic step a pure elastic prediction, exactly as at the stage flip.
        clone->setLadrunoImplexOptions(mImplexOpt, false);                            // Ladruno
        // Ladruno ADR-92 P2-5: not a constructor argument either -- the wrapper's
        // own constructor does not carry the trailing reversalTol slot (out of
        // this class's file scope), so it is copied here, on the same rule as
        // the IMPL-EX option set just above.
        clone->mReversalTol = mReversalTol;                                           // Ladruno ADR-92 P2-5
        // Ladruno ADR-92 P2-5b: same rule as mReversalTol just above (the deck's
        // request); mDEpsNormCommit is 0.0 on "this" (the prototype is never
        // stepped), so this is a no-op that leaves the fresh Gauss point at 0.0,
        // exactly the "fresh integration point starts with no history" rule the
        // d_eps_p comment above states.
        clone->mReversalRel     = mReversalRel;                                      // Ladruno ADR-92 P2-5b
        clone->mDEpsNormCommit  = mDEpsNormCommit;                                   // Ladruno ADR-92 P2-5b
        clone->mFlipAlphaInMode = mFlipAlphaInMode;                                  // Ladruno ADR-92 P2-7
        // Ladruno ADR-92 P2-7c: unlike mPrimed, mFlipSeen crosses getCopy -- a
        // clone made AFTER this instance's own flip must not re-run the
        // once-per-flip handling either.
        clone->mFlipSeen        = mFlipSeen;                                        // Ladruno ADR-92 P2-7c
        // Ladruno (ADR-93 II.1): -pRe is not a WRAPPER constructor argument (the
        // wrappers' signatures stop at maxSubsteps, exactly as they do for
        // mReversalTol above), so it is transferred here and then re-asserted on
        // the base seam. applyLadrunoConstants() is the only writer of
        // m_PreElastic, and the clone's own constructor has already run it once
        // with the wrapper default 0.0 -- so it MUST run again here, after the
        // request has been copied, or every Gauss point would silently run with
        // the floor OFF while the deck-level prototype echoed it ON. That is the
        // ADR-86 section 3 defect, in a new variable.
        clone->mPreElasticInput = mPreElasticInput;                                 // Ladruno (ADR-93 II.1)
        clone->mCPPMOnFail      = mCPPMOnFail;                                      // Ladruno WP-130
        clone->mCPPMHalvings    = mCPPMHalvings;                                    // Ladruno WP-130
        clone->mCPPMLineSearch  = mCPPMLineSearch;                                  // Ladruno WP-130
        clone->mMEFallback      = mMEFallback;                                      // Ladruno WP-130
        clone->mCPPMStart       = mCPPMStart;                                       // Ladruno WP-130
        clone->mCPPMTangentFix  = mCPPMTangentFix;                                  // Ladruno WP-130
        clone->setLadrunoDualTangent(mLadrunoDualTangent, false);                   // Ladruno WP-272
        clone->mLadrunoDualArmed = mLadrunoDualArmed;                               // Ladruno WP-278
        clone->mLadrunoDualStrategy = mLadrunoDualStrategy;                         // Ladruno WP-279
        clone->applyLadrunoConstants();                                             // Ladruno (ADR-93 II.1)
        clone->refreshInitialElasticOperator();                                     // Ladruno (ADR-93 II.1)
        for (int i = 0; i < LMS_COUNT; i++)                                         // Ladruno WP-127
            clone->mLadrunoMEStats[i] = mLadrunoMEStats[i];                         // Ladruno WP-127
        clone->mLadrunoSas.opt = mLadrunoSas.opt;                                   // Ladruno WP-129
        for (int i = 0; i < LSAS_COUNT; i++)                                        // Ladruno WP-129
            clone->mLadrunoSas.stats[i] = mLadrunoSas.stats[i];                     // Ladruno WP-129
        clone->mLadrunoCommits        = mLadrunoCommits;                            // Ladruno WP-153
        clone->mLadrunoCommitReseats  = mLadrunoCommitReseats;                      // Ladruno WP-153
        clone->mLadrunoCommitDAlphaIn = mLadrunoCommitDAlphaIn;                     // Ladruno WP-153
        return clone;
    } else if (strcmp(type, "ThreeDimensional") == 0 || strcmp(type, "3D") == 0) {
        LadrunoSANISAND3D *clone;
        clone = new LadrunoSANISAND3D(this->getTag(), m_G0, m_nu, m_e_init, m_Mc, m_c, m_lambda_c,
                       m_e0, m_ksi, m_P_atm, m_m, m_h0, m_ch, m_nb, m_A0, m_nd, m_z_max, m_cz,
                       massDen, mScheme, mTangType, mJacoType, mTolF, mTolR,
                       mPresidualInput, mPminInput, mHonorTolR, mMaxSubsteps);        // Ladruno
        clone->setLadrunoImplexOptions(mImplexOpt, false);                            // Ladruno (ADR-92 P1)
        clone->mReversalTol = mReversalTol;                                           // Ladruno ADR-92 P2-5
        clone->mReversalRel     = mReversalRel;                                      // Ladruno ADR-92 P2-5b
        clone->mDEpsNormCommit  = mDEpsNormCommit;                                   // Ladruno ADR-92 P2-5b
        clone->mFlipAlphaInMode = mFlipAlphaInMode;                                  // Ladruno ADR-92 P2-7
        clone->mFlipSeen        = mFlipSeen;                                        // Ladruno ADR-92 P2-7c
        // Ladruno (ADR-93 II.1): -pRe is not a WRAPPER constructor argument (the
        // wrappers' signatures stop at maxSubsteps, exactly as they do for
        // mReversalTol above), so it is transferred here and then re-asserted on
        // the base seam. applyLadrunoConstants() is the only writer of
        // m_PreElastic, and the clone's own constructor has already run it once
        // with the wrapper default 0.0 -- so it MUST run again here, after the
        // request has been copied, or every Gauss point would silently run with
        // the floor OFF while the deck-level prototype echoed it ON. That is the
        // ADR-86 section 3 defect, in a new variable.
        clone->mPreElasticInput = mPreElasticInput;                                 // Ladruno (ADR-93 II.1)
        clone->mCPPMOnFail      = mCPPMOnFail;                                      // Ladruno WP-130
        clone->mCPPMHalvings    = mCPPMHalvings;                                    // Ladruno WP-130
        clone->mCPPMLineSearch  = mCPPMLineSearch;                                  // Ladruno WP-130
        clone->mMEFallback      = mMEFallback;                                      // Ladruno WP-130
        clone->mCPPMStart       = mCPPMStart;                                       // Ladruno WP-130
        clone->mCPPMTangentFix  = mCPPMTangentFix;                                  // Ladruno WP-130
        clone->setLadrunoDualTangent(mLadrunoDualTangent, false);                   // Ladruno WP-272
        clone->mLadrunoDualArmed = mLadrunoDualArmed;                               // Ladruno WP-278
        clone->mLadrunoDualStrategy = mLadrunoDualStrategy;                         // Ladruno WP-279
        clone->applyLadrunoConstants();                                             // Ladruno (ADR-93 II.1)
        clone->refreshInitialElasticOperator();                                     // Ladruno (ADR-93 II.1)
        for (int i = 0; i < LMS_COUNT; i++)                                         // Ladruno WP-127
            clone->mLadrunoMEStats[i] = mLadrunoMEStats[i];                         // Ladruno WP-127
        clone->mLadrunoSas.opt = mLadrunoSas.opt;                                   // Ladruno WP-129
        for (int i = 0; i < LSAS_COUNT; i++)                                        // Ladruno WP-129
            clone->mLadrunoSas.stats[i] = mLadrunoSas.stats[i];                     // Ladruno WP-129
        clone->mLadrunoCommits        = mLadrunoCommits;                            // Ladruno WP-153
        clone->mLadrunoCommitReseats  = mLadrunoCommitReseats;                      // Ladruno WP-153
        clone->mLadrunoCommitDAlphaIn = mLadrunoCommitDAlphaIn;                     // Ladruno WP-153
        return clone;
    } else {
        opserr << "LadrunoSANISAND::getCopy failed to get copy: " << type << endln;
        return 0;
    }
}

// ===========================================================================
//  sendSelf / recvSelf
//
//  The base Vector(97) wire format is UNCHANGED -- mixed-build parallel and
//  database restore against vanilla ManzariDafalias keep working, and the class
//  tag already separates the two materials. One extra Vector(4) follows it on the
//  same channel:
//
//      data(0) = mPresidualInput   (as given by the user)
//      data(1) = mPminInput        (as given; < 0 = "1e-3*P_atm" sentinel)
//      data(2) = m_Presidual       (the RESOLVED value actually in force)
//      data(3) = (double)mHonorTolR
//      data(4) = (double)mMaxSubsteps   (Ladruno, ADR-86b)
//
//  Ladruno (ADR-92 P1) widened it again, 5 -> 22, for the IMPL-EX option set and
//  its ONE history variable:
//
//      data(5)      = (double)mImplexOpt.enabled
//      data(6)      = (double)mImplexOpt.control
//      data(7)      = mImplexOpt.errorTol
//      data(8)      = mImplexOpt.reductionLimit
//      data(9)      = mImplexOpt.alpha
//      data(10)     = (double)mImplexOpt.dtSource
//      data(11)     = mImplexOpt.dtUser
//      data(12)     = mImplexDt          )
//      data(13)     = mImplexDtCommit    ) the step state -- WITHOUT dt_n the
//      data(14)     = mImplexDt0         ) restored point would extrapolate by
//      data(15)     = mImplexFactor      ) the wrong factor on its first step
//      data(16..21) = mImplexDEpsP(0..5) = d_eps_p(n), the D1 history
//
//  Ladruno ADR-92 P2 widened it once more, 22 -> 25:
//
//      data(22)     = (double)mImplexOpt.floorMode   (-implexFloor, P2-1)
//      data(23)     = (double)mImplexOpt.guard       (-implexGuard, P2-2)
//      data(24)     = (double)mImplexGuardArmed      the ARMED guard, P2-2
//
//  Ladruno ADR-92 P2-5 widened it once more, 25 -> 26:
//
//      data(25)     = mReversalTol   (-reversalTol; NOT an IMPL-EX option --
//                      see the parser comment -- but carried on the same
//                      wire because it is per-material deck-level state, on
//                      the same rule as mPresidualInput/mPminInput above)
//
//  Ladruno ADR-92 P2-6 widened it once more, 26 -> 27:
//
//      data(26)     = (double)mImplexOpt.trialGuard  (-implexTrialGuard)
//
//  Ladruno ADR-92 P2-5b widened it once more, 27 -> 29:
//
//      data(27)     = mReversalRel        (-reversalRel; same non-IMPL-EX rule
//                      as mReversalTol/data(25) above)
//      data(28)     = mDEpsNormCommit     (the norm of the last COMMITTED
//                      strain increment mReversalRel scales off -- COMMITTED
//                      state, crossed for the same reason mImplexDEpsP is:
//                      an MP worker that receives a material and starts its
//                      relative threshold from zero runs a different guard
//                      from the rank beside it on the very next step)
//
//  Ladruno ADR-92 P2-7 (redesign) widened it once more, 29 -> 30:
//
//      data(29)     = (double)mFlipAlphaInMode   (-flipAlphaIn; same
//                      non-IMPL-EX rule as mReversalTol/mReversalRel above --
//                      the deck's request, per-material deck-level state)
//
//  Ladruno ADR-92 P2-7c widened it once more, 30 -> 32:
//
//      data(30)     = (double)mImplexOpt.flipAbsorb   (-implexFlipAbsorb;
//                      the deck's request, same rule as the rest of
//                      mImplexOpt -- it is also carried inside
//                      setLadrunoImplexOptions()'s own struct copy on the
//                      getCopy(const char*) path, but the wire still needs
//                      its own explicit slot because recvSelf reconstructs
//                      the option set field by field)
//      data(31)     = (double)mFlipSeen   (Ladruno ADR-92 P2-7c: NOT sent by
//                      887fea475's mStageFlipHandled -- a database-restored
//                      material re-ran the once-per-flip handling on a
//                      redundant `updateMaterialStage` re-assert. mFlipSeen
//                      IS the per-instance idempotency gate now, so it has
//                      to cross for the same reason mImplexDtCommit does: a
//                      restored/MP-received instance that "forgets" it
//                      already handled the flip re-commits the
//                      -implexFlipAbsorb companion return on top of state
//                      that already includes it.)
//
//  Ladruno ADR-92 P2-9 widened it once more, 32 -> 33:
//
//      data(32)     = (double)mImplexOpt.factorMode  (-implexFactor; the
//                      deck's request, same rule as the rest of mImplexOpt --
//                      recvSelf reconstructs the option set field by field, so
//                      the wire needs its own slot even though
//                      setLadrunoImplexOptions()'s struct copy carries it on
//                      the getCopy(const char*) path)
//
//  Ladruno WP-99 (F7) widened it once more, 33 -> 34:
//
//      data(33)     = (double)mImplexCommitRefusedLatch   the commit-time
//                      refusal latch. COMMITTED-state-derived and sticky, so it
//                      crosses for the same reason mImplexDtCommit and
//                      mImplexGuardArmed do: a rank (or a restored datastore)
//                      that receives a material which has REFUSED a commit and
//                      restarts with the latch clear resumes producing exactly
//                      the invalid answers the latch exists to stop -- silently,
//                      and only on that rank.
//
//  Ladruno WP-127 widened it once more, 35 -> 35 + LMS_COUNT (= 52):
//
//      data(35..35+LMS_COUNT-1) = mLadrunoMEStats[], the per-instance ModifiedEuler
//                      census behind the `substepStats` response (cumulative,
//                      so it crosses for the reason mImplexCommitRefusedLatch
//                      does: a received instance must not forget its history).
//
//  WIRE LAYOUT since the WP-129 + WP-130 merge -- named constants in
//  LadrunoSANISAND.h (LWIRE_*), the ONLY place offsets are derived:
//      [0, 35)                         the constants above
//      [LWIRE_CENSUS, +LMS_COUNT)      the substep census (WP-127, widened by WP-130)
//      [LWIRE_CPPM, +LWIRE_CPPM_N)     WP-130: mCPPMOnFail, mCPPMHalvings,
//                                      mCPPMLineSearch, mMEFallback, mCPPMStart,
//                                      mCPPMTangentFix, mLadrunoLatchCause
//      [LWIRE_SAS, +LWIRE_SAS_OPT_N)   WP-129: errFloor, alphaBoundTol, alphaProject,
//                                      alphaInMode, errorVars, alphaEntryTol;
//                                      WP-151: hFloor, reseatHyst, softCap;
//                                      WP-152: tcPsep, tcPcontact, tcP0Max
//      [.., +LSAS_COUNT)               WP-129: the sasStats census (WP-151 appends 3,
//                                      WP-152 appends 8)
//      [LWIRE_SEP, +2)                 WP-152: the committed sep_n, sepTr_n
//      LWIRE_TAG                       WP-151: the layout tag (kLadrunoSanWireTag)
//      LWIRE_SIZE                      the total (never 97: static_assert in the header)
//  (Before the merge both WPs indexed their blocks at 35+LMS_COUNT: a restored
//  point read WP-129's defaults as CPPM options -- review #868 item 1.)
//
//  mImplexCtlFPending (P2-9) is NOT sent: it is the per-step arm for the f*
//  computation, transient and reconstructible from mImplexStepArmed, on the
//  same rule as mImplexStepArmed and mPrimed themselves.
//
//  mPrimed is still NOT sent, on the same rule as
//  mImplexGuardReversal/mImplexGuardSoftening above: it is transient,
//  reconstructible from the next commit.
//
//  mImplexGuardArmed is COMMITTED-state-derived and decides the very next step's
//  f, so it crosses for the same reason mImplexDtCommit does: a rank that
//  receives a material whose committed predecessor was softening, and restarts
//  with the guard disarmed, runs a different operator from the rank beside it.
//  mImplexGuardReversal / mImplexGuardSoftening are the diagnostic split of that
//  one bit and are NOT sent, on the same rule as mImplexError.
//
//  d_eps_p is COMMITTED state and has to cross the wire for the same reason
//  mAlpha_n does: an MP worker that receives a material mid-analysis and
//  restarts its extrapolation from zero silently runs a different constitutive
//  law from the rank beside it -- which is the ADR-86 section 3 defect, in a new
//  variable. mImplexError / the clamp counters are diagnostics and are NOT sent.
//
//  ADR-86b widened this Vector(4) to a Vector(5). Both ends of any channel are
//  the SAME BUILD in every supported workflow (an MP job runs one binary; a
//  FileDatastore is read back by the engine that wrote it), so this is a
//  fork-internal format and no compatibility shim is owed. What it DOES break is
//  reading a datastore written by a pre-ADR-86b build -- that is a size mismatch
//  on a different FileDatastore file, i.e. a loud failure, not a silent one.
//
//  data(2) is redundant with data(0) today. It is sent anyway so a restored
//  material can be compared against what the sender was actually running without
//  re-deriving it -- that comparison is the whole point of ADR 86 section 3, in
//  which serial and MP were found to be running different soils with nothing
//  warning.
//
//  Vectors of different sizes go to different FileDatastore files
//  (FileDatastore.cpp:823-856 keys the file by Vector::Size()), so a Vector(4)
//  cannot collide with the base's Vector(97) under the same dbTag/commitTag.
//  On a stream channel (MPI) the two sends are simply ordered, and recvSelf
//  reads them back in the same order.
// ===========================================================================

// Ladruno WP-151: the layout tag, the block's LAST entry (LWIRE_TAG in
// LadrunoSANISAND.h). FE_Datastore keys a sent Vector by its SIZE (FileDatastore:
// one file per `<size>.<commitTag>`) and then by dbTag, and the vanilla base sends
// its own Vector(97) under the SAME dbTag and commitTag -- so a Ladruno block that
// is also 97 long silently OVERWRITES the base state in the datastore. WP-151's
// first layout was exactly 97 (35 + 17 + 6 + 36 + 3) and every database round trip
// came back corrupted (tests/test_ladruno_sanisand.py::
// test_db_roundtrip_carries_presidual). The static_assert beside the LWIRE_* enum
// keeps any future column count off 97, and recvSelf warns when the tag it reads
// is not this one (a stream from another build, or an overwritten slot).
// LEDGER_quirks, WP-151. WP-152 changed the layout (the tension-cutoff options
// and the committed separation state), so the tag is now 152.
static const double kLadrunoSanWireTag = 272.1;   // 152.1: + tcP0Max and 4 census columns (review); 272.1: + LWIRE_DUAL (WP-272)
// Ladruno WP-301: the extension Vector's own layout tag (LWX_TAG, LadrunoSANISAND.h).
// The LWIRE block above is left as WP-272/278 wrote it, so older databases restore.
static const double kLadrunoSanWireExtTag = 301.1;

// Ladruno WP-301 round 4: the extension's fingerprint of its main record -- the committed
// strain and stress the base record carries, and a 32-bit FNV-1a of the LWIRE block's bytes
// (held exactly in a double). Computed from the members AFTER the base recvSelf restored
// them on the receiving side, so the two ends hash the same values.
void
LadrunoSANISAND::ladrunoWireFingerprint(const Vector &lwire, double fp[13]) const
{
    for (int i = 0; i < 6; i++) {
        fp[i]     = mEpsilon(i);
        fp[6 + i] = mSigma(i);
    }
    unsigned int h = 2166136261u;
    for (int k = 0; k < lwire.Size(); k++) {
        const double v = lwire(k);
        const unsigned char *b = reinterpret_cast<const unsigned char *>(&v);
        for (size_t j = 0; j < sizeof(double); j++) {
            h ^= b[j];
            h *= 16777619u;
        }
    }
    fp[12] = (double)h;
}

int
LadrunoSANISAND::sendSelf(int commitTag, Channel &theChannel)
{
    int res = ManzariDafalias::sendSelf(commitTag, theChannel);
    if (res < 0) {
        opserr << "WARNING: LadrunoSANISAND::sendSelf - base class failed to send" << endln;
        return -1;
    }

    static Vector ladrunoData(LWIRE_SIZE);   // Ladruno WP-127/129/130/151: layout in LadrunoSANISAND.h (LWIRE_*)

    ladrunoData(0) = mPresidualInput;
    ladrunoData(1) = mPminInput;
    ladrunoData(2) = m_Presidual;
    ladrunoData(3) = (double)mHonorTolR;
    ladrunoData(4) = (double)mMaxSubsteps;   // Ladruno (ADR-86b)

    // Ladruno (ADR-92 P1)
    ladrunoData(5)  = mImplexOpt.enabled ? 1.0 : 0.0;
    ladrunoData(6)  = mImplexOpt.control ? 1.0 : 0.0;
    ladrunoData(7)  = mImplexOpt.errorTol;
    ladrunoData(8)  = mImplexOpt.reductionLimit;
    ladrunoData(9)  = mImplexOpt.alpha;
    ladrunoData(10) = (double)mImplexOpt.dtSource;
    ladrunoData(11) = mImplexOpt.dtUser;
    ladrunoData(12) = mImplexDt;
    ladrunoData(13) = mImplexDtCommit;
    ladrunoData(14) = mImplexDt0;
    ladrunoData(15) = mImplexFactor;
    for (int i = 0; i < 6; i++)
        ladrunoData(16 + i) = mImplexDEpsP(i);

    // Ladruno ADR-92 P2
    ladrunoData(22) = (double)mImplexOpt.floorMode;
    ladrunoData(23) = mImplexOpt.guard ? 1.0 : 0.0;
    ladrunoData(24) = mImplexGuardArmed ? 1.0 : 0.0;

    // Ladruno ADR-92 P2-5
    ladrunoData(25) = mReversalTol;

    // Ladruno ADR-92 P2-6
    ladrunoData(26) = mImplexOpt.trialGuard ? 1.0 : 0.0;

    // Ladruno ADR-92 P2-5b
    ladrunoData(27) = mReversalRel;
    ladrunoData(28) = mDEpsNormCommit;

    // Ladruno ADR-92 P2-7 (redesign)
    ladrunoData(29) = (double)mFlipAlphaInMode;

    // Ladruno ADR-92 P2-7c
    ladrunoData(30) = mImplexOpt.flipAbsorb ? 1.0 : 0.0;
    ladrunoData(31) = mFlipSeen ? 1.0 : 0.0;

    // Ladruno ADR-92 P2-9
    ladrunoData(32) = (double)mImplexOpt.factorMode;

    // Ladruno WP-99 (F7)
    ladrunoData(33) = mImplexCommitRefusedLatch ? 1.0 : 0.0;

    // Ladruno (ADR-93 II.1): the deck's -pRe request. It MUST cross for exactly
    // the reason mPresidualInput does (ADR 86 section 3, the defect this class was
    // written about): an MP worker or a database-restored material that starts
    // with the floor at 0 while the rank beside it runs a floored one is running
    // a DIFFERENT elastic law, silently. The base seam m_PreElastic is not sent
    // separately -- it is not on the vanilla Vector(97) and recvSelf re-derives it
    // through applyLadrunoConstants(), which is the only writer.
    ladrunoData(34) = mPreElasticInput;

    // Ladruno WP-127 (F20a): the ModifiedEuler census, data(35 .. 35+LMS_COUNT-1).
    // Diagnostic, but CUMULATIVE per instance: a restored or MP-received material
    // that restarted it from zero would report a post-mortem that silently omits
    // everything before the transfer.
    for (int i = 0; i < LMS_COUNT; i++)
        ladrunoData(LWIRE_CENSUS + i) = mLadrunoMEStats[i];

    // Ladruno WP-130: the CPPM requests (LWIRE_CPPM .. +LWIRE_CPPM_N-1), after the census. Deck options,
    // so they cross for the reason mMaxSubsteps does (a received instance must
    // run the integrator the sender ran).
    ladrunoData(LWIRE_CPPM + 0) = (double)mCPPMOnFail;                  // Ladruno WP-130
    ladrunoData(LWIRE_CPPM + 1) = (double)mCPPMHalvings;                // Ladruno WP-130
    ladrunoData(LWIRE_CPPM + 2) = (double)mCPPMLineSearch;              // Ladruno WP-130
    ladrunoData(LWIRE_CPPM + 3) = (double)mMEFallback;                  // Ladruno WP-130
    ladrunoData(LWIRE_CPPM + 4) = (double)mCPPMStart;                   // Ladruno WP-130
    ladrunoData(LWIRE_CPPM + 5) = (double)mCPPMTangentFix;              // Ladruno WP-130
    ladrunoData(LWIRE_CPPM + 6) = (double)mLadrunoLatchCause;           // Ladruno WP-130 (review r1)
    // Ladruno WP-129: the SAS-ME option set (the deck's request) and its
    // per-instance census, after the WP-127 block. Indexed off LMS_COUNT so a
    // wider WP-127 census shifts this block instead of colliding with it.
    {
        const int b = LWIRE_SAS;   // Ladruno WP-130 merge: own offset (review #868 item 1)
        ladrunoData(b + 0) = mLadrunoSas.opt.errFloor;
        ladrunoData(b + 1) = mLadrunoSas.opt.alphaBoundTol;
        ladrunoData(b + 2) = (double)mLadrunoSas.opt.alphaProject;
        ladrunoData(b + 3) = (double)mLadrunoSas.opt.alphaInMode;
        ladrunoData(b + 4) = (double)mLadrunoSas.opt.errorVars;
        ladrunoData(b + 5) = mLadrunoSas.opt.alphaEntryTol;
        for (int i = 0; i < LSAS_COUNT; i++)
            ladrunoData(b + LWIRE_SAS_OPT_N + i) = mLadrunoSas.stats[i];
        ladrunoData(b + 6) = mLadrunoSas.opt.hFloor;       // Ladruno WP-151 (LWIRE_SAS_OPT_N 6 -> 9)
        ladrunoData(b + 7) = mLadrunoSas.opt.reseatHyst;   // Ladruno WP-151
        ladrunoData(b + 8) = mLadrunoSas.opt.softCap;      // Ladruno WP-151
        ladrunoData(b + 9) = mLadrunoSas.opt.tcPsep;       // Ladruno WP-152 (LWIRE_SAS_OPT_N 9 -> 11)
        ladrunoData(b + 10) = mLadrunoSas.opt.tcPcontact;  // Ladruno WP-152
        ladrunoData(b + 11) = mLadrunoSas.opt.tcP0Max;     // Ladruno WP-152 review #2 (11 -> 12)
    }
    // Ladruno WP-152: the COMMITTED separation state crosses for the reason the
    // committed stress does -- a restored point must stay separated.
    ladrunoData(LWIRE_SEP + 0) = mLadrunoSas.sep_n ? 1.0 : 0.0;
    ladrunoData(LWIRE_SEP + 1) = mLadrunoSas.sepTr_n;
    // Ladruno WP-278: the armed flag rides in the SAME slot (FE_Datastore keys a
    // vector by its size, so a new slot would break older databases): 0 off, 1 on
    // (both as WP-272 wrote them), 2 default, 3 default and armed.
    ladrunoData(LWIRE_DUAL) = (double)mLadrunoDualTangent                  // Ladruno WP-272
                            + ((mLadrunoDualTangent == 2 && mLadrunoDualArmed) ? 1.0 : 0.0);
    ladrunoData(LWIRE_TAG) = kLadrunoSanWireTag;                           // Ladruno WP-151

    res = theChannel.sendVector(this->getDbTag(), commitTag, ladrunoData);
    if (res < 0) {
        opserr << "WARNING: LadrunoSANISAND::sendSelf - failed to send Ladruno constants"
               << " to channel" << endln;
        return -1;
    }

    // Ladruno WP-301: the extension Vector (layout LWX_*). mCe crosses verbatim: the
    // base recvSelf REBUILDS it as GetStiffness(mK, mG) (ManzariDafalias.cpp:916), but
    // in a live run the two are not that pair -- commitState() moves mK, mG to the
    // COMMITTED stress (ManzariDafalias.cpp:615) and leaves mCe as the last
    // integrate() wrote it: BackwardEuler_CPPM's GetStiffness at the step's START
    // stress (:2764-2765) or its converged sub-step's nCe (:3066). mCe is what
    // getInitialTangent() hands out (mode F's criticalTimeStep) and what the next
    // integrate()'s loading-reversal test reads. The two cumulative censuses cross for
    // the WP-127 reason. The dual's RECORD does not (mCepDual, mLadrunoDualRec, Valid,
    // Capped: WP-279 transient, ~1.1 kB a point): a received point never holds an owed
    // record. But the flags that the NEXT update's census reads do cross (LWX_DFLAGS):
    // an owed record or an unread eager pass is retired AT the restore (census [9] /
    // [11], what ladrunoDualBeginUpdate would count one update later), and the two
    // read flags (the adaptive strategy's eager decision) are restored verbatim.
    // Round 4: it ends with a fingerprint of the main record (LWX_FP), so recvSelf can
    // tell a stale extension (another save's) from this one.
    static Vector ladrunoExt(LWX_SIZE);                                       // Ladruno WP-301
    ladrunoExt(LWX_TAG) = kLadrunoSanWireExtTag;
    for (int i = 0; i < 6; i++)
        for (int j = 0; j < 6; j++)
            ladrunoExt(LWX_CE + 6 * i + j) = mCe(i, j);
    ladrunoExt(LWX_COMMIT + 0) = mLadrunoCommits;
    ladrunoExt(LWX_COMMIT + 1) = mLadrunoCommitReseats;
    ladrunoExt(LWX_COMMIT + 2) = mLadrunoCommitDAlphaIn;
    for (int i = 0; i < LDUAL_STATS_N; i++)
        ladrunoExt(LWX_DSTATS + i) = mLadrunoDualStats[i];
    ladrunoExt(LWX_DFLAGS + 0) = (double)mLadrunoDualPending;
    ladrunoExt(LWX_DFLAGS + 1) = mLadrunoDualEagerUnread ? 1.0 : 0.0;
    ladrunoExt(LWX_DFLAGS + 2) = mLadrunoDualReadSinceUpdate ? 1.0 : 0.0;
    ladrunoExt(LWX_DFLAGS + 3) = mLadrunoDualReadThisStep ? 1.0 : 0.0;
    {
        double fp[13];
        this->ladrunoWireFingerprint(ladrunoData, fp);
        for (int i = 0; i < 13; i++)
            ladrunoExt(LWX_FP + i) = fp[i];
    }
    res = theChannel.sendVector(this->getDbTag(), commitTag, ladrunoExt);
    if (res < 0) {
        opserr << "WARNING: LadrunoSANISAND::sendSelf - failed to send the WP-301 extension"
               << " to channel" << endln;
        return -1;
    }

    return 0;
}

int
LadrunoSANISAND::recvSelf(int commitTag, Channel &theChannel, FEM_ObjectBroker &theBroker)
{
    int res = ManzariDafalias::recvSelf(commitTag, theChannel, theBroker);
    if (res < 0) {
        opserr << "WARNING: LadrunoSANISAND::recvSelf - base class failed to receive" << endln;
        return -1;
    }

    static Vector ladrunoData(LWIRE_SIZE);   // Ladruno WP-127/129/130/151: layout in LadrunoSANISAND.h (LWIRE_*)

    res = theChannel.recvVector(this->getDbTag(), commitTag, ladrunoData);
    if (res < 0) {
        opserr << "WARNING: LadrunoSANISAND::recvSelf - failed to receive Ladruno constants"
               << " from channel" << endln;
        return -1;
    }
    // Ladruno WP-151 (review #893 M3): a block whose layout tag is not this
    // build's is REFUSED before anything is assigned from it -- a stream from
    // another build, or a datastore slot another vector overwrote, would
    // otherwise be read into the wrong members silently.
    if (ladrunoData(LWIRE_TAG) != kLadrunoSanWireTag) {
        opserr << "WARNING: LadrunoSANISAND::recvSelf - the Ladruno block's layout tag is "
               << ladrunoData(LWIRE_TAG) << ", expected " << kLadrunoSanWireTag
               << " (a stream from another build, or an overwritten datastore slot). Refused."
               << endln;
        return -1;
    }

    mPresidualInput = ladrunoData(0);
    mPreElasticInput = ladrunoData(34);   // Ladruno (ADR-93 II.1)
    for (int i = 0; i < LMS_COUNT; i++)                        // Ladruno WP-127
        mLadrunoMEStats[i] = ladrunoData(LWIRE_CENSUS + i);    // Ladruno WP-127
    {                                                          // Ladruno WP-129
        const int b = LWIRE_SAS;   // Ladruno WP-130 merge: own offset (review #868 item 1)
        mLadrunoSas.opt.errFloor      = ladrunoData(b + 0);
        mLadrunoSas.opt.alphaBoundTol = ladrunoData(b + 1);
        mLadrunoSas.opt.alphaProject  = (int)ladrunoData(b + 2);
        mLadrunoSas.opt.alphaInMode   = (int)ladrunoData(b + 3);
        mLadrunoSas.opt.errorVars     = (int)ladrunoData(b + 4);
        mLadrunoSas.opt.alphaEntryTol = ladrunoData(b + 5);
        for (int i = 0; i < LSAS_COUNT; i++)
            mLadrunoSas.stats[i] = ladrunoData(b + LWIRE_SAS_OPT_N + i);
        mLadrunoSas.opt.hFloor     = ladrunoData(b + 6);   // Ladruno WP-151
        mLadrunoSas.opt.reseatHyst = ladrunoData(b + 7);   // Ladruno WP-151
        mLadrunoSas.opt.softCap    = ladrunoData(b + 8);   // Ladruno WP-151
        // Ladruno WP-151: the parser's ranges (finite, >= 0; kappa < 1), else OFF
        if (!(std::isfinite(mLadrunoSas.opt.hFloor) && mLadrunoSas.opt.hFloor >= 0.0))
            mLadrunoSas.opt.hFloor = 0.0;
        if (!(std::isfinite(mLadrunoSas.opt.reseatHyst) && mLadrunoSas.opt.reseatHyst >= 0.0))
            mLadrunoSas.opt.reseatHyst = 0.0;
        if (!(mLadrunoSas.opt.softCap >= 0.0 && mLadrunoSas.opt.softCap < 1.0))   // excludes NaN and inf
            mLadrunoSas.opt.softCap = 0.0;
        // Ladruno WP-152: the tension cutoff, in the parser's ranges or OFF
        // (p_contact > p_min is re-checked against the received p_min below)
        mLadrunoSas.opt.tcPsep     = ladrunoData(b + 9);
        mLadrunoSas.opt.tcPcontact = ladrunoData(b + 10);
        mLadrunoSas.opt.tcP0Max    = ladrunoData(b + 11);
        if (!(std::isfinite(mLadrunoSas.opt.tcPsep) && std::isfinite(mLadrunoSas.opt.tcPcontact)
              && std::isfinite(mLadrunoSas.opt.tcP0Max)
              && mLadrunoSas.opt.tcPsep >= 0.0 && mLadrunoSas.opt.tcPcontact > mLadrunoSas.opt.tcPsep
              && mLadrunoSas.opt.tcP0Max >= mLadrunoSas.opt.tcPcontact
              && mLadrunoSas.opt.hFloor > 0.0))
            mLadrunoSas.opt.tcPsep = mLadrunoSas.opt.tcPcontact = mLadrunoSas.opt.tcP0Max = 0.0;
    }
    mLadrunoSas.sep_n   = (ladrunoData(LWIRE_SEP + 0) > 0.5) && (mLadrunoSas.opt.tcPcontact > 0.0);   // Ladruno WP-152
    mLadrunoSas.sepTr_n = std::isfinite(ladrunoData(LWIRE_SEP + 1)) ? ladrunoData(LWIRE_SEP + 1) : 0.0;
    mLadrunoSas.sep     = mLadrunoSas.sep_n;
    mLadrunoSas.sepTr   = mLadrunoSas.sepTr_n;
    mPminInput      = ladrunoData(1);
    m_Presidual     = ladrunoData(2);   // overwritten by applyLadrunoConstants below;
                                        // restored first so a future divergence is visible
    mHonorTolR      = (int)ladrunoData(3);
    mMaxSubsteps    = (int)ladrunoData(4);   // Ladruno (ADR-86b)
    mCPPMOnFail     = (int)ladrunoData(LWIRE_CPPM + 0);   // Ladruno WP-130 (applied by the
    mCPPMHalvings   = (int)ladrunoData(LWIRE_CPPM + 1);   // Ladruno WP-130  applyLadrunoConstants
    mCPPMLineSearch = (int)ladrunoData(LWIRE_CPPM + 2);   // Ladruno WP-130  call further down)
    mMEFallback     = (int)ladrunoData(LWIRE_CPPM + 3);   // Ladruno WP-130
    mCPPMStart      = (int)ladrunoData(LWIRE_CPPM + 4);   // Ladruno WP-130
    mCPPMTangentFix = (int)ladrunoData(LWIRE_CPPM + 5);   // Ladruno WP-130
    mLadrunoLatchCause = (int)ladrunoData(LWIRE_CPPM + 6); // Ladruno WP-130 (review r1)
    {   // Ladruno WP-272; WP-278: see sendSelf's encoding
        const double v = ladrunoData(LWIRE_DUAL);
        this->setLadrunoDualTangent((v == 0.0) ? 0 : ((v == 2.0 || v == 3.0) ? 2 : 1), false);
        mLadrunoDualArmed = (v == 3.0);
        // A RESTORE (a datastore, not an MP transfer) that changes the mode the
        // user last read for this tag says so, once.
        if (theChannel.isDatastore()) {
            int &shown = ladrunoDualShown[this->getTag()];
            if ((shown & (1 << mLadrunoDualTangent)) == 0) {
                shown |= (1 << mLadrunoDualTangent);
                opserr << "LadrunoSANISAND tag " << this->getTag() << ": restored with -dualTangent "
                       << ladrunoDualModeWords(mLadrunoDualTangent)
                       << " (the database's mode, whatever the deck's nDMaterial command printed)" << endln;
            }
        }
    }
    // Ladruno WP-130 (review #868 item 1): clamp what a wire could smuggle in,
    // on the setLadrunoCPPMOptions rule (the parser never sees a received point).
    mCPPMOnFail     = (mCPPMOnFail != 0) ? 1 : 0;                        // Ladruno WP-130
    mCPPMHalvings   = (mCPPMHalvings < 0) ? 0 : ((mCPPMHalvings > 9) ? 9 : mCPPMHalvings); // Ladruno WP-130
    mCPPMLineSearch = (mCPPMLineSearch != 0) ? 1 : 0;                    // Ladruno WP-130
    mMEFallback     = (mMEFallback != 0) ? 1 : 0;                        // Ladruno WP-130
    mCPPMStart      = (mCPPMStart != 0) ? 1 : 0;                         // Ladruno WP-130
    mCPPMTangentFix = (mCPPMTangentFix != 0) ? 1 : 0;                    // Ladruno WP-130

    // Ladruno (ADR-92 P1). setLadrunoImplexOptions() is used rather than a raw
    // assignment so a restored material passes the SAME D3 scheme checks the
    // deck did -- if the sender's IntScheme did not survive the base recvSelf,
    // this is where that shows up, loudly, instead of running an unqualified
    // companion. Quiet, because recvSelf runs once per received material.
    {
        LadrunoImplexOptions opt;
        opt.enabled        = (ladrunoData(5) != 0.0);
        opt.control        = (ladrunoData(6) != 0.0);
        opt.errorTol       = ladrunoData(7);
        opt.reductionLimit = ladrunoData(8);
        opt.alpha          = ladrunoData(9);
        opt.dtSource       = (int)ladrunoData(10);
        opt.dtUser         = ladrunoData(11);
        opt.floorMode      = (int)ladrunoData(22);          // Ladruno ADR-92 P2-1
        opt.guard          = (ladrunoData(23) != 0.0);      // Ladruno ADR-92 P2-2
        opt.trialGuard     = (ladrunoData(26) != 0.0);      // Ladruno ADR-92 P2-6
        opt.flipAbsorb     = (ladrunoData(30) != 0.0);      // Ladruno ADR-92 P2-7c
        opt.factorMode     = (int)ladrunoData(32);          // Ladruno ADR-92 P2-9
        this->ladrunoImplexInitState();
        if (opt.enabled && this->setLadrunoImplexOptions(opt, false) != 0) {
            opserr << "WARNING: LadrunoSANISAND::recvSelf - the received -implex option set"
                   << " was REFUSED by this build's ADR-92 D3 checks; this material will run"
                   << " the implicit companion only. The sending process was running IMPL-EX."
                   << endln;
        }
        mImplexDt       = ladrunoData(12);
        mImplexDtCommit = ladrunoData(13);
        mImplexDt0      = ladrunoData(14);
        mImplexFactor   = ladrunoData(15);
        for (int i = 0; i < 6; i++)
            mImplexDEpsP(i) = ladrunoData(16 + i);
        // Ladruno ADR-92 P2-2: the armed guard is committed-state-derived and
        // decides the very next step's f, so it is restored with the clock and
        // the history rather than recomputed (recomputing would need the
        // PREVIOUS mAlpha_in_n, which is not committed state on the base).
        mImplexGuardArmed = (ladrunoData(24) != 0.0);
    }

    // Ladruno ADR-92 P2-5
    mReversalTol = ladrunoData(25);

    // Ladruno ADR-92 P2-5b: set AFTER ladrunoImplexInitState() (called above,
    // inside the opt block) zeroed mDEpsNormCommit -- same ordering the other
    // history fields (mImplexDt etc.) already use.
    mReversalRel    = ladrunoData(27);
    mDEpsNormCommit = ladrunoData(28);

    // Ladruno ADR-92 P2-7 (redesign): the deck's request. The sender's mode
    // always wins; the broker's null constructor starts at init (0, the
    // WP-112 default) only until this line runs, so an MP rank or restored
    // datastore can never fall back to a different mode from the sender's.
    mFlipAlphaInMode = (int)ladrunoData(29);

    // Ladruno ADR-92 P2-7c: mFlipSeen IS restored (unlike 887fea475's
    // mStageFlipHandled, which was not) -- a received material must NOT
    // re-run the once-per-flip handling (in particular the
    // -implexFlipAbsorb companion commit) on a redundant
    // `updateMaterialStage` re-assert, and its dispatch-independent lazy
    // trigger in ladrunoTrialUpdate() would otherwise run it again the very
    // next trial call. mPrimed is still NOT restored (see the sendSelf
    // comment) -- transient, reconstructible from the next commit.
    mFlipSeen = (ladrunoData(31) != 0.0);

    // Ladruno WP-99 (F7): the commit-time refusal latch IS restored -- see the
    // sendSelf comment. A received/restored material that has already refused a
    // commit must stay refusing.
    mImplexCommitRefusedLatch = (ladrunoData(33) != 0.0);   // Ladruno WP-99 (F7)

    // The base recvSelf restored m_Pmin from its own data(96) and never re-runs
    // initialize(); we take the last write here.
    this->applyLadrunoConstants();                                                    // Ladruno

    // Ladruno WP-152: the parser's p_contact > p_min, against the p_min now in
    // force; a received setting that violates it is OFF (and so is its state).
    if (mLadrunoSas.opt.tcPcontact > 0.0
        && (!(mLadrunoSas.opt.tcPcontact > m_Pmin) || m_Presidual != 0.0     // + review #4
            || m_PreElastic != 0.0)) {                                         // + re-review LOW-7
        mLadrunoSas.opt.tcPsep = mLadrunoSas.opt.tcPcontact = mLadrunoSas.opt.tcP0Max = 0.0;
        mLadrunoSas.sep = mLadrunoSas.sep_n = false;
        mLadrunoSas.stats[LSAS_SEP_ACTIVE] = 0.0;                             // re-review LOW-5
    }

    // Ladruno WP-301: the extension Vector, if the record has one. Only a DATASTORE
    // can hold a pre-WP-301 record; a stream channel (an MP transfer) is the same
    // build at both ends, whose sendSelf always sends it. A pre-WP-301 database has no
    // record of this size: FileDatastore prints "FileDatastore::recvVector() - failed"
    // for it (vanilla; it also creates an empty .VECs.<LWX_SIZE>.<commitTag> file), the
    // read returns < 0 and the point keeps the pre-WP-301 behaviour (mCe from the base
    // recvSelf's GetStiffness(mK, mG), the censuses as restored before). Not a refusal.
    // Round 4: an extension whose fingerprint (LWX_FP) does not match the record just
    // restored is another save's (a stale file) and is ignored the same way.
    // Assigned LAST, after every call above that could touch these members.
    {
        static Vector ladrunoExt(LWX_SIZE);                                   // Ladruno WP-301
        ladrunoExt.Zero();
        const int rx = theChannel.recvVector(this->getDbTag(), commitTag, ladrunoExt);
        bool match = (rx >= 0 && ladrunoExt(LWX_TAG) == kLadrunoSanWireExtTag);
        if (match) {
            double fp[13];
            this->ladrunoWireFingerprint(ladrunoData, fp);
            for (int i = 0; i < 13 && match; i++)
                match = (ladrunoExt(LWX_FP + i) == fp[i]);
        }
        if (match) {
            for (int i = 0; i < 6; i++)
                for (int j = 0; j < 6; j++)
                    mCe(i, j) = ladrunoExt(LWX_CE + 6 * i + j);
            mLadrunoCommits        = ladrunoExt(LWX_COMMIT + 0);
            mLadrunoCommitReseats  = ladrunoExt(LWX_COMMIT + 1);
            mLadrunoCommitDAlphaIn = ladrunoExt(LWX_COMMIT + 2);
            for (int i = 0; i < LDUAL_STATS_N; i++)
                mLadrunoDualStats[i] = ladrunoExt(LWX_DSTATS + i);
            // The sender's owed record / unread eager pass is not carried: the restore
            // retires it, counted as ladrunoDualDrop / ladrunoDualBeginUpdate count it.
            if (ladrunoExt(LWX_DFLAGS + 0) != 0.0)
                mLadrunoDualStats[9] += 1.0;
            if (ladrunoExt(LWX_DFLAGS + 1) != 0.0)
                mLadrunoDualStats[11] += 1.0;
            mLadrunoDualPending = 0;
            mLadrunoDualEagerUnread = false;
            mLadrunoDualReadSinceUpdate = (ladrunoExt(LWX_DFLAGS + 2) != 0.0);
            mLadrunoDualReadThisStep    = (ladrunoExt(LWX_DFLAGS + 3) != 0.0);
        } else if (!theChannel.isDatastore()) {
            opserr << "WARNING: LadrunoSANISAND::recvSelf - the WP-301 extension did not arrive,"
                   << " or does not match its record, on a stream channel (the sender is another"
                   << " build)" << endln;
            return -1;
        }
    }

    return 0;
}

// ===========================================================================
//  Ladruno (ADR-92 P1): IMPL-EX for LadrunoSANISAND
//
//  THE OPERATOR, in the material's own (compression-positive) convention, with
//  `n` the last committed step:
//
//      f        = (dt_{n+1} / dt_n) * implexAlpha
//      sigma~   = sigma_n + Ce(p_n) : ( (eps_{n+1} - eps_n) - f * d_eps_p(n) )
//      dsigma~/deps = Ce(p_n)                       (constant within the step)
//
//  and, at commitState ONLY, the true return from state `n` with the actual
//  strain increment, which produces sigma_implicit, the whole internal state,
//  and the next d_eps_p.
//
//  THREE THINGS THAT LOOK LIKE DETAILS AND ARE NOT:
//
//  1. INCREMENTAL, NOT TOTAL. SANISAND's elasticity is hypoelastic -- the base
//     integrates dsigma = Ce(p):deps_e with the moduli read at the COMMITTED
//     stress -- so sigma~ must be advanced FROM sigma_n and never rebuilt from a
//     total elastic strain. P0 measured the total form returning p = 1.11 kPa
//     against a committed 5.00 kPa (78 % error) at a ZERO strain increment. That
//     form is the negative control for this file, not an alternative to it.
//
//  2. Ce IS FROZEN AT THE COMMITTED MEAN STRESS. If the moduli are re-read on
//     the extrapolated stress the delivered tangent is no longer the operator the
//     stress was built with, and acceptance 1 (tangent identity to machine
//     precision; P0 measured 3.5e-11 on the oracle) fails. All three tangent
//     slots are written, so the identity holds whatever TanType the deck asked
//     for -- under -implex TanType is inert and the echo says so.
//
//  3. THE EXTRAPOLATED STRESS IS CLAMPED AT p_min. The floor bounds the
//     COMMITTED stress; it does not bound f*d_eps_p(n), and P0 measured sigma~
//     crossing into tension (min p = -1.37 kPa on a committed +0.0101 kPa state,
//     first order in the step but O(1)-O(10) relative). The code's own device --
//     `sigma~ = dev(sigma~) + p_min*I1` -- is applied here, and the DEVIATORIC
//     error is measured beside the pressure error at every commit, because ADR-92
//     P1 section 4 decides clamp-vs-bound-on-f on those two numbers.
//
//  WHY THE PLASTIC STRAIN AND NOT dGamma (D1, measured at P0: 18-22x better on
//  the deck-default integrator): mDGamma is the step total only under
//  BackwardEuler_CPPM. Under every substepped explicit scheme it is the LAST
//  SUBSTEP's multiplier, and at the corner the substep count swings by orders of
//  magnitude between steps, so extrapolating it extrapolates noise.
//  eps_p(n) = mEpsilon_n - mEpsilonE_n is committed and exact on the base, which
//  is why this whole file needs NO hook into vanilla ManzariDafalias (D5:
//  vanilla footprint ZERO).
// ===========================================================================

// Ladruno WP-107 (ADR-75b stage L3-1). See the declaration in LadrunoSANISAND.h.
bool
LadrunoSANISAND::ladrunoThreadSafeUpdate(void) const   // Ladruno WP-107
{
    // Ladruno WP-258: both WP-107 refusals are lifted.
    //
    // (1) -implex: the process-wide ledger (LadrunoImplexGlobals below) now
    //     keeps per-thread error partials keyed by the commit loop and folds
    //     them before any read, and its refusal counters are std::atomic; the
    //     -implex warn budgets are atomic and print under LadrunoOutputGuard.
    //     No number that feeds the answer comes from the ledger.
    // (2) the base's segfault was opserr -> PythonStream on a worker thread
    //     (see ManzariDafalias::ladrunoThreadSafeUpdate()).
    //
    // Admitted: IntScheme 1 (the base's answer), 2 (BackwardEuler_CPPM: its
    // live path inverts on the stack, ladrunoInvertLocal, and this class caps
    // its substeps) and 129 (SAS-ME), with or without -implex, 3D and
    // PlaneStrain -- the schemes tests/test_wp258_soil_threads.py and
    // tests/test_ladruno_mpm_wp258_soil_threads.py gate.
    if (mScheme == 2 || (mScheme == LADRUNO_INT_SAS_ME && mLadrunoSas.allowed))
        return true;
    return this->ManzariDafalias::ladrunoThreadSafeUpdate();
}

// Ladruno WP-260f: see the declaration in LadrunoSANISAND.h. Equal to the
// update answer (what ManzariDafalias::ladrunoThreadSafeForm() returned through
// the virtual call before this override existed: no answer changes).
bool
LadrunoSANISAND::ladrunoThreadSafeForm(void) const   // Ladruno WP-260f
{
    return this->ladrunoThreadSafeUpdate();
}


// Process-wide IMPL-EX error accounting, on the
// `ASDConcrete3DMaterial::GlobalParameters` template (:307-342). Anonymous
// namespace: this is one process's diagnostic accumulator, not an interface, and
// nothing outside this translation unit may reach it.
// (Red-team N3: WP-107 had spliced its ladrunoThreadSafeUpdate() between this
// paragraph and the `namespace {` it documents. Restored.)
namespace {

class LadrunoImplexGlobals                                    // Ladruno (ADR-92 P1)
{
  public:
    static LadrunoImplexGlobals &instance(void)
    {
        static LadrunoImplexGlobals theInstance;
        return theInstance;
    }
    void accumulate(double e)
    {
        // Ladruno WP-258: inside a threaded commit loop, add to this thread's
        // partial (no lock, no shared write); see ladrunoFold() below.
        if (ladruno_inThreadedRegion()) {
            LadrunoPartial &q = ladrunoPartial();
            const long long loop = ladruno_currentLoopId();
            if (q.loop != loop) {
                if (q.count > 0) {
                    std::lock_guard<std::mutex> g(ladrunoMutex);
                    ladrunoFold(q);
                }
                q.loop = loop;
            }
            if (q.count == 0)
                ladrunoAnyPartial.store(true);   // once per thread per loop
            if (e > q.maxe)                      // as the serial `e > maxError`
                q.maxe = e;
            q.sum += e;
            q.count++;
            return;
        }
        this->ladrunoFlush();
        if (e > maxError)
            maxError = e;
        sumError += e;
        count++;
    }

    // Ladruno ADR-92 fix (red/blue major RED-1 F6, contract item 6): the error
    // accumulators are reset at each commit ROUND rather than never (maxError)
    // and rather than on every read (the average). "Since the process started"
    // made maxError a number that survived ops.reset() and could not be
    // attributed to any step; a destructive read made the average correct at the
    // FIRST integration point a recorder touched and exactly 0.0 at every other
    // one (1599 of 1600 reads on a 200-element x 8-GP mesh).
    //
    // The round boundary cannot be read from the domain -- a material has no
    // handle on one -- so it is detected from the identity of the first Gauss
    // point that ever committed: Domain::commit() walks the element iterator in
    // a fixed order, so seeing that same object again means a new round began.
    // ADDRESS identity, not tag identity: getCopy(const char*) gives every
    // integration point the SAME tag and a DIFFERENT object.
    //
    // Degenerate case (the first committer leaves the model mid-run): the reset
    // stops firing and the pair degrades to the old since-process-start
    // behaviour. These are diagnostics; nothing here may be given a job that
    // affects the answer.
    //
    // Ladruno WP-258 -- under threads. The commit loop runs on several threads,
    // so "the marker committed before everyone else" no longer holds, and the
    // accumulators would race. Inside a threaded loop (ladruno_parallelFor),
    // the marker records its LOOP id instead of resetting, and every point
    // accumulates into its thread's partial tagged with the loop id. A partial
    // is folded (under a mutex) when its thread moves to another loop and
    // before any read: a partial from a loop OLDER than the latest marker loop
    // belongs to a finished round and is dropped; otherwise the globals are
    // reset once for the marker's round and the partial merged. One commit loop
    // is one round, so every point's error lands in the round it belongs to.
    // The max is exact; the sum is folded in thread order, so avgImplexError
    // may differ from the serial value in its last bits (a diagnostic, as the
    // ASDConcrete WP-192 partials). Serial paths fold any partials first and
    // then run the original code, so a one-thread run is unchanged.
    void noteCommitRound(const void *who)
    {
        if (ladruno_inThreadedRegion()) {                       // Ladruno WP-258
            const void *none = 0;
            if (firstCommitter.compare_exchange_strong(none, who))
                return;
            if (who == firstCommitter.load())
                ladrunoMarkerLoop.store(ladruno_currentLoopId());
            return;
        }
        this->ladrunoFlush();                                    // Ladruno WP-258
        if (firstCommitter.load() == 0)
            firstCommitter.store(who);
        else if (who == firstCommitter.load()) {
            maxError = 0.0;
            sumError = 0.0;
            count    = 0;
        }
    }

    double getMaxError(void) { this->ladrunoFlush(); return maxError; }   // Ladruno WP-258: flush first

    // Ladruno ADR-92 fix (red/blue major RED-1 F6, contract item 6): the mean
    // over the current commit round, read NON-DESTRUCTIVELY, so every
    // integration point a recorder touches reports the same value.
    double getAverageError(void)   // Ladruno WP-258: flushes the threaded partials first
    {
        this->ladrunoFlush();
        return (count > 0) ? (sumError / (double)count) : 0.0;
    }

    // Ladruno ADR-92 fix (red/blue B3 + majors RED-1 F7/F8, contract item 5):
    // the process-wide refusal ledger. Every site that returns
    // LADRUNO_MATERIAL_REFUSED bumps exactly one bucket, so a driver can read
    // what no log can supply -- the warnings are throttled to 10 per process by
    // design (F7), which is precisely why the COUNT has to live somewhere else.
    // Read through the `implexRefusals` response, non-destructively, and NOT
    // cleared by a commit round: a leg's running total is what lane C books.
    void noteRefusalD2(void)        { nRefusedD2++; }
    void noteRefusalControl(void)   { nRefusedControl++; }
    void noteRefusalCompanion(void) { nRefusedCompanion++; }
    long getRefusalsD2(void) const        { return nRefusedD2; }
    long getRefusalsControl(void) const   { return nRefusedControl; }
    long getRefusalsCompanion(void) const { return nRefusedCompanion; }

    // Ladruno WP-99 (F7): POST-LATCH refusals get their own bucket, and are
    // deliberately NOT folded into the total.
    //
    // A latched instance refuses on every setTrialStrain call, i.e. once per
    // Newton ITERATION per Gauss point, so counting them beside the genuine
    // events destroys the one number the other three buckets exist to give:
    // review round 1 measured 244 companion refusals against 4 real cap hits on
    // a deck with one starved element. Slots 0-3 therefore keep meaning "how
    // many times did a material actually refuse something new"; this one means
    // "how many updates were turned away because a refusal had already
    // happened", which is a measure of how long the driver kept pushing after
    // the run was already dead.
    void noteRefusalLatched(void)         { nRefusedLatched++; }
    long getRefusalsLatched(void) const   { return nRefusedLatched; }

    long getRefusalsTotal(void) const
    {
        // NOT nRefusedLatched -- see noteRefusalLatched().
        return nRefusedD2 + nRefusedControl + nRefusedCompanion;
    }

    // Ladruno ADR-92 P2: the guard census, read through `implexGuards`. Same
    // contract as the refusal ledger above -- process-wide, non-destructive,
    // NOT cleared by a commit round -- and for the same reason: none of the
    // three events prints anything per occurrence (they are the NORMAL,
    // designed behaviour of P2-1/2/3, not a warning), so the count is the only
    // record there is that they fired at all.
    void noteFloorFallback(void)  { nFloorFallback++; }   // Ladruno ADR-92 P2-1
    void noteGuardF0(void)        { nGuardF0++; }         // Ladruno ADR-92 P2-2
    void noteHoldPreserved(void)  { nHoldPreserved++; }   // Ladruno ADR-92 P2-3
    long getFloorFallbacks(void) const { return nFloorFallback; }
    long getGuardsFired(void) const    { return nGuardF0; }
    long getHoldsPreserved(void) const { return nHoldPreserved; }

    // Ladruno ADR-92 P2-5: the reversal-noise guard census, read through
    // `implexGuards`'s formerly-reserved slot 3. Same contract as the other
    // three above -- process-wide, non-destructive, NOT cleared by a commit
    // round -- and it fires with -implex OFF exactly as with it ON, because
    // the defect it repairs is in the base's integrate(), not in this class.
    void noteReversalNoiseGuard(void)      { nReversalNoise++; }
    long getReversalNoiseGuards(void) const { return nReversalNoise; }

    // Ladruno ADR-92 P2-6: the trial-time graded fallback census, read through
    // `implexGuards`'s new slot 4. Same contract as the four counters above --
    // process-wide, non-destructive, NOT cleared by a commit round -- and it
    // fires from the TRIAL (ladrunoImplexTrial), not from a commit, which is
    // why it needs its own slot rather than reusing P2-2's.
    void noteTrialGuardF0(void)       { nTrialGuardF0++; }   // Ladruno ADR-92 P2-6
    long getTrialGuardF0(void) const  { return nTrialGuardF0; }

    // Ladruno ADR-92 P2-5c: the hold-SKIP-commit census, read through
    // `implexGuards`'s new slot 5. Unlike `nReversalNoise` above (bumped once
    // per ladrunoGuardReversalNoise() CALL -- once per Newton trial as well as
    // at commit), this is bumped exactly ONCE PER COMMIT, at the two commit
    // sites (the plain implicit commitState() path and ladrunoImplexCommit()),
    // whenever that commit's own ops_Dt == 0.0. A hold on an N-point mesh
    // therefore reads +N here regardless of how many Newton iterations the
    // hold took to converge -- the number a harness can check against the
    // mesh's own point count.
    void noteHoldSkipCommit(void)       { nHoldSkipCommit++; }
    long getHoldSkipCommits(void) const { return nHoldSkipCommit; }

    // Ladruno ADR-92 P2-9: the control-informed factor "BACKED OFF" census,
    // read through `implexGuards`'s new slot 6. Bumped once per STEP per Gauss
    // point (the f* computation is consumed once per step, with the arm)
    // whenever the chosen f* is less than half the clock ratio f_max it was
    // bounded by -- i.e. whenever the companion actually disagreed with the
    // committed plastic direction enough to matter. It is the graded successor
    // of P2-2's slot 1: a P2-2 fire is the special case f_max == 0, which is
    // NOT counted here (there was no choice to make). Same contract as every
    // counter above -- process-wide, non-destructive, not cleared by a commit
    // round.
    void noteControlFactorBackoff(void)       { nCtlFactorBackoff++; }
    long getControlFactorBackoffs(void) const { return nCtlFactorBackoff; }

    // Ladruno WP-104: `wipe` is the semantic zero point of every counter here.
    //
    // Every accumulator in this singleton is "process-wide" so that a driver
    // can read one integration point's response as the LEG's census (the
    // warnings are throttled, so the count is the only record). That contract
    // was written for arms of ONE model; it was never meant to outlive the
    // model. Measured (apeGmsh live test, 2026-09-15): a FRESH
    // `nDMaterial LadrunoSANISAND` in a NEW model, after `ops.wipe()` and with
    // a different tag, reported `implexRefusals = [9,0,0,9,0,9]` -- the nine
    // companion refusals an EARLIER model in the same process had latched --
    // so a guide assertion like `implexRefusals[3] == 0` at the end of a run
    // passed or failed on process order (which pytest module ran first).
    //
    // Same rule, same precedent as `Ladruno::EnergyChannelRegistry::
    // resetOnWipe()` in Domain::clearAll() (ADR-69/72): `wipe` destroys every
    // producer (each Gauss point's material instance) and every consumer (the
    // recorders and the elements the response is read through), so nothing
    // that could still be counting survives it -- a total carried across it is
    // a number about objects that no longer exist. Called from
    // OPS_clearAllNDMaterial() (the nD-material wipe hook both interpreters
    // and OpenSees.exe go through), NOT from Domain::clearAll(): that one also
    // runs from Domain::recvSelf() on an MP rank mid-setup, which is not a
    // wipe. ops.reset() / revertToStart() are deliberately NOT a reset: they
    // rewind the SAME model, and a leg's running totals across reverts are
    // exactly what "read it as deltas" (LEDGER_quirks) is for.
    //
    // The commit-round marker resets too: after a wipe `firstCommitter` is a
    // dangling address (its object was deleted), and the next model's
    // maxError/avgError would otherwise degrade to since-process-start
    // (`noteCommitRound()`'s documented degenerate case) for the rest of the
    // process, or -- worse -- reset mid-round if the allocator hands the same
    // address to some other integration point.
    //
    // The 10-per-process `opserr` throttles at the refusal sites are function-
    // local statics and are NOT touched: a warning budget is a log-volume
    // contract for the process, not a per-model census (LEDGER_quirks: "use a
    // CHILD process when a gate needs a fresh throttle").
    void resetOnWipe(void)
    {
        {                                                       // Ladruno WP-258
            std::lock_guard<std::mutex> g(ladrunoMutex);
            for (LadrunoPartial *q : ladrunoPartials)
                *q = LadrunoPartial();
            ladrunoMarkerLoop.store(0);
            ladrunoRoundLoop = 0;
        }
        maxError          = 0.0;
        sumError          = 0.0;
        count             = 0;
        firstCommitter    = 0;
        nRefusedD2        = 0;
        nRefusedControl   = 0;
        nRefusedCompanion = 0;
        nRefusedLatched   = 0;
        nFloorFallback    = 0;
        nGuardF0          = 0;
        nHoldPreserved    = 0;
        nReversalNoise    = 0;
        nTrialGuardF0     = 0;
        nHoldSkipCommit   = 0;
        nCtlFactorBackoff = 0;
    }

  private:
    // Ladruno WP-258: one thread's share of a threaded commit loop's errors.
    struct LadrunoPartial {
        long long loop;
        double    maxe;
        double    sum;
        long      count;
        LadrunoPartial() : loop(0), maxe(0.0), sum(0.0), count(0) {}
    };
    LadrunoPartial &ladrunoPartial(void)
    {
        thread_local LadrunoPartial *q = 0;
        if (q == 0) {
            q = new LadrunoPartial();   // registered for the process' life: folded by any thread
            std::lock_guard<std::mutex> g(ladrunoMutex);
            ladrunoPartials.push_back(q);
        }
        return *q;
    }
    // Under ladrunoMutex. See the note above noteCommitRound().
    void ladrunoFold(LadrunoPartial &q)
    {
        if (q.count > 0) {
            const long long marker = ladrunoMarkerLoop.load();
            if (q.loop >= marker) {
                if (marker != 0 && ladrunoRoundLoop != marker) {
                    maxError = 0.0;
                    sumError = 0.0;
                    count    = 0;
                    ladrunoRoundLoop = marker;
                }
                if (q.maxe > maxError)
                    maxError = q.maxe;
                sumError += q.sum;
                count    += q.count;
            }
        }
        q = LadrunoPartial();
    }
    void ladrunoFlush(void)
    {
        if (!ladrunoAnyPartial.load())   // the serial hot path: nothing threaded to fold
            return;
        std::lock_guard<std::mutex> g(ladrunoMutex);
        ladrunoAnyPartial.store(false);
        for (LadrunoPartial *q : ladrunoPartials)
            if (q->count > 0)
                ladrunoFold(*q);
    }

    LadrunoImplexGlobals()
      : maxError(0.0), sumError(0.0), count(0), firstCommitter(0),
        ladrunoMarkerLoop(0), ladrunoRoundLoop(0), ladrunoAnyPartial(false),   // Ladruno WP-258
        nRefusedD2(0), nRefusedControl(0), nRefusedCompanion(0),
        nRefusedLatched(0),   // Ladruno WP-99 (F7)
        nFloorFallback(0), nGuardF0(0), nHoldPreserved(0),
        nReversalNoise(0), nTrialGuardF0(0),
        nHoldSkipCommit(0),
        nCtlFactorBackoff(0) {}   // Ladruno ADR-92 P2-5 / P2-6 / P2-5c / P2-9
    LadrunoImplexGlobals(const LadrunoImplexGlobals &);
    LadrunoImplexGlobals &operator=(const LadrunoImplexGlobals &);

    double      maxError;
    double      sumError;
    long        count;
    std::atomic<const void *> firstCommitter;   // Ladruno ADR-92 fix: the commit-round marker (WP-258: atomic)
    std::atomic<long long> ladrunoMarkerLoop;   // Ladruno WP-258: loop id of the latest threaded marker commit
    long long   ladrunoRoundLoop;               // Ladruno WP-258: the marker loop whose round the globals hold
    std::atomic<bool> ladrunoAnyPartial;        // Ladruno WP-258: some partial may hold data
    std::mutex  ladrunoMutex;                   // Ladruno WP-258: guards ladrunoPartials and every fold
    std::vector<LadrunoPartial *> ladrunoPartials;   // Ladruno WP-258
    // Ladruno WP-258: the counters are atomic -- they are bumped from worker threads.
    std::atomic<long> nRefusedD2;
    std::atomic<long> nRefusedControl;
    std::atomic<long> nRefusedCompanion;
    std::atomic<long> nRefusedLatched;   // Ladruno WP-99 (F7): post-latch, NOT in the total
    std::atomic<long> nFloorFallback;    // Ladruno ADR-92 P2-1
    std::atomic<long> nGuardF0;          // Ladruno ADR-92 P2-2
    std::atomic<long> nHoldPreserved;    // Ladruno ADR-92 P2-3
    std::atomic<long> nReversalNoise;    // Ladruno ADR-92 P2-5
    std::atomic<long> nTrialGuardF0;     // Ladruno ADR-92 P2-6
    std::atomic<long> nHoldSkipCommit;   // Ladruno ADR-92 P2-5c
    std::atomic<long> nCtlFactorBackoff; // Ladruno ADR-92 P2-9
};

} // anonymous namespace

// Ladruno WP-104: the one door into the anonymous-namespace singleton above.
// Called by OPS_clearAllNDMaterial() (SRC/material/nD/NDMaterial.cpp) on
// `wipe`, from both interpreters and from OpenSees.exe. Declared in
// LadrunoSANISAND.h so the definition here is checked against the signature;
// NDMaterial.cpp reaches it through a local `extern` (vanilla's own idiom for
// the OPS_clearAll* hooks in commands.cpp) rather than pulling this header into
// the NDMaterial base file.
void
ladrunoSanisandResetImplexGlobals(void)
{
    LadrunoImplexGlobals::instance().resetOnWipe();
}

// Zeroes the IMPL-EX state and sizes the one history vector. Called from all
// four constructors, from initialize() (hence revertToStart), from recvSelf, and
// at the elastoplastic stage flip -- W5's "the history initialises at the stage
// switch, not before it". It does NOT touch mImplexOpt: the option set is the
// deck's request and survives a revertToStart exactly as p_residual does.
void
LadrunoSANISAND::ladrunoImplexInitState(void)
{
    if (mImplexDEpsP.Size() != 6)
        mImplexDEpsP.resize(6);
    mImplexDEpsP.Zero();

    mImplexDt         = 0.0;
    mImplexDtCommit   = 0.0;
    mImplexDt0        = 0.0;
    mImplexFactor     = 0.0;
    mImplexCtlFPending = false;   // Ladruno ADR-92 P2-9: armed by ladrunoImplexArmStep()
    mImplexCtlFMax     = 0.0;     // Ladruno ADR-92 P2-9
    mImplexStepArmed  = true;
    mImplexTrialDone  = false;
    // Ladruno ADR-92 P2-2: the guard is COMMITTED-state derived, so it starts
    // disarmed exactly as the history it protects starts at zero.
    mImplexGuardArmed     = false;
    mImplexGuardReversal  = false;
    mImplexGuardSoftening = false;
    mImplexError      = 0.0;
    mImplexErrorDev   = 0.0;
    mImplexErrorVol   = 0.0;
    mImplexClampFired = false;
    mImplexClampCount = 0;

    // Ladruno ADR-92 P2-5b: revertToStart puts the material back at step 0, so
    // the relative reversal-noise threshold's reference goes with it -- a
    // scale carried over from a discarded load path is exactly as misleading
    // as d_eps_p(n) would be (see the comment just above).
    mDEpsNormCommit = 0.0;
}

// ---------------------------------------------------------------------------
//  The option set, and D3's refusals.
//
//  Validated HERE and not in the parser because the checks need mScheme and
//  mMaxSubsteps, which do not exist until the material is built -- and because
//  getCopy(const char*) and recvSelf also reach this function, so a clone or a
//  restored material cannot smuggle past a rule the deck was refused. Same
//  argument as sanitiseLadrunoInputs(), one level up.
// ---------------------------------------------------------------------------
int
LadrunoSANISAND::setLadrunoImplexOptions(const LadrunoImplexOptions &opt, bool verbose)
{
    if (!opt.enabled) {
        // A control tolerance, an alpha or a dt source with no -implex to read
        // them is the "a flag claims to have done something it did not do"
        // defect this class exists to make impossible. Refuse, do not ignore.
        // Ladruno ADR-92 P2: -implexFloor / -implexGuard / -implexTrialGuard
        // (P2-6) join the list. Their defaults are NOT neutral (implicit / on /
        // on), so the test is "differs from the default", exactly as it is for
        // alpha and the dt source. Ladruno ADR-92 P2-7c: -implexFlipAbsorb
        // joins too -- its default IS neutral (false/OFF), so the test is
        // simply "asked for ON".
        // Ladruno ADR-92 P2-9: -implexFactor joins the list on the same rule --
        // its default (fixed) IS neutral, so the test is "asked for control".
        if (opt.control || opt.alpha != 1.0 ||
            opt.dtSource != LadrunoImplexOptions::DT_PSEUDO ||
            opt.floorMode != LadrunoImplexOptions::FLOOR_IMPLICIT ||
            !opt.guard || !opt.trialGuard || opt.flipAbsorb ||
            opt.factorMode != LadrunoImplexOptions::FACTOR_FIXED) {
            opserr << "WARNING LadrunoSANISAND tag " << this->getTag()
                   << ": -implexControl / -implexAlpha / -implexDt / -implexFloor /"
                      " -implexGuard / -implexTrialGuard / -implexFlipAbsorb /"
                      " -implexFactor were given"
                      " without -implex. Nothing would read them. Add -implex, or remove"
                      " them."
                   << endln;
            return -1;
        }
        mImplexOpt = opt;
        this->ladrunoImplexInitState();
        return 0;
    }

    const int s = (int)mScheme;

    // D3, as REVERSED by P0. The companion must be an integrator whose failure
    // mode is bounded and observable.
    if (s != 1 && s != 2) {
        opserr << "WARNING LadrunoSANISAND tag " << this->getTag()
               << ": -implex REFUSES IntScheme " << s << ".";
        if (s == 3 || s == 5 || s == 7 || s == 8 || s == 9) {
            opserr << " ADR 92 D3: schemes 3/5/7/8/9 carry no error control on the"
                      " substep, so the IMPL-EX companion could not report a failed"
                      " return and -implexControl would have nothing to refuse.";
            if (s == 5)
                opserr << " Scheme 5 additionally runs ForwardEuler, whose `r` is"
                          " identically zero (a block-scoped redeclaration,"
                          " ManzariDafalias.cpp ForwardEuler): it silently drops both"
                          " volumetric coupling terms and cost 26 % in mobilised"
                          " strength when P0 measured it.";
        }
        else {
            opserr << " ADR 92 qualified only IntScheme 1 (ModifiedEuler, the deck"
                      " default) and IntScheme 2 (BackwardEuler_CPPM) as IMPL-EX"
                      " companions; nothing else was measured at P0, and an"
                      " unqualified companion is a wrong answer that passes every"
                      " gate.";
        }
        opserr << " Use IntScheme 1 with -maxSubsteps." << endln;
        return -1;
    }

    // The companion runs once per committed step and there is no global Newton
    // left to walk it through a seizure, so it MUST be able to fail. On scheme 1
    // that is precisely what -maxSubsteps buys (ADR-86b / #792 T1); without it
    // ModifiedEuler is bounded only by dT_min = 1e-6, i.e. up to 1e6 return maps
    // in one commit, and ADR-90 GATE U measured single updates of 34 minutes.
    if (s == 1 && mMaxSubsteps <= 0) {
        opserr << "WARNING LadrunoSANISAND tag " << this->getTag()
               << ": -implex on IntScheme 1 REQUIRES -maxSubsteps > 0 (got "
               << mMaxSubsteps << "). The IMPL-EX companion runs at commitState,"
                  " where no global Newton is left to react, so it must be able to"
                  " FAIL rather than force-accept at dT_min. See ADR 92 D3 and"
                  " ADR-90 GATE U." << endln;
        return -1;
    }

    // Ladruno ADR-92 fix (red/blue major RED-1 F5, contract item 8): scheme 2
    // without a cap is REFUSED, exactly as scheme 1 is, and the refusal is NOT
    // gated on `verbose`. It used to be an advisory nested inside
    // `if (s == 2 && verbose)`, and `verbose` is false on every getCopy() and
    // recvSelf() path -- so a per-Gauss-point clone or a restored/parallel rank
    // got no warning at all while the scheme-1 hard refusal still fired there.
    // Worse, with mMaxSubsteps == 0 the base's mSubstepCapHitInME is unreachable,
    // so -implexControl's ONLY companion-failure detector is dead and D3's
    // requirement ("the companion must be able to fail") is not met on scheme 2
    // either. Scheme 2's own retry ladder ends in explicit_integrator, so it can
    // still spend an unbounded number of ModifiedEuler substeps in one commit.
    if (s == 2 && mMaxSubsteps <= 0) {
        opserr << "WARNING LadrunoSANISAND tag " << this->getTag()
               << ": -implex on IntScheme 2 REQUIRES -maxSubsteps > 0 (got "
               << mMaxSubsteps << "). Scheme 2's retry ladder ends in"
                  " explicit_integrator (ModifiedEuler), so an uncapped companion can"
                  " spend an unbounded number of substeps in one commitState, where no"
                  " global Newton is left to react -- and with no cap the substep-cap"
                  " flag never sets, so -implexControl has no companion-failure"
                  " detector at all. See ADR 92 D3 and ADR-90 GATE U." << endln;
        return -1;
    }

    // Ladruno ADR-92 P2-9: `-implexFactor control` without `-implexControl` is
    // REFUSED, not silently downgraded. f* is chosen by aiming at the companion
    // stress sigma_impl, and the companion is computed at the TRIAL only under
    // -implexControl (ladrunoImplexTrial's `if (mImplexOpt.control)` probe) --
    // with the control off there is nothing to aim at, so the flag would claim
    // to have done something it did not do. Unconditional (NOT gated on
    // `verbose`), on the P2-7c/RED-1 F5 rule: getCopy(const char*) and recvSelf
    // pass verbose == false, and a per-Gauss-point clone must be refused
    // exactly as the deck was.
    if (opt.factorMode != LadrunoImplexOptions::FACTOR_FIXED && !opt.control) {
        opserr << "WARNING LadrunoSANISAND tag " << this->getTag()
               << ": -implexFactor control REQUIRES -implexControl. The"
                  " control-informed factor f* = clamp((A:B)/(B:B), 0, f_max) is chosen"
                  " by minimising the distance to the COMPANION stress sigma_impl"
                  " (A = sigma_n + Ce:d_eps - sigma_impl, B = Ce:d_eps_p(n)), and the"
                  " companion exists at the trial only under -implexControl. Add"
                  " -implexControl $tol $reductionLimit, or use -implexFactor fixed"
                  " (the DEFAULT), whose committed-predecessor guard (-implexGuard,"
                  " ADR-92 P2-2) is the no-control fallback." << endln;
        return -1;
    }

    if (s == 2 && verbose) {
        opserr << "WARNING LadrunoSANISAND tag " << this->getTag()
               << ": -implex with IntScheme 2 is PERMITTED but is not the ADR-92"
                  " default. P0 measured 58-74 % of BackwardEuler_CPPM's calls on the"
                  " low-confinement corner path taking its low-p branch, whose Newton"
                  " is disabled by a literal errFlag = 0 and which therefore integrates"
                  " by explicit_integrator (ModifiedEuler) -- so scheme 2 is not an"
                  " implicit return where this campaign's problem lives, and it costs a"
                  " 19-unknown Newton everywhere else." << endln;
        // (The uncapped case is REFUSED above, unconditionally -- see the
        // Ladruno ADR-92 fix note there.)
    }

    mImplexOpt = opt;
    this->ladrunoImplexInitState();

    if (verbose) {
        opserr << "LadrunoSANISAND tag " << this->getTag()
               << ": IMPL-EX ON. companion IntScheme " << s
               << (s == 1 ? " (ModifiedEuler, capped at " : " (BackwardEuler_CPPM, cap ")
               << mMaxSubsteps << " substeps), alpha = " << mImplexOpt.alpha
               << ", dt = "
               << (mImplexOpt.dtSource == LadrunoImplexOptions::DT_PSEUDO ? "pseudo (ops_Dt)"
                  : (mImplexOpt.dtSource == LadrunoImplexOptions::DT_STRAIN ? "strain increment norm"
                                                                           : "user"));
        if (mImplexOpt.dtSource == LadrunoImplexOptions::DT_USER)
            opserr << " " << mImplexOpt.dtUser;
        if (mImplexOpt.control)
            opserr << ", -implexControl tol = " << mImplexOpt.errorTol
                   << " reductionLimit = " << mImplexOpt.reductionLimit
                   << " (refuses at the TRIAL with LADRUNO_MATERIAL_REFUSED = "
                   << LADRUNO_MATERIAL_REFUSED
                   << ", which cuts the step on every element that FORWARDS"
                      " setTrialStrain's code -- e.g. LadrunoBrick"
                      " (sentinel-filtered, per ADR-33/34), LadrunoBrick20,"
                      " LadrunoQuad/CST/LST, BezierTet10/Tri6, and the whole"
                      " vanilla u-p family (FourNodeQuadUP, BBarFourNodeQuadUP,"
                      " Nine_Four_Node_QuadUP, Twenty_Eight_Node_BrickUP) --"
                      " and is DISCARDED by e.g. Brick (= stdBrick), BbarBrick,"
                      " BrickUP, BBarBrickUP, SSPquad/SSPquadUP,"
                      " SSPbrick/SSPbrickUP and LadrunoSolidShell. These lists"
                      " are EXAMPLES, not the whole roster: the full audited"
                      " table is in Ladruno_implementation/LEDGER_quirks.md,"
                      " 'element refusal roster')";
        else
            opserr << ", -implexControl OFF (the extrapolation error is measured and"
                      " reported at every commit but NOTHING refuses a step; P0 measured"
                      " IMPL-EX unusable from d_eps = 5e-4 at p0 = 5 kPa, so at a"
                      " low-confinement corner the control is a requirement, not an option)";
        opserr << ". TanType " << (int)mTangType
               << " is INERT under -implex: the delivered tangent is Ce(p_n), which is"
                  " symmetric -- the non-associated consistent tangent disappears."
               << endln;
        // Ladruno ADR-92 P2: echo the two new choices at construction, on the
        // same rule as everything else in this block -- a record that cannot
        // state what it ran is the defect ADR 86 section 4.4 exists to prevent.
        opserr << "LadrunoSANISAND tag " << this->getTag()
               << ": ADR-92 P2 -- -implexFloor "
               << (mImplexOpt.floorMode == LadrunoImplexOptions::FLOOR_IMPLICIT
                     ? "implicit (DEFAULT: at the -implexControl reduction floor this"
                       " Gauss point delivers the COMPANION's stress for the step under"
                       " the frozen Ce -- SPD kept, +1-2 iterations, no O(1) commit)"
                  : (mImplexOpt.floorMode == LadrunoImplexOptions::FLOOR_ACCEPT
                     ? "accept (the PRE-P2 behaviour: the extrapolation is committed at"
                       " the floor whatever its error -- ADR 93's 2026-09-07 census"
                       " measured that feeding a self-sustaining gap-closing loop)"
                     : "refuse (the sentinel is returned at the floor too -- an honest"
                       " wall instead of a creeping curve)"))
               << ", -implexGuard "
               << (mImplexOpt.guard
                     ? "on (DEFAULT: f = 0 on any step whose committed predecessor showed"
                       " a loading reversal or Kp <= 0)"
                     : "OFF (steps after a reversal or a softening commit extrapolate a"
                       " plastic increment that belongs to a branch the material has"
                       " left; _adr93_seat_replay.md measured err 0.4625 there)")
               << ", -implexTrialGuard "
               << (mImplexOpt.trialGuard
                     ? "on (DEFAULT: a trial past -implexControl's tol, above the"
                       " reduction floor, retries with f = 0 before refusing -- Esmeralda"
                       " 146569 measured the leg crawling at 0.8 um/step without it)"
                     : "OFF (a trial past tol refuses immediately, the pre-P2-6"
                       " behaviour)")
               << ", -implexFactor "                                   // Ladruno ADR-92 P2-9
               << (mImplexOpt.factorMode == LadrunoImplexOptions::FACTOR_CONTROL_ITER
                     ? "controlIter (f* = clamp((A:B)/(B:B), 0, f_max) recomputed at EVERY"
                       " trial of the step -- the plan's priced alternative; step linearity"
                       " is spent; the P2-2 guard still wins outright)"
                     : mImplexOpt.factorMode == LadrunoImplexOptions::FACTOR_CONTROL
                     ? "control (f* = clamp((A:B)/(B:B), 0, f_max) at the FIRST trial of"
                       " each step, frozen for the step -- the clock ratio becomes an"
                       " upper bound and the companion picks the degree; the P2-2 guard"
                       " still wins outright, since it makes f_max = 0)"
                     : "fixed (DEFAULT: f = alpha*dt_{n+1}/dt_n, byte-identical to the"
                       " pre-P2-9 build)")
               << ". All are counted in the `implexGuards` response." << endln;
        opserr << "LadrunoSANISAND tag " << this->getTag()
               << ": READING HAZARD (ADR 92 section 8) -- every equilibrium on this"
                  " material is an equilibrium of the EXTRAPOLATED stress. Any limit"
                  " point read off an -implex leg must be confirmed on the implicit"
                  " material, and implexError must be printed beside the verdict."
               << endln;
    }

    return 0;
}

// ---------------------------------------------------------------------------
//  Stage-0 inertness (W5), in one expression.
//
//  mElastFlag is a STATIC shared by every ManzariDafalias instance and is
//  flipped for all of them at once by `updateMaterialStage`. While it is 0 the
//  base takes its elastic_integrator branch and -implex is inert, so gravity and
//  the `LoadControl 0.0` re-equilibration are bit-identical with the flag on and
//  off. There is no branch to get wrong: the extrapolated path is simply not
//  reachable.
// ---------------------------------------------------------------------------
bool
LadrunoSANISAND::ladrunoImplexActive(void) const
{
    return mImplexOpt.enabled && (mElastFlag != 0);
}

// ---------------------------------------------------------------------------
//  The one entry point both wrappers' setTrialStrain uses.
//
//  With -implex OFF the trial-update pair below is
//  `this->integrate(); return this->ladrunoUpdateStatus();` -- the two
//  statements ADR-86b left in the wrappers -- so every existing SANISAND deck
//  stays byte-identical THERE. It is not, deliberately, byte-identical with
//  the pre-P2-7 build AT THE ELASTIC->PLASTIC STAGE FLIP: see the lazy
//  trigger just below.
// ---------------------------------------------------------------------------
int
LadrunoSANISAND::ladrunoTrialUpdate(void)
{
    // Ladruno WP-99 (F7): the commit-time refusal latch, read FIRST.
    //
    // This is the SECOND line of defence, not the first. The first is
    // Domain::commit() itself, which aborts the commit the moment any
    // integration point declares a refusal (see LadrunoMaterialStatus.h and
    // ladrunoImplexCommit() below) -- element-independent, so a discarding
    // element cannot swallow it. This latch then makes sure a driver that
    // IGNORES the analysis return code still cannot advance: every later update
    // on this instance refuses, which an element that forwards
    // setTrialStrain's code turns into a failed step as well. Review round 1
    // measured why both are needed: with only the latch, two stacked stdBrick
    // under `algorithm Linear` ran 20 more accepted steps with the starved
    // element frozen as a rigid inclusion and analyze() == 0 throughout.
    //
    // The trial is put back on the committed state first, so getStress() /
    // getStrain() keep reporting the last VALID committed answer rather than
    // whatever strain the element just pushed in: a refusing material must not
    // also be an inventing one.
    if (mImplexCommitRefusedLatch) {
        mEpsilon = mEpsilon_n;
        this->ladrunoRestoreTrialFromCommitted();

        // Ladruno WP-99 (F7), review round 1: a 10-per-process budget naming
        // EACH tag, like every sibling warning in this file -- the first
        // version was a single `static bool`, so on a model with several
        // SANISAND materials it named whichever tag happened to latch first
        // and hid the rest.
        static std::atomic<int> ladrunoCommitLatchWarnCount(0);   // Ladruno WP-99 (F7)
        if (ladrunoCommitLatchWarnCount < 10) {
            LadrunoOutputGuard ladrunoOut;   // Ladruno WP-258: opserr from a worker
            opserr << "WARNING LadrunoSANISAND tag " << this->getTag()
                   << ": REFUSING every further update (" << LADRUNO_MATERIAL_REFUSED << "). ";
            // Ladruno WP-130 (review r1 + merge with WP-129): name the cause.
            if (mLadrunoLatchCause == 0)
                opserr << "The -implex companion hit the -maxSubsteps cap at a"
                          " commitState; that commit was aborted by Domain::commit()"
                          " and this integration point has committed nothing since."
                          " Re-run with -implexControl, which refuses BEFORE the step"
                          " converges and is therefore recoverable, or raise"
                          " -maxSubsteps.";
            else
                opserr << "A REFUSED update ("
                       << (mLadrunoLatchCause == 1 ? "BackwardEuler_CPPM: -cppmOnFail refuse or a failed -meFallback"
                           : mLadrunoLatchCause == 2 ? "SAS-ME" : "the ModifiedEuler -maxSubsteps cap")
                       << ") reached commitState under an element that DISCARDS the"
                          " material's return code; that commit was aborted by"
                          " Domain::commit() and this point has committed nothing since."
                          " The latch holds until reset() (revertToStart) -- a smaller"
                          " step does NOT clear it. Use an element that forwards the code"
                          " (quad, LadrunoQuad/Brick, the u-p family) so the step is cut.";
            opserr << " (Post-latch refusals are counted in the"
                      " `latched` slot of the `implexRefusals` response, NOT in"
                      " its total -- they fire once per Newton iteration.)"
                   << endln;
            if (++ladrunoCommitLatchWarnCount == 10)
                opserr << "WARNING LadrunoSANISAND: further post-latch refusal"
                          " warnings suppressed (budget 10 per process)." << endln;
        }

        // Ladruno WP-99 (F7), review round 1: NOT noteRefusalCompanion(). This
        // fires once per Newton iteration per Gauss point, so counting it as a
        // companion refusal destroyed that bucket's meaning (measured: 244
        // against 4 genuine cap hits). Own slot, and NOT in the total.
        LadrunoImplexGlobals::instance().noteRefusalLatched();
        return LADRUNO_MATERIAL_REFUSED;
    }

    // Ladruno ADR-92 P2-7c: per-instance, DISPATCH-INDEPENDENT flip
    // detection. See the mFlipSeen member note in the header for the defect
    // this fixes (`MaterialStageParameter::setDomain()`'s early-exit element
    // loop reaches ONE element's Gauss points; every other instance's
    // mElastFlag -- the STATIC every instance reads -- becomes nonzero with
    // no per-instance notification). This is the ONE place every instance
    // passes through once per step regardless of dispatch, so it is where
    // the once-per-flip handling (ladrunoRunStageFlipOnce()) runs lazily,
    // the first time THIS instance observes the flag nonzero. Placed before
    // the -implex branch below so the flip fires exactly once whichever
    // branch this trial call ends up taking.
    if (mElastFlag == 0) {
        // Mirrors updateParameter()'s "back to stage 0" branch, likewise
        // made dispatch-independent: every instance re-arms itself.
        if (mFlipSeen) {
            mFlipSeen = false;
            mPrimed   = false;
        }
    } else if (!mFlipSeen) {
        this->ladrunoRunStageFlipOnce();
    }

    // Ladruno WP-112 (F14): read-only diagnostic, placed BEFORE either branch
    // so it sees the committed (alpha_n, alpha_in_n) pair that integrate()'s
    // reversal test is about to read, on the implicit and the -implex path.
    this->ladrunoWarnRoundoffAlphaIn();

    if (!this->ladrunoImplexActive()) {
        mImplexTrialDone = false;   // so commitState() takes the base path
        this->integrate();
        // Ladruno WP-129: SAS-ME under the paper's alpha_in rule decides
        // alpha_in itself (onset / (alpha - alpha_in):n = 0) and ignores
        // integrate()'s trial-based reset, so the P2-5 noise guard -- which
        // exists to undo THAT reset -- must not overwrite its answer.
        if (!this->ladrunoSasPaperRule())
            this->ladrunoGuardReversalNoise();   // Ladruno ADR-92 P2-5
        return this->ladrunoUpdateStatus();
    }
    return this->ladrunoImplexTrial();
}

// ---------------------------------------------------------------------------
//  dt_{n+1} and the extrapolation factor, computed ONCE per step.
//
//  The freeze is not a micro-optimisation. Under `-implexDt strain` the source
//  is the norm of the strain increment, so an f recomputed on every trial call
//  would be a FUNCTION OF eps and d(sigma~)/d(eps) would no longer be Ce -- the
//  tangent identity (acceptance 1) would fail by exactly the term nobody would
//  think to look for. Freezing f at the first trial call after a commit makes it
//  a constant within the step for every dt source, which is what the identity
//  needs and what the P0 oracle does (one extrapolate() call per step).
//
//  D2's guards:
//    dt_{n+1} == 0   a hold. f = 0: no time advanced, so no plastic flow is
//                    predicted, and sigma~ = sigma_n + Ce:d_eps exactly.
//    dt_n == 0       the ratio is undefined (first step after a hold, or the
//                    first step of all). Fall back to f = alpha, which is what
//                    the P0 oracle's default does; on the first plastic step
//                    d_eps_p is zero anyway, so the fallback is unobservable there.
//    dt_{n+1} < 0    REFUSED in ladrunoImplexTrial(), not here.
// ---------------------------------------------------------------------------
void
LadrunoSANISAND::ladrunoImplexArmStep(void)
{
    double dt = 0.0;

    if (mImplexOpt.dtSource == LadrunoImplexOptions::DT_STRAIN) {
        Vector dEps(6);
        dEps = mEpsilon;
        dEps.addVector(1.0, mEpsilon_n, -1.0);
        dt = this->GetNorm_Cov(dEps);
    }
    else if (mImplexOpt.dtSource == LadrunoImplexOptions::DT_USER) {
        dt = mImplexOpt.dtUser;
    }
    else {
        // ops_Dt is the domain's `currentTime - committedTime`, i.e. the pseudo
        // time increment of the step. Under LoadControl on a prescribed-settlement
        // pattern it is proportional to the settlement increment, which is D2's
        // whole argument for the default.
        dt = ops_Dt;
    }

    mImplexDt = dt;

    // Ladruno ADR-92 fix (red/blue B2, contract item 2): arm the -implexControl
    // reduction floor from the first NON-ZERO dt and store its MAGNITUDE. The
    // test was `dt > 0.0`, so on a deck that drives settlement downward --
    // `ops.integrator("LoadControl", -ds)`, which is this campaign's own deck --
    // mImplexDt0 stayed 0.0 for the whole analysis and the floor at the W7
    // refusal short-circuited on `mImplexDt0 <= 0.0`, refusing without limit.
    // The ctl arm died still being refused at ds = 1.5625e-7 m, BELOW its own
    // intended floor of 0.01 * 2e-5 = 2e-7 m. The parser documents this quantity
    // as "a fraction of the FIRST dt seen", i.e. a magnitude; store it as one.
    if (mImplexDt0 <= 0.0 && dt != 0.0)
        mImplexDt0 = (dt < 0.0) ? -dt : dt;

    // Ladruno ADR-92 fix (red/blue B1, contract item 1): SIGN-CONSISTENT. The
    // gate was `mImplexDtCommit > 0.0`, so the ratio was never computed on a
    // monotonically negative clock and f collapsed to alpha for the life of
    // every LoadControl(-ds) leg -- the exact deck the D2 guard at
    // ladrunoImplexTrial() was widened to admit, on the argument that two
    // negative increments give a positive ratio. That ratio now exists. The two
    // consumers of mImplexDtCommit agreed on nothing: `!= 0.0` at the D2 guard,
    // `> 0.0` here. They agree on `!= 0.0` now. A dt that has CHANGED SIGN is
    // still refused, in ladrunoImplexTrial(), which is where D2 belongs.
    if (mImplexDtCommit != 0.0)
        mImplexFactor = (dt / mImplexDtCommit) * mImplexOpt.alpha;
    else
        mImplexFactor = mImplexOpt.alpha;

    if (dt == 0.0)
        mImplexFactor = 0.0;

    // Ladruno ADR-92 P2-2: the softening / reversal guard, CONSUMED here.
    //
    // The flag was armed at the last commit (ladrunoImplexCommit) and says that
    // the committed state this step extrapolates FROM either just took a loading
    // reversal (mAlpha_in_n moved) or sits at a non-positive plastic modulus.
    // In both cases d_eps_p(n) is an increment of a branch the material has left,
    // and extrapolating it is the ONE mechanism the seat replay reproduced:
    // element 4095 GP 8 of the dense census leg, Kp = -0.757 G, err 0.4625 as
    // shipped and 0.029 -- under tol -- with f = 0 (_adr93_seat_replay.md sec.4).
    //
    // f = 0 makes sigma~ = sigma_n + Ce:d_eps, a pure elastic predictor. The
    // tangent identity is UNAFFECTED (f is still a constant within the step, and
    // it is still exactly Ce), the operator stays SPD, and nothing is refused --
    // this costs accuracy of the prediction, not the step. Counted once per step
    // per Gauss point, because the arm is consumed once per step.
    //
    // Deliberately AFTER the dt branches above so it wins over every one of them:
    // there is no dt for which extrapolating the wrong increment is right.
    if (mImplexOpt.guard && mImplexGuardArmed) {
        mImplexFactor = 0.0;
        LadrunoImplexGlobals::instance().noteGuardF0();
    }

    // Ladruno ADR-92 P2-9: the factor now standing is f_max -- the clock ratio,
    // already knocked to 0 by the P2-2 guard above if that fired. Under
    // `-implexFactor control` the FIRST trial pass of this step will replace it
    // with f* <= f_max; arm that here, so "first trial of a step" means exactly
    // what mImplexStepArmed already means (the first setTrialStrain carrying a
    // strain increment after a commitState or a revertToLastCommit) and no
    // second notion of freshness is introduced.
    //
    // PRECEDENCE, chosen and recorded here: the P2-2 guard is NOT bypassed. It
    // runs first and unconditionally, so when it fires f_max == 0 and the clamp
    // can only return 0 -- the guard wins outright, exactly as it does today,
    // and its census slot 1 still counts it. f* replaces the guard's DEGREE
    // only where the guard had nothing to say. Everything downstream (the W7
    // refusal, the reduction floor, the P2-6 trial guard, implexDetail[5])
    // reads mImplexFactor, i.e. the f ACTUALLY used, so none of that machinery
    // can be short-circuited by this flag.
    mImplexCtlFPending = (mImplexOpt.factorMode != LadrunoImplexOptions::FACTOR_FIXED);

    mImplexStepArmed = false;
}

// Put every TRIAL member back on its committed twin. mEpsilon is deliberately
// NOT touched: it is the element's own input and the caller (the -implexControl
// probe) still needs it. revertToLastCommit() restores it separately.
void
LadrunoSANISAND::ladrunoRestoreTrialFromCommitted(void)
{
    mSigma     = mSigma_n;
    mEpsilonE  = mEpsilonE_n;
    mAlpha     = mAlpha_n;
    mFabric    = mFabric_n;
    mAlpha_in  = mAlpha_in_n;
    mDGamma    = mDGamma_n;
    // mVoidRatio has no committed twin on the base -- it is a single copy that
    // every integrator overwrites in place and commitState() re-derives. Re-derive
    // it here from the committed strain for the same reason, because
    // getVoidRatio() is public and a probe run must not leave it on a trial value.
    mVoidRatio = m_e_init - (1 + m_e_init) * this->GetTrace(mEpsilon_n);
}

// ---------------------------------------------------------------------------
//  Ladruno ADR-92 P2-5 / P2-5b: the loading-reversal noise guard.
//
//  ManzariDafalias::integrate() (ManzariDafalias.cpp:1002-1013) always
//  resolves mAlpha_in from the SIGN of
//  (alpha_n - alpha_in_n):(Ce:(eps - eps_n)) -- with no magnitude guard:
//
//      tmp = mEpsilon; tmp -= mEpsilon_n;
//      trialDirection = mCe * tmp;
//      tmp = mAlpha_n; tmp -= mAlpha_in_n;
//      if (DoubleDot2_2_Contr(tmp, trialDirection) < 0.0)
//          mAlpha_in = mAlpha_n;        // "a loading reversal"
//      else
//          mAlpha_in = mAlpha_in_n;     // (already a no-op on the committed value)
//
//  On a genuinely zero-strain-increment step (a `LoadControl 0.0` hold, or
//  the zero-strain state-determination pass Domain::revertToLastCommit()
//  pushes through every material at dT = 0 -- see the note at
//  ladrunoImplexArmStep()) mEpsilon - mEpsilon_n is machine round-off
//  (1e-12..1e-16), the dot product's sign is noise, and the "reversal"
//  branch commits at that noise's whim: measured on Esmeralda 146458 at
//  28-54% of 34,560 Gauss points. The plastic modulus h ~
//  1/|(alpha - alpha_in):n| then jumps toward infinity and the column
//  stiffens ~2.5x for tens of steps. IMPL-EX's own zero-increment branch in
//  ladrunoImplexTrial() (W6) skips integrate() entirely on such a step and is
//  therefore affected less; the implicit path is affected in full.
//
//  P2-5B: A FIXED ABSOLUTE THRESHOLD CANNOT WORK ALONE. Esmeralda's R3
//  footing census (1600 GPs, LoadControl 0.0 hold) measured the per-point
//  strain increment at median ~4e-9, max 6.4e-8 (IMPL-EX) / 1.4e-6
//  (implicit) -- Newton-tolerance scale, not machine round-off -- so
//  reversalTol's default 1e-10 caught only a fraction of them (resets at
//  42% IMPL-EX / 9.5% implicit of the points), and even 1e-7 still left the
//  implicit arm at 2.2%. The noise floor tracks the SOLVER tolerance, which
//  varies with depth and confinement, so no single absolute number can
//  bound it everywhere: a bare -reversalTol 1e-7 was separately measured to
//  fire the guard ~10k point-calls on an ORDINARY 1e-4 m step of a 34k-point
//  deck (deep points whose genuine increment is itself tiny) -- harmless by
//  itself, but the wrong knob. mReversalRel adds a SECOND threshold scaled
//  off mDEpsNormCommit, the norm of the last COMMITTED strain increment: a
//  hold's increment is <= 1e-2 of a real step's, a genuine reversal step is
//  ~1x it, a halved retry is 0.5x, so reversalRel = 0.05 separates a hold
//  from either with margin while reversalTol stays at its tiny absolute
//  default (round-off only). The combined predicate is
//
//      ||d_eps|| < max(reversalTol, reversalRel * mDEpsNormCommit)
//
//  Call this AFTER integrate() (or the -implexControl probe's own call to
//  it, ladrunoImplexTrial()) returns, while mEpsilon / mEpsilon_n still hold
//  the increment integrate() just read. If its norm is below the combined
//  threshold, the reset is undone -- mAlpha_in is put back on the COMMITTED
//  mAlpha_in_n, exactly what the no-reversal branch above would have done.
//  This is safe unconditionally: on the no-reversal branch mAlpha_in already
//  equals mAlpha_in_n, so the assignment is a no-op; on the reversal branch
//  it is precisely the repair. The trial return itself moved nothing on such
//  an increment (sigma~ = sigma_n to machine precision either way), so there
//  is nothing else to put back.
//
//  GetNorm_Cov, not GetNorm_Contr, for BOTH the trial increment and
//  mDEpsNormCommit: mEpsilon is a strain (covariant, engineering-shear-
//  component) quantity, not a stress -- see the base's own comments at
//  ManzariDafalias.cpp:5279-5299 ("computes covariant (strain-like) norm" vs
//  "contravariant (stress-like) norm"). Mixing norm conventions between the
//  two sides of the comparison would scale the ratio by the engineering-
//  shear factor wherever shear dominates the increment, which is exactly
//  the kind of silent unit mismatch this guard exists to avoid elsewhere.
//
//  reversalTol == 0 AND reversalRel == 0 disables the guard outright (the
//  deck's own opt-out); reversalRel == 0 alone recovers P2-5's pure
//  absolute test exactly.
//
//  RETURN VALUE (P2-5b): true when this call classified the increment as
//  noise (whether or not it actually changed mAlpha_in -- see the no-op
//  case above) and therefore undid the reset. ladrunoImplexCommit() reads
//  this to gate the P2-2 reversal/softening detection at commit with the
//  SAME criterion (see the note there); the two trial-time call sites
//  discard it.
//
//  Ladruno ADR-92 P2-5c: reversal test skipped on dt == 0. P2-5b's relative
//  floor still undershoots at points whose own last committed increment was
//  itself tiny (far-field, early push): the R3 footing measured 136/1600
//  IMPL-EX and 88/1600 implicit points still resetting mAlpha_in on a hold
//  after P2-5b. A hold is a GLOBAL fact the material can read directly --
//  `ops_Dt`, the domain's pseudo-time increment, is exactly 0.0 on a
//  `LoadControl(0.0)` hold step and on the zero-strain settle pass
//  `Domain::revertToLastCommit()` pushes through every material (P2-3 already
//  keys the IMPL-EX history freeze on the analogous `mImplexDt == 0.0`).
//  Checked FIRST, unconditionally -- ahead of the mReversalTol / mReversalRel
//  opt-out below, because a hold produces no loading to test for a reversal
//  in regardless of how the deck tuned the noise floor. Hold-skip commits
//  (once per point per hold, not per call here) are counted separately in
//  `implexGuards[5]` at the two commit sites.
//
//  Ladruno ADR-92 P2-7 (redesign): GUARD SCOPE -- gated on mPrimed, ahead of
//  even the P2-5c dt==0 check. Before the first plastic commitState() since
//  the elastic->plastic stage flip, this whole function is a no-op and
//  ManzariDafalias::integrate()'s own loading-reversal sign test stands
//  exactly as it ran: harmless under `-flipAlphaIn init` (the DEFAULT since
//  WP-112: mAlpha_in was just set equal to mAlpha at the flip, so the test
//  reads an exact 0 and takes the no-reset branch deterministically), and a
//  faithful reproduction of real ManzariDafalias under `vanilla`, which is
//  the whole point of that token -- including its sign-at-round-off
//  behaviour (WP-112 / F14; see ladrunoWarnRoundoffAlphaIn()). mPrimed is set at the first plastic
//  commitState() (see commitState() / ladrunoImplexCommit()) -- NOT by the
//  -implex synthetic companion return in updateParameter(), which stays
//  un-priming by construction (it calls ManzariDafalias::commitState()
//  directly, bypassing this class's override).
// ---------------------------------------------------------------------------
bool
LadrunoSANISAND::ladrunoGuardReversalNoise(void)
{
    if (!mPrimed)   // Ladruno ADR-92 P2-7 (redesign)
        return false;

    // Ladruno ADR-92 P2-5c: sufficient on its own -- see the block comment
    // above. `ops_Dt` (OPS_Globals.h) is the domain's own pseudo-time
    // increment for the CURRENT update, visible regardless of -implexDt
    // source.
    if (ops_Dt == 0.0) {
        mAlpha_in = mAlpha_in_n;
        LadrunoImplexGlobals::instance().noteReversalNoiseGuard();
        return true;
    }

    if (mReversalTol <= 0.0 && mReversalRel <= 0.0)
        return false;

    Vector dEps(6);
    dEps = mEpsilon;
    dEps.addVector(1.0, mEpsilon_n, -1.0);

    const double relPart   = mReversalRel * mDEpsNormCommit;   // Ladruno ADR-92 P2-5b
    const double threshold = (relPart > mReversalTol) ? relPart : mReversalTol;

    if (this->GetNorm_Cov(dEps) < threshold) {
        mAlpha_in = mAlpha_in_n;
        LadrunoImplexGlobals::instance().noteReversalNoiseGuard();
        return true;
    }
    return false;
}

// ---------------------------------------------------------------------------
//  Ladruno WP-112 (F14): the sign-at-round-off warning (`-flipAlphaIn vanilla`
//  only). READ-ONLY -- it changes no state the analysis reads, so it cannot
//  move an answer; its only write is its own latch.
//
//  THE HAZARD. ManzariDafalias::integrate() (ManzariDafalias.cpp:1022-1026)
//  resets alpha_in := alpha_n when (alpha_n - alpha_in_n) : (Ce : d_eps) < 0,
//  with no magnitude guard on EITHER factor. The elastic stage runs the same
//  test every step (it sits before the mElastFlag branch), so after a
//  LoadControl(0) hold -- whose d_eps is solver noise, whose sign is therefore
//  a coin -- alpha_in := alpha_n at roughly half the points, and on the next
//  step alpha_n - alpha_in_n is only the round-off by which alpha moved since.
//  On the first PLASTIC increment that round-off vector's sign against a real
//  d_eps picks the branch, and the branch picks h = b0/((alpha-alpha_in):n):
//  TIMs F14 measured the first push step at 1.511/1.824/1.824/1.489 kPa at
//  1/2/4/8 MKL threads. `init` (the default) removes it by construction.
//
//  "AT ROUND-OFF" -- the threshold, and why it is 1e-8 relative:
//      0 < ||alpha_n - alpha_in_n|| <= 1e-8 * max(||alpha_n||, m)
//  * relative to ||alpha_n||, because alpha = dev(sigma)/p is a RATIO and the
//    round-off in it scales with its own size; floored at the yield-surface
//    size m (m_m, ~0.005-0.01 in calibrated sets) so a near-isotropic state
//    (||alpha_n|| ~ 1e-16, e.g. an isotropically confined brick, where
//    init and vanilla still differ at 1e-6 relative) is judged against the
//    natural scale of the back-stress rather than against its own round-off;
//  * MEASURED on the WP-112 test deck (12x6 LadrunoQuad, two elastic holds,
//    old build): the round-off population sits at <= 1e-12 of that scale
//    (229/288 points), the genuine population at exactly 1.0 (alpha_in = 0);
//    1e-8 is 4 decades above the former (double precision u = 1.1e-16,
//    amplified by the solve and a few steps of accumulation) and 8 decades
//    below the latter, and 4+ decades below the back-stress travel of a real
//    plastic step (~2G*d_eps/p relative: 1e-4 and up at d_eps >= 1e-7).
//    STATED LIMIT: a hold whose Newton tolerance is loose leaves a
//    Newton-tolerance-scale (not round-off) difference -- alpha moves by
//    ~2G/p times the strain noise, and ADR-92 P2-5b measured that noise at
//    4e-9..1.4e-6 in the plastic stage -- which can exceed 1e-8 and then
//    carries the same sign lottery WITHOUT this warning. `init` removes both;
//    this warning names only the round-off case the F14 request asked for;
//  * EXACTLY zero is excluded on purpose: 0 : x = 0 is not < 0, so the test
//    deterministically keeps alpha_in = alpha_in_n (= alpha_n) -- there is no
//    lottery, whatever the round-off in d_eps.
//
//  WHEN. Only on a plastic-stage trial (mElastFlag != 0) with a nonzero strain
//  increment (a hold's d_eps == 0 dots to exactly 0 and decides nothing), in
//  vanilla mode, and once per material INSTANCE, i.e. once per Gauss point
//  (mRoundoffAlphaInWarned) -- with a 10-per-process print budget like every
//  sibling warning in this file, because a strip has thousands of points in
//  the same state and the first ten carry all the information.
// ---------------------------------------------------------------------------
void
LadrunoSANISAND::ladrunoWarnRoundoffAlphaIn(void)
{
    if (mRoundoffAlphaInWarned || mElastFlag == 0 ||
        mFlipAlphaInMode != FLIP_ALPHA_IN_VANILLA)
        return;

    bool moved = false;
    for (int i = 0; i < 6; i++)
        if (mEpsilon(i) != mEpsilon_n(i)) { moved = true; break; }
    if (!moved)
        return;

    // Contravariant (stress-like) Voigt norm, as GetNorm_Contr computes it,
    // written out so the diagnostic allocates nothing on the trial path.
    double d2 = 0.0, a2 = 0.0;
    for (int i = 0; i < 6; i++) {
        const double w = (i < 3) ? 1.0 : 2.0;
        const double d = mAlpha_n(i) - mAlpha_in_n(i);
        d2 += w * d * d;
        a2 += w * mAlpha_n(i) * mAlpha_n(i);
    }
    const double dNorm = sqrt(d2);
    if (dNorm == 0.0)
        return;
    const double aNorm = sqrt(a2);
    const double scale = (aNorm > m_m) ? aNorm : m_m;
    if (dNorm > 1.0e-8 * scale)
        return;

    mRoundoffAlphaInWarned = true;
    static std::atomic<int> ladrunoRoundoffAlphaInWarnCount(0);   // Ladruno WP-112 (F14)
    if (ladrunoRoundoffAlphaInWarnCount < 10) {
        LadrunoOutputGuard ladrunoOut;   // Ladruno WP-258: opserr from a worker
        opserr << "WARNING LadrunoSANISAND tag " << this->getTag()
               << ": -flipAlphaIn vanilla and ||alpha - alpha_in|| = " << dNorm
               << " is at round-off (<= 1e-8 * max(||alpha|| = " << aNorm
               << ", m = " << m_m << ")) on a plastic increment. ManzariDafalias's"
                  " loading-reversal test reads only the SIGN of"
                  " (alpha - alpha_in):Ce:d_eps, so here round-off -- e.g. the MKL"
                  " thread count -- picks the branch and the plastic modulus that"
                  " follows (TIMs F14). Use -flipAlphaIn init (the default) unless"
                  " you mean to reproduce real ManzariDafalias. Once per Gauss"
                  " point." << endln;
        if (++ladrunoRoundoffAlphaInWarnCount == 10)
            opserr << "WARNING LadrunoSANISAND: further round-off alpha_in warnings"
                      " suppressed (budget 10 per process)." << endln;
    }
}

// Ce(p_n) into all three tangent slots.
//
// It does NOT write mK / mG, and that omission is deliberate. Those two are the
// moduli integrate() hands its integrators, and vanilla's own contract for them
// is "whatever commitState() last derived from the committed stress" -- which
// this function's expression reproduces at every step EXCEPT the one right after
// an elastoplastic stage flip, where commitState() ran with mElastFlag == 0 (no
// sqrt(p/P_atm) factor) and this call would run with it == 1. Writing them would
// therefore silently change the companion's first plastic step relative to the
// implicit run it is supposed to be compared against. The extrapolation operator
// itself IS built with the stage-1 moduli, which is correct for sigma~ and keeps
// the tangent identity exact; the -implexControl probe saves and restores mK/mG
// around its integrate() so nothing it touches escapes either.
//
// mCe IS written, and that is not optional: integrate() reads it for the
// loading-reversal test (`trialDirection = mCe*(mEpsilon - mEpsilon_n)`), and the
// P0 oracle does that test with the COMMITTED stiffness, so writing it is what
// makes the companion reproduce the oracle rather than nearly reproduce it.
void
LadrunoSANISAND::ladrunoImplexFreezeTangent(double &K, double &G)
{
    this->GetElasticModuli(mSigma_n, mVoidRatio, K, G);
    mCe             = this->GetStiffness(K, G);
    mCep            = mCe;
    mCep_Consistent = mCe;
}

// ---------------------------------------------------------------------------
//  Ladruno ADR-92 P2-2: the plastic modulus at the COMMITTED state.
//
//  THE SEAM, AND WHY THIS ONE.  ADR 92 P2-2 allows either a source-true Kp or
//  the cheap sign proxy `(alpha - alpha_in):n` (the replay's `aain = -0.16449`).
//  The source-true seam exists and costs one call, so the proxy is not used:
//  ManzariDafalias::GetStateDependent() is `protected` (ManzariDafalias.h:373)
//  and returns `h`, `b` and `n` directly, and the base's OWN expression for the
//  plastic modulus -- identical at ManzariDafalias.cpp:1373, :1598, :1669 and in
//  GetElastoPlasticTangent(:4954) -- is
//
//      p  = tr(sigma)/3 + p_residual
//      Kp = (2/3) * p * h * (b : n)
//
//  reproduced here VERBATIM. Reasons to prefer it over the proxy: (a) the proxy
//  is only the sign of `h`'s denominator, so it misses a softening state reached
//  through `b:n < 0` (past the bounding surface) entirely -- and the seat is NOT
//  at the bounding surface (eta/M^b = 0.52), so the two disagree on exactly the
//  kind of point this guard is for; (b) `h` carries the base's own `1e10` guard
//  for `aain -> 0`, so the seam inherits the sign convention instead of
//  re-deriving it; (c) it is checkable against the replay -- the seat's numbers
//  are Kp = -5.106e+04 kPa = -0.757 G on the row-331 committed state.
//
//  Cost: ONE GetStateDependent() per COMMIT (not per trial, not per iteration),
//  and only with -implex AND -implexGuard on. The base's own commitState()
//  already makes exactly this call for ManzariDafaliasRO's benefit and throws
//  `h` away; this is the same call, one line later, keeping it.
//
//  Read-only: every argument is a committed member and every output is a local.
// ---------------------------------------------------------------------------
double
LadrunoSANISAND::ladrunoImplexCommittedKp(void)
{
    Vector n(6), d(6), b(6), R(6);
    double cos3Theta = 0.0, h = 0.0, psi = 0.0, aB = 0.0, aD = 0.0, b0 = 0.0;
    double A = 0.0, D = 0.0, B = 0.0, C = 0.0;

    this->GetStateDependent(mSigma_n, mAlpha_n, mFabric_n, mVoidRatio, mAlpha_in_n,
                            n, d, b, cos3Theta, h, psi, aB, aD, b0, A, D, B, C, R);

    const double p = one3 * this->GetTrace(mSigma_n) + m_Presidual;

    return two3 * p * h * this->DoubleDot2_2_Contr(b, n);
}

// The IMPL-EX error and its two parts, on ADR 92 section 2's definition:
//
//     implexError = ||sigma~ - sigma_impl|| / ( ||sigma_impl|| + P_atm*||eps|| )
//
//  with the contravariant norm on BOTH terms -- including on the strain, which
//  is what the P0 oracle does (`norm_contr(m.eps_n)`), so parity is exact rather
//  than nearly so.
//
//  The split: sigma = dev + p*I1 and dev : I1 = 0, so
//  ||d_sigma||^2 = ||d_dev||^2 + 3*(dp)^2 exactly, and the two reported numbers
//  are the two legs of that identity over the same denominator. ADR-92 P1
//  section 4 decides clamp-vs-bound on whether the deviatoric leg is the same
//  order the pressure leg was before the clamp -- which is why this is measured
//  at every commit and not only when someone asks.
void
LadrunoSANISAND::ladrunoImplexMeasureError(const Vector &sigTilde, const Vector &sigImplicit,
                                           const Vector &epsRef)
{
    Vector d(6);
    d = sigTilde;
    d.addVector(1.0, sigImplicit, -1.0);

    double den = this->GetNorm_Contr(sigImplicit) + m_P_atm * this->GetNorm_Contr(epsRef);
    if (den < small)
        den = small;

    Vector dDev(6);
    dDev = this->GetDevPart(d);

    mImplexError    = this->GetNorm_Contr(d) / den;
    mImplexErrorDev = this->GetNorm_Contr(dDev) / den;
    mImplexErrorVol = sqrt(3.0) * fabs(one3 * this->GetTrace(d)) / den;
}

// ---------------------------------------------------------------------------
//  The extrapolated update -- the response the element sees, every global
//  iteration.
//
//  WHERE -implexControl COMPUTES ITS IMPLICIT (ADR-92 P1 section 4, second open
//  question), and why this file computes it HERE rather than a-posteriori at
//  commit:
//
//    * only the in-step site can refuse the step it measured. The a-posteriori
//      site can only shrink the NEXT step, so the step whose error it measured
//      is already committed -- and P0 measured errors of 1.26 (p0 = 5 kPa,
//      d_eps = 5e-4) where the answer is not merely inaccurate but wrong
//      (q/p 0.09 against 2.07);
//    * only the in-step site can discover a COMPANION FAILURE before commit. If
//      the substep cap fires inside the commit-time return there is no good
//      move left: committing that state is garbage and refusing at commit
//      leaves the analysis believing a step advanced that did not;
//    * the cost objection -- ASD pays one implicit return per setTrialStrain --
//      is bounded by IMPL-EX's own structural claim: on a frozen operator the
//      global step is linear, so it is 1-2 returns per step against the 125
//      state-determination passes ADR-90 GATE U measured. If the BVP gate shows
//      the ladder still firing at CP1's rate, that claim is refuted and THIS is
//      the first thing to move.
//
//  The decision is recorded in the plan's section 4 and the BVP gate is its
//  falsifier. The a-posteriori number is produced for free either way: the
//  companion runs at every commit, so implexError is reported with -implexControl
//  off as well.
// ---------------------------------------------------------------------------
int
LadrunoSANISAND::ladrunoImplexTrial(void)
{
    // commitState() owes a companion return after this.
    mImplexTrialDone = true;

    // W6: freeze f for the step -- but ONLY from a trial call that actually
    // carries a strain increment.
    //
    // The naive `if (mImplexStepArmed) armStep();` is WRONG, and it is wrong on
    // the DEFAULT dt source. `Domain::revertToLastCommit()` does not stop at
    // reverting: it sets `dT = 0.0`, re-applies the committed load and ends
    // `return this->update();` (Domain.cpp), i.e. it pushes ONE zero-increment
    // state determination through every material at `ops_Dt == 0`. That call
    // would arm the step at `dt = 0`, hence `f = 0`, and CONSUME the arm -- so
    // the retried step that follows would run its whole ladder rung with the
    // plastic extrapolation switched off, silently, and `implexError` would be
    // the error of an operator the deck never asked for. A failed step followed
    // by a revert is an ordinary event in every adaptive run, and this is the
    // same trap `LEDGER_quirks` already records for rate-dependent materials
    // ("Domain::revertToLastCommit() sets dT = 0 and re-applies the load").
    //
    // A zero strain increment therefore takes f = 0 for THAT evaluation --
    // sigma~ = sigma_n exactly, which is what W6 requires of a `LoadControl 0.0`
    // hold -- and leaves the step ARMED for the first call that moves. On a
    // genuine hold every call is a zero increment, so f stays 0 throughout and
    // the hold is unchanged. Under `-implexDt pseudo` this cannot perturb any
    // step that does move: ops_Dt is the same on every call of a step, so which
    // call arms it is unobservable.
    if (mImplexStepArmed) {
        Vector dArm(6);
        dArm = mEpsilon;
        dArm.addVector(1.0, mEpsilon_n, -1.0);
        if (this->GetNorm_Cov(dArm) > 0.0) {
            this->ladrunoImplexArmStep();       // clears mImplexStepArmed
        } else {
            mImplexDt     = 0.0;
            mImplexFactor = 0.0;                // no strain advanced, no plastic flow predicted
            // Ladruno ADR-92 P2-9: a zero-increment evaluation has nothing to
            // choose an f from (f_max is 0 here by construction), and it does
            // NOT consume the arm -- so make sure it does not consume P2-9's
            // arm either, or a stale `pending` from a trial refused before W1
            // would be spent on this inert pass instead of on the first pass
            // that actually moves.
            mImplexCtlFPending = false;
        }
    }

    // D2's refusal, by symptom. A material has no handle on the integrator, so
    // "refuse DisplacementControl and arc length" is enforced where it actually
    // bites: a pseudo-time increment that has gone NEGATIVE is a load factor that
    // has turned round past a limit point, and dt_{n+1}/dt_n is then not the
    // extrapolation the operator assumes. NOTE THE GAP, it is real and it is now
    // WIDER than first written: this catches only a REVERSAL, so a
    // DisplacementControl run before its limit point (d(lambda) > 0) is not
    // caught, and neither is one whose lambda merely decreases monotonically.
    // Such a deck must pass -implexDt user (or strain).
    // MEASURED 2026-09-06 by the ADR-92 BVP gate, and this guard was WRONG as
    // first written: it refused `mImplexDt < 0.0`. The campaign's OWN deck drives
    // settlement DOWNWARD -- `ops.integrator("LoadControl", -ds)` on a prescribed-
    // settlement sp pattern (sanisand_tau0_band.py:779) -- so its pseudo-time
    // increment is negative on EVERY step, by design. The first push step was
    // refused 4896 times, cut to the DS_MIN floor, and the leg died at
    // s/B = 0.00000 without ever starting.
    //
    // The extrapolation factor is dt_{n+1}/dt_n, so two consecutive NEGATIVE
    // increments give a POSITIVE, correct ratio. What D2 means to catch is the
    // load factor TURNING ROUND -- a SIGN CHANGE between consecutive steps --
    // not a clock that runs monotonically downward. Refuse the sign change.
    if (mImplexDtCommit != 0.0 && mImplexDt * mImplexDtCommit < 0.0) {
        // Ladruno ADR-92 fix (red/blue major RED-1 F7, contract items 4 + 5):
        // THROTTLED, and COUNTED. This block emitted one 527-character line per
        // event with no budget at all; commit 3c788778f recorded 4896 refusals in
        // a single push step, i.e. 2.58 MB of synchronous console output for one
        // step. Same process-wide budget as the direct parent's low-p clamp
        // notice (ManzariDafalias.cpp:1451-1466) and for the same reason: every
        // Gauss point is its own material object, so neither "once per call" nor
        // "once per instance" bounds the output. Throttling the message is only
        // safe because the count is now recoverable from `implexRefusals`.
        LadrunoImplexGlobals::instance().noteRefusalD2();
        static std::atomic<int> ladrunoImplexD2WarnCount(0);     // Ladruno ADR-92 fix
        if (ladrunoImplexD2WarnCount < 10) {
            LadrunoOutputGuard ladrunoOut;   // Ladruno WP-258: opserr from a worker
            opserr << "WARNING LadrunoSANISAND tag " << this->getTag()
                   << ": -implex REFUSES this step -- the pseudo-time increment CHANGED"
                      " SIGN (" << mImplexDtCommit << " -> " << mImplexDt << ")."
                      " dt_{n+1}/dt_n is the extrapolation factor itself, so a load factor"
                      " that has TURNED ROUND (DisplacementControl or arc length past a"
                      " limit point) makes it a wrong answer that would pass every gate."
                      " A consistently negative clock is NOT refused: a deck that drives"
                      " settlement downward has dt < 0 on every step and a positive,"
                      " correct ratio. Use -implexDt user or -implexDt strain on a deck"
                      " whose clock genuinely reverses."
                   << endln;
            if (++ladrunoImplexD2WarnCount == 10)
                opserr << "WARNING LadrunoSANISAND: further -implex sign-change refusal"
                          " warnings suppressed (budget 10 per process). The running"
                          " count stays readable through the `implexRefusals` material"
                          " response." << endln;
        }
        this->ladrunoRestoreTrialFromCommitted();
        double Kr = 0.0, Gr = 0.0;
        this->ladrunoImplexFreezeTangent(Kr, Gr);

        // Ladruno ADR-92 fix (BVP ctl regression, 2026-09-06): a refused trial
        // must leave the step RE-ARMED and the commit hook disowned, at EVERY
        // refusal site. The arm is consumed by ladrunoImplexArmStep() on the first
        // trial call that carries a strain increment, and dt / f are frozen with
        // it for the whole step. Today the re-arm happens only in
        // revertToLastCommit(), i.e. only because StaticAnalysis.cpp:185 calls
        // Domain::revertToLastCommit() on a failed solveCurrentStep -- so a driver
        // that halves its increment and re-analyses WITHOUT a revert, or an element
        // that does not propagate the refusal, would run the retry on the FIRST
        // attempt's frozen dt and f and measure an error belonging to an increment
        // it never applied. Re-arming here makes the retry measure its own
        // increment whatever the caller does, and costs nothing when the revert
        // does happen (it re-arms an already-armed step).
        mImplexStepArmed = true;
        mImplexTrialDone = false;
        return LADRUNO_MATERIAL_REFUSED;
    }

    // ---- -implexControl: the in-step implicit -----------------------------
    // A plain local, NOT a function-local static: a static would be shared by
    // every Gauss point in the process, and this one is live across a call to
    // integrate(). The allocation is noise beside the implicit return it holds.
    Vector sigImplicit(6);
    // Ladruno ADR-92 P2-1: the rest of the companion's TRIAL state, kept beside
    // its stress so the floor branch can deliver a CONSISTENT implicit trial
    // rather than a stress with the extrapolation's bookkeeping behind it. These
    // are exactly the members ladrunoRestoreTrialFromCommitted() is about to put
    // back on their committed twins, saved one line before it does. Six Vectors
    // and a double beside a full implicit return map is noise.
    Vector epsEImplicit(6), alphaImplicit(6), fabricImplicit(6), alphaInImplicit(6);
    double dGammaImplicit = 0.0;
    if (mImplexOpt.control) {
        // The probe must be invisible: mK / mG are vanilla's committed moduli and
        // integrate() overwrites them with the last substep's, which the
        // commit-time companion would then inherit.
        const double Kprobe = mK;
        const double Gprobe = mG;

        this->integrate();          // clobbers every trial member; restored below
        this->ladrunoGuardReversalNoise();   // Ladruno ADR-92 P2-5: before mAlpha_in
                                              // is saved into alphaInImplicit below

        mK = Kprobe;
        mG = Gprobe;

        if (mSubstepCapHitInME) {
            // The companion could not integrate this increment. That is the one
            // thing -implexControl exists to catch before the step commits.
            // Ladruno ADR-92 fix (contract item 5): counted in the COMPANION
            // bucket -- it is the same failure the commit-time site reports, just
            // caught one phase earlier, and the base's own substep-cap notice
            // (ManzariDafalias.cpp:1551) has already printed under its own budget.
            LadrunoImplexGlobals::instance().noteRefusalCompanion();
            this->ladrunoRestoreTrialFromCommitted();
            double Kf = 0.0, Gf = 0.0;
            this->ladrunoImplexFreezeTangent(Kf, Gf);

            // Ladruno ADR-92 fix (BVP ctl regression, 2026-09-06): a refused trial
            // must leave the step RE-ARMED and the commit hook disowned, at EVERY
            // refusal site. The arm is consumed by ladrunoImplexArmStep() on the first
            // trial call that carries a strain increment, and dt / f are frozen with
            // it for the whole step. Today the re-arm happens only in
            // revertToLastCommit(), i.e. only because StaticAnalysis.cpp:185 calls
            // Domain::revertToLastCommit() on a failed solveCurrentStep -- so a driver
            // that halves its increment and re-analyses WITHOUT a revert, or an element
            // that does not propagate the refusal, would run the retry on the FIRST
            // attempt's frozen dt and f and measure an error belonging to an increment
            // it never applied. Re-arming here makes the retry measure its own
            // increment whatever the caller does, and costs nothing when the revert
            // does happen (it re-arms an already-armed step).
            mImplexStepArmed = true;
            mImplexTrialDone = false;
            return LADRUNO_MATERIAL_REFUSED;
        }

        sigImplicit = mSigma;
        // Ladruno ADR-92 P2-1
        epsEImplicit    = mEpsilonE;
        alphaImplicit   = mAlpha;
        fabricImplicit  = mFabric;
        alphaInImplicit = mAlpha_in;
        dGammaImplicit  = mDGamma;
        this->ladrunoRestoreTrialFromCommitted();
    }

    // ---- W1: the extrapolated stress, INCREMENTAL --------------------------
    double K = 0.0, G = 0.0;
    this->ladrunoImplexFreezeTangent(K, G);

    // ---- W1b: Ladruno ADR-92 P2-9, the control-informed factor -------------
    //
    // Reachable ONLY under `-implexFactor control`, which
    // setLadrunoImplexOptions() has already refused without -implexControl --
    // so sigImplicit above is a live companion return, not the uninitialised
    // Vector it is on the control-off path. Under the DEFAULT `fixed` not one
    // line of this block executes and the operator is byte-identical to the
    // pre-P2-9 build.
    //
    // sigma~(f) is affine in f on the frozen Ce:
    //
    //     sigma~(f) - sigma_impl = A - f*B
    //     A = sigma_n + Ce:d_eps - sigma_impl        (the f = 0 residual)
    //     B = Ce:d_eps_p(n)                          (what one unit of f buys)
    //
    // so the f minimising ||A - f*B|| is (A:B)/(B:B), clamped into
    // [0, f_max]. The inner product is DoubleDot2_2_Contr -- the one
    // GetNorm_Contr, and therefore implexError itself, is built on, so the
    // quantity being minimised IS the numerator of the control's own error.
    //
    // B:B == 0 means d_eps_p(n) is identically zero (an unprimed history, or a
    // purely elastic one): there is no direction to choose and f_max stands,
    // which is exactly today's behaviour -- and it is what keeps the P0 oracle's
    // G0 rows byte-identical.
    //
    // Computed ONCE per step (mImplexCtlFPending, armed with the step in
    // ladrunoImplexArmStep) and held: later iterates reuse it, so f is a
    // constant within the step and the delivered operator is still exactly Ce.
    // That is the property that removed the ladder, and P2-9 does not spend it.
    // A retry at a smaller dt reverts first, which re-arms the step, so the
    // retry recomputes f* against its own f_max.
    const bool ctlFirstPass = mImplexCtlFPending;
    if (mImplexCtlFPending ||
        mImplexOpt.factorMode == LadrunoImplexOptions::FACTOR_CONTROL_ITER) {
        if (mImplexCtlFPending) {
            mImplexCtlFPending = false;
            // f_max: the clock ratio as ladrunoImplexArmStep() left it -- already 0
            // if the P2-2 guard fired, which is how that guard keeps precedence.
            // Stored, because under controlIter the later passes find mImplexFactor
            // already overwritten with the previous pass's f*.
            mImplexCtlFMax = (mImplexFactor > 0.0) ? mImplexFactor : 0.0;
        }
        const double fMax = mImplexCtlFMax;

        Vector dEpsTot(6);
        dEpsTot = mEpsilon;
        dEpsTot.addVector(1.0, mEpsilon_n, -1.0);          // d_eps

        Vector Bctl(6);
        Bctl = mCe * mImplexDEpsP;                         // B = Ce:d_eps_p(n)
        const double BB = this->DoubleDot2_2_Contr(Bctl, Bctl);

        if (BB > 0.0) {
            Vector Actl(6);
            Actl = mSigma_n;
            Actl.addVector(1.0, mCe * dEpsTot, 1.0);
            Actl.addVector(1.0, sigImplicit, -1.0);        // A = sigma_n + Ce:d_eps - sigma_impl

            double fStar = this->DoubleDot2_2_Contr(Actl, Bctl) / BB;
            if (fStar < 0.0)  fStar = 0.0;
            if (fStar > fMax) fStar = fMax;

            // "Backed off": the companion asked for less than half the clock
            // ratio. Not counted when fMax == 0 -- there was no choice to make
            // there, and P2-2's own slot 1 has already recorded it.
            if (ctlFirstPass && fMax > 0.0 && fStar < 0.5 * fMax)   // once per step in both control modes
                LadrunoImplexGlobals::instance().noteControlFactorBackoff();

            mImplexFactor = fStar;
        }
        // else: no plastic history to extrapolate; f_max stands untouched.
    }

    Vector dEps(6);
    dEps = mEpsilon;
    dEps.addVector(1.0, mEpsilon_n,  -1.0);          // d_eps
    dEps.addVector(1.0, mImplexDEpsP, -mImplexFactor);  // d_eps - f*d_eps_p(n)

    mSigma = mSigma_n;
    mSigma.addVector(1.0, mCe * dEps, 1.0);

    // ---- W2: the p_min floor clamp ----------------------------------------
    // The same device the base applies to the committed stress (the pre-loop
    // guard in ModifiedEuler and its four siblings). The test omits m_Presidual
    // on both sides exactly as those sites do -- it cancels there and it cancels
    // here.
    //
    // AND A CONSEQUENCE THE ADR DID NOT CARRY, recorded because acceptance 1 has
    // to know about it: the clamp is a PROJECTION, so wherever it fires
    // d(sigma~)/d(eps) is the deviatoric projection of Ce, not Ce -- the tangent
    // identity holds exactly everywhere the clamp is idle and nowhere it is not.
    // The delivered operator stays Ce, which keeps it symmetric and positive
    // definite (the reason IMPL-EX was asked for), so this is a knowingly
    // inexact tangent at the floor, not a broken one. It is also a NEW argument
    // for ADR-92 P1 section 4's alternative: bounding f keeps sigma~ admissible
    // WITHOUT a projection and therefore keeps the identity exact everywhere.
    // See the section-4 record in _adr92_p1_execution_plan.md.
    mImplexClampFired = false;
    if (one3 * this->GetTrace(mSigma) < m_Pmin) {
        Vector sTilde(6);
        sTilde = this->GetDevPart(mSigma);
        mSigma = sTilde;
        mSigma.addVector(1.0, mI1, m_Pmin);
        mImplexClampFired = true;
        mImplexClampCount++;
    }

    // The trial elastic strain that goes with the extrapolated stress, so
    // getEStrain() / getPStrain() report the extrapolated split rather than a
    // stale committed one. Nothing in the base READS the trial mEpsilonE (the
    // integrators take mEpsilonE_n), so this is a recorder-facing consistency
    // fix and cannot feed back into the companion.
    mEpsilonE = mEpsilonE_n;
    mEpsilonE.addVector(1.0, dEps, 1.0);

    // mAlpha, mFabric, mAlpha_in and mDGamma are DELIBERATELY untouched: no
    // fabric is accumulated and no loading reversal is detected on an
    // extrapolated state (ADR 92 section 2). They advance only at commit.

    // ---- W7: the refusal ---------------------------------------------------
    if (mImplexOpt.control) {
        this->ladrunoImplexMeasureError(mSigma, sigImplicit, mEpsilon);

        // Ladruno ADR-92 fix (BVP ctl regression, MEASURED 2026-09-06): do not
        // refuse a step the extrapolation operator has not been PRIMED for.
        //
        // mImplexDEpsP is identically zero until the first commit after the
        // elastoplastic stage flip (ladrunoImplexInitState's own contract, and
        // what makes the first plastic step a pure elastic prediction). On that
        // one step sigma~ = sigma_n + Ce:d_eps carries NO extrapolated plastic
        // strain, so implexError is not measuring the extrapolation at all -- it
        // is measuring the distance the IMPLICIT companion travels on its own,
        // which at a stage flip includes the finite yield-surface drift
        // correction of a committed stress that was accumulated elastically
        // (mElastFlag == 0) and is now outside the freshly activated surface.
        //
        // That quantity does NOT vanish with d_eps, so refusing it makes the
        // control refuse for ever and hands the driver a dead analysis. MEASURED
        // on the ADR-92 BVP registered arm (adr92_bvp_fix/ctl_diag): with f = 1
        // and |d_eps_p(n)| = 0 at every rung, the error over the seven-rung
        // subdivision ladder ran 0.139 / 0.0758 / 0.145 / 0.110 / 0.0911 /
        // 0.0811 / 0.0760 as |dt| fell 2e-5 -> 3.125e-7, i.e. it ASYMPTOTED at
        // ~0.076 instead of decaying, and the leg died at s/B = 0.00000 having
        // never taken a step. A pure elastic predictor's error must scale with
        // d_eps; this one does not, which is the signature of a companion jump
        // that is independent of the increment.
        //
        // The error is still measured, still accumulated, and still reported
        // through implexError / implexDetail / avgImplexError -- only the
        // REFUSAL is suppressed, and only on the un-primed step. An ordinary
        // elastic step also has d_eps_p(n) = 0, but there sigma~ is exact and
        // the error is ~0, so this guard cannot mask a real refusal.
        const bool implexPrimed = (this->GetNorm_Cov(mImplexDEpsP) > 0.0);

        if (implexPrimed && mImplexError > mImplexOpt.errorTol) {
            // Below the reduction limit there is nothing left to cut, so refusing
            // again would only turn a bounded inaccuracy into a dead analysis.
            //
            // Ladruno ADR-92 fix (red/blue B2, contract item 2): compare
            // MAGNITUDES. mImplexDt is negative on any settlement-driven deck, so
            // the old signed `>=` made this test false for every negative dt once
            // mImplexDt0 was armed -- the floor would then never engage at all --
            // while an unarmed mImplexDt0 made it refuse without limit. Both
            // halves of that contradiction are gone now that mImplexDt0 stores
            // |dt| from the first non-zero step.
            const double dtAbs = (mImplexDt < 0.0) ? -mImplexDt : mImplexDt;
            if (mImplexDt0 <= 0.0 || dtAbs >= mImplexOpt.reductionLimit * mImplexDt0) {
                // Ladruno ADR-92 P2-6: the trial-time graded fallback, tried BEFORE
                // this refusal. Esmeralda 146569 (dense q10) measured the leg
                // crawling at 0.8 um/step to its subdivision budget because THIS
                // refusal fires the instant a trial's error crosses tol -- at
                // nearly every trial above ~1.6 um -- while the P2-2 guard above
                // only catches a COMMITTED predecessor that ALREADY showed
                // Kp <= 0 or a reversal, not a trial that FIRST reaches such a
                // point with no advance warning. Retry THIS trial with f = 0 (a
                // pure elastic predictor: sigma~_0 = sigma_n + Ce:d_eps, the same
                // frozen Ce, the same p_min clamp) and re-measure against the
                // SAME sigImplicit already computed above -- no second companion
                // call. If that clears tol, deliver it and skip the refusal.
                //
                // Composes with P2-2: if the committed predecessor already armed
                // the guard, mImplexFactor is already 0.0 (ladrunoImplexArmStep()
                // consumed it before W1 ran), so mSigma already IS this trial's
                // f = 0 extrapolation and mImplexError already IS this error --
                // recomputing would reproduce the identical, already-refused
                // number for no benefit. Only try when f was actually non-zero.
                if (mImplexOpt.trialGuard && mImplexFactor != 0.0) {
                    Vector dEps0(6);
                    dEps0 = mEpsilon;
                    dEps0.addVector(1.0, mEpsilon_n, -1.0);   // d_eps, f = 0 (no plastic term)

                    Vector sigma0(6);
                    sigma0 = mSigma_n;
                    sigma0.addVector(1.0, mCe * dEps0, 1.0);

                    // Same p_min floor clamp as W2 above (this function's own),
                    // applied to sigma0 rather than mSigma.
                    bool clamp0 = false;
                    if (one3 * this->GetTrace(sigma0) < m_Pmin) {
                        Vector sTilde0(6);
                        sTilde0 = this->GetDevPart(sigma0);
                        sigma0  = sTilde0;
                        sigma0.addVector(1.0, mI1, m_Pmin);
                        clamp0 = true;
                    }

                    // Save the PRIMARY (full-f) measurement so a failed fallback
                    // can restore it -- the refusal below, and implexDetail,
                    // must report the error that actually triggered the refusal,
                    // byte-identical to pre-P2-6 behaviour when the fallback does
                    // not help.
                    const double errPrimary    = mImplexError;
                    const double errPrimaryDev = mImplexErrorDev;
                    const double errPrimaryVol = mImplexErrorVol;

                    this->ladrunoImplexMeasureError(sigma0, sigImplicit, mEpsilon);

                    if (mImplexError <= mImplexOpt.errorTol) {
                        mSigma    = sigma0;
                        mEpsilonE = mEpsilonE_n;
                        mEpsilonE.addVector(1.0, dEps0, 1.0);
                        mImplexFactor      = 0.0;   // implexDetail[5]: this step ran f = 0
                        mImplexClampFired  = clamp0;
                        if (clamp0)
                            mImplexClampCount++;

                        // mAlpha / mFabric / mAlpha_in / mDGamma stay untouched,
                        // exactly as W1 leaves them -- no fabric accumulates and
                        // no reversal is detected on an extrapolated state. The
                        // commit-time companion (ladrunoImplexCommit) still runs
                        // the true return from state n with the ACTUAL strain
                        // increment, so the history advances by the companion's
                        // plastic increment as usual and mImplexDtCommit is set
                        // from this step's dt exactly as it is for any other
                        // committed step.
                        LadrunoImplexGlobals::instance().noteTrialGuardF0();
                        return 0;
                    }

                    // The f = 0 fallback is ALSO past tol: restore the primary
                    // measurement and fall through to the unchanged refusal.
                    mImplexError    = errPrimary;
                    mImplexErrorDev = errPrimaryDev;
                    mImplexErrorVol = errPrimaryVol;
                }

                // Ladruno ADR-92 fix (red/blue major RED-1 F4/F8, contract items
                // 4 + 5 + 7). This was the file's ONE genuinely SILENT wrong
                // answer: it returned the sentinel while leaving mSigma = sigma~,
                // which is strain-DEPENDENT, so on an element that discards the
                // return (SSPbrick, Brick, BbarBrick -- everything but
                // LadrunoBrick) Newton converged normally and the step committed
                // an answer the material had refused, with nothing in any log.
                // Three things now happen, in the contract's order:
                //   (a) one THROTTLED line, budget 10 per process -- W7 is the
                //       highest-frequency refusal by construction, which is why
                //       this is the worst site in the file for an unthrottled
                //       warning and why it needs the counter more than any other;
                //   (b) mSigma = mSigma_n, so the returned stress is
                //       strain-INDEPENDENT and a non-propagating element stalls
                //       Newton loudly instead of converging on a refused state.
                //       Only mSigma: mEpsilon is the element's own input and the
                //       rest of the trial state is restored by
                //       revertToLastCommit() on the element that does propagate;
                //   (c) the counter, which is the only surviving record once the
                //       10-line budget is spent.
                LadrunoImplexGlobals::instance().noteRefusalControl();
                // Ladruno ADR-92 fix (BVP regression, 2026-09-06): a FLAT
                // 10-per-process budget is the wrong throttle for THIS site, and it
                // blinded the first diagnosis of that regression. ONE Newton sweep of
                // ONE step refuses at many Gauss points at once, so the entire budget
                // is spent on the FIRST ladder rung; every later rung of the
                // subdivision ladder -- the only place the error-vs-dt trend is
                // visible, and the exact thing a seizure at the driver's DS_MIN floor
                // has to be diagnosed from -- printed nothing at all. Keep the flat
                // budget AND additionally allow one line at each NEW |dt| (i.e. once
                // per rung), under a hard overall cap so the 2.58 MB failure mode
                // RED-1 F7 measured cannot come back.
                static std::atomic<double> ladrunoImplexCtlLastDt(-1.0);   // Ladruno ADR-92 fix
                static std::atomic<int>    ladrunoImplexCtlRungLines(0);      // Ladruno ADR-92 fix
                bool newRung = false;                             // Ladruno ADR-92 fix
                // Ladruno WP-258: atomics (the pair is a cosmetic log throttle; a
                // lost update across threads changes which lines print, nothing else)
                if (dtAbs != ladrunoImplexCtlLastDt.load() && ladrunoImplexCtlRungLines.load() < 40) {
                    ladrunoImplexCtlLastDt = dtAbs;
                    ladrunoImplexCtlRungLines++;
                    newRung = true;
                }
                static std::atomic<int> ladrunoImplexCtlWarnCount(0);   // Ladruno ADR-92 fix
                if (newRung || ladrunoImplexCtlWarnCount < 10) {
                    LadrunoOutputGuard ladrunoOut;   // Ladruno WP-258: opserr from a worker
                    opserr << "WARNING LadrunoSANISAND tag " << this->getTag()
                           << ": -implexControl REFUSES this step -- implexError "
                           << mImplexError << " > tol " << mImplexOpt.errorTol
                           << " at |dt| = " << dtAbs << " (floor "
                           << mImplexOpt.reductionLimit * mImplexDt0
                           << ", f = " << mImplexFactor
                           << ", |d_eps_p(n)| = " << this->GetNorm_Cov(mImplexDEpsP)
                           << "). This is a TRIAL-time refusal, so it cuts the step on"
                              " every element that FORWARDS setTrialStrain's code --"
                              " e.g. LadrunoBrick (sentinel-filtered), LadrunoBrick20,"
                              " LadrunoQuad/CST/LST, BezierTet10/Tri6 and the vanilla"
                              " u-p family (FourNodeQuadUP, BBarFourNodeQuadUP,"
                              " Nine_Four_Node_QuadUP, Twenty_Eight_Node_BrickUP)."
                              " Under an element that DISCARDS it -- e.g. Brick"
                              " (= stdBrick), BbarBrick, BrickUP, BBarBrickUP,"
                              " SSPquad/SSPquadUP, SSPbrick/SSPbrickUP,"
                              " LadrunoSolidShell -- the refusal is a log line only."
                              " Examples, not the whole roster: the full audited table"
                              " is in LEDGER_quirks.md, 'element refusal roster'."
                           << endln;
                    if (ladrunoImplexCtlWarnCount < 10 && ++ladrunoImplexCtlWarnCount == 10)
                        opserr << "WARNING LadrunoSANISAND: further -implexControl refusal"
                                  " warnings suppressed (budget 10 per process, plus one"
                                  " line per new |dt| rung up to 40). The running count"
                                  " stays readable through the `implexRefusals` material"
                                  " response." << endln;
                }
                mSigma = mSigma_n;

                // Ladruno ADR-92 fix (BVP ctl regression, 2026-09-06): a refused trial
                // must leave the step RE-ARMED and the commit hook disowned, at EVERY
                // refusal site. The arm is consumed by ladrunoImplexArmStep() on the first
                // trial call that carries a strain increment, and dt / f are frozen with
                // it for the whole step. Today the re-arm happens only in
                // revertToLastCommit(), i.e. only because StaticAnalysis.cpp:185 calls
                // Domain::revertToLastCommit() on a failed solveCurrentStep -- so a driver
                // that halves its increment and re-analyses WITHOUT a revert, or an element
                // that does not propagate the refusal, would run the retry on the FIRST
                // attempt's frozen dt and f and measure an error belonging to an increment
                // it never applied. Re-arming here makes the retry measure its own
                // increment whatever the caller does, and costs nothing when the revert
                // does happen (it re-arms an already-armed step).
                mImplexStepArmed = true;
                mImplexTrialDone = false;
                return LADRUNO_MATERIAL_REFUSED;
            }
            // ---- Ladruno ADR-92 P2-1: AT THE FLOOR ------------------------
            //
            // Reached only when the error is past tol AND |dt| has already been
            // cut below reductionLimit*|dt0|, i.e. there is nothing left to cut.
            //
            // WHAT USED TO HAPPEN, AND WHY IT WAS WRONG.  This branch did not
            // exist: control fell through and the extrapolation was delivered
            // and then committed, error and all. ADR 93's 2026-09-07 census
            // (jobs 146455/146456/146457) measured what that costs. The
            // committed stress is the companion's while equilibrium was found on
            // sigma~, so a committed O(1) error is an O(1) EQUILIBRIUM GAP; the
            // next linear solve closes it with a strain increment that does not
            // scale with ds (2-9x per ds at the ring, relaxing over ~15 rows and
            // GROWING on repeats); that strain refuses again, hits the floor
            // again, and commits again. Self-sustaining. Loose leg 146456 ended
            // with Q wandering 2527 -> 2462 -> 2554 kN over 0.0004 s/B.
            //
            // WHAT HAPPENS NOW (FLOOR_IMPLICIT, the default).  The companion is
            // ALREADY COMPUTED -- it is the sigImplicit this branch just measured
            // against, so this costs no return map -- and this Gauss point simply
            // delivers it for this step, with the elastic-strain and plastic
            // bookkeeping the companion itself produced. The step is NOT refused.
            //
            // Three properties, all load-bearing:
            //   * the operator is UNCHANGED -- the frozen Ce written above stays
            //     in all three tangent slots, so the assembled matrix is still
            //     symmetric positive definite and the global solve is still the
            //     linear one IMPL-EX was asked for. Only the RESIDUAL sees a
            //     nonlinear stress at these points, which costs the 1-2 extra
            //     iterations ADR 93's candidate (B) priced;
            //   * no O(1) commit is possible here any more: ladrunoImplexCommit()
            //     measures the delivered stress against the commit-time
            //     companion, and the delivered stress IS a companion return from
            //     the same committed state, so implexError at these points goes
            //     to ~0 and the gap the loop fed on is gone;
            //   * it is LOCAL. Only the Gauss points that reached the floor
            //     switch; everything else is untouched IMPL-EX.
            //
            // FLOOR_ACCEPT reproduces the pre-P2 behaviour byte for byte (fall
            // through, exactly as before). FLOOR_REFUSE returns the sentinel at
            // the floor too -- ADR 93's candidate (A), an honest wall at the
            // depth the control reached instead of a curve that keeps moving.
            else if (mImplexOpt.floorMode != LadrunoImplexOptions::FLOOR_ACCEPT) {
                if (mImplexOpt.floorMode == LadrunoImplexOptions::FLOOR_REFUSE) {
                    // Counted in the CONTROL bucket: it is the same refusal the
                    // branch above makes, taken one rung lower.
                    LadrunoImplexGlobals::instance().noteRefusalControl();
                    mSigma = mSigma_n;          // strain-INDEPENDENT, as above
                    mImplexStepArmed = true;
                    mImplexTrialDone = false;
                    return LADRUNO_MATERIAL_REFUSED;
                }

                // FLOOR_IMPLICIT. Deliver the companion's trial state.
                mSigma     = sigImplicit;
                mEpsilonE  = epsEImplicit;
                mAlpha     = alphaImplicit;
                mFabric    = fabricImplicit;
                mAlpha_in  = alphaInImplicit;
                mDGamma    = dGammaImplicit;
                mVoidRatio = m_e_init - (1 + m_e_init) * this->GetTrace(mEpsilon);

                // mImplexClampFired / mImplexClampCount are DELIBERATELY left
                // alone. Both describe the EXTRAPOLATION -- which was still
                // computed on this pass, and still clamped if it crossed the
                // floor -- and implexDetail[3] and [4] have to stay consistent
                // with each other: zeroing the flag while the count had already
                // been incremented would make the pair contradict itself at
                // exactly the points ADR 93's census reads them to separate the
                // floor mechanism from the others. What is DELIVERED here is the
                // companion's stress, which is admissible by construction and
                // never needed a clamp.
                //
                // mImplexError is DELIBERATELY left at the value just measured:
                // it is the error that TRIGGERED the fallback and it is the
                // number the census reads. What is delivered is the implicit
                // stress, and the commit-time measurement will say so.
                LadrunoImplexGlobals::instance().noteFloorFallback();
                return 0;
            }
        }
    }

    return 0;
}

// ---------------------------------------------------------------------------
//  The companion return, at commitState only.
// ---------------------------------------------------------------------------
int
LadrunoSANISAND::ladrunoImplexCommit(void)
{
    // The extrapolated stress the element actually equilibrated with.
    Vector sigTilde(6);
    sigTilde = mSigma;

    // eps_p(n), before the companion advances the committed state.
    Vector epsPOld(6);
    epsPOld = mEpsilon_n;
    epsPOld.addVector(1.0, mEpsilonE_n, -1.0);

    // The true return from state n with the actual strain increment.
    this->integrate();
    // Ladruno ADR-92 P2-5: BEFORE ManzariDafalias::commitState() (below) bakes
    // a noise-triggered "reversal" into mAlpha_in_n for good.
    //
    // Ladruno ADR-92 P2-5b: the return value is kept -- it says whether THIS
    // commit's own increment was itself classified as noise, which is read
    // below to gate the P2-2 reversal/softening detection with the same
    // criterion (Esmeralda 146580: without this, a noise-sized commit still
    // read Kp / alpha_in as a genuine signal even though the alpha_in RESET
    // itself was correctly suppressed, so the guard armed f = 0 for the next
    // step anyway -- the tangent jump after a hold was carried by the P2-2
    // guard, not by alpha_in).
    const bool reversalNoiseGuardFired = this->ladrunoGuardReversalNoise();

    // Ladruno ADR-92 P2-5c: this commit's own hold-skip census, keyed on the
    // SAME `ops_Dt == 0.0` predicate ladrunoGuardReversalNoise() just checked
    // -- but counted once HERE, at commit, not once per call of that function
    // (it is also called from the IMPL-EX trial/control-probe sites, which
    // would otherwise multiply-count a single hold). See the `implexGuards[5]`
    // contract at LadrunoImplexGlobals::noteHoldSkipCommit().
    if (ops_Dt == 0.0)
        LadrunoImplexGlobals::instance().noteHoldSkipCommit();

    // Ladruno ADR-92 P2-5b: the norm of the strain increment THIS commit is
    // about to bake in, captured NOW while mEpsilon / mEpsilon_n still hold
    // the trial / OLD-committed pair (same convention as the guard call
    // above -- ManzariDafalias::commitState() below overwrites mEpsilon_n).
    // Used after implexHold is known (P2-3), further down, to update
    // mDEpsNormCommit hold-safely.
    Vector dEpsThisCommit(6);
    dEpsThisCommit = mEpsilon;
    dEpsThisCommit.addVector(1.0, mEpsilon_n, -1.0);
    const double dEpsNormThisCommit = this->GetNorm_Cov(dEpsThisCommit);

    // Ladruno ADR-92 fix (red/blue B3, contract item 3), AMENDED BY WP-99 (F7).
    //
    // HISTORY, because the reasoning matters. ADR-92 found that the commit-time
    // companion refusal used to EARLY-RETURN here, and that this was dead code
    // twice over: Domain::commit() calls `elePtr->commitState();` bare and the
    // return is dropped, so the refusal reached nobody -- and the early return
    // sat BEFORE every state update below, so the step was accepted by the
    // domain while mEpsilon_n, mImplexDEpsP, mImplexDtCommit, mImplexStepArmed
    // and mImplexTrialDone were all left frozen at n. Every LATER step then ran
    // a two-step dEps against a one-step-old d_eps_p(n) with a stale f,
    // silently, in the DEFAULT configuration (control off, cap mandatory).
    //
    // ADR-92's answer was to commit the companion's best state anyway, on the
    // argument that a self-consistent short-increment history beats an exact
    // one built on a stale datum. True -- but it is a choice between two
    // INVALID runs, and the measured cost of choosing either is the TIMs strip:
    // 25.9 M capped commits to 2674 kPa with every step reported converged.
    //
    // WP-99's answer is that the refusal must leave the element path entirely.
    // It is DECLARED to Domain::commit() out of band (ladrunoNoteCommitRefusal,
    // LadrunoMaterialStatus.h), which aborts the commit for every element type,
    // forwarder or discarder. `-implexControl` remains the way to refuse such a
    // step BEFORE it converges, which is the only RECOVERABLE refusal.
    const bool companionFailed = mSubstepCapHitInME || mLadrunoSas.refused;   // Ladruno ADR-92 fix; WP-129
    if (companionFailed) {
        LadrunoImplexGlobals::instance().noteRefusalCompanion();
        static std::atomic<int> ladrunoImplexCompanionWarnCount(0);   // Ladruno ADR-92 fix
        if (ladrunoImplexCompanionWarnCount < 10) {
            LadrunoOutputGuard ladrunoOut;   // Ladruno WP-258: opserr from a worker
            opserr << "WARNING LadrunoSANISAND tag " << this->getTag()
                   << ": the -implex COMPANION hit the -maxSubsteps cap at commitState."
                      " This commit is REFUSED (" << LADRUNO_MATERIAL_REFUSED
                   << "). THIS GAUSS POINT commits nothing -- the partial state"
                      " ModifiedEuler left at T < 1 is discarded and the trial is put"
                      " back on the last valid committed state -- but the nodes and the"
                      " sibling integration points have ALREADY committed by the time"
                      " this runs (Domain::commit() walks nodes, then elements, and each"
                      " Gauss point is its own material object), so the model state at"
                      " this commit is INCONSISTENT. That is why the commit is aborted"
                      " rather than repaired: Domain::commit() returns a failure as soon"
                      " as any point declares a refusal, and this material also LATCHES"
                      " so a driver that ignores the return code still cannot advance."
                      " This is the ADR-92 section 8 risk measured: under -implex the"
                      " global step is solved on the elastic operator, so the increment"
                      " handed to the commit-time return can be larger and differently"
                      " directed than implicit Newton would have found. Re-run with"
                      " -implexControl, which refuses such a step BEFORE it converges"
                      " and is therefore RECOVERABLE, or raise -maxSubsteps."
                   << endln;
            if (++ladrunoImplexCompanionWarnCount == 10)
                opserr << "WARNING LadrunoSANISAND: further -implex commit-time companion"
                          " failure warnings suppressed (budget 10 per process). The"
                          " running count stays readable through the `implexRefusals`"
                          " material response." << endln;
        }

        // Ladruno WP-99 (F7): the state update is SKIPPED, not merely reported.
        //
        // Before this WP the block below ran on regardless: ManzariDafalias::
        // commitState() baked the partially-integrated state in, the history
        // variables advanced, and the sentinel was returned into a caller
        // (Domain::commit()) that drops it. The argument for that was that a
        // self-consistent short-increment history beats an exact one built on a
        // stale datum -- true, but it decides between two invalid runs. The
        // measured cost of continuing is the TIMs plane-strain strip: 25.9
        // million capped commits, a straight-line load-settlement curve to
        // 2674 kPa, every step reported converged.
        //
        // So: restore the trial from the committed state (nothing partial
        // survives at THIS point -- see the warning above for what has already
        // committed elsewhere), DECLARE the refusal to Domain::commit(), latch,
        // and return the sentinel.
        //
        // Ladruno WP-99 (F7), review round 1: ladrunoNoteCommitRefusal() is the
        // load-bearing line. The latch alone is not enough -- it only works on
        // an element that forwards setTrialStrain's code, and MEASURED on two
        // stacked stdBrick under `algorithm Linear` the run took 20 more
        // accepted steps with the starved element frozen as a rigid inclusion
        // and analyze() == 0 throughout. The declaration makes Domain::commit()
        // abort the commit itself (LadrunoMaterialStatus.h), which is
        // element-independent; the latch stays as the second line of defence
        // for a driver that ignores the analysis return code.
        // `-implexControl` -- the trial-time refusal -- is unchanged and is
        // still the recoverable path.
        ladrunoNoteCommitRefusal();                       // Ladruno WP-99 (F7)
        mImplexCommitRefusedLatch = true;
        mLadrunoLatchCause = 0;                           // Ladruno WP-130 (review r1)
        this->ladrunoRestoreTrialFromCommitted();
        mEpsilon = mEpsilon_n;

        double Kr = 0.0, Gr = 0.0;
        this->ladrunoImplexFreezeTangent(Kr, Gr);

        mImplexStepArmed = true;
        mImplexTrialDone = false;

        return LADRUNO_MATERIAL_REFUSED;
    }

    Vector sigImplicit(6);
    sigImplicit = mSigma;

    // Ladruno ADR-92 P2-2: the loading-reversal half of the guard, read across
    // the base commit. ManzariDafalias::commitState() opens with
    // `mAlpha_in_n = mAlpha_in` (ManzariDafalias.cpp), so mAlpha_in_n MOVES in
    // exactly the commits whose step detected a reversal -- the cheapest true
    // signal there is, and it needs no hook into vanilla.
    Vector alphaInOld(6);
    alphaInOld = mAlpha_in_n;

    // Ladruno ADR-92 P2-2b: the SAME "is there a committed plastic history yet"
    // predicate ladrunoImplexTrial()'s W7 refusal check uses (its local
    // `implexPrimed`, `GetNorm_Cov(mImplexDEpsP) > 0.0`), captured here before
    // this commit overwrites mImplexDEpsP below (W3) -- so this reads the value
    // going INTO this commit, i.e. the OLD committed d_eps_p(n).
    //
    // Without this exemption the reversal/softening guard below fires on the
    // very FIRST plastic commit after the elastic (mElastFlag == 0) -> plastic
    // stage flip on essentially every deck: mAlpha_in_n necessarily MOVES at
    // that commit as an initialisation artefact (it has never been set by a
    // real integrate() before), not because of an actual loading reversal, so
    // mImplexGuardReversal reads it as one and the SECOND plastic step runs
    // f = 0 -- measured: f 0.7 -> 0.0 -> 0.7. Gating both halves of the guard
    // on `guardPrimed` (softening too: an un-primed step's Kp is equally not a
    // signal about the branch d_eps_p(n) belongs to, because d_eps_p(n) is
    // still zero) leaves the guard live for every commit AFTER the first.
    const bool guardPrimed = (this->GetNorm_Cov(mImplexDEpsP) > 0.0);   // Ladruno ADR-92 P2-2b

    // The committed state is the IMPLICIT one -- standard IMPL-EX, and the same
    // choice ASDConcrete3DMaterial::commitState() makes. Only the EQUILIBRIUM was
    // found on the extrapolated stress.
    this->ladrunoNoteCommitAlphaIn();                      // Ladruno WP-153
    this->ladrunoDualWindowCommit();                       // Ladruno WP-278
    int res = ManzariDafalias::commitState();

    // Ladruno ADR-92 P2-7 (redesign): PRIMED at the first plastic commit after
    // the flip -- see the guard-scope note at ladrunoGuardReversalNoise().
    // This path (ladrunoImplexCommit()) only ever runs while elastoplastic
    // (mImplexTrialDone is set true only from ladrunoImplexTrial(), reached
    // only when ladrunoImplexActive() -- mElastFlag != 0 -- was true), so no
    // extra guard is needed here.
    mPrimed = true;

    // Ladruno ADR-92 P2-3: a ZERO-INCREMENT commit must not overwrite the
    // extrapolation history.
    //
    // A hold (`analyze` at dt = 0, the `LoadControl 0.0` re-equilibration, or any
    // step whose strain increment is identically zero -- ladrunoImplexTrial()
    // sets mImplexDt = 0 for those too) commits a d_eps_p of zero and a dt of
    // zero. Storing them makes the NEXT step's f fall back to alpha against a
    // ZERO history: an extrapolation with the plastic increment silently
    // switched off, on a step nobody asked to change. ADR 93's census leg ran
    // 4 / 21 / 29 % above the plain leg after a hold, and RED-1 F9 was wrongly
    // downgraded on the reading that the hold was inert. It is not: the hold
    // itself is inert, the step AFTER it was not.
    //
    // Keep both. The history and the clock then describe the last step that
    // actually moved, which is the only step either of them can describe.
    const bool implexHold = (mImplexDt == 0.0);   // Ladruno ADR-92 P2-3
    if (implexHold) {
        LadrunoImplexGlobals::instance().noteHoldPreserved();
        // Ladruno ADR-92 P2-5b: mDEpsNormCommit stays at its PRE-hold value
        // too -- same reasoning as mImplexDtCommit / mImplexDEpsP just above:
        // storing a hold's (near-)zero increment as the reference would make
        // the NEXT step's relative threshold collapse toward zero, silently
        // re-arming the absolute-only failure mode P2-5b exists to fix.
    } else {
        // W3: the one new history variable, d_eps_p(n+1) = eps_p(n+1) - eps_p(n).
        // After the base commit, mEpsilon_n / mEpsilonE_n are the NEW committed pair.
        mImplexDEpsP = mEpsilon_n;
        mImplexDEpsP.addVector(1.0, mEpsilonE_n, -1.0);
        mImplexDEpsP.addVector(1.0, epsPOld,     -1.0);

        mImplexDtCommit = mImplexDt;

        // Ladruno ADR-92 P2-5b: the committed reference the NEXT step's
        // relative reversal-noise threshold reads.
        mDEpsNormCommit = dEpsNormThisCommit;
    }

    // Ladruno ADR-92 P2-2: ARM the guard for the next step from the state this
    // commit just produced. Recomputed at every commit, so it is a property of
    // the committed predecessor and nothing else -- and it survives a
    // revertToLastCommit(), correctly: the retried step extrapolates from the
    // same committed state and needs the same guard.
    //
    // `reversal`  -- mAlpha_in_n moved in this commit (see alphaInOld above).
    // `softening` -- Kp at the NEW committed state is <= 0, from the base's own
    //                (2/3) p h (b:n), see ladrunoImplexCommittedKp().
    //
    // Evaluated only when -implexGuard is on, so a deck that turns it off pays
    // nothing for the extra GetStateDependent() call. Ladruno ADR-92 P2-2b:
    // AND only when guardPrimed -- see the note at its declaration above.
    //
    // Ladruno ADR-92 P2-5b: AND only when this commit's own increment was NOT
    // itself classified as noise (reversalNoiseGuardFired) and was not a
    // literal hold (implexHold). Esmeralda 146580: -reversalTol 1e-7 cut the
    // alpha_in resets 1702 -> 290 but the post-hold tangent jump stayed
    // ~1.9x, because dAlphaIn / Kp at commit read the SAME noise the alpha_in
    // restore just suppressed -- Kp on a near-zero increment (or a literal
    // zero one) is not a measurement of the branch d_eps_p(n) belongs to, any
    // more than d_eps_p(n) itself is (P2-2b) or the clock is (P2-3). On such
    // a commit, LEAVE mImplexGuardReversal / mImplexGuardSoftening /
    // mImplexGuardArmed exactly as the PREVIOUS commit set them -- not reset
    // to false, so a genuine flag armed the step before a hold SURVIVES the
    // hold, and not recomputed from noise either.
    const bool guardSkipThisCommit = reversalNoiseGuardFired || implexHold;   // Ladruno ADR-92 P2-5b
    if (!guardSkipThisCommit) {
        mImplexGuardReversal  = false;
        mImplexGuardSoftening = false;
        if (mImplexOpt.guard && guardPrimed) {
            Vector dAlphaIn(6);
            dAlphaIn = mAlpha_in_n;
            dAlphaIn.addVector(1.0, alphaInOld, -1.0);
            // Contravariant, because alpha_in is a stress-RATIO tensor (the same norm
            // the error measure uses on stress). Any positive-definite norm answers
            // "did it move", since the base's commit assigns mAlpha_in_n = mAlpha_in
            // exactly; the convention is picked to be right rather than merely
            // sufficient.
            mImplexGuardReversal  = (this->GetNorm_Contr(dAlphaIn) > 0.0);
            mImplexGuardSoftening = (this->ladrunoImplexCommittedKp() <= 0.0);
        }
        mImplexGuardArmed = (mImplexGuardReversal || mImplexGuardSoftening);
    }
    // else: mImplexGuardReversal / mImplexGuardSoftening / mImplexGuardArmed
    // are left untouched -- see the P2-5b note above.

    mImplexStepArmed = true;
    mImplexTrialDone = false;

    // The denominator uses the NEW committed strain, matching the P0 oracle's
    // `Implex.commit()` (which measures after `m.commit()`), so parity is exact.
    // Ladruno ADR-92 fix (contract item 6): open the commit ROUND before
    // accumulating, so maxError and the average describe THIS step rather than
    // the whole process. The call is keyed on `this`, not on the tag -- every
    // Gauss point is its own object and they all share a tag.
    LadrunoImplexGlobals::instance().noteCommitRound((const void *)this);
    this->ladrunoImplexMeasureError(sigTilde, sigImplicit, mEpsilon_n);
    LadrunoImplexGlobals::instance().accumulate(mImplexError);

    // Hand the next step -- and anything that asks for a tangent between now and
    // the next setTrialStrain -- the frozen operator at the new committed p.
    double K = 0.0, G = 0.0;
    this->ladrunoImplexFreezeTangent(K, G);

    // Ladruno WP-99 (F7): the ADR-92 "sentinel AFTER the state update, not
    // instead of it" rule is RETIRED here -- a companion failure now returns
    // from its own block above, before any of this ran, so `companionFailed`
    // is false by construction at this point. Reaching here means the
    // companion integrated the increment and `res` is the base's own code.
    return res;
}

// ---------------------------------------------------------------------------
//  commitState / revertToLastCommit
// ---------------------------------------------------------------------------
// Ladruno WP-153: the committed-path alpha_in census (header note). Called with
// the trial state about to be committed and mAlpha_in_n still the LAST commit's.
void
LadrunoSANISAND::ladrunoNoteCommitAlphaIn(void)
{
    mLadrunoCommits += 1.0;
    Vector d(mAlpha_in);
    d.addVector(1.0, mAlpha_in_n, -1.0);
    const double dn = d.Norm();
    if (dn > 0.0) {
        mLadrunoCommitReseats += 1.0;
        mLadrunoCommitDAlphaIn += dn;
    }
}

int
LadrunoSANISAND::commitState(void)
{
    // Ladruno WP-279: carry this step's tangent reads into the next update's eager
    // guess (a newStep update precedes the first read of a Newmark step). Cost only:
    // the pending record itself survives the commit, as mLadrunoDualValid does.
    if (mLadrunoDualReadThisStep)
        mLadrunoDualReadSinceUpdate = true;
    mLadrunoDualReadThisStep = false;

    // Ladruno WP-99 (F7): once the commit-time latch is set NOTHING commits.
    // Without this the latched material would keep taking the base path below
    // (mImplexTrialDone is false after a latched commit) and commit the strain
    // the element pushed in AFTER the refusal -- which is exactly the silent
    // continuation the latch exists to stop. See the member note in the header.
    //
    // Review round 1: the declaration is re-made on EVERY latched commit, not
    // only on the one that latched. Under a DISCARDING element the trial-time
    // refusal is invisible, so a driver can reach commitState() again on the
    // next step; without this line Domain::commit() would see an empty counter
    // and accept that step. Measured on two stacked stdBrick with `algorithm
    // Linear`: 20 accepted steps after the latch, analyze() == 0 throughout.
    if (mImplexCommitRefusedLatch) {
        ladrunoNoteCommitRefusal();                      // Ladruno WP-99 (F7)
        return LADRUNO_MATERIAL_REFUSED;
    }

    // mImplexTrialDone is false with -implex off AND on stage 0, so gravity and
    // the LoadControl 0.0 hold take the base path verbatim.
    if (!mImplexTrialDone) {
        // Ladruno WP-129 (review #871, item 1) + WP-130 (review #868, merge): a
        // TRIAL that was refused -- the SAS-ME refusal, the ModifiedEuler
        // -maxSubsteps cap, or a CPPM refusal (-cppmOnFail refuse, or an
        // ME->CPPM fallback that failed too) -- must never be committed. Under an
        // element that FORWARDS setTrialStrain's code the step fails before
        // commit and this is unreachable; under one that DISCARDS it (SSPquad,
        // stdBrick, BbarBrick, SSPbrick, BrickUP, LadrunoSolidShell --
        // LEDGER_quirks "element refusal roster") the analysis converged on a
        // state the material said it could not produce (measured on SSPquad: 9
        // "converged" steps, strain to +4e-3, stress frozen). The WP-99 channel
        // aborts the commit for every element type (Domain::commit() reads the
        // counter) and latches. Numerically inert elsewhere: none of the three
        // flags is ever true on a converged commit under a forwarding element.
        if (mLadrunoSas.refused || mSubstepCapHitInME || mLadrunoCPPMRefused) { // Ladruno WP-129/130
            // cause, most specific first (a failed ME->CPPM fallback sets both
            // the cap and the CPPM flag: it is reported as the CPPM's)
            mLadrunoLatchCause = mLadrunoCPPMRefused ? 1 : (mLadrunoSas.refused ? 2 : 3); // Ladruno WP-130
            if (!mLadrunoSas.commitRefusalWarned) {
                mLadrunoSas.commitRefusalWarned = true;
                LadrunoOutputGuard ladrunoOut;   // Ladruno WP-258: opserr from a worker
                opserr << "WARNING LadrunoSANISAND tag " << this->getTag()
                       << ": a REFUSED update ("
                       << (mLadrunoLatchCause == 1 ? "BackwardEuler_CPPM: -cppmOnFail refuse or a failed -meFallback"
                           : mLadrunoLatchCause == 2 ? "SAS-ME" : "ModifiedEuler -maxSubsteps cap")
                       << ") reached commitState -- the host element discarded the"
                          " material's return code. The commit is ABORTED ("
                       << LADRUNO_MATERIAL_REFUSED << ") and this point LATCHES until"
                          " reset(): use an element that forwards the code (quad,"
                          " LadrunoQuad, the u-p family, ...) so the step is cut instead."
                       << endln;
            }
            ladrunoNoteCommitRefusal();
            mImplexCommitRefusedLatch = true;
            this->ladrunoRestoreTrialFromCommitted();
            mEpsilon = mEpsilon_n;
            return LADRUNO_MATERIAL_REFUSED;
        }
        // Ladruno ADR-92 P2-5b: mDEpsNormCommit is read by
        // ladrunoGuardReversalNoise()'s relative threshold with -implex OFF
        // exactly as with it ON (the guard is not an -implex option -- see
        // the parser comment), so it has to be maintained on THIS, the plain
        // implicit commit path, too -- not only inside ladrunoImplexCommit().
        // Captured while mEpsilon / mEpsilon_n still hold the trial /
        // OLD-committed pair, i.e. BEFORE ManzariDafalias::commitState()
        // below overwrites mEpsilon_n.
        //
        // Hold-safe on ops_Dt == 0.0, composing with the same intent P2-3
        // uses for mImplexDtCommit: mImplexDt itself is NOT tracked on this
        // path (ladrunoImplexArmStep() is reached only through
        // ladrunoImplexTrial(), which this path never calls), but ops_Dt is
        // the same pseudo-time source DT_PSEUDO reads and is a domain-wide
        // signal available regardless of -implex.
        if (ops_Dt != 0.0) {
            Vector dEpsCommit(6);
            dEpsCommit = mEpsilon;
            dEpsCommit.addVector(1.0, mEpsilon_n, -1.0);
            mDEpsNormCommit = this->GetNorm_Cov(dEpsCommit);
        }
        else if (!this->ladrunoSasPaperRule()) {   // Ladruno WP-129: no P2-5 guard ran
            // Ladruno ADR-92 P2-5c: this commit's own reversal test was
            // skipped by ladrunoGuardReversalNoise() (called from
            // ladrunoTrialUpdate() above, on the SAME ops_Dt == 0.0 predicate).
            // Counted once here, at commit, not at the trial call -- see the
            // `implexGuards[5]` contract at LadrunoImplexGlobals::
            // noteHoldSkipCommit().
            LadrunoImplexGlobals::instance().noteHoldSkipCommit();
        }

        // Ladruno ADR-92 P2-7 (redesign): PRIMED at the first PLASTIC commit
        // after the flip -- see the guard-scope note at
        // ladrunoGuardReversalNoise(). A stage-0 (elastic) commit does not
        // prime; mElastFlag is the STATIC shared flag every instance reads.
        if (mElastFlag != 0)
            mPrimed = true;

        // Ladruno WP-152: the separation state commits with the stress it produced
        // (the cutoff is refused with -implex, so only this path carries it).
        switch (mLadrunoSas.sepEvent) {   // counted ONCE, when the transition commits
        case 1: mLadrunoSas.stats[LSAS_SEP_ENTRIES_TENSION] += 1.0; break;
        case 2: mLadrunoSas.stats[LSAS_SEP_ENTRIES_LOWP] += 1.0; break;
        default: break;
        }
        if (mLadrunoSas.sepEvent == 1 || mLadrunoSas.sepEvent == 2) {   // review #3: the masked code
            mLadrunoSas.stats[LSAS_SEP_LAST_CODE] = (double)mLadrunoSas.sepCode;
            if (mLadrunoSas.sepP0 > mLadrunoSas.stats[LSAS_SEP_MAX_P0])
                mLadrunoSas.stats[LSAS_SEP_MAX_P0] = mLadrunoSas.sepP0;
        }
        switch (mLadrunoSas.sepEvent) {
        case 3: mLadrunoSas.stats[LSAS_SEP_EXITS] += 1.0; break;
        default: break;
        }
        mLadrunoSas.sepEvent = 0;
        mLadrunoSas.sep_n = mLadrunoSas.sep;
        mLadrunoSas.sepTr_n = mLadrunoSas.sepTr;
        mLadrunoSas.stats[LSAS_SEP_ACTIVE] = mLadrunoSas.sep ? 1.0 : 0.0;

        this->ladrunoNoteCommitAlphaIn();                  // Ladruno WP-153
        this->ladrunoDualWindowCommit();                   // Ladruno WP-278
        return ManzariDafalias::commitState();
    }

    return this->ladrunoImplexCommit();
}

int
LadrunoSANISAND::revertToLastCommit(void)
{
    // Ladruno WP-278 (orchestrator, within the owner's "safe first step"): in mode 2
    // a FAILED step re-opens the safe step at this point, so the retry runs on off's
    // tangent and the next real commit closes it again. Measured on the review's
    // footing: after a failed and reverted step the state is bit-identical, yet the
    // next step does not repeat its history (quirk WP-278-a-reverted-step-is-not-
    // invisible), and the dual's second step then failed where off ran. Only when
    // the reverted trial was REAL (measured before anything is restored), so a revert
    // with no trial since the last commit changes nothing. Modes 0 and 1 untouched.
    // ONLY on a revert an analysis makes because a step FAILED (the flag set around
    // the failure branches of StaticAnalysis, DirectIntegrationAnalysis, VariableTime-
    // StepDirectIntegrationAnalysis and `mpm analyze`): drivers that revert by design
    // (LadrunoStaggeredDriver's fixed-stress iterations, MPM implicit/two-phase,
    // contact, ...) must not re-open it on every step (review of #1216, MAJOR-A).
    if (ladrunoFailedStepRevert() &&
        mLadrunoDualTangent == 2 && mElastFlag != 0 && !mLadrunoDualArmed) {
        Vector d(mEpsilon);
        d.addVector(1.0, mEpsilon_n, -1.0);
        if (this->GetNorm_Cov(d) > kLadrunoDualRealStep) {
            mLadrunoDualArmed = true;
            mLadrunoDualStats[6] += 1.0;
        }
    }

    int res = ManzariDafalias::revertToLastCommit();   // an empty `return 0` today

    mLadrunoSas.sep = mLadrunoSas.sep_n;               // Ladruno WP-152
    mLadrunoSas.sepTr = mLadrunoSas.sepTr_n;           // Ladruno WP-152
    mLadrunoSas.sepEvent = 0;                          // Ladruno WP-152

    if (!mImplexOpt.enabled)
        return res;

    // Under -implex the trial members hold an EXTRAPOLATED state with no
    // companion behind it. A rejected step must put them back, and must re-arm
    // the step so the next attempt recomputes f from the new dt -- which is the
    // whole point of a subdivision.
    mEpsilon = mEpsilon_n;
    this->ladrunoRestoreTrialFromCommitted();

    mImplexTrialDone  = false;
    mImplexStepArmed  = true;
    mImplexDt         = mImplexDtCommit;
    mImplexClampFired = false;

    // The -implexControl probe's integrate() writes these two, and nothing on
    // the IMPL-EX path calls ladrunoUpdateStatus() to clear them. Left sticky
    // they would make the `substeps` response and Print() report a cap hit
    // belonging to a step that was thrown away. Diagnostic-only -- integrate()
    // resets both at its top -- but a diagnostic that survives a revert is a
    // diagnostic that lies.
    mSubstepsTakenInME = 0;
    mSubstepCapHitInME = false;

    double K = 0.0, G = 0.0;
    this->ladrunoImplexFreezeTangent(K, G);

    return res;
}

// ---------------------------------------------------------------------------
//  Ladruno ADR-92 P2-7c: the once-per-flip handling, factored out so BOTH
//  updateParameter()'s fast path (reaches the one element/Gauss-point group
//  `MaterialStageParameter::setDomain()`'s early-exit loop dispatches to) and
//  ladrunoTrialUpdate()'s lazy per-instance trigger (reaches every instance,
//  at its own next trial call) run the identical three things. Callers are
//  responsible for the `!mFlipSeen` guard; this function does not check it,
//  so it can be shared without either call site having to know about the
//  other's state beyond that one flag.
//
//  SOURCE FACTS (see the class-level design note / ADR-92 P2-7 plan):
//  `ManzariDafalias::elastic_integrator` sets `NextAlpha = dev(sigma)/p` on
//  EVERY elastic-stage step (`:1055`), so at this flip `mAlpha = mAlpha_n` is
//  already the committed gravity ratio -- but `mAlpha_in` is NEVER touched in
//  the elastic stage (elastic_integrator does not write it, and
//  `Elastic2Plastic()`, just run above inside the base call, does not either
//  -- its own initialisation lines are commented out). The ONLY place
//  `mAlpha_in` is ever set is `integrate()`'s own loading-reversal sign test
//  (`:1005-1013`).
// ---------------------------------------------------------------------------
void
LadrunoSANISAND::ladrunoRunStageFlipOnce(void)
{
    // --- (1) the -flipAlphaIn mode's deterministic mAlpha_in reset. `init`
    // (the DEFAULT since WP-112) sets mAlpha_in := mAlpha_n here -- the
    // Dafalias-Manzari choice in which the reference IS the current
    // back-stress (h -> infinity initially). `vanilla` (opt-in) is a no-op --
    // ManzariDafalias::integrate()'s own sign test decides, exactly as it
    // always has. Ladruno WP-112 (F14): that test is deterministic only where
    // (alpha_n - alpha_in_n) is NOT at round-off; after elastic-stage holds it
    // is at round-off at most points (measured: 229/288 Gauss points below
    // 1e-12 relative after two LoadControl(0) holds on the WP-112 deck), and
    // there the thread-count-dependent round-off picks the branch.
    if (mFlipAlphaInMode == FLIP_ALPHA_IN_INIT) {
        mAlpha      = mAlpha_n;    // trial/committed consistent
        mAlpha_in   = mAlpha_n;
        mAlpha_in_n = mAlpha_n;
    }

    // --- (2) PRIMED-AT-FLIP = false, UNCONDITIONALLY -- THE REAL FIX. The
    // P2-5/5b/5c reversal-noise guard (ladrunoGuardReversalNoise()) is a
    // no-op until the first plastic commitState() completes (see the
    // guard-scope note at its definition): the guard used to fire on the
    // UN-PRIMED first plastic commit and treat mAlpha_in_n's flip-time
    // initialisation artefact as a genuine reversal/softening signal.
    mPrimed = false;

    // Ladruno ADR-92 P2-7c: the idempotency gate. Set here, unconditionally,
    // regardless of which of (1)/(3) actually ran -- a caller only has to
    // check `!mFlipSeen` before calling this function at all.
    mFlipSeen = true;

    // --- (3) UNDER -implex AND -implexFlipAbsorb ONLY: the zero pseudo-
    // time-increment companion return -- OPT-IN (P2-7c reversed this from
    // the first P2-7 redesign's unconditional-under-implex behaviour; see
    // the LadrunoImplexOptions::flipAbsorb member note for why the DEFAULT
    // is now off). Committed HOLD-STYLE: mImplexDEpsP / mImplexDtCommit / the
    // P2-2 guard flags are left untouched (ladrunoImplexInitState(), called
    // separately by both call sites when -implex is on, is what actually
    // zeroes the fresh plastic-stage history), and it calls
    // ManzariDafalias::commitState() DIRECTLY, bypassing this class's
    // commitState() override entirely, so it does NOT set mPrimed a second
    // time -- the "hold rule" (P2-3/P2-5c) that governs an ORDINARY hold
    // commit must not apply at the flip itself.
    if (mImplexOpt.enabled && mImplexOpt.flipAbsorb) {
        // mEpsilon may hold the REAL trial strain for this step (the lazy
        // path runs mid-setTrialStrain) or already equal mEpsilon_n (the
        // updateParameter() fast path runs between steps) -- save/restore
        // unconditionally so this function is correct at either call site
        // without either one having to know which.
        Vector epsilonBeforeFlip(mEpsilon);
        // Ladruno ADR-92 P2-7c (cosmetic): a hold-shaped commit must not move
        // the committed back-stress. Esmeralda measured 362/28629 points
        // losing |alpha - alpha_in| < 1e-9 equality post-flip under
        // -flipAlphaIn vanilla -- round-off in the zero-increment return's
        // stress correction moved mAlpha_n while mAlpha_in_n stayed exactly
        // where the (neutral, dot == 0 on a zero increment) sign test left
        // it.
        Vector alphaNBeforeFlipCommit(mAlpha_n);

        mEpsilon = mEpsilon_n;
        this->integrate();                        // mElastFlag == 1: the plastic
                                                    // return, its own stress
                                                    // correction included, now
                                                    // starting from the corrected
                                                    // mAlpha_in (if init).
        ManzariDafalias::commitState();            // the hold-preserved,
                                                    // NON-PRIMING commit.
        mAlpha_n = alphaNBeforeFlipCommit;         // see the note above.

        LadrunoImplexGlobals::instance().noteHoldSkipCommit();   // it IS one

        // Every OTHER commit site (ladrunoImplexCommit(), revertToLastCommit()'s
        // re-arm) re-freezes mCe at the new mSigma_n before returning --
        // integrate()'s own loading-reversal test reads mCe, and the first
        // REAL push step may be the very next integrate() call. Skipping this
        // would leave mCe at its stage-0 value (a different sqrt(p/P_atm)
        // factor than mElastFlag == 1 uses) and reopen a mismatch of the same
        // shape this fix removes.
        double Kabs = 0.0, Gabs = 0.0;
        this->ladrunoImplexFreezeTangent(Kabs, Gabs);

        mEpsilon = epsilonBeforeFlip;   // resume with the real trial strain
    }
}

// ---------------------------------------------------------------------------
//  setParameter / updateParameter -- `implexError` and `avgImplexError` on the
//  ASDConcrete3DMaterial.cpp:2073-2077 template, plus the one writable knob.
//
//  IDs sit in the same 3308x band as the ADR-86b response id, for the same
//  reason: they only have to miss the base's 1..9, they are NOT class tags, and
//  nothing may derive one from them.
// ---------------------------------------------------------------------------
static const int LadrunoSanisandImplexErrorParamID    = 33087;   // Ladruno (ADR-92 P1)
static const int LadrunoSanisandAvgImplexErrorParamID = 33088;   // Ladruno (ADR-92 P1)
static const int LadrunoSanisandImplexDtParamID       = 33089;   // Ladruno (ADR-92 P1)
static const int LadrunoSanisandDualTangentParamID    = 27401;   // Ladruno WP-274: dualTangent / exactTangent
static const int LadrunoSanisandDualStrategyParamID   = 27901;   // Ladruno WP-279: dualTangentStrategy

// Ladruno WP-274: where -dualTangent can act -- the parser's three refusals
// (IntScheme 1 or 2, TanType 2, no -implex), read off the live members so a
// runtime IntegrationScheme update is honoured. 0 = qualified, else the reason.
const char *
LadrunoSANISAND::ladrunoDualUnqualified(void) const
{
    if ((int)mScheme != INT_LSANISAND_ModifiedEuler && (int)mScheme != INT_LSANISAND_BackwardEuler)
        return "needs IntScheme 1 (ModifiedEuler) or 2 (BackwardEuler_CPPM)";
    if ((int)mTangType != 2)
        return "replaces the TanType 2 (consistent) tangent, and this material runs another TanType";
    if (mImplexOpt.enabled)
        return "is not qualified with -implex (the IMPL-EX tangent is Ce(p_n) whatever TanType says)";
    return 0;
}

int
LadrunoSANISAND::setParameter(const char **argv, int argc, Parameter &param)
{
    if (argc > 0) {
        // Deliberately NOT guarded by argv[1] == this->getTag(), matching the ASD
        // template: these two are PROCESS-wide accumulators, not per-material
        // state, and a deck asks for them once.
        if (strcmp(argv[0], "implexError") == 0 || strcmp(argv[0], "ImplexError") == 0) {
            param.setValue(LadrunoImplexGlobals::instance().getMaxError());
            return param.addObject(LadrunoSanisandImplexErrorParamID, this);
        }
        if (strcmp(argv[0], "avgImplexError") == 0 || strcmp(argv[0], "AvgImplexError") == 0) {
            // Ladruno ADR-92 fix (contract item 6): non-destructive read.
            param.setValue(LadrunoImplexGlobals::instance().getAverageError());
            return param.addObject(LadrunoSanisandAvgImplexErrorParamID, this);
        }
        if (strcmp(argv[0], "implexDt") == 0 || strcmp(argv[0], "implexDT") == 0) {
            param.setValue(mImplexOpt.dtUser);
            return param.addObject(LadrunoSanisandImplexDtParamID, this);
        }
        // Ladruno ADR-92 P2-4: claim `stressCorrection` (the base's id 9) HERE,
        // WITHOUT the base's `atoi(argv[1]) == getTag()` guard, so the ELEMENT
        // route reaches it.
        //
        // The base's own registration needs argc >= 2 with the material tag in
        // argv[1] (ManzariDafalias.cpp:820-825). An element selector --
        // `setParameter -val 0 -ele $eleTag stressCorrection`, which is how every
        // other setParameter call in this fork's test suite is written -- hands
        // the material argv = {"stressCorrection"}, argc = 1 (Brick::setParameter
        // forwards the remaining args verbatim to every material point), so the
        // base returns -1 and no parameter is ever created. That is the SECOND
        // half of the 2026-09-07 quirk: even a deck that knew about the theInt /
        // theDouble mismatch could not reach the flag by the idiomatic route.
        // Both routes work now -- the tag-guarded form still falls through to
        // the base below when argv[1] carries a tag, and lands on the same id 9,
        // which updateParameter() claims either way.
        if (strcmp(argv[0], "stressCorrection") == 0 ||
            strcmp(argv[0], "StressCorrection") == 0) {
            param.setValue(mStressCorrectionInUse ? 1.0 : 0.0);
            return param.addObject(9, this);
        }
        // Ladruno WP-274: the runtime tangent switch. `dualTangent` is always
        // claimed, so a refusal (an unqualified material asked for 1) reaches
        // updateParameter and fails the command by name. The umbrella
        // `exactTangent` is claimed only where -dualTangent can act: on any other
        // SANISAND it has nothing to switch, so it is not this material's token.
        if (strcmp(argv[0], "dualTangent") == 0 ||
            (strcmp(argv[0], "exactTangent") == 0 && this->ladrunoDualUnqualified() == 0)) {
            param.setValue((double)mLadrunoDualTangent);
            return param.addObject(LadrunoSanisandDualTangentParamID, this);
        }
        // Ladruno WP-279: the lazy dual's strategy, a DIAGNOSTIC (0 adaptive, the
        // default; 1 eager; 2 lazy). The tangent handed out is the same bits under
        // all three; it exists so a test can compare them on one engine.
        if (strcmp(argv[0], "dualTangentStrategy") == 0) {
            param.setValue((double)mLadrunoDualStrategy);
            return param.addObject(LadrunoSanisandDualStrategyParamID, this);
        }
    }
    return ManzariDafalias::setParameter(argv, argc, param);
}

int
LadrunoSANISAND::updateParameter(int parameterID, Information &info)
{
    // Ladruno WP-129 (review #871, items 6/9): the base's id 2 is
    // `IntegrationScheme`, written straight into an unsigned char. Refuse a value
    // outside [0, 255] (385 would silently become 129) and SAS-ME under -implex
    // (the parser refuses that pair; this is the runtime back door).
    if (parameterID == 2) {
        const double v = info.theDouble;
        if (!(v >= 0.0 && v <= 255.0) || v != (double)(int)v) {
            opserr << "WARNING LadrunoSANISAND tag " << this->getTag()
                   << ": IntegrationScheme " << v << " is not an integer in [0, 255];"
                      " refused." << endln;
            return -1;
        }
        if ((int)v == LADRUNO_INT_SAS_ME && mImplexOpt.enabled) {
            opserr << "WARNING LadrunoSANISAND tag " << this->getTag()
                   << ": IntegrationScheme 129 (SAS-ME) is not a qualified -implex"
                      " companion; refused (the parser refuses the same pair)." << endln;
            return -1;
        }
    }
    // Read-only diagnostics: a `parameter` object bound to them exists so a deck
    // can RECORD them; writing one would falsify the accumulator it reports.
    if (parameterID == LadrunoSanisandImplexErrorParamID ||
        parameterID == LadrunoSanisandAvgImplexErrorParamID)
        return 0;

    // Ladruno WP-274: the runtime -dualTangent. The integer travels as a double:
    // exactly 1 (exact), 0 (robust: TanType 2's mCep_Consistent) or, WP-278, 2 (the
    // default: exact with a safe first step), else refused. 2 exists so a script
    // that switched a default point to 0 can put back what was there.
    // Switching to 1 or 2 needs the parser's qualification; 0 is always accepted.
    // NO flag reset (unlike setLadrunoDualTangent): mLadrunoDualValid/Capped are
    // rewritten by EVERY integrate() -- false whenever the flag was off -- so they
    // always describe the current trial state. Switching on after an off update
    // hands out mCep_Consistent until the next update (Valid is false: robust, not
    // stale); off -> on with no update between reuses the dual tangent of THIS
    // state, so a toggle with no step between is a bit-identical no-op.
    if (parameterID == LadrunoSanisandDualTangentParamID) {
        const double v = info.theDouble;
        if (v != 0.0 && v != 1.0 && v != 2.0) {
            opserr << "WARNING LadrunoSANISAND tag " << this->getTag()
                   << ": dualTangent / exactTangent wants 1 (exact), 0 (robust) or 2 (the default:"
                      " exact with a safe first step), got " << v
                   << "; refused, the tangent stays "
                   << ladrunoDualModeWords(mLadrunoDualTangent) << " (WP-274, WP-278)" << endln;
            return -1;
        }
        if (v != 0.0) {
            const char *why = this->ladrunoDualUnqualified();
            if (why != 0) {
                opserr << "WARNING LadrunoSANISAND tag " << this->getTag()
                       << ": dualTangent " << (int)v << " refused: -dualTangent " << why
                       << "; the tangent stays TanType 2 (WP-274)" << endln;
                return -1;
            }
        }
        mLadrunoDualTangent = (int)v;
        return 0;
    }
    // Ladruno WP-279: the strategy (cost only). A switch never touches the record:
    // an owed tangent stays owed and is computed at the next read under any strategy.
    if (parameterID == LadrunoSanisandDualStrategyParamID) {
        const double v = info.theDouble;
        if (v != 0.0 && v != 1.0 && v != 2.0) {
            opserr << "WARNING LadrunoSANISAND tag " << this->getTag()
                   << ": dualTangentStrategy wants 0 (adaptive), 1 (eager) or 2 (lazy), got "
                   << v << "; refused (WP-279)" << endln;
            return -1;
        }
        mLadrunoDualStrategy = (int)v;
        return 0;
    }

    if (parameterID == LadrunoSanisandImplexDtParamID) {
        if (info.theDouble < 0.0) {
            opserr << "WARNING LadrunoSANISAND tag " << this->getTag()
                   << ": implexDt must be >= 0 (got " << info.theDouble << "); ignored."
                   << endln;
            return 0;
        }
        mImplexOpt.dtUser  = info.theDouble;
        mImplexOpt.dtSource = LadrunoImplexOptions::DT_USER;
        return 0;
    }

    // ---- Ladruno ADR-92 P2-4: the base ids that read `info.theInt` -----------
    //
    // THE DEFECT (LEDGER_quirks, 2026-09-07). `ManzariDafalias::updateParameter`
    // reads `info.theInt` for id 9, `stressCorrection`
    // (ManzariDafalias.cpp:897) -- but every interpreter path writes
    // `info.theDouble`, never `theInt`:
    //
    //     OPS_updateParameter (OpenSeesParameterCommands.cpp:498-504) reads a
    //     DOUBLE and calls Domain::updateParameter(tag, double) ->
    //     Parameter::update(double) -> `theInfo.theDouble = newValue`
    //     (Parameter.cpp:194). Nothing there touches theInt.
    //
    // So `setParameter ... stressCorrection` was a SILENT NO-OP: it returned 0,
    // the deck believed the correction was off, and it was not. It cost ADR 93 a
    // whole probe arm (the 2026-09-07 fork-side probe's "stress-correction-off"
    // arm was not one).
    //
    // THE RULE, and it is deliberately not the symmetric "theInt OR theDouble".
    // `Information`'s default constructor does NOT initialise `theInt`
    // (Information.cpp:35-40 lists only theType and the four pointers), and
    // `Parameter`'s constructor sets only `theInfo.theDouble = 1.0`
    // (Parameter.cpp:37). On the double path `theInt` therefore holds
    // INDETERMINATE memory. ORing it in would make "turn the correction OFF"
    // depend on whatever was in that word -- a second silent wrong answer, in
    // the opposite direction. So:
    //
    //     ON  <=>  info.theDouble != 0.0
    //
    // theInt is read only where it is meaningful, i.e. nowhere for this id:
    // NOTHING in the tree calls Parameter::update(int) on a `stressCorrection`
    // parameter (there is no dedicated command for it, unlike
    // `updateMaterialStage`), and Parameter's own 1.0 default means an untouched
    // parameter reads ON, which is the base's default and the pre-P2 behaviour.
    //
    // ids 1 (`updateMaterialStage`) and 5 (`materialState`) are NOT intercepted.
    // id 5 already reads theDouble. id 1 has a dedicated command that DOES take
    // the int path (OpenSeesNDMaterialCommands.cpp:371 ->
    // Domain::updateParameter(tag, int) -> Parameter::update(int)), so theInt is
    // meaningful there and `updateMaterialStage 0` -- the standard "go elastic"
    // call -- must keep working exactly as it does. Reading theDouble as a
    // fallback would turn that 0 into the stale 1.0 and silently keep the
    // material elastoplastic. A deck that needs the double path for the stage
    // flip already has `materialState`.
    //
    // Zero vanilla footprint: this is an override, and the base is still asked
    // for every id this one does not claim.
    if (parameterID == 9) {
        mStressCorrectionInUse = (info.theDouble != 0.0);
        return 0;
    }

    int res = ManzariDafalias::updateParameter(parameterID, info);

    // W5: the history initialises AT THE STAGE FLIP, not before it. ids 1 and 5
    // are the base's `updateMaterialStage` and `materialState`; both write the
    // static mElastFlag and, on 1, run Elastic2Plastic(). Anything IMPL-EX
    // accumulated during the elastic stage is the wrong history to extrapolate
    // from, and there is no reason a stage-0 dt should set the ratio for the
    // first plastic step either.
    //
    // Ladruno ADR-92 P2-7c: this block is a FAST PATH ONLY. It is reachable
    // for exactly the one element (and its Gauss points) that
    // `MaterialStageParameter::setDomain()`'s early-exit element loop
    // dispatches `updateMaterialStage` to (SRC/domain/component/
    // MaterialStageParameter.cpp:68-77, vanilla, NOT edited) -- on a
    // multi-element mesh every OTHER Gauss point's mElastFlag (the STATIC
    // every instance shares) still flips correctly, but nothing ever calls
    // THIS function for it. ladrunoTrialUpdate()'s lazy per-instance trigger
    // is the dispatch-independent path that reaches every instance, at its
    // own next trial call; the two are made IDEMPOTENT by sharing the same
    // `mFlipSeen` gate, so whichever runs first for a given instance marks it
    // and the other is a no-op.
    if (res == 0 && (parameterID == 1 || parameterID == 5)) {
        if (mElastFlag != 0) {
            if (!mFlipSeen)
                this->ladrunoRunStageFlipOnce();   // Ladruno ADR-92 P2-7c
            if (mImplexOpt.enabled)
                this->ladrunoImplexInitState();
        } else {
            // Ladruno ADR-92 P2-7c: back to stage 0 -- reset so a LATER flip
            // re-runs ladrunoRunStageFlipOnce() and starts un-primed again.
            // (ladrunoTrialUpdate()'s lazy trigger does the SAME reset,
            // dispatch-independently, for every instance this fast path does
            // not reach.)
            mFlipSeen = false;
            mPrimed   = false;
        }
    }

    return res;
}

// ===========================================================================
//  Ladruno (ADR-86b): the substep-cap status, and its diagnostic response
// ===========================================================================

// The rule the wrappers' setTrialStrain returns, in ONE place.
//
// `mSubstepCapHitInME` is reset at the top of every ManzariDafalias::integrate()
// and set only by ModifiedEuler()'s cap, so it describes THIS material update
// and no earlier one. When it is set the strain increment was not integrated:
// the trial state is partially updated (harmless -- nothing reads it after a
// failed update) and the COMMITTED state is untouched, because integrate()
// writes only trial members.
//
// LADRUNO_MATERIAL_REFUSED, not a bare -1, and the distinction is load-bearing:
// see the long note in SRC/material/LadrunoMaterialStatus.h. In one line --
// `ASDConcrete3DMaterial` already returns a negative code to mean "an inner
// iteration missed, here is my best state", and the fork's own rule (ADR-33/34,
// LEDGER_quirks) is that such a code must NOT fail the step, because doing so
// makes softening analyses fragile. Measured: propagating any `< 0` in
// LadrunoBrick killed two long-green ASDConcrete mesh-objectivity gates. This
// code means something else -- "the increment was not integrated at all" -- so
// it gets its own value and the element propagates only that.
//
// NOT applied to schemes that never call ModifiedEuler: on those the flag can
// never be set, so this is 0 by construction rather than by a branch.
int
LadrunoSANISAND::ladrunoUpdateStatus(void) const
{
    // Ladruno WP-129 + WP-130: every "this increment was not integrated" flag
    // takes the same code -- the ModifiedEuler cap, an SAS-ME refusal, a CPPM
    // refusal (-cppmOnFail refuse, or a failed ME->CPPM fallback). All three are
    // reset at the top of integrate().
    return (mSubstepCapHitInME || mLadrunoSas.refused || mLadrunoCPPMRefused)
               ? LADRUNO_MATERIAL_REFUSED : 0;                                   // Ladruno WP-129/130
}

// Ladruno (ADR-86b): "substeps" / "substepsME" -- what the last update cost.
//
// Cheap by construction: two ints already maintained by the integrator, read
// through the ordinary MaterialResponse path, so nothing is computed for a deck
// that does not ask. Defined on the BASE Ladruno class, so LadrunoSANISAND3D and
// LadrunoSANISANDPlaneStrain (neither of which overrides setResponse) inherit
// it, and anything else falls through to ManzariDafalias::setResponse unchanged.
//
// The id only has to miss the base's 1..8; it is not a class tag and nothing may
// derive one from it. Named for what it reports rather than for its digits, and
// `constexpr` rather than a macro for the same reasons as the refusal code.
constexpr int LadrunoSanisandSubstepResponseID = 33086;   // Ladruno (ADR-86b)

// Ladruno (ADR-92 P1): the IMPL-EX diagnostics. Same band, same rule -- these
// are response ids, not class tags, and nothing may derive one from them.
//
// `implexError` is the PER-INTEGRATION-POINT value at the last commit, which is
// what a recorder wants; `avgImplexError` is the process accumulator on the
// ASDConcrete3D template. `implexDetail` carries the split ADR-92 P1 section 4
// needs to decide clamp-vs-bound, plus the clamp's own counters -- gate 4's
// evidence, readable from a deck instead of a debugger.
constexpr int LadrunoSanisandImplexErrorResponseID    = 33090;   // Ladruno (ADR-92 P1)
constexpr int LadrunoSanisandAvgImplexErrorResponseID = 33091;   // Ladruno (ADR-92 P1)
constexpr int LadrunoSanisandImplexDetailResponseID   = 33092;   // Ladruno (ADR-92 P1)
// Ladruno ADR-92 fix (red/blue B3, contract item 5): `implexRefusals`, the
// process-wide refusal ledger. Same band, same rule -- a response id, not a
// class tag, and nothing may derive one from it.
constexpr int LadrunoSanisandImplexRefusalsResponseID = 33093;   // Ladruno ADR-92 fix
// Ladruno (TIMs request 2026-09-07, F4): the two scalars the model computes on
// every update and never exposed -- the state parameter psi = e - e_c(p') and
// the yield-function value GetF() (the signed distance to the surface). Same
// band, same rule: response ids, not class tags.
constexpr int LadrunoSanisandPsiResponseID           = 33094;   // Ladruno (TIMs F4)
constexpr int LadrunoSanisandYieldDistanceResponseID = 33095;   // Ladruno (TIMs F4)
// Ladruno ADR-92 P2: `implexGuards`, the census of seven P2 events (P2-1, P2-2,
// P2-3, P2-5's slot 3 (formerly reserved), P2-6's slot 4, P2-5c's slot 5, and
// P2-9's slot 6 -- the control-informed factor backing off below 0.5*f_max).
// Same band, same rule -- a response id, not a class tag. None of the six
// prints anything per occurrence (they are the designed behaviour of
// P2-1/2/3/5/5c/6, not warnings), so this response is the ONLY record that
// they fired.
// Ladruno WP-127 (TIMs F20a): `substepStats`, the per-instance ModifiedEuler
// census. Same band, same rule.
constexpr int LadrunoSanisandSubstepStatsResponseID    = 33097;   // Ladruno WP-127
// Ladruno WP-129: `sasStats` (the SAS-ME census, per instance) and `tangentEP`
// (the continuum elastoplastic tangent at the COMMITTED state, whatever
// TanType -- TIMs F20(c)). Same band, same rule.
constexpr int LadrunoSanisandSasStatsResponseID        = 33098;   // Ladruno WP-129
constexpr int LadrunoSanisandTangentEPResponseID       = 33099;   // Ladruno WP-129
// Ladruno WP-130 (review r1): `cppmOptions`, the options this INSTANCE runs
// (so a wire/database round trip is checkable). 33098/33099 are WP-129's.
constexpr int LadrunoSanisandCppmOptionsResponseID     = 33100;   // Ladruno WP-130
// Ladruno WP-130 (confirmation review L3): `sasOptions`, WP-129's SAS-ME option
// set of THIS instance, so a wire/database round trip can be value-checked.
// Ladruno WP-151: nine values -- WP-129's six in wire order, then hFloor,
// reseatHyst, softCap.
constexpr int LadrunoSanisandSasOptionsResponseID      = 33101;   // Ladruno WP-130 / WP-151
constexpr int LadrunoSanisandCommitStatsResponseID     = 33102;   // Ladruno WP-153
constexpr int LadrunoSanisandDualTangentResponseID     = 33103;   // Ladruno WP-272
constexpr int LadrunoSanisandConsistentTanResponseID   = 33104;   // Ladruno WP-272
constexpr int LadrunoSanisandDualStatsResponseID       = 33105;   // Ladruno WP-272
constexpr int LadrunoSanisandContinuumTanResponseID    = 33106;   // Ladruno WP-272
constexpr int LadrunoSanisandElasticTanResponseID      = 33107;   // Ladruno WP-272
constexpr int LadrunoSanisandTangentModeResponseID     = 33108;   // Ladruno WP-274
constexpr int LadrunoSanisandImplexGuardsResponseID    = 33096;   // Ladruno ADR-92 P2 (33094/33095 taken by TIMs F4 psi/yieldDistance)

Response *
LadrunoSANISAND::setResponse(const char **argv, int argc, OPS_Stream &output)
{
    if (argc > 0 && (strcmp(argv[0], "substeps") == 0 ||
                     strcmp(argv[0], "substepsME") == 0 ||
                     strcmp(argv[0], "ladrunoSubsteps") == 0)) {
        static Vector probe(2);
        // Ladruno (WP-86d): ResponseType names so a recorder gets "substeps_me" /
        // "substeps_capHit" columns instead of generic C1/C2 -- apeGmsh's reader
        // depends on these exact strings.
        output.tag("NdMaterialOutput");
        output.attr("matType", getClassType());
        output.attr("matTag", getTag());
        output.tag("ResponseType", "substeps_me");
        output.tag("ResponseType", "substeps_capHit");
        output.endTag();
        return new MaterialResponse(this, LadrunoSanisandSubstepResponseID, probe);
    }
    // Ladruno (ADR-92 P1)
    if (argc > 0 && (strcmp(argv[0], "implexError") == 0 ||
                     strcmp(argv[0], "ImplexError") == 0)) {
        static Vector probe1(1);
        // Ladruno (WP-86d): ResponseType name
        output.tag("NdMaterialOutput");
        output.attr("matType", getClassType());
        output.attr("matTag", getTag());
        output.tag("ResponseType", "implexError");
        output.endTag();
        return new MaterialResponse(this, LadrunoSanisandImplexErrorResponseID, probe1);
    }
    if (argc > 0 && (strcmp(argv[0], "avgImplexError") == 0 ||
                     strcmp(argv[0], "AvgImplexError") == 0)) {
        static Vector probe1(1);
        // Ladruno (WP-86d): ResponseType name
        output.tag("NdMaterialOutput");
        output.attr("matType", getClassType());
        output.attr("matTag", getTag());
        output.tag("ResponseType", "avgImplexError");
        output.endTag();
        return new MaterialResponse(this, LadrunoSanisandAvgImplexErrorResponseID, probe1);
    }
    if (argc > 0 && (strcmp(argv[0], "implexDetail") == 0 ||
                     strcmp(argv[0], "ImplexDetail") == 0)) {
        static Vector probe6(6);
        // Ladruno (WP-86d): ResponseType names, one per slot, in the order the
        // material fills probe6 -- total/dev/vol/clampFired/clampCount/f.
        output.tag("NdMaterialOutput");
        output.attr("matType", getClassType());
        output.attr("matTag", getTag());
        output.tag("ResponseType", "implexDetail_total");
        output.tag("ResponseType", "implexDetail_dev");
        output.tag("ResponseType", "implexDetail_vol");
        output.tag("ResponseType", "implexDetail_clampFired");
        output.tag("ResponseType", "implexDetail_clampCount");
        output.tag("ResponseType", "implexDetail_f");
        output.endTag();
        return new MaterialResponse(this, LadrunoSanisandImplexDetailResponseID, probe6);
    }
    // Ladruno ADR-92 fix (red/blue B3, contract item 5)
    if (argc > 0 && (strcmp(argv[0], "implexRefusals") == 0 ||
                     strcmp(argv[0], "ImplexRefusals") == 0)) {
        static Vector probeRef6(6);   // Ladruno WP-99 (F7): 4 -> 6
        // Ladruno (WP-86d): ResponseType names, one per slot -- total/signChange/
        // control/companion. Ladruno WP-99 (F7) adds slot 4 (commitLatched, the
        // only PER-INSTANCE entry) and slot 5 (latched, the process-wide count of
        // POST-latch refusals, deliberately NOT folded into slot 0).
        output.tag("NdMaterialOutput");
        output.attr("matType", getClassType());
        output.attr("matTag", getTag());
        output.tag("ResponseType", "implexRefusals_total");
        output.tag("ResponseType", "implexRefusals_signChange");
        output.tag("ResponseType", "implexRefusals_control");
        output.tag("ResponseType", "implexRefusals_companion");
        output.tag("ResponseType", "implexRefusals_commitLatched");
        output.tag("ResponseType", "implexRefusals_latched");
        output.endTag();
        return new MaterialResponse(this, LadrunoSanisandImplexRefusalsResponseID, probeRef6);
    }
    // Ladruno (TIMs request 2026-09-07, F4): read-only diagnostics. Both are
    // evaluated from the COMMITTED state at read time (post-commit
    // mSigma == mSigma_n, mVoidRatio refreshed in commitState), so a recorder
    // sees the psi and f that fed the last committed update.
    if (argc > 0 && (strcmp(argv[0], "psi") == 0 ||
                     strcmp(argv[0], "stateParameter") == 0)) {
        static Vector probe1(1);
        // Ladruno (WP-86d): ResponseType name
        output.tag("NdMaterialOutput");
        output.attr("matType", getClassType());
        output.attr("matTag", getTag());
        output.tag("ResponseType", "psi");
        output.endTag();
        return new MaterialResponse(this, LadrunoSanisandPsiResponseID, probe1);
    }
    if (argc > 0 && (strcmp(argv[0], "yieldDistance") == 0 ||
                     strcmp(argv[0], "yieldFunction") == 0)) {
        static Vector probe1(1);
        // Ladruno (WP-86d): ResponseType name
        output.tag("NdMaterialOutput");
        output.attr("matType", getClassType());
        output.attr("matTag", getTag());
        output.tag("ResponseType", "yieldDistance");
        output.endTag();
        return new MaterialResponse(this, LadrunoSanisandYieldDistanceResponseID, probe1);
    }
    // Ladruno ADR-92 P2 (grown to 5 slots by P2-6, 6 by P2-5c, 7 by P2-9)
    if (argc > 0 && (strcmp(argv[0], "implexGuards") == 0 ||
                     strcmp(argv[0], "ImplexGuards") == 0)) {
        static Vector probe4g(7);   // Ladruno ADR-92 P2-9
        return new MaterialResponse(this, LadrunoSanisandImplexGuardsResponseID, probe4g);
    }
    // Ladruno WP-127 (TIMs F20a): the per-instance ModifiedEuler census. EVERY
    // column is PER INTEGRATION POINT (this material instance); none is
    // process-wide. Layout and meaning: ManzariDafalias.h, LMS_*; guide sec. 6.2.
    if (argc > 0 && (strcmp(argv[0], "substepStats") == 0 ||
                     strcmp(argv[0], "SubstepStats") == 0)) {
        static const char *names[LMS_COUNT] = {
            "substepStats_updates", "substepStats_meCalls", "substepStats_substeps",
            "substepStats_accepted", "substepStats_rejectedErr",
            "substepStats_forcedAtDTmin", "substepStats_forcedClampMc",
            "substepStats_rejectedLowP", "substepStats_abandonedLowP",
            "substepStats_capHits", "substepStats_entryPminClamps",
            "substepStats_pnResets", "substepStats_maxSubstepsOneUpdate",
            "substepStats_lastSubsteps", "substepStats_lastForcedAtDTmin",
            "substepStats_lastAbandonedLowP", "substepStats_lastCapHit",
            // Ladruno WP-130 (columns 17..28): BackwardEuler_CPPM + ME fallback
            "substepStats_cppmCalls", "substepStats_cppmNewtonFail",
            "substepStats_cppmHalvings", "substepStats_cppmExplicitFail",
            "substepStats_cppmExplicitLowP", "substepStats_cppmRefusals",
            "substepStats_meFallbacks", "substepStats_meFallbackOk",
            "substepStats_lastCppmRefused",
            "substepStats_cppmGuessTries", "substepStats_cppmGuessOk",
            "substepStats_cppmLineSearchCuts"};
        output.tag("NdMaterialOutput");
        output.attr("matType", getClassType());
        output.attr("matTag", getTag());
        for (int i = 0; i < LMS_COUNT; i++)
            output.tag("ResponseType", names[i]);
        output.endTag();
        Vector probe(LMS_COUNT);
        return new MaterialResponse(this, LadrunoSanisandSubstepStatsResponseID, probe);
    }
    // Ladruno WP-130 (review r1): the WP-130 options of THIS instance.
    if (argc > 0 && strcmp(argv[0], "cppmOptions") == 0) {
        output.tag("NdMaterialOutput");
        output.attr("matType", getClassType());
        output.attr("matTag", getTag());
        output.tag("ResponseType", "cppmOptions_onFail");
        output.tag("ResponseType", "cppmOptions_halvings");
        output.tag("ResponseType", "cppmOptions_lineSearch");
        output.tag("ResponseType", "cppmOptions_meFallback");
        output.tag("ResponseType", "cppmOptions_start");
        output.tag("ResponseType", "cppmOptions_tangentFixed");
        output.tag("ResponseType", "cppmOptions_latchCause");
        output.endTag();
        Vector probe7(7);
        return new MaterialResponse(this, LadrunoSanisandCppmOptionsResponseID, probe7);
    }
    // Ladruno WP-130 (review L3): WP-129's SAS-ME options of THIS instance, in
    // wire order: errFloor, alphaBoundTol, alphaProject, alphaInMode, errorVars,
    // alphaEntryTol; Ladruno WP-151: then hFloor, reseatHyst, softCap.
    if (argc > 0 && (strcmp(argv[0], "sasOptions") == 0 || strcmp(argv[0], "SasOptions") == 0)) {
        static const char *names[] = {
            "sas_errFloor", "sas_alphaBoundTol", "sas_alphaProject", "sas_alphaInMode",
            "sas_errorVars", "sas_alphaEntryTol",
            "sas_hFloor", "sas_reseatHyst", "sas_softCap",                     // Ladruno WP-151
            "sas_tcPsep", "sas_tcPcontact", "sas_tcP0Max"};                     // Ladruno WP-152
        static_assert(sizeof(names) / sizeof(names[0]) == LWIRE_SAS_OPT_N,   // Ladruno WP-151 (review NIT)
                      "sasOptions names must match LWIRE_SAS_OPT_N (the response and the wire block)");
        output.tag("NdMaterialOutput");
        output.attr("matType", getClassType());
        output.attr("matTag", getTag());
        for (int i = 0; i < LWIRE_SAS_OPT_N; i++)
            output.tag("ResponseType", names[i]);
        output.endTag();
        Vector probe(LWIRE_SAS_OPT_N);
        return new MaterialResponse(this, LadrunoSanisandSasOptionsResponseID, probe);
    }
    // Ladruno WP-129: the SAS-ME census. EVERY column is PER INTEGRATION POINT,
    // cumulative since revertToStart except the LAST_* ones; survives
    // revertToLastCommit. Layout: ManzariDafalias.h, LSAS_*; guide "choosing an IntScheme".
    // Ladruno WP-153: the committed-path alpha_in census (see the header).
    if (argc > 0 && (strcmp(argv[0], "commitStats") == 0 || strcmp(argv[0], "CommitStats") == 0)) {
        output.tag("NdMaterialOutput");
        output.attr("matType", getClassType());
        output.attr("matTag", getTag());
        output.tag("ResponseType", "commits");
        output.tag("ResponseType", "commitReseats");
        output.tag("ResponseType", "commitDAlphaIn");
        output.endTag();
        Vector probe(3);
        return new MaterialResponse(this, LadrunoSanisandCommitStatsResponseID, probe);
    }
    if (argc > 0 && (strcmp(argv[0], "sasStats") == 0 || strcmp(argv[0], "SasStats") == 0)) {
        static const char *names[LSAS_COUNT] = {
            "sas_updates", "sas_elastic", "sas_substeps", "sas_accepted", "sas_rejectedErr",
            "sas_rejectedLowP", "sas_rejectedNonPosH", "sas_rejectedDrift", "sas_rejectedAlpha",
            "sas_elasticStages", "sas_driftCorrections", "sas_alphaInReseats", "sas_hBrackets",
            "sas_alphaProjected", "sas_intersectFail", "sas_refusals", "sas_refStartF",
            "sas_refStartAlpha", "sas_refStartOther", "sas_refDTmin", "sas_refNonPosH",
            "sas_refLowP", "sas_refDrift", "sas_refAlpha", "sas_refCap",
            "sas_maxSubstepsOneUpdate", "sas_lastSubsteps", "sas_lastRefuseCode",
            "sas_maxAlphaRatio", "sas_lastAlphaRatio", "sas_lastF", "sas_entryOverKappa",
            "sas_rejectedReversal",
            "sas_hFloored", "sas_hSoftCapped", "sas_reseatHeld",    // Ladruno WP-151
            "sas_sepEntriesTension", "sas_sepEntriesLowP", "sas_sepExits", "sas_sepActive",   // Ladruno WP-152
            "sas_sepLastCode", "sas_sepMaxP0", "sas_sepHeldHighP", "sas_sepHeldCompressing"};   // WP-152 review
        output.tag("NdMaterialOutput");
        output.attr("matType", getClassType());
        output.attr("matTag", getTag());
        for (int i = 0; i < LSAS_COUNT; i++)
            output.tag("ResponseType", names[i]);
        output.endTag();
        Vector probe(LSAS_COUNT);
        return new MaterialResponse(this, LadrunoSanisandSasStatsResponseID, probe);
    }
    // Ladruno WP-272: the dual tangent of the LAST finite dual pass (capped or not;
    // zeros until the first), today's TanType-2 chain mCep_Consistent, the
    // continuum tangent mCep (TanType 1: the capped fallback), the elastic mCe,
    // and the dual census [flag, attempts, non-finite/singular, capped (-> mCep),
    // other path (-> mCep_Consistent), off the kernel path, last valid, last
    // capped]. 6x6 in the tangentEP convention (internal Voigt; the element
    // convention for a tangent).
    if (argc > 0 && (strcmp(argv[0], "dualTangent") == 0 || strcmp(argv[0], "consistentTangent") == 0 ||
                     strcmp(argv[0], "continuumTangent") == 0 || strcmp(argv[0], "elasticTangent") == 0)) {
        const bool dual = (strcmp(argv[0], "dualTangent") == 0);
        const int  rid  = dual ? LadrunoSanisandDualTangentResponseID
                        : strcmp(argv[0], "consistentTangent") == 0 ? LadrunoSanisandConsistentTanResponseID
                        : strcmp(argv[0], "continuumTangent") == 0 ? LadrunoSanisandContinuumTanResponseID
                        : LadrunoSanisandElasticTanResponseID;
        output.tag("NdMaterialOutput");
        output.attr("matType", getClassType());
        output.attr("matTag", getTag());
        for (int i = 0; i < 6; i++)
            for (int j = 0; j < 6; j++) {
                char nm[32];
                snprintf(nm, sizeof(nm), "%s_%d%d", argv[0], i + 1, j + 1);
                output.tag("ResponseType", nm);
            }
        output.endTag();
        Matrix probe(6, 6);
        return new MaterialResponse(this, rid, probe);
    }
    // Ladruno WP-274: the runtime switch's readback, 1 = the exact (dual) tangent
    // is selected, 0 = robust. The same first entry on every WP-274 object. WP-278
    // appends the raw mode (0 off, 1 on, 2 default), as LadrunoRCConcrete does.
    if (argc > 0 && strcmp(argv[0], "tangentMode") == 0) {
        output.tag("NdMaterialOutput");
        output.attr("matType", getClassType());
        output.attr("matTag", getTag());
        output.tag("ResponseType", "exactTangent");
        output.tag("ResponseType", "rawMode");                          // Ladruno WP-278
        output.endTag();
        return new MaterialResponse(this, LadrunoSanisandTangentModeResponseID, Vector(2));
    }
    if (argc > 0 && strcmp(argv[0], "dualTangentStats") == 0) {
        output.tag("NdMaterialOutput");
        output.attr("matType", getClassType());
        output.attr("matTag", getTag());
        output.tag("ResponseType", "dualTangent_on");
        output.tag("ResponseType", "dualTangent_attempts");
        output.tag("ResponseType", "dualTangent_nonFinite");
        output.tag("ResponseType", "dualTangent_capped");
        output.tag("ResponseType", "dualTangent_otherPath");
        output.tag("ResponseType", "dualTangent_offKernel");
        output.tag("ResponseType", "dualTangent_lastValid");
        output.tag("ResponseType", "dualTangent_lastCapped");
        output.tag("ResponseType", "dualTangent_safeStep");             // Ladruno WP-278
        output.tag("ResponseType", "dualTangent_armed");                // Ladruno WP-278
        output.tag("ResponseType", "dualTangent_rearms");               // Ladruno WP-278: failed steps
        output.tag("ResponseType", "dualTangent_eagerPasses");          // Ladruno WP-279
        output.tag("ResponseType", "dualTangent_replays");              // Ladruno WP-279
        output.tag("ResponseType", "dualTangent_neverRead");            // Ladruno WP-279
        output.tag("ResponseType", "dualTangent_replayMismatch");       // Ladruno WP-279
        output.tag("ResponseType", "dualTangent_eagerUnread");          // Ladruno WP-279
        output.tag("ResponseType", "dualTangent_pending");              // Ladruno WP-279
        output.tag("ResponseType", "dualTangent_strategy");             // Ladruno WP-279
        output.endTag();
        Vector probe(18);
        return new MaterialResponse(this, LadrunoSanisandDualStatsResponseID, probe);
    }
    // Ladruno WP-129 (TIMs F20(c)): 6x6, internal (compression-positive) Voigt,
    // which is also the element convention for a tangent (both signs flip).
    if (argc > 0 && (strcmp(argv[0], "tangentEP") == 0 || strcmp(argv[0], "TangentEP") == 0)) {
        output.tag("NdMaterialOutput");
        output.attr("matType", getClassType());
        output.attr("matTag", getTag());
        for (int i = 0; i < 6; i++)
            for (int j = 0; j < 6; j++) {
                char nm[32];
                snprintf(nm, sizeof(nm), "tangentEP_%d%d", i + 1, j + 1);
                output.tag("ResponseType", nm);
            }
        output.endTag();
        Matrix probe(6, 6);
        return new MaterialResponse(this, LadrunoSanisandTangentEPResponseID, probe);
    }
    return ManzariDafalias::setResponse(argv, argc, output);
}

// Ladruno WP-129 (TIMs F20(c)): the continuum elastoplastic tangent at the
// COMMITTED state (mSigma_n, mAlpha_n, mFabric_n, mAlpha_in_n, e_n), plastic
// loading assumed, with the committed-state moduli -- regardless of TanType
// and of the IntScheme. It is the operator GetElastoPlasticTangent builds, i.e.
// what TanType 1 hands the element after a plastic step ending at that state.
Matrix
LadrunoSANISAND::ladrunoTangentEP(void)
{
    Matrix Cep(6, 6);
    const double e = m_e_init - (1 + m_e_init) * GetTrace(mEpsilon_n);
    if (mLadrunoSas.sep_n) {   // Ladruno WP-152: a SEPARATED point: C_e at its (isotropic) stress --
        double K, G;           // at p_min while open (the regularisation) -- and, while CLOSING
        GetElasticModuli(mSigma_n, e, K, G);   // (g > 0), the consistent bulk K(p_contact) (re-review MED-3)
        if (GetTrace(mEpsilon_n) - mLadrunoSas.sepTr_n > 0.0) {
            Vector Sc(mI1);
            Sc *= (mLadrunoSas.opt.tcPcontact - m_Presidual);
            double Gc;
            GetElasticModuli(Sc, e, K, Gc);
        }
        return GetStiffness(K, G);
    }
    ladrunoSasContinuumTangent(mSigma_n, mAlpha_n, mFabric_n, mAlpha_in_n, e, Cep);
    return Cep;
}

int
LadrunoSANISAND::getResponse(int responseID, Information &matInformation)
{
    if (responseID == LadrunoSanisandSubstepResponseID) {
        static Vector out(2);
        out(0) = (double)mSubstepsTakenInME;   // substeps spent in the LAST update
        out(1) = mSubstepCapHitInME ? 1.0 : 0.0;
        return matInformation.setVector(out);
    }
    // Ladruno (ADR-92 P1)
    if (responseID == LadrunoSanisandImplexErrorResponseID) {
        static Vector out1(1);
        out1(0) = mImplexError;
        return matInformation.setVector(out1);
    }
    if (responseID == LadrunoSanisandAvgImplexErrorResponseID) {
        // Ladruno ADR-92 fix (contract item 6): non-destructive read, so an
        // `-ele all -material 1 avgImplexError` recorder reports the same mean at
        // every integration point instead of the mean at one and 0.0 at the rest.
        static Vector out1(1);
        out1(0) = LadrunoImplexGlobals::instance().getAverageError();
        return matInformation.setVector(out1);
    }
    // Ladruno ADR-92 fix (red/blue B3 + majors RED-1 F7/F8, contract item 5):
    // the refusal ledger. The warnings are throttled to 10 per process, so this
    // is the ONLY way to recover how many steps the material actually refused.
    if (responseID == LadrunoSanisandImplexRefusalsResponseID) {
        static Vector out6(6);   // Ladruno WP-99 (F7): 4 -> 6
        const LadrunoImplexGlobals &g = LadrunoImplexGlobals::instance();
        out6(0) = (double)g.getRefusalsTotal();      // GENUINE refusals only
        out6(1) = (double)g.getRefusalsD2();         // pseudo-time sign change
        out6(2) = (double)g.getRefusalsControl();    // -implexControl past tol
        out6(3) = (double)g.getRefusalsCompanion();  // companion hit -maxSubsteps
        // Ladruno WP-99 (F7): slot 4 is the only PER-INSTANCE entry in this
        // response -- 1 while THIS integration point's commit-time latch is set,
        // i.e. while it is refusing every update. The counters beside it are
        // process-wide totals; this one answers "is the run dead yet", which no
        // running total can.
        out6(4) = mImplexCommitRefusedLatch ? 1.0 : 0.0;
        // Ladruno WP-99 (F7), review round 1: POST-latch refusals, process-wide.
        // Kept OUT of slot 0 on purpose -- they fire once per Newton iteration per
        // Gauss point, so folding them in destroys the "how many genuine refusals"
        // reading slots 0-3 exist to give (measured: 244 against 4).
        out6(5) = (double)g.getRefusalsLatched();
        return matInformation.setVector(out6);
    }
    // Ladruno ADR-92 P2: the guard census (grown 4 -> 5 by P2-6, 5 -> 6 by
    // P2-5c). Process-wide, non-destructive, and NOT cleared by a commit
    // round -- a leg's running totals, exactly like `implexRefusals` beside it.
    if (responseID == LadrunoSanisandImplexGuardsResponseID) {
        static Vector out4g(7);   // Ladruno ADR-92 P2-9
        const LadrunoImplexGlobals &g = LadrunoImplexGlobals::instance();
        out4g(0) = (double)g.getFloorFallbacks();        // P2-1: floor -> implicit stress
        out4g(1) = (double)g.getGuardsFired();           // P2-2: f = 0 after reversal/softening
        out4g(2) = (double)g.getHoldsPreserved();        // P2-3: zero-dt commits left alone
        out4g(3) = (double)g.getReversalNoiseGuards();   // Ladruno ADR-92 P2-5: reversal-noise guards
        out4g(4) = (double)g.getTrialGuardF0();          // Ladruno ADR-92 P2-6: trial-time f = 0 fallbacks
        out4g(5) = (double)g.getHoldSkipCommits();       // Ladruno ADR-92 P2-5c: hold-skip commits (once/point/hold)
        out4g(6) = (double)g.getControlFactorBackoffs(); // Ladruno ADR-92 P2-9: f* < 0.5*f_max ("backed off")
        return matInformation.setVector(out4g);
    }
    if (responseID == LadrunoSanisandImplexDetailResponseID) {
        static Vector out6(6);
        out6(0) = mImplexError;                        // total
        out6(1) = mImplexErrorDev;                     // deviatoric leg
        out6(2) = mImplexErrorVol;                     // volumetric leg (sqrt(3)|dp|)
        out6(3) = mImplexClampFired ? 1.0 : 0.0;       // p_min clamp on the LAST pass
        out6(4) = (double)mImplexClampCount;           // ... and how often, ever
        // Ladruno ADR-92 P2-9: this slot is "the f ACTUALLY used for the last
        // extrapolation" and always was -- under `-implexFactor control` it now
        // carries f* rather than the raw clock ratio, and it still carries the
        // 0.0 that P2-2's guard or P2-6's trial fallback wrote if either acted.
        out6(5) = mImplexFactor;                       // f, frozen for this step
        return matInformation.setVector(out6);
    }
    // Ladruno (TIMs request 2026-09-07, F4)
    if (responseID == LadrunoSanisandPsiResponseID) {
        // The model's OWN definition, GetStateDependent verbatim: p' carries
        // m_Presidual and is floored at `small`, so this is the psi that fed
        // M^b / M^d at the last commit -- not a post-processed e - e_c(p).
        // With the fork's default p_r = 0 the two coincide.
        static Vector out1(1);
        double p = one3 * this->GetTrace(mSigma_n) + m_Presidual;
        p = (p < small) ? small : p;
        out1(0) = this->GetPSI(mVoidRatio, p);
        return matInformation.setVector(out1);
    }
    if (responseID == LadrunoSanisandYieldDistanceResponseID) {
        // f = |s - p'*alpha| - sqrt(2/3)*m*p' on the committed pair. Negative
        // inside the cone, ~0 (to mTolF) on it; never positive after a
        // converged return.
        static Vector out1(1);
        out1(0) = this->GetF(mSigma_n, mAlpha_n);
        return matInformation.setVector(out1);
    }
    // Ladruno WP-130 (review r1)
    if (responseID == LadrunoSanisandSasOptionsResponseID) {       // Ladruno WP-130 (review L3)
        Vector out(LWIRE_SAS_OPT_N);
        out(0) = mLadrunoSas.opt.errFloor;
        out(1) = mLadrunoSas.opt.alphaBoundTol;
        out(2) = (double)mLadrunoSas.opt.alphaProject;
        out(3) = (double)mLadrunoSas.opt.alphaInMode;
        out(4) = (double)mLadrunoSas.opt.errorVars;
        out(5) = mLadrunoSas.opt.alphaEntryTol;
        out(6) = mLadrunoSas.opt.hFloor;        // Ladruno WP-151
        out(7) = mLadrunoSas.opt.reseatHyst;    // Ladruno WP-151
        out(8) = mLadrunoSas.opt.softCap;       // Ladruno WP-151
        out(9) = mLadrunoSas.opt.tcPsep;        // Ladruno WP-152
        out(10) = mLadrunoSas.opt.tcPcontact;   // Ladruno WP-152
        out(11) = mLadrunoSas.opt.tcP0Max;      // Ladruno WP-152 review #2
        return matInformation.setVector(out);
    }
    if (responseID == LadrunoSanisandCppmOptionsResponseID) {
        Vector out(7);
        out(0) = (double)mCPPMOnFail;
        out(1) = (double)mCPPMHalvings;
        out(2) = (double)mCPPMLineSearch;
        out(3) = (double)mMEFallback;
        out(4) = (double)mCPPMStart;
        out(5) = (double)mCPPMTangentFix;
        out(6) = (double)mLadrunoLatchCause;
        return matInformation.setVector(out);
    }
    // Ladruno WP-127 (TIMs F20a)
    if (responseID == LadrunoSanisandSubstepStatsResponseID) {
        Vector out(LMS_COUNT);
        for (int i = 0; i < LMS_COUNT; i++)
            out(i) = mLadrunoMEStats[i];
        return matInformation.setVector(out);
    }
    // Ladruno WP-129
    if (responseID == LadrunoSanisandDualTangentResponseID) {           // Ladruno WP-272
        this->ladrunoDualEnsure();                                      // Ladruno WP-279: a reader
        return matInformation.setMatrix(mCepDual);
    }
    if (responseID == LadrunoSanisandConsistentTanResponseID)           // Ladruno WP-272
        return matInformation.setMatrix(mCep_Consistent);
    if (responseID == LadrunoSanisandContinuumTanResponseID)            // Ladruno WP-272
        return matInformation.setMatrix(mCep);
    if (responseID == LadrunoSanisandElasticTanResponseID)              // Ladruno WP-272
        return matInformation.setMatrix(mCe);
    if (responseID == LadrunoSanisandTangentModeResponseID) {           // Ladruno WP-274
        Vector m(2);
        m(0) = (mLadrunoDualTangent != 0) ? 1.0 : 0.0;
        m(1) = (double)mLadrunoDualTangent;                             // Ladruno WP-278
        return matInformation.setVector(m);
    }
    if (responseID == LadrunoSanisandDualStatsResponseID) {             // Ladruno WP-272
        // The 18 slots (WP-279 appended 11..17; none moved). Reading them does NOT
        // compute an owed dual tangent (slot 16 says one is owed; read `dualTangent`
        // or the tangent to force it), so the census can show what was never computed.
        //    0  -dualTangent on (any mode != 0)
        //    1  updates for which the dual tangent was WANTED (merged `attempts`; WP-279:
        //       counted at the update whether or not it was then computed)
        //    2  computed duals non-finite / singular -> mCep_Consistent
        //    3  computed duals above the cap (3 ||Ce||) -> mCep
        //    4  wanted updates produced by another path (ME -> CPPM rescue, -maxSubsteps
        //       cap, low-p abandon; a halved / explicit / refused CPPM) -> mCep_Consistent
        //    5  updates off both dual paths (elastic stage)
        //    6  the current update's dual tangent is valid (computed, finite, under the cap)
        //    7  ... computed, finite, above the cap
        //    8  WP-278: updates inside mode 2's safe first step
        //    9  WP-278: the safe step is armed
        //   10  WP-278: re-arms after a failed analysis step
        //   11  WP-279: dual passes run EAGERLY inside the update
        //   12  WP-279: dual tangents computed LAZILY at a read (replays)
        //   13  WP-279: wanted updates whose tangent was never read, never computed
        //   14  WP-279: replays whose value lanes missed the double pass's bits (must be 0)
        //   15  WP-279: eager passes nobody read (the adaptive guess wasted)
        //   16  WP-279: the current update's dual tangent is owed (not yet computed)
        //   17  WP-279: strategy (0 adaptive; 1 eager; 2 lazy, the default since WP-280)
        // Computed duals = 11 + 12. Slots 2, 3, 6, 7 count computed duals only, so
        // under the lazy strategy they cover the updates someone read.
        Vector outD(18);
        outD(0) = (mLadrunoDualTangent != 0) ? 1.0 : 0.0;
        for (int i = 0; i < 5; i++)
            outD(1 + i) = mLadrunoDualStats[i];
        outD(6) = mLadrunoDualValid ? 1.0 : 0.0;
        outD(7) = mLadrunoDualCapped ? 1.0 : 0.0;
        outD(8) = mLadrunoDualStats[5];                                 // Ladruno WP-278
        outD(9) = mLadrunoDualArmed ? 1.0 : 0.0;                        // Ladruno WP-278
        outD(10) = mLadrunoDualStats[6];                                // Ladruno WP-278: re-arms on revert
        for (int i = 7; i < LDUAL_STATS_N; i++)                         // Ladruno WP-279: 11..15
            outD(4 + i) = mLadrunoDualStats[i];
        outD(16) = (mLadrunoDualPending != 0) ? 1.0 : 0.0;              // Ladruno WP-279
        outD(17) = (double)mLadrunoDualStrategy;                        // Ladruno WP-279
        return matInformation.setVector(outD);
    }
    if (responseID == LadrunoSanisandCommitStatsResponseID) {           // Ladruno WP-153
        static Vector out3(3);
        out3(0) = mLadrunoCommits;
        out3(1) = mLadrunoCommitReseats;
        out3(2) = mLadrunoCommitDAlphaIn;
        return matInformation.setVector(out3);
    }
    if (responseID == LadrunoSanisandSasStatsResponseID) {
        Vector out(LSAS_COUNT);
        for (int i = 0; i < LSAS_COUNT; i++)
            out(i) = mLadrunoSas.stats[i];
        return matInformation.setVector(out);
    }
    if (responseID == LadrunoSanisandTangentEPResponseID)
        return matInformation.setMatrix(this->ladrunoTangentEP());
    return ManzariDafalias::getResponse(responseID, matInformation);
}

// ===========================================================================
//  Print -- a record that cannot state what it ran is the thing this override
//  exists to prevent (ADR 86 section 4.4, and D5a/D5b in section 7.2 / 7.2.1).
// ===========================================================================
void
LadrunoSANISAND::Print(OPS_Stream &s, int flag)
{
    s << "LadrunoSANISAND Material, tag: " << this->getTag() << endln;

    // ManzariDafalias::getType() is "subclass responsibility" and calls exit(-1),
    // so only ask for it on a dimension-specific instance. The object the material
    // registry holds carries the base tag and has no type.
    if (this->getClassTag() == ND_TAG_LadrunoSANISAND)
        s << "  Type: (dimensionless prototype; getCopy(\"3D\"|\"PlaneStrain\") makes the working copy)" << endln;
    else
        s << "  Type: " << this->getType() << endln;

    s << "  Base model: ManzariDafalias (Dafalias & Manzari 2004; A.Ghofrani, P.Arduino, UW)" << endln;
    s << "  p_residual = " << m_Presidual
      << "   (input " << mPresidualInput
      << (mPresidualInput == 0.0 ? ", default: cohesionless)" : ", user)") << endln;
    // Ladruno (ADR-93 II.1): the elastic-only confinement floor.
    s << "  pRe        = " << m_PreElastic
      << (mPreElasticInput == 0.0
            ? "   (default 0: OFF, no stiffness floor)"
            : "   (user: ELASTIC-ONLY floor, G,K ~ sqrt(max(p+pRe,p_min)/P_atm);"
              " strength side untouched)") << endln;
    s << "  p_min      = " << m_Pmin;
    if (mPminInput < 0.0)
        s << "   (default = 1e-3*P_atm, P_atm = " << m_P_atm << ")" << endln;
    else
        s << "   (input " << mPminInput << ", user)" << endln;
    s << "  P_atm      = " << m_P_atm << ",  IntScheme = " << (int)mScheme
      << ",  TanType = " << (int)mTangType << ",  JacoType = " << (int)mJacoType << endln;
    s << "  -dualTangent " << ladrunoDualModeWords(mLadrunoDualTangent)               // Ladruno WP-278
      << ((mLadrunoDualTangent == 2 && mLadrunoDualArmed) ? " (in its safe first step)" : "") << endln;
    s << "  TolF       = " << mTolF << ",  TolR = " << mTolR
      << ",  honorTolR = " << mHonorTolR << endln;
    // Ladruno ADR-92 P2-5: reported unconditionally, like reversalTol's echo --
    // this guard is not an -implex option.
    s << "  reversalTol = " << mReversalTol
      << (mReversalTol == 0.0 ? "  (DISABLED)"
                              : "  (undoes integrate()'s loading-reversal reset on a"
                                " round-off strain increment; see `implexGuards`[3])") << endln;
    // Ladruno ADR-92 P2-5b: the relative half of the same guard, echoed on the
    // same unconditional rule.
    s << "  reversalRel = " << mReversalRel;
    if (mReversalRel == 0.0)
        s << "  (relative part DISABLED; reversalTol's absolute test only)" << endln;
    else
        s << "  (2nd threshold = reversalRel * ||last committed d_eps|| = "
          << (mReversalRel * mDEpsNormCommit)
          << "; see `implexGuards`[3])" << endln;
    // Ladruno ADR-92 P2-5c: unconditional, ahead of both thresholds above.
    s << "  reversal test skipped on dt == 0 (ops_Dt, unconditionally);"
         " hold-skip commits counted in implexGuards[5]" << endln;
    // Ladruno (ADR-86b): the substep cap and the state it left behind.
    s << "  maxSubsteps = " << mMaxSubsteps
      << (mMaxSubsteps == 0 ? "  (UNCAPPED = vanilla; ModifiedEuler is bounded only by"
                              " dT_min = 1e-6, i.e. up to 1e6 substeps per update)"
                            : "  (ModifiedEuler returns FAILURE past this count instead of"
                              " force-accepting; the committed state is left untouched)") << endln;
    s << "             last update: " << mSubstepsTakenInME << " ModifiedEuler substep(s)"
      << (mSubstepCapHitInME ? ", CAP HIT (that update did not integrate)" : "") << endln;
    s << "             since revertToStart (WP-127 `substepStats`): "              // Ladruno WP-127
      << mLadrunoMEStats[LMS_SUBSTEPS] << " substep(s), "
      << mLadrunoMEStats[LMS_FORCED_DTMIN] << " force-accepted at dT_min, "
      << mLadrunoMEStats[LMS_ABANDON_LOWP] << " abandoned at low p, "
      << mLadrunoMEStats[LMS_CAP_HITS] << " cap hit(s)" << endln;
    s << "  CPPM (WP-130): -cppmOnFail " << (mCPPMOnFail ? "refuse" : "explicit")      // Ladruno WP-130
      << ", -cppmHalvings " << mCPPMHalvings
      << ", -cppmLineSearch " << (mCPPMLineSearch ? "on" : "off")
      << ", -cppmStart " << (mCPPMStart ? "explicit" : "trial")
      << ", -cppmTangent " << (mCPPMTangentFix ? "fixed" : "vanilla")
      << ", -meFallback " << (mMEFallback ? "cppm" : "off")
      << "; since revertToStart: " << mLadrunoMEStats[LMS_CPPM_CALLS] << " call(s), "
      << mLadrunoMEStats[LMS_CPPM_EXPL_FAIL] << " silent explicit fallback(s), "
      << mLadrunoMEStats[LMS_CPPM_REFUSALS] << " refusal(s), "
      << mLadrunoMEStats[LMS_ME_FALLBACK_OK] << "/" << mLadrunoMEStats[LMS_ME_FALLBACKS]
      << " ME->CPPM fallback(s) returned" << endln;
    // Ladruno (ADR-86b): the same inertness note the -honorTolR block below carries.
    // Both flags drive seams read at EXACTLY ONE site, inside ModifiedEuler(), so on
    // a scheme that never routes there the cap is stored, echoed, wired -- and does
    // nothing. NB IntScheme 7 is called INT_MAXSTR_MFE and does NOT reach
    // ModifiedEuler: MaxStrainInc has no case for it and falls through to
    // ForwardEuler (ManzariDafalias.cpp:1199-1207). Read the switch, not the name.
    // Ladruno (WP-108): schemeReachesModifiedEuler() used to also get scheme 2
    // wrong by the same "read the switch" rule -- BackwardEuler_CPPM's own
    // fallback ladder ends in explicit_integrator's `default:` -> ModifiedEuler,
    // so the cap DOES bind there (conditionally). Fixed; see the function's
    // header comment and LEDGER_quirks.md.
    if (mMaxSubsteps != 0 && !this->schemeReachesModifiedEuler())
        s << "             NOTE: IntScheme " << (int)mScheme << " does not route to"
             " ModifiedEuler(), so -maxSubsteps is INERT on this deck." << endln;
    // A record that also states what the cap would COST if it fired: the element
    // must propagate the refusal. Ladruno WP-99 (F7) corrected the list -- it
    // said "today LadrunoBrick" and named QuadUP among the discarders, and both
    // halves were wrong (audited on 9c2f964ea). Review round 1 then found the
    // REPLACEMENT list was still a wrong CLOSED list, so these strings now name
    // EXAMPLES and point at LEDGER_quirks.md's full table. The material cannot
    // see its element, so this is a statement, not a check.
    if (mMaxSubsteps != 0) {
        s << "             NOTE: a TRIAL-time cap refusal is only acted on by an"
             " element that FORWARDS setTrialStrain's return code -- e.g."
             " LadrunoBrick (sentinel-filtered), LadrunoBrick20, LadrunoQuad/CST/"
             "LST, BezierTet10/Tri6 and the vanilla u-p family (FourNodeQuadUP,"
             " BBarFourNodeQuadUP, Nine_Four_Node_QuadUP,"
             " Twenty_Eight_Node_BrickUP). Brick (= stdBrick), BbarBrick, BrickUP,"
             " BBarBrickUP, SSPquad/SSPquadUP, SSPbrick/SSPbrickUP and"
             " LadrunoSolidShell DISCARD it. Examples, not the whole roster: the"
             " full audited table is in LEDGER_quirks.md, 'element refusal"
             " roster'." << endln;
        s << "             NOTE: a COMMIT-time cap refusal is acted on by no element"
             " at all -- Domain::commit() drops every element's commitState()"
             " return. Under -implex the material therefore declares the refusal to"
             " Domain::commit() out of band, which ABORTS the commit for every"
             " element type (Ladruno WP-99), and also LATCHES so a driver that"
             " ignores the analysis return code cannot advance either;"
             " -implexControl refuses at the trial and is the recoverable path."
          << endln;
    }
    // Ladruno (ADR-86 PR-3): the seam is wired now (it was "inactive in PR-1").
    // Report the tolerance the integrator ACTUALLY ran with, and whether this
    // deck's scheme even reaches the site that reads it -- a record that says
    // "honorTolR = 1" while the scheme never calls ModifiedEuler is a record that
    // overstates what happened.
    if ((int)mScheme == LADRUNO_INT_SAS_ME) {                        // Ladruno WP-129
        const LadrunoSasOptions &o = mLadrunoSas.opt;
        s << "             IntScheme 129 = SAS-ME (WP-129): substep error on stress"
          << (o.errorVars == 0 ? ", alpha and fabric" : " ONLY (attribution switch)")
          << " <= TolR = " << mTolR << ", sigma_ref = "
          << (o.errFloor < 0.0 ? m_P_atm / 101.0 : o.errFloor)
          << ", alpha_in " << (o.alphaInMode == 0 ? "reseat (paper rule)"
                               : o.alphaInMode == 1 ? "bracket" : "STALE (attribution)")
          << ", rho_alpha bound 1 + " << o.alphaBoundTol
          << (o.alphaProject ? " (projected)" : " (reject / refuse)")
          << "; refusals so far " << mLadrunoSas.stats[LSAS_REFUSALS]
          << " (sasStats); -honorTolR and the ModifiedEuler TolE below are INERT"
          << (o.alphaInMode == 0 ? "; -reversalTol/-reversalRel are INERT (no P2-5 guard"
                                   " under the paper rule)" : "") << endln;
    }
    s << "             ModifiedEuler substep TolE = " << (mHonorTolR ? mTolR : 1.0e-4)
      << (mHonorTolR ? "  (this deck's TolR, via the ManzariDafalias mHonorTolRInME seam)"
                     : "  (vanilla's hardcoded 1e-4; -honorTolR 1 selects TolR instead)") << endln;
    if (mHonorTolR != 0 && !this->schemeReachesModifiedEuler())
        s << "             NOTE: IntScheme " << (int)mScheme << " does not route to"
             " ModifiedEuler(), so -honorTolR 1 is INERT on this deck." << endln;

    // Ladruno (ADR-92 P1): the IMPL-EX record. A curve produced on this material
    // cannot be read without these numbers -- see ADR 92 section 8's reading
    // hazard and section 10's disclosure text.
    if (!mImplexOpt.enabled) {
        s << "  IMPL-EX     = OFF (ADR 92; -implex not given, so this material is"
             " byte-identical to the pre-ADR-92 build)" << endln;
    } else {
        s << "  IMPL-EX     = ON (ADR 92 P1).  alpha = " << mImplexOpt.alpha
          << ",  dt source = "
          << (mImplexOpt.dtSource == LadrunoImplexOptions::DT_PSEUDO ? "pseudo (ops_Dt)"
             : (mImplexOpt.dtSource == LadrunoImplexOptions::DT_STRAIN ? "strain-increment norm"
                                                                       : "user"))
          << ",  f (this step) = " << mImplexFactor << endln;
        s << "              dt_n+1 = " << mImplexDt << ", dt_n = " << mImplexDtCommit
          << ", dt_0 = " << mImplexDt0
          << (mElastFlag == 0 ? "   [stage 0: INERT, the elastic integrator is running]" : "")
          << endln;
        s << "              -implexControl = " << (mImplexOpt.control ? "ON" : "OFF");
        if (mImplexOpt.control)
            s << " (tol " << mImplexOpt.errorTol << ", reductionLimit "
              << mImplexOpt.reductionLimit << "; refuses with "
              << LADRUNO_MATERIAL_REFUSED << ")";
        s << endln;
        // Ladruno ADR-92 P2: the two new choices and the guard's current state.
        s << "              -implexFloor = "
          << (mImplexOpt.floorMode == LadrunoImplexOptions::FLOOR_IMPLICIT
                ? "implicit (at the reduction floor this point delivers the COMPANION's"
                  " stress under the frozen Ce; SPD kept, no O(1) commit)"
             : (mImplexOpt.floorMode == LadrunoImplexOptions::FLOOR_ACCEPT
                ? "accept (PRE-P2: the extrapolation is committed at the floor whatever"
                  " its error)"
                : "refuse (the sentinel at the floor too -- an honest wall)")) << endln;
        s << "              -implexGuard = " << (mImplexOpt.guard ? "on" : "OFF")
          << ", armed for the next step: " << (mImplexGuardArmed ? "YES" : "no")
          << " [reversal " << (mImplexGuardReversal ? "1" : "0")
          << ", softening (Kp <= 0) " << (mImplexGuardSoftening ? "1" : "0")
          << "]" << endln;
        s << "              -implexTrialGuard = " << (mImplexOpt.trialGuard ? "on" : "OFF")
          << " (ADR-92 P2-6: f = 0 retry of a trial past -implexControl's tol,"
             " before refusing and before the reduction floor)" << endln;
        s << "              -implexFlipAbsorb = " << (mImplexOpt.flipAbsorb ? "on" : "OFF")
          << " (ADR-92 P2-7c: zero-pseudo-time-increment companion return"
             " committed AT the elastic->plastic stage flip; -flipAlphaIn "
          << (mFlipAlphaInMode == FLIP_ALPHA_IN_INIT ? "init (DEFAULT)" : "vanilla")   // Ladruno WP-112
          << ")" << endln;
        // Ladruno ADR-92 P2-9
        s << "              -implexFactor = "
          << (mImplexOpt.factorMode == LadrunoImplexOptions::FACTOR_CONTROL_ITER
                ? "controlIter (f* recomputed at EVERY trial of the step from that"
                  " iterate's d_eps -- the priced alternative, costs step linearity)"
                : mImplexOpt.factorMode == LadrunoImplexOptions::FACTOR_CONTROL
                ? "control (f* = clamp((A:B)/(B:B), 0, f_max) with"
                  " A = sigma_n + Ce:d_eps - sigma_impl and B = Ce:d_eps_p(n), chosen at"
                  " the FIRST trial of the step and frozen for it; the clock ratio is"
                  " the upper bound f_max, and -implexGuard still wins outright because"
                  " it makes f_max = 0)"
                : "fixed (DEFAULT: f = alpha*dt_{n+1}/dt_n, byte-identical to the"
                  " pre-P2-9 build)")
          << endln;
        s << "              implexError (last commit) = " << mImplexError
          << "   [deviatoric " << mImplexErrorDev
          << ", volumetric " << mImplexErrorVol << "]" << endln;
        s << "              p_min clamp on sigma~: "
          << (mImplexClampFired ? "FIRED on the last pass" : "not on the last pass")
          << ", " << mImplexClampCount << " time(s) at this point" << endln;
        s << "              READING HAZARD: every equilibrium here is an equilibrium of"
             " the EXTRAPOLATED" << endln;
        s << "              stress, not of the converged one. A limit point read off this"
             " leg must be" << endln;
        s << "              confirmed on the implicit material, and implexError printed"
             " beside it." << endln;
        s << "              The step size is the regularization parameter and it has no"
             " length in it:" << endln;
        s << "              every band and post-peak branch read off an -implex leg is"
             " regularized by dt." << endln;
    }

    // ADR 86 section 7.2 / 7.2.1.  D5b is DONE (vanilla, PR-2); D5a is open.
    // The PR-1 text this replaces asserted the sigmoid "ships UNCHANGED" and "is
    // still kPa-DIMENSIONAL in this PR", then contradicted itself two lines later
    // by reporting the PR-2 repair.  Both halves cannot be true after PR-2 merged.
    s << "  ADR 86 D5b (DONE, vanilla, PR-2): the D_factor dilatancy sigmoid is" << endln;
    s << "             non-dimensionalised at all four sites. For p < 0.05*P_atm the model" << endln;
    s << "             applies D_factor = 1/(1 + exp(7.6349 - 7.2713*101.0/P_atm * p))." << endln;
    s << "             The shipped form multiplied a RAW stress by the bare literal 7.2713," << endln;
    s << "             which therefore carried units of 1/stress: at a true confinement of" << endln;
    s << "             1 kPa the factor was 0.410 in kPa, 1.000 in Pa (never fires) and" << endln;
    s << "             0.0005 in MPa (total suppression). The repair is an EXACT no-op" << endln;
    s << "             wherever P_atm = 101 (kPa); it changes only Pa/MPa decks, and a deck" << endln;
    s << "             declaring P_atm = 101.3 shifts ~1.3% in D_factor at 1 kPa." << endln;
    s << "  ADR 86 D5a (OPEN): whether the sigmoid should exist AT ALL once p_residual = 0" << endln;
    s << "             is a separate modelling question and is NOT settled by the units" << endln;
    s << "             repair. This class does not change its shape. Half-suppression sits" << endln;
    s << "             at p = 7.6349/7.2713 = 1.050 kPa, within 4% of vanilla's p_residual" << endln;
    s << "             of 1.01 kPa -- see ADR 86 section 7.2.1 and the PR-3 tripwire memo." << endln;
}
// ===========================================================================
//  Ladruno WP-127 (TIMs F20a / F21): the ModifiedEuler census response and
//  the material-point state replay.
// ===========================================================================

// Called on a PRIVATE working copy (LadrunoSANISAND3D / PlaneStrain) that the
// command below made with getCopy(type) and deletes afterwards. See the
// header declaration for the full contract.
int
LadrunoSANISAND::ladrunoReplayRun(const LadrunoReplayRequest &q,
                                  std::vector<double> &out)   // Ladruno WP-127
{
    if (mImplexOpt.enabled) {
        opserr << "WARNING ladrunoSANISANDReplay: material " << this->getTag()
               << " was defined with -implex; the replay drives the IMPLICIT update"
                  " (ModifiedEuler and friends) only. Define the replay material"
                  " without -implex." << endln;
        return -1;
    }

    const double sgn = q.compressionPositive ? 1.0 : -1.0;
    Vector sig(6), a(6), ain(6), z(6), de(6);
    for (int i = 0; i < 6; i++) {
        sig(i) = sgn * q.sigma[i];     // internal mSigma is COMPRESSION-positive
        a(i)   = q.alpha[i];           // ratios: no sign flip in either convention
        ain(i) = q.alphaIn[i];
        z(i)   = q.fabric[i];
        de(i)  = sgn * q.dStrain[i];   // internal mEpsilon is compression-positive
    }

    // Deviatoric projection of the three traceless tensors. The model keeps
    // tr(alpha) = tr(alpha_in) = tr(z) = 0 by construction, so a nonzero trace
    // in a dumped state is either print round-off or a real defect; both are
    // reported (the pre-projection traces go into the output block), and the
    // loud line fires only above round-off.
    double tr0[3];
    Vector *tens[3] = {&a, &ain, &z};
    const char *names[3] = {"alpha", "alpha_in", "fabric z"};
    for (int k = 0; k < 3; k++) {
        Vector &v = *tens[k];
        const double t = v(0) + v(1) + v(2);
        tr0[k] = t;
        const double scale = (this->GetNorm_Contr(v) > m_m) ? this->GetNorm_Contr(v) : m_m;
        if (fabs(t) > 1.0e-6 * scale)
            opserr << "WARNING ladrunoSANISANDReplay: tr(" << names[k] << ") = " << t
                   << " (norm " << this->GetNorm_Contr(v) << "); projected to its"
                      " deviatoric part before loading." << endln;
        v(0) -= t / 3.0; v(1) -= t / 3.0; v(2) -= t / 3.0;
    }

    // Committed strain carrying ONLY the void ratio: e = e_init - (1+e_init) tr(eps),
    // split in-plane so that the plane-strain wrapper (which pins eps_zz = 0)
    // sees exactly the same committed strain as the 3D one.
    const double vol = (m_e_init - q.e) / (1.0 + m_e_init);
    Vector epsN(6);
    epsN(0) = 0.5 * vol;
    epsN(1) = 0.5 * vol;

    // The stage flag is a STATIC shared by every ManzariDafalias instance, and
    // the P2-5c hold rule reads the global ops_Dt: both are set for this call
    // and restored before returning, so nothing outlives the command.
    const char unsigned savedStage = mElastFlag;
    const double savedDt = ops_Dt;
    mElastFlag = 1;
    ops_Dt = q.dt;

    mSigma_n = sig;       mSigma = sig;
    mAlpha_n = a;         mAlpha = a;
    mAlpha_in_n = ain;    mAlpha_in = ain;
    mFabric_n = z;        mFabric = z;
    mEpsilon_n = epsN;    mEpsilon = epsN;
    mEpsilonE_n = epsN;   mEpsilonE = epsN;   // bookkeeping only: no stress update reads it
    mDGamma_n = 0.0;      mDGamma = 0.0;
    // The BASE commit, not this class's override (no IMPL-EX / priming side
    // effects): it re-derives mVoidRatio from the committed strain and mK, mG
    // exactly as a converged analysis step leaves them for the next one.
    ManzariDafalias::commitState();
    mCe = this->GetStiffness(mK, mG);
    mCep = mCe;
    mCep_Consistent = mCe;
    mFlipSeen = true;                       // the flip happened long ago: do not re-run it
    mPrimed = q.primed;
    mDEpsNormCommit = q.prevIncrNorm;
    mImplexCommitRefusedLatch = false;
    this->ladrunoResetMEStats();
    this->ladrunoResetSasStats();                              // Ladruno WP-129
    this->ladrunoResetSasSep();                                // Ladruno WP-152: a replay starts NORMAL

    const double fBefore = this->GetF(mSigma_n, mAlpha_n);
    // Ladruno WP-129: the loaded state's alpha/alpha^b and continuum tangent,
    // for the appended SAS-ME tail block (see the command's docs below).
    const double ratioBefore = this->ladrunoSasAlphaRatio(mAlpha_n, mSigma_n, mVoidRatio);
    const Matrix tangentEPBefore = this->ladrunoTangentEP();

    LadrunoMESubstepTrace trace;
    trace.capRecords = q.traceCap;
    mLadrunoTrace.p = (q.traceCap > 0) ? &trace : 0;

    Vector epsTot(6);
    epsTot = epsN;
    epsTot += de;
    int rc;
    if (q.planeStrain) {
        Vector e3(3);
        e3(0) = -epsTot(0);
        e3(1) = -epsTot(1);
        e3(2) = -epsTot(3);
        rc = this->setTrialStrain(e3);
    } else {
        Vector e6(6);
        e6 = epsTot;
        e6 *= -1.0;
        rc = this->setTrialStrain(e6);
    }

    mLadrunoTrace.p = 0;
    mElastFlag = savedStage;
    ops_Dt = savedDt;

    const int nRec = (int)(trace.rec.size() / LADRUNO_ME_TRACE_WIDTH);
    out.clear();
    out.reserve(6 + LMS_COUNT + 34 + trace.rec.size());
    out.push_back(1.0);                        // format version
    out.push_back((double)rc);
    out.push_back((double)LMS_COUNT);
    out.push_back((double)nRec);
    out.push_back((double)LADRUNO_ME_TRACE_WIDTH);
    out.push_back(trace.dropped);
    for (int i = 0; i < LMS_COUNT; i++)
        out.push_back(mLadrunoMEStats[i]);
    for (int i = 0; i < 6; i++) out.push_back(sgn * mSigma(i));
    for (int i = 0; i < 6; i++) out.push_back(mAlpha(i));
    for (int i = 0; i < 6; i++) out.push_back(mAlpha_in(i));
    for (int i = 0; i < 6; i++) out.push_back(mFabric(i));
    out.push_back(mVoidRatio);
    const double pOut = this->GetTrace(mSigma) / 3.0;
    out.push_back(pOut);
    out.push_back(sqrt(1.5) * this->GetNorm_Contr(this->GetDevPart(mSigma)));
    out.push_back(fBefore);
    out.push_back(this->GetF(mSigma, mAlpha));
    out.push_back((double)mLadrunoLastPath);
    out.push_back(mLadrunoLastElasticRatio);
    out.push_back(tr0[0]);
    out.push_back(tr0[1]);
    out.push_back(tr0[2]);
    out.insert(out.end(), trace.rec.begin(), trace.rec.end());
    // Ladruno WP-129: an appended TAIL (format version stays 1; a v1 reader
    // that stops after the trace records is unaffected):
    //   129 (tail tag), LSAS_COUNT, the `sasStats` census of this update,
    //   alpha/alpha^b before, alpha/alpha^b after (Lode angle of alpha itself),
    //   the continuum tangentEP at the LOADED state (36, row-major).
    out.push_back((double)LADRUNO_INT_SAS_ME);
    out.push_back((double)LSAS_COUNT);
    for (int i = 0; i < LSAS_COUNT; i++)
        out.push_back(mLadrunoSas.stats[i]);
    out.push_back(ratioBefore);
    out.push_back(this->ladrunoSasAlphaRatio(mAlpha, mSigma, mVoidRatio));
    for (int i = 0; i < 6; i++)
        for (int j = 0; j < 6; j++)
            out.push_back(tangentEPBefore(i, j));
    // Ladruno WP-279: a second appended tail (a reader that stops after the WP-129
    // tail is unaffected): 279 (tag), 3, then this private copy's dual census for the
    // update -- eager passes (dualTangentStats slot 11), replays (slot 12), and 1 if the
    // update's dual tangent is owed (slot 16). The copy dies with the command, so this
    // is the only place its census can be read.
    out.push_back(279.0);
    out.push_back(3.0);
    out.push_back(mLadrunoDualStats[7]);
    out.push_back(mLadrunoDualStats[8]);
    out.push_back((mLadrunoDualPending != 0) ? 1.0 : 0.0);
    return 0;
}

// ---------------------------------------------------------------------------
//  Ladruno WP-127 (TIMs F21): the `ladrunoSANISANDReplay` command.
//
//    ladrunoSANISANDReplay $matTag -convention compressionPositive|tensionPositive
//        -sigma s1..s6 -alpha a1..a6 -alphaIn ai1..ai6 -fabric z1..z6
//        -voidRatio $e -dStrain d1..d6
//        <-type 3D|PlaneStrain> <-trace $maxRecords> <-dt $dt>
//        <-primed 0|1> <-prevIncrNorm $norm>
//
//  Operates on a PRIVATE getCopy($type) of the nDMaterial prototype $matTag,
//  so no element, domain or analysis is involved and nothing the call does
//  survives it. Returns ONE flat list (format version 1):
//
//    [0] 1 (format)  [1] setTrialStrain return  [2] nStats (17)
//    [3] nRecords    [4] record width (5)        [5] records dropped (cap)
//    [6 .. 6+nStats)       the `substepStats` census of this one update
//    next 34               sigma(6, request convention), alpha(6), alpha_in(6),
//                          z(6), e, p (compression-positive), q, f before,
//                          f after, path code, elastic ratio, tr(alpha),
//                          tr(alpha_in), tr(z) as GIVEN (before projection)
//    then nRecords x 5     T, dT, err, outcome code, at-dT_min (0/1)
//    then two tails        WP-129 (tag 129: sasStats, alpha ratios, tangentEP) and
//                          WP-279 (tag 279, 3: eager passes, replays, dual owed)
//
//  Ladruno_scripts/sanisand_replay.py is the Python reader; the guide
//  (LadrunoSANISAND_implex_guide.md section 6.3) documents every code.
// ---------------------------------------------------------------------------
int
OPS_LadrunoSANISANDReplay(void)   // Ladruno WP-127
{
    if (OPS_GetNumRemainingInputArgs() < 1) {
        opserr << "WARNING want: ladrunoSANISANDReplay matTag -convention"
                  " compressionPositive|tensionPositive -sigma 6 -alpha 6 -alphaIn 6"
                  " -fabric 6 -voidRatio e -dStrain 6 <-type 3D|PlaneStrain>"
                  " <-trace maxRecords> <-dt dt> <-primed 0|1> <-prevIncrNorm norm>" << endln;
        return -1;
    }
    int tag = 0, numData = 1;
    if (OPS_GetIntInput(&numData, &tag) != 0) {
        opserr << "WARNING ladrunoSANISANDReplay: invalid material tag" << endln;
        return -1;
    }

    LadrunoReplayRequest q;
    bool haveConv = false, haveSig = false, haveA = false, haveAin = false,
         haveZ = false, haveE = false, haveDe = false;
    while (OPS_GetNumRemainingInputArgs() > 0) {
        // Copied: the interpreter's string buffer may be reused by the next
        // OPS_Get* call, and `flag` is read again after reading its value.
        const std::string flagStr = OPS_GetString();
        const char *flag = flagStr.c_str();
        double *dst = 0;
        bool *seen = 0;
        if (strcmp(flag, "-convention") == 0) {
            if (OPS_GetNumRemainingInputArgs() < 1) { opserr << "WARNING ladrunoSANISANDReplay: -convention needs a value" << endln; return -1; }
            const char *c = OPS_GetString();
            if (strcmp(c, "compressionPositive") == 0 || strcmp(c, "internal") == 0)
                q.compressionPositive = true;
            else if (strcmp(c, "tensionPositive") == 0 || strcmp(c, "opensees") == 0)
                q.compressionPositive = false;
            else {
                opserr << "WARNING ladrunoSANISANDReplay: -convention " << c
                       << " unknown (compressionPositive|tensionPositive)" << endln;
                return -1;
            }
            haveConv = true;
            continue;
        } else if (strcmp(flag, "-type") == 0) {
            if (OPS_GetNumRemainingInputArgs() < 1) { opserr << "WARNING ladrunoSANISANDReplay: -type needs a value" << endln; return -1; }
            const char *t = OPS_GetString();
            if (strcmp(t, "3D") == 0 || strcmp(t, "ThreeDimensional") == 0)
                q.planeStrain = false;
            else if (strcmp(t, "PlaneStrain") == 0 || strcmp(t, "PlaneStrain2D") == 0)
                q.planeStrain = true;
            else {
                opserr << "WARNING ladrunoSANISANDReplay: -type " << t << " unknown (3D|PlaneStrain)" << endln;
                return -1;
            }
            continue;
        } else if (strcmp(flag, "-trace") == 0 || strcmp(flag, "-primed") == 0) {
            int iv = 0;
            if (OPS_GetNumRemainingInputArgs() < 1 || OPS_GetIntInput(&numData, &iv) != 0) {
                opserr << "WARNING ladrunoSANISANDReplay: " << flag << " needs an integer" << endln;
                return -1;
            }
            if (flag[1] == 't') {
                if (iv < 0) { opserr << "WARNING ladrunoSANISANDReplay: -trace must be >= 0" << endln; return -1; }
                q.traceCap = iv;
            } else {
                q.primed = (iv != 0);
            }
            continue;
        } else if (strcmp(flag, "-dt") == 0 || strcmp(flag, "-prevIncrNorm") == 0 ||
                   strcmp(flag, "-voidRatio") == 0) {
            double v = 0.0;
            if (OPS_GetNumRemainingInputArgs() < 1 || OPS_GetDoubleInput(&numData, &v) != 0) {
                opserr << "WARNING ladrunoSANISANDReplay: " << flag << " needs a number" << endln;
                return -1;
            }
            if (strcmp(flag, "-dt") == 0) q.dt = v;
            else if (strcmp(flag, "-prevIncrNorm") == 0) q.prevIncrNorm = v;
            else { q.e = v; haveE = true; }
            continue;
        } else if (strcmp(flag, "-sigma") == 0)   { dst = q.sigma;   seen = &haveSig; }
        else if (strcmp(flag, "-alpha") == 0)     { dst = q.alpha;   seen = &haveA; }
        else if (strcmp(flag, "-alphaIn") == 0)   { dst = q.alphaIn; seen = &haveAin; }
        else if (strcmp(flag, "-fabric") == 0)    { dst = q.fabric;  seen = &haveZ; }
        else if (strcmp(flag, "-dStrain") == 0)   { dst = q.dStrain; seen = &haveDe; }
        else {
            opserr << "WARNING ladrunoSANISANDReplay: unknown option " << flag << endln;
            return -1;
        }
        int six = 6;
        if (OPS_GetNumRemainingInputArgs() < 6 || OPS_GetDoubleInput(&six, dst) != 0) {
            opserr << "WARNING ladrunoSANISANDReplay: " << flag << " needs 6 numbers" << endln;
            return -1;
        }
        *seen = true;
    }
    if (!haveConv) {
        opserr << "WARNING ladrunoSANISANDReplay: -convention is REQUIRED (no default,"
                  " on purpose: internal mSigma is compression-positive, the element"
                  " stress is tension-positive, and a dump can be either)" << endln;
        return -1;
    }
    if (!(haveSig && haveA && haveAin && haveZ && haveE && haveDe)) {
        opserr << "WARNING ladrunoSANISANDReplay: need all of -sigma -alpha -alphaIn"
                  " -fabric -voidRatio -dStrain" << endln;
        return -1;
    }
    if (q.planeStrain && (q.dStrain[2] != 0.0 || q.dStrain[4] != 0.0 || q.dStrain[5] != 0.0)) {
        opserr << "WARNING ladrunoSANISANDReplay: -type PlaneStrain needs dStrain zz, yz,"
                  " zx == 0 (the wrapper pins them)" << endln;
        return -1;
    }

    NDMaterial *proto = OPS_getNDMaterial(tag);
    if (proto == 0 || dynamic_cast<LadrunoSANISAND *>(proto) == 0) {
        opserr << "WARNING ladrunoSANISANDReplay: nDMaterial " << tag
               << " does not exist or is not a LadrunoSANISAND" << endln;
        return -1;
    }
    NDMaterial *copy = proto->getCopy(q.planeStrain ? "PlaneStrain" : "ThreeDimensional");
    LadrunoSANISAND *work = dynamic_cast<LadrunoSANISAND *>(copy);
    if (work == 0) {
        opserr << "WARNING ladrunoSANISANDReplay: getCopy failed" << endln;
        delete copy;
        return -1;
    }
    std::vector<double> out;
    const int res = work->ladrunoReplayRun(q, out);
    delete copy;
    if (res != 0)
        return -1;
    int n = (int)out.size();
    if (OPS_SetDoubleOutput(&n, out.data(), false) < 0) {
        opserr << "WARNING ladrunoSANISANDReplay: failed to set the output list" << endln;
        return -1;
    }
    return 0;
}
