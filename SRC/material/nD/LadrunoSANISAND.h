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

// Ladruno: LadrunoSANISAND -- Manzari-Dafalias (2004) with the two low-stress
// constants made settable, carried on the wire, and echoed at construction.
//
// `ManzariDafalias::initialize()` assigns, unconditionally and with no way to
// override:
//
//     m_Pmin      = 1.0e-4 * m_P_atm;   //  0.0101 kPa at P_atm = 101
//     m_Presidual = 1.0e-2 * m_P_atm;   //  1.01   kPa at P_atm = 101
//
// `m_Presidual` is threaded through ~30 mean-stress evaluations as
// `p = one3*GetTrace(stress) + m_Presidual`, including the one that feeds
// `GetPSI()`, so it displaces the state parameter psi and with it M^b, M^d and
// the dilatancy. It acts as an apparent cohesion c = p_r*tan(phi) ~ 0.95 kPa:
// negligible at 100 kPa, +20 % on the model's own bounding-surface identity at
// 1 kPa. It is also NOT on the vanilla wire (`Vector(97)` carries `m_Pmin` at
// data(96) and nothing for `m_Presidual`), so an OpenSeesMP worker or a
// database-restored material runs at p_r = 0 while the serial process beside it
// runs at 1.01 kPa.
//
// This class changes exactly two constants and nothing else. Defaults follow
// NTUASand02 (Gorini): p_residual = 0 (a cohesionless sand has no cohesion) and
// p_min = 1.0e-3 * P_atm.
//
// Ladruno (ADR-93 II.1) adds a THIRD low-stress constant, `-pRe`, and it is the
// mirror image of p_residual rather than another of it: p_residual floors
// STRENGTH (it reaches ~30 plastic-side mean-stress sites and never the moduli),
// `-pRe` floors STIFFNESS (it reaches the three GetElasticModuli overloads and
// nothing else). The default is 0.0 = OFF, so every pre-ADR-93 deck is
// byte-identical; a non-zero value declares a small non-vanishing small-strain
// stiffness at zero confinement -- what ADR 93 needs at the free-surface ring,
// where `G, K -> 0` today and the integrator spends thousands of substeps
// proving to relative tolerance a stress that carries nothing.
//
// TWO THINGS `-pRe` IS NOT, both measured rather than argued (blue team on #842):
//   (1) it is NOT active in the ELASTIC stage. `mElastFlag == 0` selects a branch
//       of all three GetElasticModuli overloads in which the `sqrt(pn/P_atm)`
//       factor is dropped, so the gravity/K0 stage runs a pressure-INDEPENDENT
//       G and there is no confinement dependence for a confinement floor to
//       floor. `-Pmin` is inert there for the same reason. A stage-0 leg is
//       bit-identical at `pRe = 0` and `pRe = 1e6` alike, and that is pinned.
//   (2) its EFFECT is not confined to elasticity even though the VARIABLE is:
//       the floored G, K are handed to Stress_Correction, IntersectionFactor,
//       GetElastoPlasticTangent and the plastic multiplier, so the path moves
//       (~+6-8 % on a strip footing's load-settlement curve) while the bounding
//       state eta = M^b -- a strength identity the moduli do not enter -- does
//       not. Capacity-neutral, NOT path-neutral. See mPreElasticInput below.
//
// DESIGN NOTE (do not "clean up"):
//   `m_Presidual` and `m_Pmin` are PROTECTED DATA read at run time by every base
//   integrator, so this subclass never has to override an integrator -- it only
//   has to win the LAST WRITE. Every method it must control for that is already
//   virtual through NDMaterial/MovableObject: revertToStart, sendSelf, recvSelf,
//   both getCopy forms, Print.
//
//   `initialize()` is NOT virtual and MUST NOT BECOME VIRTUAL. The declaration
//   below is deliberately a *shadow*: the base constructor's `initialize()` call
//   still binds to the base version (correct -- the base must run its own init),
//   and the derived constructor re-applies the two constants afterwards.
//   `ManzariDafaliasRO` (UWmaterials/ManzariDafaliasRO.h:93-97) shadows
//   `initialize()` and two `GetElasticModuli` overloads with identical
//   signatures; adding `virtual` to any of those in the base would silently turn
//   those shadows into overrides and make every existing RO deck run
//   Ramberg-Osgood elasticity from inside the base integrators.
//
// Vanilla `ManzariDafalias` is edited ONLY where the seams live -- as of ADR-93
// II.1 that is the member `m_PreElastic`, its 0.0 initialisation in
// `initialize()`, and the `+ m_PreElastic` in the three `GetElasticModuli`
// overloads (LEDGER_vanilla_files.md). Every one of those is inert at the
// default, so vanilla `ManzariDafalias` decks stay bit-identical.
// See Ladruno_implementation/86_ladruno_sanisand_adr.md and
// 93_ladruno_sanisand_zero_confinement_adr.md.
// classTags 33019 (base) / 33020 (3D) / 33021 (PlaneStrain).
// Written: N. Mora-Bowen (Ladruno), 2026.

#ifndef LadrunoSANISAND_h
#define LadrunoSANISAND_h

// Quote-include so it resolves against THIS file's own directory first --
// SRC/material/nD/, where fork-authored ND materials live flat (the LadrunoJ2
// convention, ADR 86 sec.4.2) -- which is why the path carries the
// `UWmaterials/` segment: the base lives one level down, in
// SRC/material/nD/UWmaterials/. Same spelling FEM_ObjectBrokerAllClasses.cpp uses.
// (An earlier version of this comment said THIS file lives in UWmaterials/. It
// does not; the include resolved correctly anyway, so nothing depended on the
// error, but on this class the comments have been wrong more often than the code.)
#include "UWmaterials/ManzariDafalias.h"
#include "LadrunoSANISANDKernelTypes.h"   // Ladruno WP-279: DualRecord (plain data, no templates)

// ===========================================================================
//  Ladruno (ADR-92 P1): the IMPL-EX option block.
//
//  Carried as ONE aggregate rather than seven more trailing constructor
//  arguments. The four constructors already take up to 28; adding seven more
//  would have to be repeated in both full constructors, both wrapper
//  constructors and getCopy(const char*) -- exactly the duplication
//  sanitiseLadrunoInputs() exists to undo. The parser (and getCopy(const char*))
//  construct first and then call setLadrunoImplexOptions(); the wrappers'
//  getCopy(void) is a memberwise `*clone = *this` and carries this struct for
//  free.
//
//  DEFAULTS ARE "OFF" AND THAT IS LOAD-BEARING: with `enabled == false` every
//  code path added by ADR 92 is skipped by a single branch in
//  ladrunoTrialUpdate() / commitState() / revertToLastCommit(), so a deck that
//  does not say -implex is byte-identical to the pre-ADR-92 build.
// ===========================================================================
struct LadrunoImplexOptions            // Ladruno (ADR-92 P1)
{
    // dt source (ADR-92 D2). `pseudo` = ops_Dt, the ASDConcrete3D behaviour and
    // the default; `strain` = the norm of the strain increment; `user` = a value
    // the deck supplies with `-implexDt user $dt` (or at run time through
    // setParameter "implexDt").
    enum DtSource { DT_PSEUDO = 0, DT_STRAIN = 1, DT_USER = 2 };

    // Ladruno ADR-92 P2-1: what -implexControl does at the reduction floor, where
    // there is nothing left to cut. `implicit` (the DEFAULT) delivers the
    // COMPANION's stress for that step at that Gauss point, under the frozen Ce
    // -- the operator stays SPD, the committed state cannot carry an O(1) error,
    // and the self-sustaining gap-closing loop ADR 93's 2026-09-07 census
    // measured has nothing left to feed on. `accept` is the pre-P2 behaviour
    // (commit the extrapolation whatever its error). `refuse` returns the
    // sentinel at the floor too -- an honest wall instead of a creeping curve.
    enum FloorMode { FLOOR_IMPLICIT = 0, FLOOR_ACCEPT = 1, FLOOR_REFUSE = 2 };

    // Ladruno ADR-92 P2-9: how the extrapolation factor f is CHOSEN.
    // `fixed` (the DEFAULT, and byte-identical to every build before P2-9)
    // takes f = alpha*dt_{n+1}/dt_n, the clock ratio, and lets the P2-2 guard
    // knock it to zero on a bad committed predecessor. `control` keeps that
    // value as an UPPER BOUND f_max and picks, at the first trial of the step,
    // the f that minimises the distance to the -implexControl companion:
    //
    //     sigma~(f) - sigma_impl = A - f*B
    //     A = sigma_n + Ce:d_eps - sigma_impl,   B = Ce:d_eps_p(n)
    //     f* = clamp( (A:B)/(B:B), 0, f_max )
    //
    // (the inner product is DoubleDot2_2_Contr, the one GetNorm_Contr and
    // therefore implexError itself are built on). f* -> 0 exactly where the
    // committed plastic increment points the wrong way -- the P2-2 case,
    // reached WITHOUT a model-specific trigger and one step earlier, at the
    // trial rather than from the predecessor -- and f* -> f_max where the
    // history is right. B:B == 0 (an unprimed or purely elastic history) means
    // there is nothing to choose and f = f_max stands. REQUIRES
    // -implexControl: without a companion there is no sigma_impl at the trial,
    // and the request is refused rather than silently ignored.
    // FACTOR_CONTROL_ITER is the plan's priced alternative: f* recomputed at
    // EVERY trial of the step from that iterate's d_eps (the first iterate is
    // the elastic predictor, whose companion plastic increment is biased small
    // -- measured on the R3 arm, see _adr92_p2_9_r3_results.md). Costs step
    // linearity: the delivered operator is still Ce but the stress is no
    // longer affine in d_eps within the step.
    enum FactorMode { FACTOR_FIXED = 0, FACTOR_CONTROL = 1, FACTOR_CONTROL_ITER = 2 };   // Ladruno ADR-92 P2-9

    bool   enabled;          // -implex
    bool   control;          // -implexControl
    double errorTol;         // -implexControl $tol
    double reductionLimit;   // -implexControl ... $reductionLimit
    double alpha;            // -implexAlpha
    int    dtSource;         // -implexDt {pseudo|strain|user}
    double dtUser;           // -implexDt user $dt
    int    floorMode;        // -implexFloor {implicit|accept|refuse}  Ladruno ADR-92 P2-1
    bool   guard;            // -implexGuard {on|off}                  Ladruno ADR-92 P2-2

    // Ladruno ADR-92 P2-6: the TRIAL-time graded fallback. Esmeralda 146569
    // (dense q10) measured the leg crawling to its subdivision budget because
    // W7 refuses a trial extrapolated with the full f the instant its error
    // crosses tol, even when the committed predecessor gave no advance warning
    // (the P2-2 guard only catches a predecessor that ALREADY showed Kp <= 0 or
    // a reversal). ON (the DEFAULT) tries f = 0 for THIS trial, before
    // refusing, whenever the primary extrapolation's error is past tol and the
    // reduction floor has not been reached; OFF reproduces the pre-P2-6
    // behaviour (refuse immediately, exactly as P2-1..P2-5 shipped it).
    bool   trialGuard;       // -implexTrialGuard {on|off}             Ladruno ADR-92 P2-6

    // Ladruno ADR-92 P2-7c: whether the elastic->plastic stage flip's
    // zero-pseudo-time-increment companion return (the drift "absorption")
    // actually runs. DEFAULT OFF -- Esmeralda measured that with the
    // reversal-noise guard confined to PRIMED states (mPrimed, the real
    // fix), the implicit twin's step-1 stiffness already matches the pre-P2
    // engine to the digit with NO absorption, so committing the extra
    // zero-increment state at the flip is not needed for correctness and
    // was found to break the ADR-92 gate-5 -implex-ON-vs-OFF byte-identity
    // on a zero-free-DOF deck (the flip normally commits nothing new; the
    // absorption does, under ON only). ON is opt-in via
    // `-implexFlipAbsorb on`, for a deck that wants the drift correction
    // anyway. Applies only under -implex (mImplexOpt.enabled); a value of
    // true with -implex off is refused, on the same rule as guard/trialGuard.
    bool   flipAbsorb;       // -implexFlipAbsorb {on|off}             Ladruno ADR-92 P2-7c

    // Ladruno ADR-92 P2-9: see the FactorMode note above. DEFAULT FACTOR_FIXED
    // -- under `fixed` no P2-9 arithmetic is reachable at all, so the operator
    // is byte-identical to the pre-P2-9 build. `control` is an -implex option
    // AND an -implexControl option: it is refused without either.
    int    factorMode;       // -implexFactor {fixed|control|controlIter}  Ladruno ADR-92 P2-9

    // errorTol default: measured 2026-09-06 (_adr92_p1_bvp_gate_rerun.md sweep)
    // -- 0.05 fails on reach, 0.1 is the tightest tolerance that beats the
    // implicit control's depth under 5% mean deviation. (WP-92d)
    LadrunoImplexOptions()
      : enabled(false), control(false), errorTol(0.1), reductionLimit(0.01),
        alpha(1.0), dtSource(DT_PSEUDO), dtUser(0.0),
        floorMode(FLOOR_IMPLICIT), guard(true),
        trialGuard(true),                                             // Ladruno ADR-92 P2 / P2-6
        flipAbsorb(false),     // Ladruno ADR-92 P2-7c: OFF by default
        factorMode(FACTOR_FIXED) {}   // Ladruno ADR-92 P2-9: fixed until the gate passes
};

// ===========================================================================
//  Ladruno WP-127 (TIMs F21): one material-point state replay request, as the
//  `ladrunoSANISANDReplay` command parses it. See ladrunoReplayRun().
// ===========================================================================
struct LadrunoReplayRequest            // Ladruno WP-127
{
    bool   compressionPositive;  // true: sigma/dStrain are the INTERNAL (mSigma) convention
    bool   planeStrain;          // run on a LadrunoSANISANDPlaneStrain copy (else 3D)
    double sigma[6];             // Voigt xx yy zz xy yz zx
    double alpha[6];             // back-stress ratio (no sign flip in either convention)
    double alphaIn[6];           // alpha at the last load reversal
    double fabric[6];            // fabric z
    double e;                    // void ratio
    double dStrain[6];           // strain increment, ENGINEERING shear
    int    traceCap;             // max trace records kept (0 = no trace)
    double dt;                   // ops_Dt for the call (the P2-5c hold rule reads it)
    bool   primed;               // the P2-7 reversal-noise guard armed (a plastic commit happened)
    double prevIncrNorm;         // ||last committed d_eps|| for -reversalRel
    LadrunoReplayRequest()
      : compressionPositive(true), planeStrain(false), e(0.0), traceCap(10000),
        dt(1.0), primed(true), prevIncrNorm(0.0)
    {
        for (int i = 0; i < 6; i++)
            sigma[i] = alpha[i] = alphaIn[i] = fabric[i] = dStrain[i] = 0.0;
    }
};

// Ladruno WP-272: the IntScheme-1 kernel's host adapter
// (LadrunoSANISANDKernelGlue.h, included by LadrunoSANISAND.cpp only).
namespace ladruno_sanisand_kernel { template <class H> struct Glue; }

class LadrunoSANISAND : public ManzariDafalias
{
  public:
    // Ladruno WP-272: the kernel glue reads and writes the integrator members
    // (the vanilla names), exactly as ManzariDafalias::integrate() did.
    template <class H> friend struct ladruno_sanisand_kernel::Glue;

    // full constructor, explicit classTag -- used by the parser and by the
    // LadrunoSANISAND3D / LadrunoSANISANDPlaneStrain wrappers.
    // Defaults of the five optional integration args match the base's
    // equivalent (int tag, int classTag, ...) form: 1, 0, 1, 1e-7, 1e-7.
    LadrunoSANISAND(int tag, int classTag, double G0, double nu, double e_init, double Mc, double c, double lambda_c,
                    double e0, double ksi, double P_atm, double m, double h0, double ch, double nb, double A0,
                    double nd, double z_max, double cz, double mDen,
                    int integrationScheme = 1, int tangentType = 0, int JacoType = 1,
                    double TolF = 1.0e-7, double TolR = 1.0e-7,
                    double Presidual = 0.0, double Pmin = -1.0, int honorTolR = 0,
                    int maxSubsteps = 0,
                    double reversalTol = 1.0e-10,    // Ladruno ADR-92 P2-5
                    double reversalRel = 0.05,       // Ladruno ADR-92 P2-5b
                    int flipAlphaInMode = 0,         // Ladruno WP-112 (F14): 0 = init (DEFAULT),
                                                      //   1 = vanilla (opt-in; the P2-7c default;
                                                      //   see the FlipAlphaInMode note below)
                    double PreElastic = 0.0);        // Ladruno (ADR-93 II.1): -pRe, the
                                                      //   elastic-only confinement floor.
                                                      //   0.0 = OFF = byte-identical.

    // full constructor, classTag defaults to ND_TAG_LadrunoSANISAND.
    // Defaults of the five optional integration args match the base's
    // equivalent (int tag, ...) form: 2, 2, 1, 1e-7, 1e-7.
    LadrunoSANISAND(int tag, double G0, double nu, double e_init, double Mc, double c, double lambda_c,
                    double e0, double ksi, double P_atm, double m, double h0, double ch, double nb, double A0,
                    double nd, double z_max, double cz, double mDen,
                    int integrationScheme = 2, int tangentType = 2, int JacoType = 1,
                    double TolF = 1.0e-7, double TolR = 1.0e-7,
                    double Presidual = 0.0, double Pmin = -1.0, int honorTolR = 0,
                    int maxSubsteps = 0,
                    double reversalTol = 1.0e-10,    // Ladruno ADR-92 P2-5
                    double reversalRel = 0.05,       // Ladruno ADR-92 P2-5b
                    int flipAlphaInMode = 0,         // Ladruno WP-112 (F14): 0 = init (DEFAULT),
                                                      //   1 = vanilla (opt-in; the P2-7c default;
                                                      //   see the FlipAlphaInMode note below)
                    double PreElastic = 0.0);        // Ladruno (ADR-93 II.1): -pRe, the
                                                      //   elastic-only confinement floor.
                                                      //   0.0 = OFF = byte-identical.

    // specific-type null constructor (used by the wrappers' null constructors)
    LadrunoSANISAND(int classTag);

    // null constructor (FEM_ObjectBroker)
    LadrunoSANISAND();

    // destructor
    ~LadrunoSANISAND();

    // --- the six overrides. See ADR 86 section 4.4; none is optional. -------

    // Replicates the base ops_InitialStateAnalysis guard but re-initialises
    // through THIS class's initialize(), so p_residual is not restored to
    // 1.0e-2*P_atm mid-analysis.
    int revertToStart(void);

    // The base getCopy(const char*) hardcodes `new ManzariDafalias3D(...)` /
    // `new ManzariDafaliasPlaneStrain(...)`, which would strip these settings at
    // every Gauss point.
    NDMaterial *getCopy(void);
    NDMaterial *getCopy(const char *type);

    // Base Vector(97) wire format unchanged; one extra Vector(35) follows it
    // (Vector(4) at ADR-86, 5 at ADR-86b, 22 at ADR-92 P1, 25 at ADR-92 P2,
    // 26 at ADR-92 P2-5, ... 34 at WP-99/F7, 35 at ADR-93 II.1).
    int sendSelf(int commitTag, Channel &theChannel);
    int recvSelf(int commitTag, Channel &theChannel, FEM_ObjectBroker &theBroker);

    void Print(OPS_Stream &s, int flag = 0);

    // --- ADR-92 P1: IMPL-EX --------------------------------------------------

    // The companion return and the extrapolation history live here, so the
    // commit hook is a seventh override. `ManzariDafalias::commitState()` is
    // virtual through NDMaterial; when -implex is off this delegates to it
    // unconditionally and the deck is byte-identical.
    int commitState(void);              // Ladruno (ADR-92 P1)

    // The base's is an empty `return 0`. Under -implex the trial members hold an
    // EXTRAPOLATED state that has no companion behind it, so a rejected step
    // must put them back on the committed ones and re-arm the step. Guarded on
    // the flag -- with -implex off this is the base's empty body verbatim.
    int revertToLastCommit(void);       // Ladruno (ADR-92 P1)

    // Set after construction (see the struct's note). Validates the option set
    // against this deck's IntScheme and -maxSubsteps and refuses what ADR 92 D3
    // refuses; returns 0 on accept, -1 if the options were rejected (in which
    // case IMPL-EX is left OFF and the material runs implicit).
    // `verbose` is false on the getCopy / recvSelf paths: those run once per
    // Gauss point, and the echo rule for this class (ADR 86 sec.4.4) is
    // once per DECK command, not once per integration point.
    int  setLadrunoImplexOptions(const LadrunoImplexOptions &opt,
                                 bool verbose = true);               // Ladruno (ADR-92 P1)
    const LadrunoImplexOptions &getLadrunoImplexOptions(void) const { return mImplexOpt; }

    // Ladruno WP-232k (MPM soil particles, tests/mpm_soil_interface.md D4): read-only
    // accessors the MPM host needs. The integration scheme (admission, D2), and the
    // class-wide elastic/plastic stage flag (`mElastFlag`, a STATIC shared by every
    // ManzariDafalias instance of every tag in the process) for the D10 stage guard.
    int ladrunoIntegrationScheme(void) const { return (int)mScheme; }
    static int ladrunoStageFlag(void) { return (int)mElastFlag; }
    // WP-232k (S6): a restored MPM host re-asserts the flag its particles were staged with; the
    // instances already carry their flipped state (mFlipSeen is restored), so no per-instance
    // flip runs (contrast updateParameter's Elastic2Plastic).
    static void ladrunoRestoreStageFlag(int s) { mElastFlag = (char unsigned)s; }

    // Ladruno WP-130 (TIMs F18(c)/(d)): the BackwardEuler_CPPM options, set
    // after construction on the IMPL-EX rule (not constructor arguments, so the
    // wrappers' signatures do not move). The PARSER validates them against
    // IntScheme / -maxSubsteps / -implex; this setter clamps and stores, then
    // re-asserts the base seams through applyLadrunoConstants(). `verbose`
    // echoes one line (the deck-level command only).
    void setLadrunoCPPMOptions(int onFail, int halvings, int lineSearch,
                               int meFallback, int start, int tangentFix,
                               bool verbose);                          // Ladruno WP-130

    // Ladruno WP-272: `-dualTangent on`. The parser validates it (IntScheme 1 or
    // 2, TanType 2, no -implex); this setter stores it. `verbose` echoes one line.
    // Ladruno WP-278: THREE modes. 0 off; 1 an explicit `-dualTangent on`, exactly
    // WP-272's; 2 the parser DEFAULT: the dual with a safe first step (see
    // mLadrunoDualArmed). `byDefault` says the deck gave no -dualTangent (the line
    // then names the default and, when off, why); it changes nothing stored.
    void setLadrunoDualTangent(int mode, bool verbose, bool byDefault = false);   // Ladruno WP-272, WP-278
    static const char *ladrunoDualModeWords(int mode);                // Ladruno WP-278
    const char *ladrunoDualUnqualified(void) const;                   // Ladruno WP-274: 0 = -dualTangent can act
    // Ladruno WP-278: the PARSER's default for a deck without -dualTangent: mode 2
    // (returns 0) wherever it can act, else the reason it is quietly off (the
    // three WP-274 refusals, plus IntScheme 2 under -cppmTangent vanilla, whose
    // reproduction the dual would replace). Called on the constructed material.
    const char *ladrunoDualDefaultOff(void) const;                    // Ladruno WP-278

    // `implexError` / `avgImplexError`, on the ASDConcrete3DMaterial.cpp
    // :2073-2077 template, plus this material's own per-point detail response.
    int setParameter(const char **argv, int argc, Parameter &param);  // Ladruno (ADR-92 P1)
    int updateParameter(int parameterID, Information &info);          // Ladruno (ADR-92 P1)

    // --- ADR-86b: the substep cap's two public seams -------------------------

    // Ladruno (ADR-86b): "substeps" / "substepsME" -- the ModifiedEuler substep
    // count of the LAST material update at this integration point, and whether
    // the cap fired. Response IDs are in the 3308x band so they cannot collide
    // with the base's 1..8. Added on the BASE Ladruno class so both wrappers
    // inherit them (neither overrides setResponse).
    Response *setResponse(const char **argv, int argc, OPS_Stream &output);
    int       getResponse(int responseID, Information &matInformation);

    // --- ADR-92 P1: the one entry point both wrappers' setTrialStrain use -----
    //
    // Replaces the bare `this->integrate(); return this->ladrunoUpdateStatus();`
    // pair. With -implex OFF it IS that pair, in that order, so both wrappers
    // stay byte-identical; with -implex ON it runs the extrapolated update
    // instead. Public because the wrappers call it from their own
    // setTrialStrain, which is public, and because a test may want to drive it.
    int ladrunoTrialUpdate(void);   // Ladruno (ADR-92 P1)

    // Ladruno WP-107, revised by WP-258: IntScheme 1, 2 and 129, with or
    // without -implex (the definition says why). The -implex ledger
    // (LadrunoImplexGlobals) is thread-safe since WP-258: atomic counters, and
    // per-thread error partials folded before any read. Its maxError and every
    // counter are exact under threads; avgImplexError's FP sum is folded per
    // thread, so under threads it may differ from one thread in its last bits
    // (a diagnostic; the ASDConcrete WP-192 precedent). Nothing that feeds the
    // answer reads the ledger. 258_thread_safe_soil_materials.md section 2.2.
    virtual bool ladrunoThreadSafeUpdate(void) const;   // Ladruno WP-107
    // Ladruno WP-260f: the form answer (getStress / getTangent /
    // getInitialTangent / commitState / revertToLastCommit), spelled here rather
    // than inherited from ManzariDafalias::ladrunoThreadSafeForm() so that a
    // change to the vanilla base's answer cannot widen or narrow this class's
    // silently. Same schemes as the update answer: the getters return
    // per-instance state (mCep, mCep_Consistent, the wrappers' thread_local
    // buffers), and commitState's ledger is per-thread since WP-258. The SAS-ME
    // path (129) was re-audited for WP-260f: no mutable static, every print under
    // LadrunoOutputGuard (260f_ladruno_element_threading.md section 3).
    virtual bool ladrunoThreadSafeForm(void) const;     // Ladruno WP-260f

    // Ladruno WP-127 (TIMs F21): load a state into THIS instance and apply one
    // strain increment through the ordinary setTrialStrain path (so the
    // wrapper's sign flip and plane-strain packing are exercised as in an
    // element), with a bounded per-substep trace attached for the call.
    // DESTRUCTIVE: meant for a private getCopy() made by the
    // `ladrunoSANISANDReplay` command, never for a Gauss point of a live model.
    // The static stage flag (forced to 1) and ops_Dt are restored on return.
    // Returns 0 and fills `out` (layout: OPS_LadrunoSANISANDReplay), or -1.
    int ladrunoReplayRun(const LadrunoReplayRequest &q, std::vector<double> &out);   // Ladruno WP-127

    // Ladruno WP-129: the SAS-ME (IntScheme 129) option set, applied after
    // construction by the parser (and carried by getCopy / the wire). The
    // scheme itself lives in the base (LadrunoSANISANDSasME.cpp); this class
    // is what makes it reachable (mLadrunoSas.allowed, set in
    // applyLadrunoConstants) because its wrappers forward the refusal.
    void setLadrunoSasOptions(const LadrunoSasOptions &opt, bool verbose = true);  // Ladruno WP-129
    // Ladruno WP-129 (TIMs F20(c)): the `tangentEP` response's operator.
    Matrix ladrunoTangentEP(void);                                                  // Ladruno WP-129
    // Ladruno WP-129: SAS-ME with the paper alpha_in rule decides alpha_in
    // itself; the P2-5 guard (and its hold-skip census) does not apply.
    bool ladrunoSasPaperRule(void) const {                                          // Ladruno WP-129
        return mLadrunoSas.allowed && (int)mScheme == LADRUNO_INT_SAS_ME
               && mLadrunoSas.opt.alphaInMode == 0;
    }

  protected:

    // Ladruno WP-272: HIDES ManzariDafalias::integrate() (non-virtual; every
    // caller is a LadrunoSANISAND member, so all of them now reach this one).
    // On the IntScheme-1 plastic stage it runs the extracted kernel
    // (LadrunoSANISANDKernel.h) through LadrunoSANISANDKernelGlue.h -- in
    // double, bit-identical to the vanilla code (tests/
    // test_ladruno_sanisand_kernel_cpp.py), or, under -dualTangent on, in
    // Dual<6>, whose value path is the same bits and whose derivative is the
    // algorithmic tangent of the executed substep chain. Every other stage and
    // scheme calls ManzariDafalias::integrate() unchanged.
    // Ladruno WP-279: and, when nobody read the previous update's tangent, it runs
    // the update in double and only RECORDS what the dual needs (the lazy dual):
    // ladrunoDualEnsure(), called by every reader, then computes it once.
    void integrate();                                                  // Ladruno WP-272
    void ladrunoDualInit(void);                                        // Ladruno WP-272
    void ladrunoCPPMDualTangent(const double *censusBefore, bool eager);   // Ladruno WP-272 (IntScheme 2); WP-279: eager
    // Ladruno WP-272: finite + norm cap. WP-279: Ce (row-major) is the operator the
    // update left in mCe, from the replay; 0 = read mCe (the eager passes).
    void ladrunoDualAccept(const double *D, const double *Ce = 0);
    // Ladruno WP-279: the lazy dual. ladrunoDualEnsure() is the ONE gate in front of
    // every reader of mLadrunoDualValid / mLadrunoDualCapped / mCepDual (the wrappers'
    // getTangent under TanType 2 with the dual on, the `dualTangent` response): if the
    // current update's dual tangent is still pending it computes it, once, from
    // mLadrunoDualRec (into scratch: the material's state is never touched) and
    // accepts it exactly as the eager pass would have (same D, same cap, same stats).
    // It also marks the tangent READ, which is what the adaptive strategy keys on.
    // ladrunoDualBeginUpdate() opens every integrate(): it retires the previous
    // update's pending record (counted as never read) and says whether THIS update
    // runs the dual eagerly.
    void ladrunoDualEnsure(void);                                      // Ladruno WP-279
    bool ladrunoDualBeginUpdate(void);                                // Ladruno WP-279
    void ladrunoDualDrop(void);                                        // Ladruno WP-279: forget a pending record
    void ladrunoCPPMDualCompute(void);                                 // Ladruno WP-279: IntScheme 2 from the record
    static int ladrunoDualStrategyFromEnv(void);                       // Ladruno WP-279: diagnostic
    // Ladruno WP-278: the PARSER defaults it to 2 where it can act
    // (ladrunoDualDefaultOff); the MEMBER's construction value stays 0, so every
    // non-parser path (getCopy, recvSelf, the wire) carries the value it is handed
    // and an older database, which carries 0 or 1, restores 0 or 1.
    int    mLadrunoDualTangent;   // Ladruno WP-272: -dualTangent; 0 off, 1 on, 2 the default (WP-278)
    // Ladruno WP-278: the safe first step of mode 2 (owner, 2026-12-03). While
    // armed, a plastic-stage update hands out what `off` hands out and runs no dual
    // pass. ARMED by an accepted commit on the elastic stage (never by a trial);
    // CLOSED by the first accepted commit on the plastic stage whose strain
    // increment norm exceeds 1e-10: a hold's is ~1e-19 (measured), a real step's
    // > 1e-7. In mode 2 a FAILED step re-arms it (revertToLastCommit, when the
    // reverted trial was real), so the retry runs on off's tangent too; going back
    // to stage 0 and committing re-arms. Arming and closing are bookkeeping in every
    // mode (they act in mode 2 only), so a runtime 2 -> 0 -> 2 keeps its place; the
    // re-arm on a revert is mode 2's only. A point with no stage-0 commit never arms.
    bool   mLadrunoDualArmed;     // Ladruno WP-278
    void   ladrunoDualWindowCommit(void);                              // Ladruno WP-278: call BEFORE the base commit
    bool   mLadrunoDualValid;     // Ladruno WP-272: the LAST update left a usable dual tangent
    bool   mLadrunoDualCapped;    // Ladruno WP-272: ... a finite one above the cap: TanType 2 hands out mCep
    Matrix mCepDual;              // Ladruno WP-272: d sigma/d eps of the last finite dual pass (internal Voigt)
    // Ladruno WP-279: the lazy dual's state. ALL of it is transient (never on the
    // wire; revertToStart, setLadrunoDualTangent and so recvSelf / getCopy(type)
    // clear the record; getCopy() copies it memberwise, as it copies mCepDual).
    //   mLadrunoDualPending   0 none; 1 the current update's IntScheme-1 dual is owed
    //                         (a Dual<6> replay of mLadrunoDualRec); 2 its IntScheme-2
    //                         IFT is owed. Valid/Capped are false while it is owed.
    //                         It SURVIVES commitState and revertToLastCommit, exactly
    //                         as mLadrunoDualValid does: the first tangent of a
    //                         LoadControl step is read after the commit and before
    //                         any update, and the retry after a failed step reads the
    //                         failed trial's tangent before its first update.
    //   mLadrunoDualStrategy  0 adaptive, 1 eager (the WP-272 pass inside every
    //                         integrate), 2 lazy (always record, compute on read;
    //                         the DEFAULT since WP-280, was adaptive). A DIAGNOSTIC (setParameter `dualTangentStrategy`,
    //                         or LADRUNO_SANISAND_DUAL_STRATEGY=adaptive|eager|lazy at
    //                         construction): the tangent handed out is the same bits
    //                         under all three; only the cost moves.
    //   mLadrunoDualReadSinceUpdate  a reader came through ladrunoDualEnsure() since
    //                         the last integrate(): the adaptive strategy runs the next
    //                         update eagerly (full Newton keeps WP-272's one pass per
    //                         update, no double pass);
    //   mLadrunoDualReadThisStep     ... since the last commit; carried into the flag
    //                         above AT the commit, so the update a Newmark/Displacement-
    //                         Control newStep makes before its first tangent read is
    //                         eager too;
    //   mLadrunoDualEagerUnread      the current update ran an eager pass nobody has
    //                         read yet (census slot 11 counts the ones never read).
    int    mLadrunoDualPending;           // Ladruno WP-279
    int    mLadrunoDualStrategy;          // Ladruno WP-279
    bool   mLadrunoDualReadSinceUpdate;   // Ladruno WP-279
    bool   mLadrunoDualReadThisStep;      // Ladruno WP-279
    bool   mLadrunoDualEagerUnread;       // Ladruno WP-279
    ladruno_sanisand_kernel::DualRecord mLadrunoDualRec;   // Ladruno WP-279 (~1.1 kB per point)
    // Ladruno WP-272 census (per instance, since revertToStart; on the wire since
    // WP-301 in the extension Vector, LWX_DSTATS -- the counters only: Valid/Capped/
    // Pending stay transient).
    // The `dualTangentStats` response's slots are given at its definition
    // (LadrunoSANISAND::getResponse); the internal indices:
    //   [0] plastic-stage updates for which the dual tangent was WANTED (the dual is
    //       on, the safe step is closed, the update is on a dual path; IntScheme 1:
    //       the ModifiedEuler kernel, IntScheme 2: the CPPM). WP-279: counted at the
    //       update under every strategy, so it is the merged engine's `attempts`
    //       whether or not the dual was then computed (slots 7 and 8 say that), of which
    //   [1] non-finite or singular -> mCep_Consistent (WP-279: known only once computed),
    //   [2] above the conditioning cap (kLadrunoDualNormCap = 3 ||Ce||) -> mCep (TanType 1)
    //       (WP-279: known only once computed),
    //   [3] produced by another path (IntScheme 1: the ME -> CPPM rescue, the
    //       -maxSubsteps cap, a low-p abandon at T < 1; IntScheme 2: a halved,
    //       explicit or refused CPPM return) -> mCep_Consistent;
    //   [4] updates off both paths (the elastic stage) -> mCep_Consistent (= Ce)
    //   [5] WP-278: plastic-stage updates of mode 2 inside its safe first step
    //       (no dual pass; mCep_Consistent handed out, as `off`)
    //   [6] WP-278: re-arms after a failed analysis step (mode 2; see ladrunoFailedStepRevert)
    //   [7] WP-279: dual passes run EAGERLY inside integrate() (IntScheme 1: the
    //       Dual<6> update; IntScheme 2: the IFT right after the return)
    //   [8] WP-279: dual tangents computed LAZILY, at a read (replays)
    //   [9] WP-279: wanted updates whose dual tangent was never read, so never
    //       computed (the record retired by the next update or a reset)
    //   [10] WP-279: replays whose value lanes did NOT reproduce the double pass bit for
    //       bit (must be 0; the D is accepted anyway, counted so a gate sees it)
    //   [11] WP-279: eager passes whose tangent nobody read (the adaptive guess wasted)
    enum { LDUAL_STATS_N = 12 };
    double mLadrunoDualStats[LDUAL_STATS_N];

    // Ladruno (ADR-86b): the status the wrappers' setTrialStrain returns.
    // 0 = the update integrated; -1 = the substep cap fired, the strain
    // increment was NOT integrated, and the committed state is untouched.
    // Both LadrunoSANISAND3D and LadrunoSANISANDPlaneStrain call this rather
    // than reading mSubstepCapHitInME directly, so the rule lives in one place.
    int ladrunoUpdateStatus(void) const;   // Ladruno

    double mPresidualInput;   // Ladruno: p_residual as given by the user (>= 0)
    // Ladruno (ADR-93 II.1): `-pRe`, the DECK-LEVEL request for the elastic-only
    // confinement floor, in the deck's stress units (>= 0). Two names on purpose,
    // the same convention as mHonorTolR / mHonorTolRInME: this is the request,
    // the base's `m_PreElastic` is the seam it acts on, and
    // applyLadrunoConstants() is the one writer.
    //
    // 0.0 is the DEFAULT and it is load-bearing: at 0.0 the three
    // GetElasticModuli overloads compute `p + 0.0`, so every existing SANISAND
    // deck is byte-identical to the pre-ADR-93 build.
    //
    // What it is NOT: a cohesion. `mPresidualInput` (p_r) enters ~30 PLASTIC-side
    // mean-stress sites -- the yield function, psi, M^b, M^d, D, the D_factor
    // sigmoid -- and never reached the moduli; this one is its exact mirror
    // image, reaching ONLY the moduli. Raising it puts a floor under G, K at the
    // free-surface ring (ADR 93's whole subject) and adds no strength, which is
    // what makes it calibratable separately from everything the strength
    // calibration used.
    //
    // "Elastic-only" is a statement about the VARIABLE, not about the EFFECT
    // (blue-team SHOULD-2). The floored G, K are passed by reference into the
    // plastic machinery and change what it computes: Stress_Correction (including
    // its low-p rescue dLambda = (p_min - p)/K), IntersectionFactor /
    // IntersectionFactor_Unloading, GetElastoPlasticTangent, and the plastic
    // multiplier itself -- NextDGamma = (2G n:de_dev - K de_v (n:r))
    // / (Kp + 2G(B - C tr(n^3)) - K D (n:r)), where Kp is UNfloored. So the
    // load path moves (+41 % on G at p' = 1 kPa, +9.5 % at 5 kPa, ~+6-8 % on a
    // strip footing's load-settlement curve) while the DESTINATION does not: the
    // bounding state eta = M^b is a strength identity the moduli do not enter, and
    // WP-106 measured eta/M^b moving < 1e-5 where -Presidual 1.01 moves it +18 %.
    // Capacity-neutral, not path-neutral.
    //
    // NOT re-asserted by any setParameter: updateParameter (ManzariDafalias.cpp
    // :859-902) never re-runs initialize(), so updateMaterialStage / materialState
    // / ShearModulus / poissonRatio / voidRatio cannot drop the seam. That is the
    // non-obvious half of "applyLadrunoConstants() is the only writer".
    double mPreElasticInput;  // Ladruno (ADR-93 II.1)
    double mPminInput;        // Ladruno: p_min as given; < 0 is the SENTINEL for
                              //          "resolve to 1.0e-3 * P_atm" (P_atm is not
                              //          known until the base ctor has run)
    int    mHonorTolR;        // Ladruno: the DECK-LEVEL request, 0 or 1. Wired in PR-3
                              //          to the base's `bool mHonorTolRInME` (opened by
                              //          PR-2), which ModifiedEuler() reads as
                              //          `TolE = mHonorTolRInME ? mTolR : 1e-4`.
                              //          0 = vanilla's hardcoded 1e-4 substep error
                              //          tolerance; 1 = honour the deck's TolR.
                              //          Two names on purpose: this is the request,
                              //          mHonorTolRInME is the base-side seam it acts
                              //          on, and keeping them distinct keeps the two
                              //          greppable apart.
    int    mMaxSubsteps;      // Ladruno (ADR-86b): the DECK-LEVEL request, >= 0.
                              //          0 = UNCAPPED = vanilla, the default, so every
                              //          existing deck stays byte-identical. A positive
                              //          value is wired to the base's `int
                              //          mMaxSubstepsInME` seam, which
                              //          ManzariDafalias::ModifiedEuler() reads as a
                              //          substep-COUNT cap and on which it FAILS the
                              //          update rather than force-accepting. Same
                              //          two-name convention as mHonorTolR above: this
                              //          is the request, mMaxSubstepsInME is the
                              //          base-side seam it acts on.
    // Ladruno WP-130 (TIMs F18(c)/(d)): the DECK-LEVEL requests for the CPPM
    // seams (two-name convention again: these are the requests, the base's
    // mLadrunoCPPM* / mLadrunoMEFallback are the seams, applyLadrunoConstants()
    // is the one writer). Defaults reproduce vanilla: explicit / 9 / off / off / trial, and TANGENT FIXED (1): the one
    // WP-130 default that is NOT vanilla (owner decision; the vanilla sign is wrong).
    int    mCPPMOnFail;       // 0 explicit (vanilla), 1 refuse
    int    mCPPMHalvings;     // 0..9; base mLadrunoCPPMMaxLevel = this + 1
    int    mCPPMLineSearch;   // 0 off, 1 on
    int    mMEFallback;       // 0 off, 1 cppm
    int    mCPPMStart;        // 0 trial (vanilla), 1 explicit guess before halving
    int    mCPPMTangentFix;   // 1 fixed (DEFAULT, owner decision WP-130), 0 vanilla (sign-flipped)
    // WP-130 review r1: WHY the WP-99 commit latch (mImplexCommitRefusedLatch)
    // was set -- 0 the -implex companion hit -maxSubsteps, 1 a CPPM refusal on
    // the plain commit path. Only the warning text reads it; crosses the wire
    // with the latch.
    int    mLadrunoLatchCause;   // 0 implex companion, 1 CPPM, 2 SAS-ME, 3 ME cap (plain commit path)

    // The sendSelf/recvSelf Vector layout (WP-127/129/130), derived in ONE place
    // so two blocks can never again be indexed at the same offset (review #868
    // item 1: both WPs wrote 35 + LMS_COUNT + k). See the layout note above
    // LadrunoSANISAND::sendSelf.
    enum {
        LWIRE_CENSUS    = 35,
        LWIRE_CPPM      = LWIRE_CENSUS + LMS_COUNT,
        LWIRE_CPPM_N    = 7,
        LWIRE_SAS       = LWIRE_CPPM + LWIRE_CPPM_N,
        LWIRE_SAS_OPT_N = 12,  // WP-129's six + WP-151's hFloor, reseatHyst, softCap (b+6..b+8)
                               // + WP-152's tcPsep, tcPcontact, tcP0Max (b+9..b+11)
        LWIRE_SEP       = LWIRE_SAS + LWIRE_SAS_OPT_N + LSAS_COUNT,   // Ladruno WP-152: sep_n, sepTr_n
        LWIRE_DUAL      = LWIRE_SEP + 2,                              // Ladruno WP-272: -dualTangent (WP-278: 3 = mode 2, armed)
        LWIRE_TAG       = LWIRE_DUAL + 1,                             // Ladruno WP-151: layout tag
        LWIRE_SIZE      = LWIRE_TAG + 1
    };
    // Ladruno WP-151: FE_Datastore keys a sent Vector by its SIZE, so a block of the
    // base's size (97) would overwrite the base state under the same dbTag and
    // commitTag (LEDGER_quirks, WP-151).
    static_assert(LWIRE_SIZE != 97, "LadrunoSANISAND wire block must not be the size of "
                  "ManzariDafalias::sendSelf's Vector(97): the datastore keys vectors by size");

    // Ladruno WP-301: the EXTENSION Vector, sent after the LWIRE block under the same
    // dbTag and commitTag. The LWIRE block keeps its pre-WP-301 layout, size and tag
    // (272.1), so a database written before WP-301 still restores; recvSelf then
    // finds no extension and keeps the pre-WP-301 behaviour (mCe rebuilt from mK, mG;
    // the two censuses as before). Its size must differ from every other Vector this
    // class sends under the dbTag (the datastore keys by size): 97 and LWIRE_SIZE.
    enum {
        LWX_TAG    = 0,                          // layout tag, kLadrunoSanWireExtTag
        LWX_CE     = 1,                          // mCe, 36 entries row by row
        LWX_COMMIT = LWX_CE + 36,                // commitStats (WP-153): 3
        LWX_DSTATS = LWX_COMMIT + 3,             // mLadrunoDualStats: LDUAL_STATS_N
        LWX_DFLAGS = LWX_DSTATS + LDUAL_STATS_N, // dual record flags: Pending, EagerUnread,
                                                 // ReadSinceUpdate, ReadThisStep (4)
        LWX_FP     = LWX_DFLAGS + 4,             // fingerprint of the main record (round 4):
                                                 // mEpsilon (6), mSigma (6), FNV-1a of the LWIRE block
        LWX_SIZE   = LWX_FP + 13
    };
    // WP-301 round 4: the extension's fingerprint of the record it belongs to (the base's
    // committed strain and stress, as the base recvSelf restored them, and a hash of the
    // LWIRE block). A stale extension -- an older build re-saved the same tag into the same
    // directory and left this build's extension file behind -- does not match and is ignored.
    void ladrunoWireFingerprint(const Vector &lwire, double fp[13]) const;
    static_assert(LWX_SIZE != 97 && LWX_SIZE != LWIRE_SIZE,
                  "LadrunoSANISAND WP-301 extension Vector must differ in size from "
                  "ManzariDafalias's Vector(97) and the LWIRE block: the datastore keys vectors by size");

    // Ladruno ADR-92 P2-5: absolute strain-increment threshold below which
    // ManzariDafalias::integrate()'s unconditional loading-reversal reset
    // (mAlpha_in := mAlpha_n on a sign test with no magnitude guard,
    // ManzariDafalias.cpp:1002-1013) is undone by
    // ladrunoGuardReversalNoise(). Measured on Esmeralda 146458: on a
    // zero-increment step (a `LoadControl 0.0` hold) the Gauss-point strain
    // increment is round-off (1e-12..1e-16), its sign is noise, and the
    // "reversal" it triggers commits at 28-54% of 34,560 points, sending the
    // plastic modulus h ~ 1/|(alpha - alpha_in):n| toward infinity.
    // Default 1.0e-10 (absolute strain); 0 disables the guard. Applies
    // unconditionally -- with -implex OFF exactly as with it ON -- because
    // the defect lives in the base's integrate(), not in ADR-92's own code.
    double mReversalTol;      // Ladruno ADR-92 P2-5

    // Ladruno ADR-92 P2-5b: P2-5's ABSOLUTE floor cannot work by itself -- a
    // LoadControl(0.0) hold's per-Gauss-point strain increment tracks the
    // SOLVER's tolerance, not round-off. Measured on the R3 footing (1600
    // GPs, LoadControl 0.0): median ~4e-9, max 6.4e-8 (IMPL-EX) / 1.4e-6
    // (implicit), so 99-100% of points exceed 1e-10 and mAlpha_in still
    // resets at 42% (IMPL-EX) / 9.5% (implicit) of them; at 1e-7 the
    // implicit arm still resets 2.2%. -reversalRel scales a SECOND,
    // RELATIVE threshold off mDEpsNormCommit (below): the guard predicate in
    // ladrunoGuardReversalNoise() becomes
    //
    //     ||d_eps|| < max(mReversalTol, mReversalRel * mDEpsNormCommit)
    //
    // Default 0.05: a hold's increment is <= 1e-2 of the previous real
    // step's, a genuine reversal step is ~1x it, and a halved retry is
    // 0.5x -- 0.05 separates a hold from either with margin. 0 disables the
    // relative part and recovers P2-5's pure absolute test exactly.
    double mReversalRel;      // Ladruno ADR-92 P2-5b

    // Ladruno ADR-92 P2-5b: the COMMITTED reference the relative threshold
    // above reads -- ||eps_n - eps_{n-1}||, GetNorm_Cov (the same convention
    // ladrunoGuardReversalNoise() uses for d_eps: mEpsilon is strain, i.e.
    // covariant/engineering-shear-component, not stress; see the base's own
    // comments at ManzariDafalias.cpp:5279-5299). Updated at EVERY commit
    // EXCEPT a zero-increment one (composes with P2-3: on the implicit path
    // a hold is `ops_Dt == 0.0`; on the IMPL-EX path it reuses P2-3's own
    // `mImplexDt == 0.0` predicate) -- a hold must not overwrite the
    // reference the NEXT step's threshold reads, on the exact same
    // reasoning P2-3 already applies to mImplexDtCommit / mImplexDEpsP.
    // Zeroed on revertToStart (ladrunoImplexInitState); carried through
    // getCopy(const char*) and the wire (sendSelf/recvSelf) like any other
    // per-Gauss-point committed history variable.
    double mDEpsNormCommit;   // Ladruno ADR-92 P2-5b

    // =======================================================================
    //  Ladruno (ADR-92 P1): IMPL-EX state.
    //
    //  D1 (measured at P0, 18-22x over the dGamma form on the deck-default
    //  integrator) extrapolates the PLASTIC STRAIN, and that is why this block
    //  needs NO hook into vanilla: eps_p(n) = mEpsilon_n - mEpsilonE_n is
    //  already committed and exact on the base, so the only new committed
    //  quantity is its increment. ADR 92 D5: vanilla footprint ZERO.
    // =======================================================================

    LadrunoImplexOptions mImplexOpt;   // Ladruno (ADR-92 P1): the deck's request

    // d_eps_p(n) = eps_p(n) - eps_p(n-1), COMMITTED. The one new history
    // variable. Zero until the first commit after the elastic-plastic stage
    // flip, which is what makes the first plastic step a pure elastic
    // prediction (and what the P0 oracle's `Implex.__init__` does).
    Vector mImplexDEpsP;               // Ladruno (ADR-92 P1)

    // Per-step bookkeeping.
    double mImplexDt;         // dt_{n+1}, frozen at the FIRST trial call of the step
    double mImplexDtCommit;   // dt_n, the frozen value of the last committed step
    double mImplexDt0;        // Ladruno ADR-92 fix (red/blue B2): the MAGNITUDE |dt|
                              //          of the first non-zero dt seen -- the
                              //          -implexControl reduction floor, which the
                              //          parser documents as a fraction of it. It armed
                              //          only from a POSITIVE dt, so on a
                              //          settlement-driven deck it stayed 0.0 and the
                              //          floor was dead.
    double mImplexFactor;     // f = (dt_{n+1}/dt_n)*alpha, frozen with mImplexDt.
                              //          Ladruno ADR-92 fix (red/blue B1): the ratio is
                              //          formed whenever dt_n != 0, sign-consistently,
                              //          so a monotonically negative clock gets the
                              //          positive ratio it is entitled to instead of
                              //          collapsing to alpha.
    // Ladruno ADR-92 P2-9: "the FIRST trial of this step still owes its f*".
    // Set by ladrunoImplexArmStep() -- i.e. exactly where mImplexStepArmed is
    // CONSUMED, on the first trial call after a commit or a revert that
    // actually carries a strain increment -- and cleared by the one trial pass
    // that computes f*. Every later iterate of the same step therefore REUSES
    // the frozen f*, which is what keeps the global step linear (frozen Ce and
    // a constant f), and a retry at a smaller dt reverts first, re-arms the
    // step and so recomputes f* against the new f_max. Transient and
    // reconstructible from the arm, so it is NOT sent on the wire -- same rule
    // as mImplexStepArmed and mPrimed. Inert unless factorMode == CONTROL.
    // Under FACTOR_CONTROL_ITER the pending flag marks only the FIRST pass (which
    // records f_max into mImplexCtlFMax and counts the census); every later
    // pass recomputes f* against that stored f_max.
    bool   mImplexCtlFPending;   // Ladruno ADR-92 P2-9
    double mImplexCtlFMax;       // Ladruno ADR-92 P2-9: f_max of the current step (control modes)
    bool   mImplexStepArmed;  // true until the first trial call after a commit/revert
    bool   mImplexTrialDone;  // the last trial pass was an EXTRAPOLATED one, so
                              // commitState() owes a companion return. False on
                              // stage 0 and with -implex off, which is what keeps
                              // gravity and the LoadControl 0.0 hold bit-identical.

    // Error accounting, all measured at commit against the companion return.
    // The deviatoric and volumetric splits exist because ADR-92 P1 section 4
    // makes the clamp-vs-bound decision on them: the p_min clamp repairs
    // tr(sigma~) only, so if the deviatoric error is the same order the
    // pressure error was, the clamp is the wrong fix and a bound on f replaces
    // it. Measured, reported, not asserted.
    // Ladruno ADR-92 P2-2: the softening / reversal guard, ARMED AT COMMIT and
    // consumed by the NEXT step's arm. `reversal` = the committed mAlpha_in_n
    // moved in this commit (the base's loading-reversal detector fired, so the
    // previous plastic increment belongs to a branch the material has just left);
    // `softening` = the plastic modulus Kp at the NEW committed state is <= 0.
    // Either makes d_eps_p(n) the wrong thing to extrapolate -- the seat replay
    // (_adr93_seat_replay.md) measured err 0.4625 there, and f = 0 on that step
    // brings it to 0.029, under tol, with no refusal. The two components are kept
    // separately only so Print() can say WHICH fired.
    bool   mImplexGuardArmed;      // Ladruno ADR-92 P2-2: reversal || softening
    bool   mImplexGuardReversal;   // Ladruno ADR-92 P2-2
    bool   mImplexGuardSoftening;  // Ladruno ADR-92 P2-2

    double mImplexError;      // ||sigma~ - sigma_impl|| / (||sigma_impl|| + P_atm*||eps_n||)
    double mImplexErrorDev;   // the deviatoric part of the same quotient
    double mImplexErrorVol;   // the volumetric part (sqrt(3)*|dp|) of the same quotient
    bool   mImplexClampFired; // the p_min clamp acted on the LAST extrapolation
    long   mImplexClampCount; // how often it has acted at this integration point

    // Ladruno WP-112 (F14), 2026-09-18: THE DEFAULT IS NOW FLIP_ALPHA_IN_INIT
    // (0), by the owner's decision. The P2-7c reading below stands as a record
    // of a real-deck measurement, but it missed one case: ManzariDafalias's
    // reversal test reads the SIGN of (alpha_n - alpha_in_n):Ce:d_eps, and the
    // elastic stage runs that test too, so after LoadControl(0) holds
    // (alpha_n - alpha_in_n) is at ROUND-OFF at most points and the thread-
    // count-dependent round-off picks the first plastic step's branch. TIMs
    // F14: 1.511/1.824/1.824/1.489 kPa at 1/2/4/8 MKL threads under vanilla;
    // 1.824/14.339/36.586 kPa at rows 1/8/15 under init on every thread count.
    // `vanilla` stays available (it reproduces real ManzariDafalias) and warns
    // once per point when it meets that state (ladrunoWarnRoundoffAlphaIn()).
    //
    // Ladruno ADR-92 P2-7c: -flipAlphaIn mode. FLIP_ALPHA_IN_VANILLA (1, the
    // DEFAULT from P2-7c until WP-112) is a no-op: mAlpha_in is left to
    // ManzariDafalias::integrate()'s own loading-reversal sign test. Esmeralda
    // measured that test is NOT noise on a real deck -- with the P2-5/5b/5c
    // guard confined to PRIMED states (mPrimed, below), vanilla's flip sign
    // test reproduces the pre-P2 implicit numbers to the digit (6.511, 11.539,
    // 16.117, 20.528 kN) because it is a genuine, DETERMINISTIC continuing-
    // loading-direction test (28629/34560 points on the R3 footing set
    // alpha_in := alpha at step 1, the same every run; the ~6000 that keep
    // alpha_in = 0 are loading in the gravity direction, which vanilla
    // intends). So there is no defect to fix at the flip itself; the fork must
    // not ship a modelling change as the default. FLIP_ALPHA_IN_INIT (0,
    // opt-in under P2-7c, the DEFAULT since WP-112) sets mAlpha_in = mAlpha_in_n := mAlpha_n
    // deterministically instead -- the alternative Dafalias-Manzari modelling
    // choice (the reference IS the current back-stress; h -> infinity
    // initially) -- an owner's (RC14) request, not a bug fix. NOT an -implex
    // option: whichever mode is selected fires on the flip on EITHER path.
    enum FlipAlphaInMode {                                        // Ladruno ADR-92 P2-7
        FLIP_ALPHA_IN_INIT    = 0,
        FLIP_ALPHA_IN_VANILLA = 1
    };
    int    mFlipAlphaInMode;   // Ladruno WP-112: -flipAlphaIn init(DEFAULT)|vanilla

    // Ladruno ADR-92 P2-7c: per-instance, DISPATCH-INDEPENDENT idempotency gate
    // for the once-per-flip handling (the mAlpha_in mode above and, under
    // -implex with -implexFlipAbsorb on, the zero-increment companion return).
    //
    // THE DEFECT THIS FIXES (LEDGER_quirks, 2026-09-07): `mElastFlag` is a
    // STATIC shared by every ManzariDafalias instance and IS flipped for all
    // of them at once by `updateMaterialStage`, but the DISPATCH that reaches
    // updateParameter() (vanilla `MaterialStageParameter::setDomain()`,
    // SRC/domain/component/MaterialStageParameter.cpp:68-77) walks the
    // Domain's element iterator and STOPS at the first element whose
    // `setParameter()` returns anything other than -1:
    //
    //     while (((theEle = theEles()) != 0) && (theResult == -1))
    //         theResult = theEle->setParameter(theString, 2, *this);
    //
    // On a multi-element mesh this reaches exactly ONE element's Gauss points
    // (measured: element 1's 8 GPs on a 200-element / 1600-GP footing;
    // elements 2 and 200 untouched, before or after the call). The
    // updateParameter() fast path below is therefore reachable for ONE
    // Gauss-point group only -- every OTHER instance's mElastFlag correctly
    // becomes nonzero (the static IS shared) but nothing ever tells THAT
    // instance so.
    //
    // THE FIX: `mFlipSeen` is each instance's OWN record of the last
    // mElastFlag value it personally acted on, checked and set at the ONE
    // point every instance passes through once per step regardless of
    // dispatch -- its own trial call (ladrunoTrialUpdate(), the single entry
    // point both wrappers' setTrialStrain use). The first time an instance
    // observes mElastFlag nonzero with mFlipSeen still false, it runs
    // ladrunoRunStageFlipOnce() itself, lazily; mFlipSeen is then true until
    // the instance next observes mElastFlag == 0, at which point THAT
    // instance resets it (mirroring updateParameter()'s "back to stage 0"
    // branch, likewise made dispatch-independent). updateParameter()'s own
    // handling is kept as a (redundant, for the one element it reaches) FAST
    // PATH -- it flips the same instance's mFlipSeen immediately rather than
    // waiting for that element's next trial call -- and is made IDEMPOTENT
    // with the lazy path by sharing the same gate: whichever of the two runs
    // first for a given instance marks mFlipSeen, and the other sees it
    // already set and does nothing.
    //
    // Unlike the flags it supersedes bookkeeping-wise, mFlipSeen crosses the
    // wire, both getCopy(const char*) forms, and is reset false on
    // revertToStart -- a restored/cloned/reverted material must not re-run
    // the once-per-flip handling (in particular the -implexFlipAbsorb
    // companion commit) on a redundant `updateMaterialStage` re-assert, and a
    // material put back at step 0 has not "seen" any flip yet with respect to
    // ITS committed state, even if mElastFlag (the domain-wide static) is
    // still nonzero from an earlier phase.
    bool   mFlipSeen;   // Ladruno ADR-92 P2-7c

    // Ladruno ADR-92 P2-7 (redesign): has at least one PLASTIC commitState()
    // happened since the flip? ladrunoGuardReversalNoise() (the P2-5/5b/5c
    // reversal-noise guard) is a no-op while this is false, so the base's own
    // loading-reversal sign test in ManzariDafalias::integrate() runs
    // UNTOUCHED on the first plastic step -- THIS is the real fix P2-7
    // delivers (P2-7c confirmed it, not the mAlpha_in mode): the guard was
    // firing on the UN-PRIMED first plastic commit and treating an
    // initialisation artefact as a genuine reversal/softening signal. Set
    // true at the first plastic commitState() after the flip (either path)
    // -- but NOT by the -implex synthetic companion return in
    // ladrunoRunStageFlipOnce(), which calls ManzariDafalias::commitState()
    // directly, bypassing this class's commitState() override entirely, and
    // must stay un-priming, per the design note there. Reset false when the
    // stage goes back to 0. NOT sent on the wire and NOT carried by getCopy
    // -- transient, reconstructible from the next flip/commit, on the same
    // rule as mImplexGuardReversal/mImplexGuardSoftening.
    bool   mPrimed;   // Ladruno ADR-92 P2-7 (redesign)

    // Ladruno WP-99 (F7): the COMMIT-TIME refusal latch.
    //
    // `Domain::commit()` (Domain.cpp) is `elePtr->commitState();` -- bare, with
    // the return value dropped -- so NO element, fork or vanilla, can refuse a
    // step at commit. Before this latch the commit-time companion failure
    // (`ladrunoImplexCommit()` finding mSubstepCapHitInME) therefore propagated
    // NOWHERE: the partially integrated state was committed, the step was
    // reported converged, and the analysis walked on. The TIMs plane-strain
    // strip measured 25.9 million such commits in one run.
    //
    // WP-99 answers that in two places, and review round 1 measured why BOTH
    // are needed.
    //
    // (1) THE COMMIT IS ABORTED, element-independently. ladrunoImplexCommit()
    //     calls ladrunoNoteCommitRefusal() (LadrunoMaterialStatus.h);
    //     Domain::commit() reads that counter after its element loop and
    //     returns a failure, which AnalysisModel::commitDomain() turns into -2
    //     and every analysis class turns into a failed step. This works under a
    //     DISCARDING element too -- with the latch alone, two stacked
    //     `stdBrick` under `algorithm Linear` took 20 more accepted steps with
    //     the starved element frozen as a rigid inclusion and analyze() == 0
    //     throughout.
    //
    // (2) THIS LATCH, as the second line of defence. Set true by
    //     ladrunoImplexCommit() when the companion fails -- which also skips
    //     ManzariDafalias::commitState() and restores the trial from the
    //     committed state -- and read at the top of ladrunoTrialUpdate(), the
    //     one entry both wrappers' setTrialStrain() uses, where it makes every
    //     later update return LADRUNO_MATERIAL_REFUSED, and at the top of
    //     commitState(), which then commits nothing and RE-declares the
    //     refusal. A driver that ignores the analysis return code still cannot
    //     advance this material.
    //
    // WHAT "COMMITS NOTHING" MEANS, precisely (review round 1): THIS GAUSS
    // POINT commits nothing. Domain::commit() walks the nodes first and then
    // the elements, and every integration point is its own material object, so
    // by the time this instance refuses, the nodes and its sibling points have
    // ALREADY committed -- measured as [1,0,0,1] latched across the four points
    // of one LadrunoQuad. The model state at that commit is therefore
    // INCONSISTENT, not merely un-advanced, which is exactly why the commit is
    // aborted rather than repaired.
    //
    // STICKY, and cleared ONLY by revertToStart(). NOT by revertToLastCommit():
    // the analysis has already ACCEPTED the step whose commit failed (that is
    // the whole defect), so "the last commit" is the corrupt datum itself --
    // there is nothing to go back to, and a retry at a smaller increment would
    // restart from a state the material has just declared it could not produce.
    // `-implexControl`, which refuses at the TRIAL, is the way to get a
    // RECOVERABLE refusal.
    //
    // SENT on the wire (data(33)) for the same reason mImplexDtCommit is: an MP
    // rank or a restored datastore that "forgets" the latch resumes producing
    // exactly the answers the latch exists to stop.
    bool   mImplexCommitRefusedLatch;   // Ladruno WP-99 (F7)

    // Ladruno WP-153: the COMMITTED-path alpha_in census (response `commitStats`,
    // id 33102). sasStats counts every re-seat of every integration CALL -- each
    // Newton iterate under an implicit solver, each of the two update passes per
    // step under LadrunoDynamicRelaxation -- so its re-seat count is not
    // comparable between solvers. These count what the analysis actually
    // COMMITTED: commits, commits whose alpha_in differs from the last committed
    // alpha_in, and the summed ||alpha_in - alpha_in_n|| over them. Updated in
    // ladrunoNoteCommitAlphaIn() just before ManzariDafalias::commitState(), on
    // both commit paths. Per instance; copied by getCopy; reset by revertToStart
    // (the sasStats rule). On the wire since WP-301, in the extension Vector
    // (LWX_COMMIT): cumulative, so a restored point that restarted it from zero
    // would misreport the history. A pre-WP-301 record restores it as before.
    double mLadrunoCommits;          // Ladruno WP-153
    double mLadrunoCommitReseats;    // Ladruno WP-153
    double mLadrunoCommitDAlphaIn;   // Ladruno WP-153
    void   ladrunoNoteCommitAlphaIn(void);   // Ladruno WP-153

    // Ladruno WP-112 (F14): once-per-instance latch of the sign-at-round-off
    // warning (ladrunoWarnRoundoffAlphaIn()). Diagnostic only: NOT sent on the
    // wire, starts false on getCopy(const char*) (every Gauss point is a fresh
    // instance that may warn; the wrappers' memberwise getCopy(void) copies
    // it), NOT reset by revertToStart -- on the same rule as the other
    // diagnostic-only members.
    bool   mRoundoffAlphaInWarned;      // Ladruno WP-112 (F14)

    // SHADOW of the non-virtual ManzariDafalias::initialize(). Same signature on
    // purpose -- see the DESIGN NOTE above. DO NOT add `virtual` here or in the
    // base.
    void initialize();

    // --- ADR-92 P1 internals -------------------------------------------------

    // Sizes mImplexDEpsP and zeroes every IMPL-EX scalar. Called from all four
    // constructors and from revertToStart via initialize(); it does NOT touch
    // mImplexOpt, because the option set is the deck's request and survives a
    // revertToStart exactly as p_residual does.
    void ladrunoImplexInitState(void);         // Ladruno (ADR-92 P1)

    // Ladruno ADR-92 P2-7c: the once-per-flip handling itself -- factored out
    // of updateParameter() so BOTH the fast path there (reaches one instance
    // per dispatch) and the lazy per-instance trigger in ladrunoTrialUpdate()
    // (reaches every instance, at its own next trial call) run the exact same
    // three things: (1) the -flipAlphaIn mode's deterministic mAlpha_in reset,
    // gated on mFlipAlphaInMode; (2) mPrimed = false, unconditionally -- the
    // real fix, confining the P2-5/5b/5c reversal-noise guard to states that
    // have taken at least one plastic commit; (3) under -implex WITH
    // -implexFlipAbsorb on only, the zero pseudo-time-increment companion
    // return (mEpsilon temporarily forced to mEpsilon_n, restored before
    // return so the caller's real trial strain survives). Sets mFlipSeen =
    // true unconditionally at the end. Callers are responsible for the
    // `!mFlipSeen` guard -- this function does not check it itself.
    void ladrunoRunStageFlipOnce(void);        // Ladruno ADR-92 P2-7c

    // true only when an extrapolated update is actually owed: the flag is on AND
    // the material is past the elastic stage. mElastFlag is a STATIC shared by
    // every instance and is flipped by `updateMaterialStage`, so this is the
    // whole of W5's stage-0 inertness.
    bool ladrunoImplexActive(void) const;      // Ladruno (ADR-92 P1)

    // The extrapolated update: freezes Ce at the committed mean stress, advances
    // sigma_n incrementally, clamps at p_min, and (with -implexControl) runs the
    // in-step implicit and refuses past tolerance.
    int  ladrunoImplexTrial(void);             // Ladruno (ADR-92 P1)

    // The companion return, at commitState only.
    int  ladrunoImplexCommit(void);            // Ladruno (ADR-92 P1)

    // dt_{n+1} for this step from the configured source, and f from it. Called
    // ONCE per step (mImplexStepArmed), so f is a constant within the step and
    // d(sigma~)/d(eps) is exactly Ce -- acceptance 1. Under `-implexDt strain`
    // that freeze is not a convenience, it is the reason the tangent identity
    // survives at all.
    void ladrunoImplexArmStep(void);           // Ladruno (ADR-92 P1)

    // Put every trial member back on its committed twin. Used by
    // revertToLastCommit and by the -implexControl in-step probe, which has to
    // undo the implicit return it just ran before handing the element the
    // extrapolated state.
    void ladrunoRestoreTrialFromCommitted(void);   // Ladruno (ADR-92 P1)

    // Ladruno ADR-92 P2-5 / P2-5b: undoes ManzariDafalias::integrate()'s
    // loading-reversal reset when the strain increment that triggered it was
    // round-off/solver noise, not a real reversal. Call AFTER integrate() (or
    // the -implexControl probe's own call to it) returns, while mEpsilon /
    // mEpsilon_n still hold the increment integrate() just read. See the
    // mReversalTol / mReversalRel member comments for the defect this repairs
    // and the relative threshold P2-5b added.
    //
    // Returns true when this call classified mEpsilon - mEpsilon_n as noise
    // (below the combined threshold) and therefore undid the reset -- read by
    // ladrunoImplexCommit() to gate the P2-2 reversal/softening detection at
    // commit with the SAME criterion; the trial-time call sites discard it.
    //
    // Ladruno ADR-92 P2-5c: `ops_Dt == 0.0` is checked FIRST and is
    // sufficient on its own, ahead of (and regardless of) mReversalTol /
    // mReversalRel -- a hold is a fact the DOMAIN reports, not something the
    // material has to infer from a strain norm, so it is not vulnerable to
    // the same undershoot P2-5b fixed for far-field / early-push points
    // whose own last increment was itself tiny (R3 footing: 136/1600
    // IMPL-EX, 88/1600 implicit still reset at the relative floor). Under
    // `-implexDt user` a user-supplied dt of exactly 0 is ALSO a hold by
    // this rule (mImplexDt tracks ops_Dt only for the DT_PSEUDO default; a
    // user or strain dt source reads a different `ops_Dt == 0.0` fact --
    // still true when the domain itself is not advancing time). A
    // genuinely load-controlled hold under DisplacementControl has d(lambda)
    // = 0 rather than ops_Dt = 0 and is NOT caught by this rule -- it is a
    // different kind of hold, unaddressed here.
    bool ladrunoGuardReversalNoise(void);          // Ladruno ADR-92 P2-5 / P2-5b / P2-5c

    // Ladruno WP-112 (F14): READ-ONLY warning, once per instance, when
    // `-flipAlphaIn vanilla` meets a plastic-stage trial whose committed
    // ||alpha_n - alpha_in_n|| is nonzero but at round-off
    // (<= 1e-8 * max(||alpha_n||, m)): the base's reversal test then reads the
    // sign of round-off. Threshold rationale at the definition.
    void ladrunoWarnRoundoffAlphaIn(void);         // Ladruno WP-112 (F14)

    // implexError and its deviatoric / volumetric split, on ADR 92 section 2's
    // definition. `epsRef` is the strain the denominator is scaled by: the P0
    // oracle uses the NEW committed strain, so the commit path passes
    // mEpsilon_n and the in-step -implexControl probe passes mEpsilon (the same
    // vector, one commit earlier).
    void ladrunoImplexMeasureError(const Vector &sigTilde,
                                   const Vector &sigImplicit,
                                   const Vector &epsRef);      // Ladruno (ADR-92 P1)

    // Write Ce(p_n) into all three tangent slots, so getTangent() returns the
    // operator the extrapolated stress was actually built with whatever TanType
    // the deck asked for. Returns K and G through the reference arguments.
    void ladrunoImplexFreezeTangent(double &K, double &G);   // Ladruno (ADR-92 P1)

    // Ladruno ADR-92 P2-2: the plastic modulus at the CURRENT COMMITTED state,
    // Kp = (2/3) p h (b:n), computed from ONE ManzariDafalias::GetStateDependent()
    // call on (mSigma_n, mAlpha_n, mFabric_n, mVoidRatio, mAlpha_in_n). This is
    // the base's own expression, verbatim from ManzariDafalias.cpp:1373 /
    // GetElastoPlasticTangent(:4954) -- the source-true seam, not a proxy. Called
    // ONCE per commit, only with -implex on and -implexGuard on. Not const:
    // GetStateDependent() is not.
    double ladrunoImplexCommittedKp(void);   // Ladruno ADR-92 P2-2

    // The single "win the last write" helper. Called from every constructor
    // (after the base ctor has returned), from revertToStart via initialize(),
    // and from recvSelf. Sets m_Presidual, m_Pmin AND (PR-3) the base's
    // mHonorTolRInME seam -- all three are base-side state that something else
    // may have written first, and all three are re-asserted in exactly one place.
    void applyLadrunoConstants(void);   // Ladruno

    // Per-construction echo (NOT latched -- see ADR 86 section 4.4).
    void echoLadrunoConstants(void);    // Ladruno

    // Ladruno (ADR-93 II.1): re-derive mK/mG/mCe/mCep/mCep_Consistent at
    // p = P_atm with `-pRe` applied. A no-op (early return, no arithmetic) when
    // the request is the default 0.0. Called from initialize() and from
    // getCopy(const char*), the two places a fresh object's initial elastic
    // operator is fixed before any strain has been seen.
    //
    // OBSERVABLE ONLY AT mElastFlag == 1. The vanilla ELASTIC stage drops the
    // sqrt(pn/P_atm) factor outright, so stage 0 has no confinement dependence to
    // floor and this call cannot move it; at stage 1 the initial tangent scales by
    // exactly sqrt((P_atm + pRe)/P_atm) (pinned at 2.000000000 for pRe = 3*P_atm).
    // The long note at the definition in the .cpp has the measurement.
    void refreshInitialElasticOperator(void);   // Ladruno (ADR-93 II.1)

    // Ladruno (ADR-86 PR-3): the three input checks, in one place rather than
    // copied into both full constructors. Called before applyLadrunoConstants().
    void sanitiseLadrunoInputs(int tag);   // Ladruno

    // Ladruno (ADR-86 PR-3): true when this deck's IntScheme actually routes to
    // ManzariDafalias::ModifiedEuler(), the ONE function that reads the
    // mHonorTolRInME seam. On every other scheme `-honorTolR 1` is stored, echoed
    // and wired -- and inert, which is the defect class this ADR exists to fix, so
    // the echo says so. See the dispatch table at the definition.
    bool schemeReachesModifiedEuler(void) const;   // Ladruno
};

// Ladruno WP-104: zero the process-wide IMPL-EX diagnostic ledger
// (`implexRefusals` slots 0-3 and 5, `implexGuards`, `avgImplexError` and its
// commit-round marker) on `wipe`. Defined in LadrunoSANISAND.cpp, where the
// singleton lives in an anonymous namespace; called from
// OPS_clearAllNDMaterial(). Not called by ops.reset()/revertToStart().
void ladrunoSanisandResetImplexGlobals(void);

// Ladruno WP-127 (TIMs F21): the `ladrunoSANISANDReplay` command (Tcl and
// Python). Defined in LadrunoSANISAND.cpp; syntax and output at the definition.
int OPS_LadrunoSANISANDReplay(void);

#endif
