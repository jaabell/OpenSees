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

// Ladruno: CDPM2-grade solid-concrete plastic-damage nDMaterial (3D). See LadrunoConcrete3D.h and
// Ladruno_implementation/31_ladruno_concrete3d_adr.md. classTag 33017.
//
// Written: N. Mora-Bowen (Ladruno), 2026.

#include <LadrunoConcrete3D.h>
#include <LadrunoConcrete3DKernel.h>   // the header-only OpenSees-free CDPM2 kernel
#include <LadrunoMaterialStatus.h>     // LADRUNO_MATERIAL_REFUSED: a failed return map cuts the step (apeGmsh #2617; WP-99 commit latch)
#include <Channel.h>
#include <FEM_ObjectBroker.h>
#include <Information.h>
#include <Parameter.h>
#include <MaterialResponse.h>
#include <Element.h>                   // ops_TheActiveElement->getCharacteristicLength()
#include <OPS_Globals.h>
#include <string.h>
#include <math.h>
#include <elementAPI.h>
#include <LadrunoThreads.h>   // Ladruno WP-259: LadrunoOutputGuard (opserr from a threaded loop)
#include <atomic>             // Ladruno WP-259: the return-map warning budget
#include <limits>             // Ladruno WP-289: the explicit commit's +inf error estimate

using Ladruno::Concrete3D::Params;
using Ladruno::Concrete3D::State;

// WP concrete3d-hang-diagnosis review (minor item): the return-map warning throttle below is a
// process-wide log-volume budget (SRC/material/nD/LadrunoSANISAND.cpp's LadrunoImplexGlobals
// documents the same design for its own refusal throttles: a warning budget is deliberately NOT a
// per-model census, so a leg's running counts are read as deltas, LEDGER_quirks). Reset on `wipe`
// anyway (not on revertToStart/revertToLastCommit -- those rewind the SAME model) so a driver that
// builds, wipes, and rebuilds several models IN ONE PROCESS (measured: apeGmsh live tests, pytest
// modules) does not have an early model's spam silently swallow a later model's real diagnostics --
// same failure mode WP-104 fixed for LadrunoSANISAND's implexRefusals census.
// WP-259: atomic, claimed with fetch_add in integrate(), so threaded instances (the WP-107 / WP-192
// element loops) neither race on it nor overshoot the 20-line budget; serially the printed lines
// and their order are exactly the pre-WP-259 ones. The claim saturates once the budget is spent
// (no fetch_add past 20), so the count cannot wrap on a 32-bit long however many returns fail.
static std::atomic<long> s_returnMapWarnPrinted(0);
// WP-289 (ADR-288 D2): the explicit-commit warning, same budget design (20 lines, then one suppression line).
static std::atomic<long> s_implexFallbackWarnPrinted(0);

void ladrunoConcrete3dResetWarningBudget(void) { s_returnMapWarnPrinted.store(0); s_implexFallbackWarnPrinted.store(0); }

// ===========================================================================
//  OPS parser
//   nDMaterial LadrunoConcrete3D tag? E? nu? fc? ft? Gf? Gc?
//       <-e e? | -kupfer ratio?> <-Df Df?> <-As As?> <-rho rho?>
//       <-hardening qh0? Hp?> <-ductility Ah? Bh? Ch? Dh?>
//       <-lch lch?> <-autoRegularization>
//       <-tensionLaw bilinear|exp> <-epsFc epsFc? | -gcLegacy> <-flowPotential cdpm2|legacy>
//       <-compressionDrive cdpm2|legacy> <-tcTemper proj|none> <-subIncr deterministic|adaptive|refuse> <-deadThreshold omega?|-noDead> <-verbose>
//       <-implex | -implexControl tol? tmin?>
//  (fc, ft are POSITIVE magnitudes; compression is negative in the model.)
//  Gf = tensile fracture energy (CDPM2 bilinear law, wf = 4.444 Gf/ft, regularized as wf/lch);
//  Gc = PHYSICAL compressive fracture energy per unit area (eps_fc calibrated so that uniaxial compression
//  dissipates Gc post-peak over lch) unless -epsFc gives the raw CDPM2 eps_fc directly.
// ===========================================================================
void* OPS_LadrunoConcrete3D(void)
{
  if (OPS_GetNumRemainingInputArgs() < 7) {
    opserr << "WARNING: insufficient args\n";
    opserr << "Want: nDMaterial LadrunoConcrete3D tag? E? nu? fc? ft? Gf? Gc? "
           << "<-e e? | -kupfer ratio?> <-Df Df?> <-As As?> <-rho rho?> "
           << "<-hardening qh0? Hp?> <-ductility Ah? Bh? Ch? Dh?> <-lch lch?> <-autoRegularization> "
           << "<-implex | -implexControl tol? tmin?> <-eta eta?> <-ctTemper none|alphat|proj> <-hoop K? <-hoopFy fy?>> "
           << "<-tensionLaw bilinear|exp> <-epsFc epsFc? | -gcLegacy> <-flowPotential cdpm2|legacy> "
           << "<-compressionDrive cdpm2|legacy> <-tcTemper proj|none> <-verbose>\n";
    return 0;
  }

  int tag;
  int numData = 1;
  if (OPS_GetIntInput(&numData, &tag) < 0) {
    opserr << "WARNING invalid LadrunoConcrete3D tag\n";
    return 0;
  }

  double d6[6];
  numData = 6;
  if (OPS_GetDoubleInput(&numData, d6) < 0) {
    opserr << "WARNING invalid LadrunoConcrete3D E nu fc ft Gf Gc\n";
    return 0;
  }
  double E = d6[0], nu = d6[1], fc = d6[2], ft = d6[3], Gf = d6[4], Gc = d6[5];

  // defaults (oracle make_material / ADR 6): e from Kupfer 1.16; CDPM2 published ductility table
  double ecc = -1.0;            // <0 => derive from Kupfer ratio below
  double kupfer = 1.16;
  bool haveE = false;
  // B3 (WP concrete3d-damage-drive): CDPM2's published defaults Df = 0.85, Hp = 0.01 (Grassl 2013 Sec.5; the
  // pre-B3 fork used Df = 1.0, Hp = 0.5 — reachable with -Df 1.0 -hardening 0.3 0.5). The ductility defaults
  // Ah..Dh are CDPM2's (they reproduce the Kupfer uniaxial peak strain, -2.20 vs -2.19 mm/m).
  double Df = 0.85, As = 2.0, rho = 0.0;
  double qh0 = 0.3, Hp = 0.01, Ah = 0.08, Bh = 0.003, Ch = 2.0, Dh = 1.0e-6;
  double lch = 1.0;
  bool autoReg = false;
  bool implex = false;
  double eta = 0.0;
  int ctTemper = 0;            // P2h compression->tension damage temper: 0=none 1=alphat 2=proj
  double hoopK = 0.0;          // P5 confined-fiber (BeamFiber view): passive hoop confining stiffness
  double hoopFy = 1.0e30;      //                                     hoop yield (caps the confining pressure)
  int tensionLaw = 1;          // CDPM2 bilinear (Grassl 2013 Eq.58) — DEFAULT since WP concrete3d-oracle-diagnosis
  double epsFcUser = 0.0;      // >0: raw CDPM2 eps_fc (bypasses Gc); 0: Gc is the physical compressive energy
  int flowPotential = 1;       // B1: full CDPM2 plastic potential (Eq.22-29) — DEFAULT; 0 = legacy v1 flow
  int compDrive = 1;           // B2: CDPM2 compressive damage drive (Eq.47-49/53/55) — DEFAULT; 0 = legacy
  bool verbose = false;        // B2: -verbose return-map diagnostics
  int subIncrMode = 0;         // return-map sub-incrementation: 0 deterministic (DEFAULT), 1 adaptive
  double omegaDead = 0.998;    // dead-point threshold on the committed damage: a point with omega_t (omega_c) >= this is a fully open crack (crushed)
  int tcTemper = 2;            // PV20: tension->compression damage temper — proj DEFAULT; 0 = none (literal CDPM2)
  bool eagerTangent = false;   // WP-260c2 test switch: form the tangent in every trial (the pre-WP path)
  bool implexControl = false;  // WP-289 (ADR-288 D4): -implexControl tol tmin = the trial-time companion + the error rule
  double implexTol = 0.05, implexTmin = 0.0;
  int implexTestFallback = 0;  // WP-289 test hook: every k-th deferred commit falls back to the explicit commit

  while (OPS_GetNumRemainingInputArgs() > 0) {
    const char* flag = OPS_GetString();
    if (strcmp(flag, "-e") == 0) {
      numData = 1;
      if (OPS_GetDoubleInput(&numData, &ecc) < 0) { opserr << "WARNING LadrunoConcrete3D: -e wants e\n"; return 0; }
      haveE = true;
    }
    else if (strcmp(flag, "-kupfer") == 0) {
      numData = 1;
      if (OPS_GetDoubleInput(&numData, &kupfer) < 0) { opserr << "WARNING LadrunoConcrete3D: -kupfer wants fcc/fc\n"; return 0; }
    }
    else if (strcmp(flag, "-Df") == 0) {
      numData = 1;
      if (OPS_GetDoubleInput(&numData, &Df) < 0) { opserr << "WARNING LadrunoConcrete3D: -Df wants Df\n"; return 0; }
    }
    else if (strcmp(flag, "-As") == 0) {
      numData = 1;
      if (OPS_GetDoubleInput(&numData, &As) < 0) { opserr << "WARNING LadrunoConcrete3D: -As wants As\n"; return 0; }
    }
    else if (strcmp(flag, "-rho") == 0) {
      numData = 1;
      if (OPS_GetDoubleInput(&numData, &rho) < 0) { opserr << "WARNING LadrunoConcrete3D: -rho wants rho\n"; return 0; }
    }
    else if (strcmp(flag, "-hardening") == 0) {
      double h[2]; numData = 2;
      if (OPS_GetDoubleInput(&numData, h) < 0) { opserr << "WARNING LadrunoConcrete3D: -hardening wants qh0 Hp\n"; return 0; }
      qh0 = h[0]; Hp = h[1];
    }
    else if (strcmp(flag, "-ductility") == 0) {
      double h[4]; numData = 4;
      if (OPS_GetDoubleInput(&numData, h) < 0) { opserr << "WARNING LadrunoConcrete3D: -ductility wants Ah Bh Ch Dh\n"; return 0; }
      Ah = h[0]; Bh = h[1]; Ch = h[2]; Dh = h[3];
    }
    else if (strcmp(flag, "-lch") == 0) {
      numData = 1;
      if (OPS_GetDoubleInput(&numData, &lch) < 0 || lch <= 0.0) { opserr << "WARNING LadrunoConcrete3D: -lch wants lch > 0\n"; return 0; }
    }
    else if (strcmp(flag, "-autoRegularization") == 0) {
      autoReg = true;
    }
    else if (strcmp(flag, "-implex") == 0) {
      implex = true;
    }
    else if (strcmp(flag, "-implexControl") == 0) {
      // ADR-288 D4: IMPL-EX with the implicit companion in EVERY trial (the pre-WP-289 path) plus ASDConcrete3D's error
      // rule: the trial refuses when max|omega_impl - omega~| > tol while dt >= tmin * dt0 (dt0 = the first step's dt),
      // and when the companion fails. Every refusal is at the trial, where the step cut recovers. Implies -implex.
      double t2[2]; numData = 2;
      if (OPS_GetNumRemainingInputArgs() < 2 || OPS_GetDoubleInput(&numData, t2) < 0 || !(t2[0] > 0.0) || t2[1] < 0.0) {
        opserr << "WARNING LadrunoConcrete3D: -implexControl wants tol > 0 and tmin >= 0\n"; return 0; }
      implex = true; implexControl = true; implexTol = t2[0]; implexTmin = t2[1];
    }
    else if (strcmp(flag, "-implexTestFallback") == 0) {
      numData = 1;
      if (OPS_GetIntInput(&numData, &implexTestFallback) < 0 || implexTestFallback < 0) {
        opserr << "WARNING LadrunoConcrete3D: -implexTestFallback wants k >= 0\n"; return 0; }
    }
    else if (strcmp(flag, "-eta") == 0) {
      numData = 1;
      if (OPS_GetDoubleInput(&numData, &eta) < 0 || eta < 0.0) { opserr << "WARNING LadrunoConcrete3D: -eta wants eta >= 0\n"; return 0; }
    }
    else if (strcmp(flag, "-ctTemper") == 0) {
      const char* mode = OPS_GetString();
      if      (strcmp(mode, "none") == 0)   ctTemper = 0;
      else if (strcmp(mode, "alphat") == 0) ctTemper = 1;
      else if (strcmp(mode, "proj") == 0)   ctTemper = 2;
      else { opserr << "WARNING LadrunoConcrete3D: -ctTemper wants {none|alphat|proj}\n"; return 0; }
    }
    else if (strcmp(flag, "-hoop") == 0) {
      // P5 confined-fiber view (§4.6): the passive transverse-steel hoop stiffness. Used ONLY by the
      // BeamFiber view (getCopy("BeamFiber"), e.g. fibers of an NDFiberSection3d); inert for the solid
      // 3D / plane views. Optional yield via a separate -hoopFy (default = no yield).
      numData = 1;
      if (OPS_GetDoubleInput(&numData, &hoopK) < 0 || hoopK < 0.0) { opserr << "WARNING LadrunoConcrete3D: -hoop wants K >= 0\n"; return 0; }
    }
    else if (strcmp(flag, "-tensionLaw") == 0) {
      const char* law = OPS_GetString();
      if      (strcmp(law, "bilinear") == 0) tensionLaw = 1;
      else if (strcmp(law, "exp") == 0 || strcmp(law, "exponential") == 0) tensionLaw = 0;
      else { opserr << "WARNING LadrunoConcrete3D: -tensionLaw wants {bilinear|exp}\n"; return 0; }
    }
    else if (strcmp(flag, "-compressionDrive") == 0) {
      const char* cd = OPS_GetString();
      if      (strcmp(cd, "cdpm2") == 0)  compDrive = 1;
      else if (strcmp(cd, "legacy") == 0) compDrive = 0;
      else { opserr << "WARNING LadrunoConcrete3D: -compressionDrive wants {cdpm2|legacy}\n"; return 0; }
    }
    else if (strcmp(flag, "-verbose") == 0) {
      verbose = true;
    }
    else if (strcmp(flag, "-tcTemper") == 0) {
      const char* tc = OPS_GetString();
      if      (strcmp(tc, "proj") == 0) tcTemper = 2;
      else if (strcmp(tc, "none") == 0) tcTemper = 0;
      else { opserr << "WARNING LadrunoConcrete3D: -tcTemper wants {proj|none}\n"; return 0; }
    }
    else if (strcmp(flag, "-subIncr") == 0) {
      const char* sm = OPS_GetString();
      if      (strcmp(sm, "deterministic") == 0) subIncrMode = 0;
      else if (strcmp(sm, "adaptive") == 0)      subIncrMode = 1;
      else if (strcmp(sm, "refuse") == 0)        subIncrMode = 2;
      else { opserr << "WARNING LadrunoConcrete3D: -subIncr wants {deterministic|adaptive|refuse}\n"; return 0; }
    }
    else if (strcmp(flag, "-deadThreshold") == 0) {
      // committed damage at or above which the point is treated as dead: the tensile part of the effective stress is
      // carried elastically (no plastic flow from tension), a crushed point is frozen. Restricted to [0.99, 1): below 0.99 a
      // point that still carries >= 1 % of its strength would be frozen (a 0.6 threshold froze a crushed point at 40 % of
      // its strength in the review probe). -noDead disables the treatment (A/B knob, reproduces the pre-treatment runaway).
      if (OPS_GetNumRemainingInputArgs() < 1) { opserr << "WARNING LadrunoConcrete3D: -deadThreshold wants omega in [0.99, 1)\n"; return 0; }
      int one = 1; double v = 0.0;
      if (OPS_GetDoubleInput(&one, &v) != 0 || !(v >= 0.99 && v < 1.0)) {
        opserr << "WARNING LadrunoConcrete3D: -deadThreshold wants a committed-damage value in [0.99, 1) (default 0.998); "
               << "use -noDead to disable the dead-point treatment\n"; return 0; }
      omegaDead = v;
    }
    else if (strcmp(flag, "-noDead") == 0) {
      omegaDead = 2.0;      // > 1: no committed damage ever reaches it (the dead-point treatment is off)
    }
    else if (strcmp(flag, "-flowPotential") == 0) {
      const char* fp = OPS_GetString();
      if      (strcmp(fp, "cdpm2") == 0)  flowPotential = 1;
      else if (strcmp(fp, "legacy") == 0) flowPotential = 0;
      else { opserr << "WARNING LadrunoConcrete3D: -flowPotential wants {cdpm2|legacy}\n"; return 0; }
    }
    else if (strcmp(flag, "-gcLegacy") == 0) {
      epsFcUser = -1.0;        // legacy eps_fc = Gc/(fc*lch) at the CURRENT lch (Gc is NOT an energy)
    }
    else if (strcmp(flag, "-epsFc") == 0) {
      numData = 1;
      if (OPS_GetDoubleInput(&numData, &epsFcUser) < 0 || epsFcUser <= 0.0) { opserr << "WARNING LadrunoConcrete3D: -epsFc wants eps_fc > 0\n"; return 0; }
    }
    else if (strcmp(flag, "-eagerTangent") == 0) {
      eagerTangent = true;
    }
    else if (strcmp(flag, "-hoopFy") == 0) {
      numData = 1;
      if (OPS_GetDoubleInput(&numData, &hoopFy) < 0 || hoopFy <= 0.0) { opserr << "WARNING LadrunoConcrete3D: -hoopFy wants fy > 0\n"; return 0; }
    }
    else {
      opserr << "WARNING LadrunoConcrete3D: unknown option '" << flag << "'\n";
      return 0;
    }
  }

  // ---- foot-gun guards (the kernel ASSUMES valid params; reject at the boundary) ----
  if (E <= 0.0)                      { opserr << "WARNING LadrunoConcrete3D: E must be > 0\n"; return 0; }
  if (nu < 0.0 || nu >= 0.5)         { opserr << "WARNING LadrunoConcrete3D: nu must be in [0,0.5)\n"; return 0; }
  if (fc <= 0.0 || ft <= 0.0)        { opserr << "WARNING LadrunoConcrete3D: fc, ft must be > 0 (POSITIVE magnitudes)\n"; return 0; }
  if (ft >= fc)                      { opserr << "WARNING LadrunoConcrete3D: need ft < fc (m0 = 3(fc^2-ft^2)/(fc ft) e/(e+1) > 0)\n"; return 0; }
  if (Gf <= 0.0 || Gc <= 0.0)        { opserr << "WARNING LadrunoConcrete3D: Gf, Gc must be > 0\n"; return 0; }
  if (As < 1.0)                      { opserr << "WARNING LadrunoConcrete3D: As must be >= 1 (ductility amplitude)\n"; return 0; }
  if (flowPotential == 1 && Df <= 0.5) { opserr << "WARNING LadrunoConcrete3D: -Df must be > 0.5 with the CDPM2 plastic potential (B_g contains ln(2Df-1)); use -flowPotential legacy for Df <= 0.5\n"; return 0; }
  if (kupfer <= 1.0)                 { opserr << "WARNING LadrunoConcrete3D: -kupfer fcc/fc must be > 1\n"; return 0; }

  if (!haveE)
    ecc = Ladruno::Concrete3D::eccentricityFromKupfer(fc, ft, kupfer);   // (0.5,1] by construction
  if (!(ecc > 0.5 && ecc <= 1.0)) {
    opserr << "WARNING LadrunoConcrete3D: eccentricity e=" << ecc << " must be in (0.5, 1]\n";
    return 0;
  }

  // The CDPM2 consistent tangent is NON-SYMMETRIC (non-associated flow, and ~2% even associated
  // from the semi-implicit theta-freeze) — a symmetric solver will under-converge or diverge.
  // The Tier-2 IMPL-EX secant (-implex) is the degraded-elastic D_dam(w~):C0 — symmetric-part SPD on
  // SINGLE-SIGN principal states (so a symmetric solver works there) but it can lose definiteness on
  // mixed-sign high-omega states (a tension crack carrying lateral compression); an unsymmetric solver
  // is the safe default in both tiers.
  if (implex)
    opserr << "LadrunoConcrete3D (tag " << tag << "): -implex (Tier-2) — the secant is the degraded-elastic "
           << "D_dam(w~):C0, symmetric-part SPD on single-sign states; an unsymmetric solver is still "
           << "the safe default (mixed-sign high-omega can lose definiteness). "
           << (implexControl ? "-implexControl: the implicit companion runs in every trial and the trial refuses on "
                               "the IMPL-EX error rule.\n"
                             : "The implicit companion runs once per step, at commit; a companion that fails there "
                               "commits the extrapolated state (counted in \"implexFallbacks\"), never a refusal.\n");
  else
    opserr << "LadrunoConcrete3D (tag " << tag << "): the consistent tangent is NON-SYMMETRIC; "
           << "use an unsymmetric solver (e.g. `system FullGeneral` or `system UmfPack`).\n";

  // Duvaut-Lions viscoplastic relaxation (-eta): relaxes the inviscid plastic return toward the elastic
  // trial by beta = dt/(eta+dt) (eta in TIME units; dt = ops_Dt). eta=0 (or no time increment) => inviscid,
  // byte-identical to Tier-1. v1 applies -eta in the Tier-1 path only; under -implex the implicit solve
  // stays inviscid (the -eta + -implex composition is deferred — warn).
  if (eta > 0.0 && implex)
    opserr << "LadrunoConcrete3D (tag " << tag << "): -eta with -implex — the Duvaut-Lions relaxation is "
           << "applied to the Tier-1 implicit path only; the IMPL-EX extrapolation runs INVISCID (the "
           << "combined mode is not yet validated).\n";
  else if (eta > 0.0)
    opserr << "LadrunoConcrete3D (tag " << tag << "): -eta = " << eta << " (Duvaut-Lions, Tier-1) — relaxes "
           << "with beta = dt/(eta+dt); needs a positive time increment (transient or pseudo-time), else inviscid.\n";

  // P2h compression->tension damage temper (-ctTemper): shields the tensile damage history during
  // compression so a subsequent tension reload is not pre-damaged to ~0 (literal CDPM2, the default
  // 'none', does pre-damage it). 'alphat' (w_t=1-alpha_c) keeps both monotonic backbones exact;
  // 'proj' (tensile-stress-projected plastic-strain fraction) lightly softens the tension backbone.
  if (ctTemper == 1)
    opserr << "LadrunoConcrete3D (tag " << tag << "): -ctTemper alphat — compression->tension damage "
           << "coupling tempered by w_t = 1 - alpha_c (tension restored after compression).\n";
  else if (ctTemper == 2)
    opserr << "LadrunoConcrete3D (tag " << tag << "): -ctTemper proj — compression->tension damage "
           << "coupling tempered by the tensile-stress-projected plastic-strain fraction.\n";

  if (hoopK > 0.0) {
    opserr << "LadrunoConcrete3D (tag " << tag << "): -hoop K=" << hoopK << (hoopFy < 1.0e29 ? "" : " (no yield)")
           << " — confined-fiber view (§4.6); active only through getCopy(\"BeamFiber\") (e.g. NDFiberSection3d).\n";
    if (implex || eta > 0.0)
      opserr << "LadrunoConcrete3D (tag " << tag << "): the confined-fiber (BeamFiber) view runs Tier-1 implicit "
             << "ONLY — -implex / -eta are INERT in this view (the 3D / plane views still use them).\n";
  }

  if (tcTemper == 0)
    opserr << "LadrunoConcrete3D (tag " << tag << "): -tcTemper none - literal CDPM2 Eq.47/48: the crack-opening plastic "
           << "strain and the hardened crack stress feed the compressive damage history (a cracked strut softens early).\n";
  if (compDrive == 0)
    opserr << "LadrunoConcrete3D (tag " << tag << "): -compressionDrive legacy - the pre-B2 drive (-sigma_min vs fc): "
           << "under confinement the nominal stress drops from fcc to fc at damage onset.\n";
  if (flowPotential == 0)
    opserr << "LadrunoConcrete3D (tag " << tag << "): -flowPotential legacy - the pre-B1 always-dilatant flow "
           << "(no compactive cap normal; hydrostatic/confined compression returns less robust; the sub-incrementation + rescue chain apply to this flow too).\n";
  if (tensionLaw == 0)
    opserr << "LadrunoConcrete3D (tag " << tag << "): -tensionLaw exp — LEGACY exponential tensile softening "
           << "(dissipates more than Gf; the CDPM2 bilinear law is the default).\n";
  if (epsFcUser > 0.0)
    opserr << "LadrunoConcrete3D (tag " << tag << "): -epsFc " << epsFcUser << " — raw CDPM2 compressive "
           << "softening strain; Gc is IGNORED (not an energy in this mode).\n";
  else if (epsFcUser < 0.0)
    opserr << "LadrunoConcrete3D (tag " << tag << "): -gcLegacy - eps_fc = Gc/(fc*lch) (pre-2026-09 mapping; "
           << "the element then dissipates ~an order of magnitude more than Gc in compression).\n";

  NDMaterial* mat = new LadrunoConcrete3D(tag, E, nu, fc, ft, Gf, Gc, ecc, Df, As,
                                          qh0, Hp, Ah, Bh, Ch, Dh, rho, lch, autoReg, implex, eta, ctTemper,
                                          hoopK, hoopFy, LadrunoConcrete3D::DIM_3D, tensionLaw, epsFcUser,
                                          flowPotential, compDrive, verbose, tcTemper, subIncrMode, omegaDead,
                                          eagerTangent);
  if (mat == 0) {
    opserr << "WARNING LadrunoConcrete3D: failed to allocate material\n";
    return 0;
  }
  static_cast<LadrunoConcrete3D*>(mat)->setImplexOptions(implexControl, implexTol, implexTmin, implexTestFallback);
  return mat;
}

// ===========================================================================
//  constructors / destructor
// ===========================================================================
LadrunoConcrete3D::LadrunoConcrete3D()
  : NDMaterial(0, ND_TAG_LadrunoConcrete3D),
    E(0.0), nu(0.0), fc(0.0), ft(0.0), Gf(0.0), Gc(0.0), ecc(0.0), m0(0.0),
    Df(0.0), As(2.0), qh0(0.3), Hp(0.5), Ah(0.08), Bh(0.003), Ch(2.0), Dh(1.0e-6),
    rho(0.0), lchFixed(1.0), autoReg(false), implex(false), eta(0.0), ctTemper(0),
    hoopK(0.0), hoopFy(1.0e30),
    tensionLaw(1), epsFcUser(0.0), flowPotential(1), compDrive(1), verbose(false), tcTemper(2), subIncrMode(0), omegaDead(0.998),
    nSub(0.0), nFail(0.0), nSubStep(0.0), nFailStep(0.0),
    gcTabReady(false), gcLch(-1.0), gcEpsFc(0.0), gcWarned(false),
    dim(DIM_3D), ncomp(6), condense(false), confined(false), cEps22(0.0),
    kp_n(0.0), etmax_n(0.0), kdt1_n(0.0), kdt2_n(0.0), kdc_n(0.0), kdc1_n(0.0), kdc2_n(0.0),
    sigtmax_n(0.0), sigcmax_n(0.0),
    wt_n(0.0), wc_n(0.0), dwt_n(0.0), dwc_n(0.0), dtn_n(0.0),
    kp_t(0.0), etmax_t(0.0), kdt1_t(0.0), kdt2_t(0.0), kdc_t(0.0), kdc1_t(0.0), kdc2_t(0.0),
    sigtmax_t(0.0), sigcmax_t(0.0),
    wt_t(0.0), wc_t(0.0), dwt_t(0.0), dwc_t(0.0), dtn_t(0.0),
    omegaT(0.0), omegaC(0.0), lastStatus(0), trialRefused(false),
    eagerTangent(false), tanValid(true), trialLch(1.0), trialEpsFc(0.0),
    nKernelTrial(0.0), nTanForm(0.0), tanPlan(new Ladruno::Concrete3D::TangentPlan()),
    implexControl(false), implexTol(0.05), implexTmin(0.0), implexTestFallback(0), implexDt0(0.0),
    implexCommitted(false), cmpPending(false), cmpDt(0.0), nImplexFallback(0.0), nImplexCommit(0.0),
    nImplexErrRefusal(0.0), implexErr(0.0), implexErr_t(0.0),
    stressOut(6), strainOut(6), tangentOut(6, 6)
{
  this->setupDim();
  this->revertToStart();
}

LadrunoConcrete3D::LadrunoConcrete3D(int tag, double E_, double nu_, double fc_, double ft_,
                                     double Gf_, double Gc_, double e_, double Df_, double As_,
                                     double qh0_, double Hp_, double Ah_, double Bh_, double Ch_, double Dh_,
                                     double rho_, double lch_, bool autoReg_, bool implex_, double eta_,
                                     int ctTemper_, double hoopK_, double hoopFy_, int dimMode,
                                     int tensionLaw_, double epsFcUser_, int flowPotential_, int compDrive_,
                                     bool verbose_, int tcTemper_, int subIncrMode_, double omegaDead_,
                                     bool eagerTangent_)
  : NDMaterial(tag, ND_TAG_LadrunoConcrete3D),
    E(E_), nu(nu_), fc(fc_), ft(ft_), Gf(Gf_), Gc(Gc_), ecc(e_),
    m0(Ladruno::Concrete3D::m0Of(fc_, ft_, e_)),
    Df(Df_), As(As_), qh0(qh0_), Hp(Hp_), Ah(Ah_), Bh(Bh_), Ch(Ch_), Dh(Dh_),
    rho(rho_), lchFixed(lch_), autoReg(autoReg_), implex(implex_), eta(eta_), ctTemper(ctTemper_),
    hoopK(hoopK_), hoopFy(hoopFy_),
    tensionLaw(tensionLaw_), epsFcUser(epsFcUser_), flowPotential(flowPotential_), compDrive(compDrive_),
    verbose(verbose_), tcTemper(tcTemper_), subIncrMode(subIncrMode_), omegaDead(omegaDead_), nSub(0.0), nFail(0.0), nSubStep(0.0), nFailStep(0.0), gcTabReady(false), gcLch(-1.0),
    gcEpsFc(0.0), gcWarned(false),
    dim(dimMode), ncomp(6), condense(false), confined(false), cEps22(0.0),
    kp_n(0.0), etmax_n(0.0), kdt1_n(0.0), kdt2_n(0.0), kdc_n(0.0), kdc1_n(0.0), kdc2_n(0.0),
    sigtmax_n(0.0), sigcmax_n(0.0),
    wt_n(0.0), wc_n(0.0), dwt_n(0.0), dwc_n(0.0), dtn_n(0.0),
    kp_t(0.0), etmax_t(0.0), kdt1_t(0.0), kdt2_t(0.0), kdc_t(0.0), kdc1_t(0.0), kdc2_t(0.0),
    sigtmax_t(0.0), sigcmax_t(0.0),
    wt_t(0.0), wc_t(0.0), dwt_t(0.0), dwc_t(0.0), dtn_t(0.0),
    omegaT(0.0), omegaC(0.0), lastStatus(0), trialRefused(false),
    eagerTangent(eagerTangent_), tanValid(true), trialLch(lch_), trialEpsFc(0.0),
    nKernelTrial(0.0), nTanForm(0.0), tanPlan(new Ladruno::Concrete3D::TangentPlan()),
    implexControl(false), implexTol(0.05), implexTmin(0.0), implexTestFallback(0), implexDt0(0.0),
    implexCommitted(false), cmpPending(false), cmpDt(0.0), nImplexFallback(0.0), nImplexCommit(0.0),
    nImplexErrRefusal(0.0), implexErr(0.0), implexErr_t(0.0),
    stressOut(6), strainOut(6), tangentOut(6, 6)
{
  this->setupDim();
  this->revertToStart();
}

LadrunoConcrete3D::~LadrunoConcrete3D() { delete tanPlan; }

void LadrunoConcrete3D::setImplexOptions(bool control, double tol, double tmin, int testFallbackEvery)
{
  implexControl = control; implexTol = tol; implexTmin = tmin; implexTestFallback = testFallbackEvery;
}

// ===========================================================================
//  dimensional view setup: reduced-vector order -> full 6-comp tensor index
//  (full ordering 0:00 1:11 2:22 3:01 4:12 5:02; the out-of-plane normal is
//  always index 2, so condensation acts on row/col 2.)
// ===========================================================================
void LadrunoConcrete3D::setupDim(void)
{
  confined = false;
  switch (dim) {
    case DIM_PSTRAIN:    ncomp = 3; { int m[3]={0,1,3};       for(int a=0;a<3;a++) vmap[a]=m[a]; } condense=false; break;
    case DIM_AXISYM:     ncomp = 4; { int m[4]={0,1,2,3};     for(int a=0;a<4;a++) vmap[a]=m[a]; } condense=false; break;
    case DIM_PLATEFIBER: ncomp = 5; { int m[5]={0,1,3,4,5};   for(int a=0;a<5;a++) vmap[a]=m[a]; } condense=true;  break;
    case DIM_PSTRESS:    ncomp = 3; { int m[3]={0,1,3};       for(int a=0;a<3;a++) vmap[a]=m[a]; } condense=true;  break;
    // P5 confined-fiber (BeamFiber): retained {00,01,02} = axial + 2 transverse shears; the lateral
    // block {11,22,12} is condensed by driveConfinedFiber vs the hoop (NOT the sigma_22=0 single-index
    // path => `condense` stays false; `confined` selects the dedicated kernel call in integrate()).
    case DIM_BEAMFIBER:  ncomp = 3; { int m[3]={0,3,5};       for(int a=0;a<3;a++) vmap[a]=m[a]; } condense=false; confined=true; break;
    case DIM_3D:
    default:             ncomp = 6; { int m[6]={0,1,2,3,4,5}; for(int a=0;a<6;a++) vmap[a]=m[a]; } condense=false; break;
  }
  stressOut.resize(ncomp);
  strainOut.resize(ncomp);
  tangentOut.resize(ncomp, ncomp);
}

// Static condensation of the out-of-plane (33, index 2) dof so sigma_22 = 0:
//   Dtan6[I][J] -= Dtan6[I][2] Dtan6[2][J] / Dtan6[2][2].
// Done in the kernel TENSOR convention; since index 2 is a NORMAL component its
// column is unscaled, and column-halving (engineering shear) commutes with this
// rank-1 update, so getTangent halves the shear columns of the condensed matrix.
void LadrunoConcrete3D::condenseTangent(void)
{
  double d22 = Dtan6[2][2];
  if (fabs(d22) < 1.0e-300) return;
  double col[6], row[6];
  for (int i = 0; i < 6; i++) { col[i] = Dtan6[i][2]; row[i] = Dtan6[2][i]; }
  for (int I = 0; I < 6; I++)
    for (int J = 0; J < 6; J++)
      Dtan6[I][J] -= col[I]*row[J]/d22;
}

// ===========================================================================
//  parameter pack + the kernel call
// ===========================================================================
// Ladruno WP-260c2: the Params of a trial, from the members and the (lch, eps_fc) the trial resolved. integrate() and
// the lazy tangent both build it here, so they see the same Params bit for bit.
void LadrunoConcrete3D::fillParams(Params& p, double lch, double epsFc) const
{
  p.E = E; p.nu = nu; p.rho = rho;
  p.fc = fc; p.ft = ft;
  p.e = ecc; p.m0 = m0;
  p.Gf = Gf; p.Gc = Gc;
  p.Df = Df; p.As = As;
  p.qh0 = qh0; p.Hp = Hp; p.Ah = Ah; p.Bh = Bh; p.Ch = Ch; p.Dh = Dh;
  p.eta = eta; p.implex = implex;                 // Tier-1 (default, +Duvaut-Lions -eta) / Tier-2 IMPL-EX (-implex)
  p.ctTemper = ctTemper;                          // P2h compression->tension damage temper (none/alphat/proj)
  p.lch = lch; p.lch_ref = lch;
  p.tensionLaw = tensionLaw;                      // CDPM2 bilinear (default) / legacy exponential
  p.flowPotential = flowPotential;                // B1: CDPM2 Eq.22-29 potential (default) / legacy v1 flow
  p.maxSubIncr = 10;   // B1 sub-incrementation (bounded by maxSubAttempts) for BOTH flows: legacy gets it too (#877 follow-up), it only engages after a direct-return failure
  p.compDrive = compDrive;                        // B2: CDPM2 compressive damage drive (default) / legacy
  p.subIncrMode = subIncrMode;                    // deterministic (0, default) / adaptive (1) sub-incrementation
  p.omegaDead = omegaDead;                        // dead-point threshold (tension cutoff on the plastic flow / crushed freeze)
  p.tcTemper = tcTemper;                          // PV20: tension->compression damage temper (proj default / none)
  p.epsFc = epsFc;                                // -epsFc, or Gc (physical energy) -> eps_fc at this lch
}

void LadrunoConcrete3D::fillCommitted(State& in) const
{
  for (int i = 0; i < 6; i++) { in.eps[i] = eps_n[i]; in.sig[i] = sig_n[i]; in.sigEff[i] = sigEff_n[i]; }
  in.kp = kp_n; in.et_max = etmax_n;
  in.kdt1 = kdt1_n; in.kdt2 = kdt2_n;
  in.kdc = kdc_n; in.kdc1 = kdc1_n; in.kdc2 = kdc2_n;
  in.sigtMax = sigtmax_n; in.sigcMax = sigcmax_n;     // P2g monotone drive history (no-heal cyclic damage)
  in.eqc = eqc_n; in.etPrev = etp_n;                  // B2 CDPM2 compressive drive history
  // IMPL-EX committed bookkeeping (the extrapolation source); harmless when !implex
  in.wt = wt_n; in.wc = wc_n; in.dwt = dwt_n; in.dwc = dwc_n; in.dt_n = dtn_n;
  for (int i = 0; i < 6; i++) in.depl[i] = depl_n[i];
}

void LadrunoConcrete3D::absorbKernelOut(const State& out)
{
  for (int i = 0; i < 6; i++) sigEff6[i] = out.sigEff[i];
  kp_t = out.kp; etmax_t = out.et_max;
  kdt1_t = out.kdt1; kdt2_t = out.kdt2;
  kdc_t = out.kdc; kdc1_t = out.kdc1; kdc2_t = out.kdc2;
  sigtmax_t = out.sigtMax; sigcmax_t = out.sigcMax;   // P2g monotone drive history
  eqc_t = out.eqc; etp_t = out.etPrev;                // B2 compressive drive history
  // trial IMPL-EX bookkeeping (committed on commitState)
  wt_t = out.wt; wc_t = out.wc; dwt_t = out.dwt; dwc_t = out.dwc; dtn_t = out.dt_n;
  for (int i = 0; i < 6; i++) depl_t[i] = out.depl[i];
}

void LadrunoConcrete3D::noteReturnStatus(int subInfo)
{
  // B2 diagnostics: count sub-incremented rescues and FINAL failures; warn only on a FINAL failure (the
  // elastic-trial fallback), rate-limited across ALL instances unless -verbose (the L&W beam printed 572k lines).
  //
  // WP concrete3d-hang-diagnosis review (defect 1): this per-call message reports the KERNEL's own
  // return-map outcome for THIS integrate() call, which is NOT necessarily the material's final word --
  // the condensed (PlaneStress/PlateFiber) sigma_22 Newton in setTrialStrain calls integrate() up to 30
  // times per trial, and an early failing call there can still be superseded by a later converging one.
  // So this message must not claim "step-cut": whether the STEP is actually cut is decided once, by
  // setTrialStrain's return value (see below), not by every intermediate kernel call.
  if (subInfo >= 2) { nSub += 1.0; nSubStep += 1.0; }
  if (lastStatus != 0) {
    nFail += 1.0; nFailStep += 1.0;
    // WP-259: one atomic claim k (the old count) replaces the check-then-increment; k < 20 prints and
    // k + 1 == 20 prints the suppression line, which is the serial sequence exactly. A spent budget
    // is not claimed again (saturation: nothing prints past 20 either way). -verbose never touches
    // the budget, as before. One LadrunoOutputGuard holds both lines, so under threads the
    // suppression line directly follows the 20th warning.
    long k = 0;
    if (!verbose) {
      k = s_returnMapWarnPrinted.load(std::memory_order_relaxed);
      if (k < 20) k = s_returnMapWarnPrinted.fetch_add(1);
    }
    if (verbose || k < 20) {
      LadrunoOutputGuard ladrunoOut;
      opserr << "WARNING LadrunoConcrete3D: return map did not converge (tag "
             << this->getTag() << ") - elastic-trial fallback this call\n";
      if (!verbose && k + 1 == 20)
        opserr << "WARNING LadrunoConcrete3D: further return-map warnings suppressed (use -verbose, or "
               << "getResponse \"returnFailures\" / \"substeps\" per material point)\n";
    }
  }
}

int LadrunoConcrete3D::integrate(bool doTangent)
{
  // crack-band: lch from the active element (mesh-objective) when -autoRegularization is on,
  // else the fixed -lch the input was calibrated for.
  double lch = lchFixed;
  if (autoReg && ops_TheActiveElement != 0) {
    double l = ops_TheActiveElement->getCharacteristicLength();
    if (l > 0.0) lch = l;
  }
  const double epsFc = this->compressiveEpsFc(lch);   // -epsFc, or Gc (physical energy) -> eps_fc at this lch
  Params p;
  this->fillParams(p, lch, epsFc);
  State in;
  this->fillCommitted(in);

  // current time increment: the IMPL-EX extrapolation ratio r = dt/dt_n (-implex) AND the Duvaut-Lions
  // relaxation factor beta = dt/(eta+dt) (-eta) both read it (ASDConcrete3D uses the same global).
  // Ignored when neither -implex nor -eta is active (inviscid Tier-1).
  double dt = ops_Dt;
  if (implex && !implexCommitted) implexDt0 = dt;   // WP-289: -implexControl's tmin reference (ASD's dtime_0)

  // WP-260c2: remember the trial's Params inputs (the lazy tangent rebuilds Params from them, so it never reads
  // ops_TheActiveElement again), and decide whether this trial defers its tangent.
  trialLch = lch; trialEpsFc = epsFc;
  nKernelTrial += 1.0;
  const bool lazy = doTangent && !eagerTangent && !condense && !confined;

  // WP-289 (ADR-288 D1): the deferred IMPL-EX trial. The reported stress and secant come from the committed state alone,
  // so the trial runs no return map: it records the strain and dt the companion will need, and commitState runs the
  // companion there. The trial (_t) internals keep their values until then; omegaT/omegaC report the extrapolated
  // damage during the trial (recorders, which run after the commit, see the companion's). A CRUSHED point takes
  // returnMap's crushed branch below (no return map either) and commits as before.
  if (this->implexDeferred() && in.wc < p.omegaDead) {
    lastStatus = Ladruno::Concrete3D::implexDeferredTrial(p, strain6, in, dt, stress6, Dtan6, doTangent,
                                                          lazy ? tanPlan : nullptr, &omegaT, &omegaC);
    for (int i = 0; i < 6; i++) cmpStrain[i] = strain6[i];
    cmpDt = dt; cmpPending = true;
    if (lazy) tanValid = false;
    else if (doTangent) { tanValid = true; nTanForm += 1.0; }
    return lastStatus;
  }
  cmpPending = false;

  State out;
  double sigEffImpl[6];
  if (confined) {
    // P5 confined-fiber view: the axial (retained {00,01,02}) strain is imposed in strain6; the lateral
    // block {11,22,12} is condensed by a nested Newton vs the passive hoop spring (§4.6). driveConfinedFiber
    // overwrites strain6[{1,2,4}] with the converged lateral strains + writes the NOMINAL stress + the
    // condensed tangent on the retained comps. omegaT/omegaC (recorders) = the implicit damage in out.
    lastStatus = Ladruno::Concrete3D::driveConfinedFiber(p, strain6, in, out, stress6, sigEffImpl, Dtan6,
                                                         doTangent, hoopK, hoopFy, dt);
    omegaT = out.wt; omegaC = out.wc;
  } else {
    lastStatus = Ladruno::Concrete3D::returnMap(p, strain6, in, out, stress6, sigEffImpl, Dtan6,
                                                doTangent, dt, /*hardening=*/true, &omegaT, &omegaC,
                                                lazy ? tanPlan : nullptr);
  }
  if (lazy) tanValid = false;
  else if (doTangent) { tanValid = true; nTanForm += 1.0; }

  this->absorbKernelOut(out);
  this->noteReturnStatus(out.subInfo);
  // WP-289 (ADR-288 D3/D4): the trial-time companion's IMPL-EX error (max |omega_impl - omega~|; 0 on a crushed point),
  // and -implexControl's rule: refuse the trial when it exceeds tol while dt >= tmin dt0 (ASDConcrete3D's
  // -implexControl). Checked after noteReturnStatus, so an error refusal is not counted as a return failure.
  if (implex && !confined) {
    implexErr_t = 0.0;
    if (in.wc < p.omegaDead) {
      double wtX = 0.0, wcX = 0.0;
      Ladruno::Concrete3D::implexDamageX(Ladruno::Concrete3D::implexRatio(p, in, dt), in, wtX, wcX);
      const double et = fabs(omegaT - wtX), ec = fabs(omegaC - wcX);
      implexErr_t = et > ec ? et : ec;
    }
    if (implexControl && lastStatus == 0 && implexErr_t > implexTol && dt >= implexTmin * implexDt0) {
      lastStatus = 3;
      nImplexErrRefusal += 1.0;
    }
  }
  return lastStatus;
}

// WP-289 (ADR-288 D1-D3): the deferred commit. Runs the implicit companion once, from the committed state to the strain
// and dt the last trial recorded, with that trial's Params (its lch / eps_fc: ops_TheActiveElement is not this element's
// at commit). The companion is a pure function of those inputs, so wherever it converges the committed state is the one
// the pre-WP-289 trial-time companion produced, bit for bit. A failed companion (every -subIncr rung) commits the
// extrapolated state instead (implexExplicitCommit): counted, warned on a budget, error estimate +inf. Never refuses.
int LadrunoConcrete3D::commitImplexCompanion(void)
{
  Params p;
  this->fillParams(p, trialLch, trialEpsFc);
  State in;
  this->fillCommitted(in);
  State out;
  double sig[6], sigE[6], D[6][6], wtI = 0.0, wcI = 0.0;
  int st = Ladruno::Concrete3D::returnMap(p, cmpStrain, in, out, sig, sigE, D, false, cmpDt, /*hardening=*/true,
                                          &wtI, &wcI);
  nImplexCommit += 1.0;
  if (implexTestFallback > 0 && fmod(nImplexCommit, (double)implexTestFallback) == 0.0) st = 2;   // test hook
  if (out.subInfo >= 2) { nSub += 1.0; nSubStep += 1.0; }
  double wtX = 0.0, wcX = 0.0;
  if (st == 0) {
    this->absorbKernelOut(out);
    omegaT = wtI; omegaC = wcI;
    Ladruno::Concrete3D::implexDamageX(Ladruno::Concrete3D::implexRatio(p, in, cmpDt), in, wtX, wcX);
    const double et = fabs(wtI - wtX), ec = fabs(wcI - wcX);
    implexErr = et > ec ? et : ec;
  } else {
    Ladruno::Concrete3D::implexExplicitCommit(p, cmpStrain, in, cmpDt, out, &wtX, &wcX);
    this->absorbKernelOut(out);
    omegaT = wtX; omegaC = wcX;
    nImplexFallback += 1.0;
    implexErr = std::numeric_limits<double>::infinity();
    long k = 0;
    if (!verbose) {
      k = s_implexFallbackWarnPrinted.load(std::memory_order_relaxed);
      if (k < 20) k = s_implexFallbackWarnPrinted.fetch_add(1);
    }
    if (verbose || k < 20) {
      LadrunoOutputGuard ladrunoOut;
      opserr << "WARNING LadrunoConcrete3D: IMPL-EX companion did not converge at commit (tag " << this->getTag()
             << ") - explicit commit (the extrapolated state the step used is committed)\n";
      if (!verbose && k + 1 == 20)
        opserr << "WARNING LadrunoConcrete3D: further explicit-commit warnings suppressed (use -verbose, or "
               << "getResponse \"implexFallbacks\" per material point)\n";
    }
  }
  implexErr_t = implexErr;
  cmpPending = false;
  return 0;
}

// apeGmsh #2617 (#2602 route 2): the code setTrialStrain hands its element. A failed integrate()
// for the returned state (the one call on the 3D / plane-strain / confined paths; the LAST pass of the
// plane-stress loop, rule B below) means that state is the off-surface elastic predictor, not an
// integrated increment, so the step must be cut. Before this, setTrialStrain always returned 0: the
// residual jumped wherever a Gauss point flipped between a converged return and the trial stress, and
// the #2602 corbel's softening peak moved by +-15% with the BLAS rounding. The kernel's +2 is not
// passed through, because DisplacementControl and LoadControl refuse only `< 0` and LadrunoBrick only
// the exact sentinel (LadrunoMaterialStatus.h); a positive code is swallowed. integrate() writes only
// the trial (_t) buffers, so the committed state is untouched and revertToLastCommit restarts clean.
static inline int concrete3DTrialCode(bool failed)
{
  return failed ? LADRUNO_MATERIAL_REFUSED : 0;
}

// ===========================================================================
//  strain interface (element passes ENGINEERING shear; kernel wants TENSOR shear)
//
//  The element vector is the reduced view; map it into the full 6-comp tensor
//  strain (the kernel is always 3D). Components NOT in vmap are zero (e.g. eps_22
//  in plane strain, the transverse shears in 2D); for condensed modes (PlaneStress
//  / PlateFiber) eps_22 is an internal unknown solved so sigma_22 = 0 — preserve
//  its running value as the Newton starting guess.
// ===========================================================================
// WP concrete3d-hang-diagnosis review, defect 1 (CRITICAL): setTrialStrain used to `return 0`
// unconditionally on every path, no matter what lastStatus said -- so a return-map failure never
// reached the element (LadrunoBrick's own `== LADRUNO_MATERIAL_REFUSED` check was dead code for this
// material) and commitState() copied the elastic-trial fallback into the committed state as if it
// were a converged answer. Measured (review probe_absorb.cpp): one wild failing increment committed
// into an already-cracked point gives a NOMINAL stress of hundreds of MPa at fc=30 and an effective
// stress over a GPa -- an absorbing garbage state that then poisons every subsequent small, ordinary
// step at that Gauss point. Every path below now reports LADRUNO_MATERIAL_REFUSED (ADR-86b's ONE
// "I did not integrate this increment" sentinel) whenever the material could not actually produce a
// converged answer, so the caller (element) can propagate it and the analysis can cut the step --
// exactly what the (now corrected) warning text in integrate() says happens.
int LadrunoConcrete3D::setTrialStrain(const Vector& e)
{
  if (confined) {
    // P5 confined-fiber (BeamFiber): retained {00,01,02} from the element; seed the condensed lateral
    // block {11,22,12} from the committed strain (warm start for the inner Newton, which lives inside
    // driveConfinedFiber). One integrate() does the whole nested lateral solve + the condensed tangent.
    strain6[1] = eps_n[1]; strain6[2] = eps_n[2]; strain6[4] = eps_n[4];
    for (int a = 0; a < ncomp; a++) {
      int full = vmap[a];
      double val = e(a);
      if (full >= 3) val *= 0.5;        // engineering -> tensor shear
      strain6[full] = val;
    }
    trialRefused = (this->integrate(true) != 0);
    return concrete3DTrialCode(trialRefused);
  }

  double eps22 = strain6[2];
  for (int i = 0; i < 6; i++) strain6[i] = 0.0;
  if (condense) strain6[2] = eps22;

  for (int a = 0; a < ncomp; a++) {
    int full = vmap[a];
    double val = e(a);
    if (full >= 3) val *= 0.5;          // engineering -> tensor shear
    strain6[full] = val;
  }

  if (!condense) {
    trialRefused = (this->integrate(true) != 0);
    return concrete3DTrialCode(trialRefused);
  }

  // enforce sigma_22 = 0: Newton on eps_22 (= strain6[2]); dSNPO sec 9.2.3. The
  // CDPM2 tangent can soften/lose definiteness post-peak (snap-back) — guard the
  // pivot and warn rather than diverge silently.
  // Refusal rule B (maintainer ruling on apeGmsh #2602, 2026-10-29): the call refuses when the LAST
  // pass's return map failed, or when the loop exits with sigma_22 unconverged (maxIt, or a near-zero
  // pivot with sigma_22 != 0). Earlier passes are iterates on eps_22: a failed one does not make a
  // converged final state bad, so it is not counted (the review of #1038 measured that counting them
  // refuses ~4x as many plane-stress trials and makes the refusal depend on the warm start).
  bool lastFailed = false;
  bool s22Converged = false;
  const int maxIt = 30;
  for (int it = 0; it < maxIt; it++) {
    lastFailed = (this->integrate(true) != 0);
    double d22 = Dtan6[2][2];
    double smag = 0.0;
    for (int i = 0; i < 6; i++) smag += stress6[i]*stress6[i];
    smag = sqrt(smag);
    double tol22 = 1.0e-9 * (smag > 1.0 ? smag : 1.0);
    if (fabs(stress6[2]) <= tol22) { s22Converged = true; break; }
    if (fabs(d22) < 1.0e-300) {        // a near-zero pivot with sigma_22 != 0: unconverged, refuse
      LadrunoOutputGuard ladrunoOut;   // WP-259: opserr is shared under threads
      opserr << "WARNING LadrunoConcrete3D: sigma_22 condensation pivot vanished (tag "
             << this->getTag() << ", |s22|=" << fabs(stress6[2]) << ")\n";
      break;
    }
    strain6[2] -= stress6[2] / d22;
    if (it == maxIt - 1) {
      LadrunoOutputGuard ladrunoOut;   // WP-259
      opserr << "WARNING LadrunoConcrete3D: sigma_22 condensation did not converge (tag "
             << this->getTag() << ", |s22|=" << fabs(stress6[2]) << ")\n";
    }
  }
  this->condenseTangent();
  // #877 x #1038 reconciliation (r4 merge): refusal rule B is the base truth -- the call refuses when the
  // LAST pass's return map failed or sigma_22 is still unconverged. #877 used to warn-and-accept a
  // sigma_22 miss (deferring it to WP-141 P1a); ladruno's merged #1038/rule B decided otherwise, so the
  // miss refuses here, and commitState's WP-99 latch refuses exactly the trials this code refused
  // (trialRefused), so a host that drops the code cannot commit them either.
  trialRefused = (lastFailed || !s22Converged);
  return concrete3DTrialCode(trialRefused);
}

int LadrunoConcrete3D::setTrialStrain(const Vector& v, const Vector&) { return this->setTrialStrain(v); }

int LadrunoConcrete3D::setTrialStrainIncr(const Vector& v)
{
  Vector ne(ncomp);
  for (int a = 0; a < ncomp; a++) {
    int full = vmap[a];
    double cur = (full >= 3) ? 2.0 * strain6[full] : strain6[full];   // tensor -> engineering
    ne(a) = cur + v(a);
  }
  return this->setTrialStrain(ne);
}

int LadrunoConcrete3D::setTrialStrainIncr(const Vector& v, const Vector&) { return this->setTrialStrainIncr(v); }

// ===========================================================================
//  responses
// ===========================================================================
const Vector& LadrunoConcrete3D::getStress(void)
{
  for (int a = 0; a < ncomp; a++) stressOut(a) = stress6[vmap[a]];   // true tensor stress == engineering
  return stressOut;
}

double LadrunoConcrete3D::getStressZZ(void)
{
  // plane strain drops sigma_zz from getStress(); it lives in stress6[2]
  if (dim == DIM_PSTRAIN)
    return stress6[2];
  return NDMaterial::getStressZZ();   // NaN = not applicable
}

// WP-289 (#1257, ADR-31 §4.4 R3): the committed EFFECTIVE stress sigma_eff. The material's plastic strain is
// eps - C^-1 : sigma_eff, so its elastic strain is C^-1 : sigma_eff, not C^-1 : sigma (the nominal stress is shrunk by the
// damage, and under IMPL-EX it is the explicit extrapolation). Under the deferred IMPL-EX this is the companion's return
// (or the explicit commit's sig_bar_x, consistent with the plastic strain that commit advanced). Read it after commitState.
int LadrunoConcrete3D::getElasticStrainStress(Vector& s)
{
  if (s.Size() != ncomp) return -1;
  for (int a = 0; a < ncomp; a++) s(a) = sigEff_n[vmap[a]];
  return 0;
}

const Vector& LadrunoConcrete3D::getStrain(void)
{
  for (int a = 0; a < ncomp; a++) {
    int full = vmap[a];
    strainOut(a) = (full >= 3) ? 2.0 * strain6[full] : strain6[full];  // tensor -> engineering shear
  }
  return strainOut;
}

const Matrix& LadrunoConcrete3D::getTangent(void)
{
  // Ladruno WP-260c2: a trial that deferred its tangent forms it here, once, from what the trial recorded (tanPlan +
  // the trial's Params inputs): a pure function of that record -- no return map, no committed state, no global --
  // so it is the tangent the eager trial formed, bit for bit, and a second request returns the same bits.
  if (!tanValid) {
    Params p;
    this->fillParams(p, trialLch, trialEpsFc);
    Ladruno::Concrete3D::planTangent(p, *tanPlan, Dtan6);
    tanValid = true;
    nTanForm += 1.0;
  }
  // kernel tangent is in the TENSOR convention (dsig_ij = 2G deps_ij); the element wants
  // d(sigma)/d(engineering strain), so the shear COLUMNS (deps_eng = 2 deps_tensor) are halved.
  // For condensed modes Dtan6 is already statically condensed (sigma_22 = 0) by setTrialStrain.
  for (int a = 0; a < ncomp; a++)
    for (int b = 0; b < ncomp; b++) {
      int fb = vmap[b];
      tangentOut(a, b) = (fb < 3) ? Dtan6[vmap[a]][fb] : 0.5 * Dtan6[vmap[a]][fb];
    }
  return tangentOut;
}

const Matrix& LadrunoConcrete3D::getInitialTangent(void)
{
  Params p;
  p.E = E; p.nu = nu;
  double Cel[6][6];
  Ladruno::Concrete3D::elasticC(p, Cel);
  // condensed views (PlaneStress / PlateFiber) get the proper plane-stress elastic
  // modulus as K0 (the rank-1 33-condensation of the isotropic C) — a correct initial
  // stiffness matters for the softening-fragile Newton path.
  if (condense) {
    double d22 = Cel[2][2];
    if (fabs(d22) > 1.0e-300) {
      double col[6], rw[6];
      for (int i = 0; i < 6; i++) { col[i] = Cel[i][2]; rw[i] = Cel[2][i]; }
      for (int I = 0; I < 6; I++)
        for (int J = 0; J < 6; J++) Cel[I][J] -= col[I]*rw[J]/d22;
    }
  } else if (confined) {
    // P5 BeamFiber: condense the elastic C over the lateral block {11,22,12}. At eps_lat=0 the hoop is
    // slack (hoopStiffness=0), so K0 is the free-reduction BeamFiber elastic stiffness on {00,01,02}.
    const int L[3] = {1, 2, 4};
    double Kll[3][3];
    for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) Kll[i][j] = Cel[L[i]][L[j]];
    double Tmat[3][6];
    for (int k = 0; k < 6; k++) {
      double rhs[3] = { Cel[L[0]][k], Cel[L[1]][k], Cel[L[2]][k] }, tcol[3];
      if (!Ladruno::Concrete3D::solve3(Kll, rhs, tcol)) { tcol[0]=tcol[1]=tcol[2]=0.0; }
      for (int i = 0; i < 3; i++) Tmat[i][k] = tcol[i];
    }
    double Ccond[6][6];
    for (int i = 0; i < 6; i++) for (int j = 0; j < 6; j++) {
      double v = Cel[i][j];
      for (int a = 0; a < 3; a++) v -= Cel[i][L[a]]*Tmat[a][j];
      Ccond[i][j] = v;
    }
    for (int i = 0; i < 6; i++) for (int j = 0; j < 6; j++) Cel[i][j] = Ccond[i][j];
  }
  for (int a = 0; a < ncomp; a++)
    for (int b = 0; b < ncomp; b++) {
      int fb = vmap[b];
      tangentOut(a, b) = (fb < 3) ? Cel[vmap[a]][fb] : 0.5 * Cel[vmap[a]][fb];
    }
  return tangentOut;
}

// ===========================================================================
//  state cycle
// ===========================================================================
int LadrunoConcrete3D::commitState(void)
{
  // WP concrete3d-hang-diagnosis review, defect 1 (CRITICAL) + the WP-99 commit-time refusal seam
  // (ADR-86b, LadrunoMaterialStatus.h): a trial the return map could not integrate (lastStatus != 0 --
  // already reported to the element as LADRUNO_MATERIAL_REFUSED by setTrialStrain above) must NEVER
  // be committed. Baking the elastic-trial fallback in here unconditionally is exactly the "absorbing
  // garbage state" the review's probe_absorb.cpp demonstrated: one wild failing increment committed
  // into an already-cracked point produced a nominal stress of hundreds of MPa (fc=30) and an
  // effective stress over a GPa, which then poisoned every ordinary small step at that Gauss point
  // afterward. Restore the trial buffers to the last GOOD committed state (so a caller that ignores
  // the return code -- e.g. LadrunoBrick's own C3a hourglass-shadow probes, or a stock element --
  // still sees a self-consistent material) and declare the refusal via ladrunoNoteCommitRefusal() so
  // Domain::commit() fails the WHOLE step even on an element that drops setTrialStrain's return code
  // (the WP-99 measurement on LadrunoSANISAND: without the declaration, two stacked stdBrick under
  // `algorithm Linear` ran 20 more accepted steps with the starved element frozen as a rigid
  // inclusion, analyze() == 0 throughout).
  // r4 merge: the latch refuses exactly what setTrialStrain refused (trialRefused: rule B, incl. a
  // sigma_22 miss) plus any failed kernel call left in lastStatus.
  if (lastStatus != 0 || trialRefused) {
    ladrunoNoteCommitRefusal();
    this->revertToLastCommit();
    lastStatus = 0; trialRefused = false;
    return LADRUNO_MATERIAL_REFUSED;
  }
  // WP-289 (ADR-288): the deferred IMPL-EX companion runs here, once, and never refuses (D2). The refusal above is the
  // WP-99 latch of a TRIAL refusal (a non-finite explicit stress, a sigma_22 miss), which the trial already reported.
  if (this->implexDeferred() && cmpPending) this->commitImplexCompanion();
  else if (implex) implexErr = implexErr_t;
  implexCommitted = true;

  for (int i = 0; i < 6; i++) { eps_n[i] = strain6[i]; sig_n[i] = stress6[i]; sigEff_n[i] = sigEff6[i]; }
  kp_n = kp_t; etmax_n = etmax_t;
  kdt1_n = kdt1_t; kdt2_n = kdt2_t;
  kdc_n = kdc_t; kdc1_n = kdc1_t; kdc2_n = kdc2_t;
  sigtmax_n = sigtmax_t; sigcmax_n = sigcmax_t;   // P2g monotone drive history
  eqc_n = eqc_t; etp_n = etp_t;                   // B2 compressive drive history
  if (verbose && (nSubStep > 0.0 || nFailStep > 0.0)) {
    LadrunoOutputGuard ladrunoOut;   // WP-259: the commit loop threads (stdBrick, ASDShellQ4)
    opserr << "LadrunoConcrete3D (tag " << this->getTag() << ") commit: " << nSubStep
           << " sub-incremented returns, " << nFailStep << " final return failures since the last commit\n";
  }
  nSubStep = nFailStep = 0.0;
  wt_n = wt_t; wc_n = wc_t; dwt_n = dwt_t; dwc_n = dwc_t; dtn_n = dtn_t;
  for (int i = 0; i < 6; i++) depl_n[i] = depl_t[i];
  cEps22 = strain6[2];               // converged out-of-plane strain (condensed modes)
  return 0;
}

int LadrunoConcrete3D::revertToLastCommit(void)
{
  // restore the trial buffers to the committed state (a re-issued setTrialStrain overwrites them)
  for (int i = 0; i < 6; i++) { strain6[i] = eps_n[i]; stress6[i] = sig_n[i]; sigEff6[i] = sigEff_n[i]; }
  if (condense) strain6[2] = cEps22;
  kp_t = kp_n; etmax_t = etmax_n;
  kdt1_t = kdt1_n; kdt2_t = kdt2_n;
  kdc_t = kdc_n; kdc1_t = kdc1_n; kdc2_t = kdc2_n;
  sigtmax_t = sigtmax_n; sigcmax_t = sigcmax_n;   // P2g monotone drive history
  eqc_t = eqc_n; etp_t = etp_n;                   // B2
  wt_t = wt_n; wc_t = wc_n; dwt_t = dwt_n; dwc_t = dwc_n; dtn_t = dtn_n;
  for (int i = 0; i < 6; i++) depl_t[i] = depl_n[i];
  omegaT = 0.0; omegaC = 0.0;
  lastStatus = 0; trialRefused = false;    // review #877 minor 4: a reverted trial's refusal must not survive into the next commitState()
  cmpPending = false; implexErr_t = implexErr;   // WP-289: a reverted trial's companion inputs are discarded
  Params p; p.E = E; p.nu = nu;
  Ladruno::Concrete3D::elasticC(p, Dtan6);
  if (condense) this->condenseTangent();
  tanValid = true;                         // WP-260c2: the elastic tangent above is the current one
  return 0;
}

int LadrunoConcrete3D::revertToStart(void)
{
  for (int i = 0; i < 6; i++) {
    eps_n[i] = 0.0; sig_n[i] = 0.0; sigEff_n[i] = 0.0;
    strain6[i] = 0.0; stress6[i] = 0.0; sigEff6[i] = 0.0;
    depl_n[i] = 0.0; depl_t[i] = 0.0;
  }
  kp_n = 0.0; etmax_n = 0.0; kdt1_n = 0.0; kdt2_n = 0.0; kdc_n = 0.0; kdc1_n = 0.0; kdc2_n = 0.0;
  kp_t = 0.0; etmax_t = 0.0; kdt1_t = 0.0; kdt2_t = 0.0; kdc_t = 0.0; kdc1_t = 0.0; kdc2_t = 0.0;
  sigtmax_n = sigcmax_n = sigtmax_t = sigcmax_t = 0.0;   // P2g monotone drive history
  eqc_n = etp_n = eqc_t = etp_t = 0.0;                   // B2 compressive drive history
  wt_n = wc_n = dwt_n = dwc_n = dtn_n = 0.0;
  wt_t = wc_t = dwt_t = dwc_t = dtn_t = 0.0;
  omegaT = 0.0; omegaC = 0.0; lastStatus = 0; trialRefused = false;
  cEps22 = 0.0;
  for (int i = 0; i < 6; i++) cmpStrain[i] = 0.0;   // WP-289
  cmpDt = 0.0; cmpPending = false; implexDt0 = 0.0; implexCommitted = false; implexErr = implexErr_t = 0.0;
  Params p; p.E = E; p.nu = nu;
  Ladruno::Concrete3D::elasticC(p, Dtan6);
  if (condense) this->condenseTangent();
  tanValid = true;                         // WP-260c2
  return 0;
}

const char* LadrunoConcrete3D::getType(void) const
{
  switch (dim) {
    case DIM_PSTRAIN:    return "PlaneStrain";
    case DIM_AXISYM:     return "AxiSymmetric";
    case DIM_PLATEFIBER: return "PlateFiber";
    case DIM_PSTRESS:    return "PlaneStress";
    case DIM_BEAMFIBER:  return "BeamFiber";
    default:             return "ThreeDimensional";
  }
}

// ===========================================================================
//  copies
// ===========================================================================
// Gc-energy table (WP concrete3d-oracle-diagnosis): built ONCE (lazily, on the first copy / integrate) —
// g(eps_fc) is lch-independent — and handed to every copy so the GPs never rebuild it (~0.2 s per build).
void LadrunoConcrete3D::ensureGcTable(void)
{
  if (gcTabReady || epsFcUser != 0.0 || E <= 0.0) return;
  Params p;
  p.E = E; p.nu = nu; p.rho = rho; p.fc = fc; p.ft = ft; p.e = ecc; p.m0 = m0;
  p.Gf = Gf; p.Gc = Gc; p.Df = Df; p.As = As;
  p.qh0 = qh0; p.Hp = Hp; p.Ah = Ah; p.Bh = Bh; p.Ch = Ch; p.Dh = Dh;
  p.ctTemper = ctTemper; p.tensionLaw = tensionLaw; p.lch = lchFixed; p.lch_ref = lchFixed;
  p.flowPotential = flowPotential; p.maxSubIncr = 10; p.subIncrMode = subIncrMode;   // both flows (#877 follow-up)
  p.omegaDead = omegaDead;
  p.compDrive = compDrive;
  Ladruno::Concrete3D::calibrateEpsFcTable(p, gcEfc, gcG);
  gcTabReady = true;
}

double LadrunoConcrete3D::compressiveEpsFc(double lch)
{
  if (epsFcUser > 0.0) return epsFcUser;
  if (epsFcUser < 0.0) return 0.0;                 // -gcLegacy: the kernel's own Gc/(fc*lch) (byte-identical)
  this->ensureGcTable();
  if (lch != gcLch) {
    int st = 0;
    gcEpsFc = Ladruno::Concrete3D::epsFcFromGc(gcEfc, gcG, Gc, lch, &st);
    gcLch = lch;
    if (st != 0 && !gcWarned) {
      LadrunoOutputGuard ladrunoOut;   // WP-259: reached from integrate() on a worker
      opserr << "WARNING LadrunoConcrete3D (tag " << this->getTag() << "): Gc/lch = " << Gc / lch
             << " is " << (st < 0 ? "BELOW" : "ABOVE") << " the calibrated range [" << gcG[0] << ", "
             << gcG[7] << "] (energy per unit volume); eps_fc clamped to " << gcEpsFc
             << (st < 0 ? " — the element is too large for this Gc (compressive snap-back limit)" : "") << "\n";
      gcWarned = true;
    }
  }
  return gcEpsFc;
}

NDMaterial* LadrunoConcrete3D::getCopy(void)
{
  this->ensureGcTable();
  LadrunoConcrete3D* c = new LadrunoConcrete3D(this->getTag(), E, nu, fc, ft, Gf, Gc, ecc, Df, As,
                               qh0, Hp, Ah, Bh, Ch, Dh, rho, lchFixed, autoReg, implex, eta, ctTemper,
                               hoopK, hoopFy, dim, tensionLaw, epsFcUser, flowPotential, compDrive, verbose,
                               tcTemper, subIncrMode, omegaDead, eagerTangent);
  for (int k = 0; k < 8; k++) { c->gcEfc[k] = gcEfc[k]; c->gcG[k] = gcG[k]; }
  c->gcTabReady = gcTabReady;
  c->setImplexOptions(implexControl, implexTol, implexTmin, implexTestFallback);   // WP-289
  return c;
}

NDMaterial* LadrunoConcrete3D::getCopy(const char* type)
{
  int d = -1;
  if      (strcmp(type, "ThreeDimensional") == 0 || strcmp(type, "3D") == 0)            d = DIM_3D;
  else if (strcmp(type, "PlaneStrain") == 0 || strcmp(type, "PlaneStrain2D") == 0)      d = DIM_PSTRAIN;
  else if (strcmp(type, "AxiSymmetric") == 0 || strcmp(type, "AxiSymmetric2D") == 0)    d = DIM_AXISYM;
  else if (strcmp(type, "PlateFiber") == 0)                                             d = DIM_PLATEFIBER;
  else if (strcmp(type, "PlaneStress") == 0 || strcmp(type, "PlaneStress2D") == 0)      d = DIM_PSTRESS;
  else if (strcmp(type, "BeamFiber") == 0)                                              d = DIM_BEAMFIBER;

  if (d < 0)
    return NDMaterial::getCopy(type);   // let the base report the unsupported type

  this->ensureGcTable();
  LadrunoConcrete3D* c = new LadrunoConcrete3D(this->getTag(), E, nu, fc, ft, Gf, Gc, ecc, Df, As,
                               qh0, Hp, Ah, Bh, Ch, Dh, rho, lchFixed, autoReg, implex, eta, ctTemper,
                               hoopK, hoopFy, d, tensionLaw, epsFcUser, flowPotential, compDrive, verbose,
                               tcTemper, subIncrMode, omegaDead, eagerTangent);
  for (int k = 0; k < 8; k++) { c->gcEfc[k] = gcEfc[k]; c->gcG[k] = gcG[k]; }
  c->gcTabReady = gcTabReady;
  c->setImplexOptions(implexControl, implexTol, implexTmin, implexTestFallback);   // WP-289
  return c;
}

// ===========================================================================
//  parallel / serialization (flat Vector — the kernel state is all fixed-size scalars)
// ===========================================================================
static const int LC3D_NDATA = 1 + 18 + 1 + 1 + 25 + 2 + 1 + 1 + 1 + 1 + 11 + 2 + 3 + 16 + 1 + 4 + 1 + 1 + 1
                             + 6;   // WP-289: implexControl, implexTol, implexTmin, implexDt0, implexCommitted, implexErr
// tag +18 params +autoReg +dim +25 state +2 P2g(sigtmax,sigcmax) +cEps22 +implex +eta
// +1 ctTemper(P2h) +IMPL-EX committed(wt,wc,dwt,dwc,dtn + depl[6]) +2 P5 hoop(hoopK,hoopFy)
// +3 (tensionLaw, epsFcUser, gcTabReady) +16 the Gc-energy table (gcEfc[8], gcG[8]) +1 flowPotential (B1)

int LadrunoConcrete3D::sendSelf(int commitTag, Channel& theChannel)
{
  static Vector data(LC3D_NDATA);
  int c = 0;
  data(c++) = this->getTag();
  data(c++) = E; data(c++) = nu; data(c++) = fc; data(c++) = ft; data(c++) = Gf; data(c++) = Gc;
  data(c++) = ecc; data(c++) = m0; data(c++) = Df; data(c++) = As;
  data(c++) = qh0; data(c++) = Hp; data(c++) = Ah; data(c++) = Bh; data(c++) = Ch; data(c++) = Dh;
  data(c++) = rho; data(c++) = lchFixed;
  data(c++) = autoReg ? 1.0 : 0.0;
  data(c++) = (double)dim;
  for (int i = 0; i < 6; i++) data(c++) = eps_n[i];
  for (int i = 0; i < 6; i++) data(c++) = sig_n[i];
  for (int i = 0; i < 6; i++) data(c++) = sigEff_n[i];
  data(c++) = kp_n; data(c++) = etmax_n;
  data(c++) = kdt1_n; data(c++) = kdt2_n;
  data(c++) = kdc_n; data(c++) = kdc1_n; data(c++) = kdc2_n;
  data(c++) = sigtmax_n; data(c++) = sigcmax_n;   // P2g monotone drive history
  data(c++) = cEps22;
  data(c++) = implex ? 1.0 : 0.0;                 // (WP-260c2: -eagerTangent, a test switch, is not sent)
  data(c++) = eta;
  data(c++) = (double)ctTemper;                    // P2h compression->tension damage temper mode
  data(c++) = wt_n; data(c++) = wc_n; data(c++) = dwt_n; data(c++) = dwc_n; data(c++) = dtn_n;
  for (int i = 0; i < 6; i++) data(c++) = depl_n[i];
  data(c++) = hoopK; data(c++) = hoopFy;           // P5 confined-fiber hoop spring (DIM_BEAMFIBER)
  data(c++) = (double)tensionLaw; data(c++) = epsFcUser; data(c++) = gcTabReady ? 1.0 : 0.0;
  for (int k = 0; k < 8; k++) data(c++) = gcEfc[k];
  for (int k = 0; k < 8; k++) data(c++) = gcG[k];
  data(c++) = (double)flowPotential;
  data(c++) = (double)compDrive; data(c++) = verbose ? 1.0 : 0.0; data(c++) = eqc_n; data(c++) = etp_n;   // B2
  data(c++) = (double)tcTemper;                    // PV20 tension->compression damage temper
  data(c++) = (double)subIncrMode;                 // sub-incrementation mode (deterministic / adaptive)
  data(c++) = omegaDead;                           // dead-point threshold
  data(c++) = implexControl ? 1.0 : 0.0; data(c++) = implexTol; data(c++) = implexTmin;   // WP-289 (ADR-288 D4)
  data(c++) = implexDt0; data(c++) = implexCommitted ? 1.0 : 0.0; data(c++) = implexErr;

  if (theChannel.sendVector(this->getDbTag(), commitTag, data) < 0) {
    opserr << "LadrunoConcrete3D::sendSelf - failed to send vector\n";
    return -1;
  }
  return 0;
}

int LadrunoConcrete3D::recvSelf(int commitTag, Channel& theChannel, FEM_ObjectBroker&)
{
  static Vector data(LC3D_NDATA);
  if (theChannel.recvVector(this->getDbTag(), commitTag, data) < 0) {
    opserr << "LadrunoConcrete3D::recvSelf - failed to recv vector\n";
    return -1;
  }
  int c = 0;
  this->setTag((int)data(c++));
  E = data(c++); nu = data(c++); fc = data(c++); ft = data(c++); Gf = data(c++); Gc = data(c++);
  ecc = data(c++); m0 = data(c++); Df = data(c++); As = data(c++);
  qh0 = data(c++); Hp = data(c++); Ah = data(c++); Bh = data(c++); Ch = data(c++); Dh = data(c++);
  rho = data(c++); lchFixed = data(c++);
  autoReg = (data(c++) != 0.0);
  dim = (int)data(c++);
  for (int i = 0; i < 6; i++) eps_n[i] = data(c++);
  for (int i = 0; i < 6; i++) sig_n[i] = data(c++);
  for (int i = 0; i < 6; i++) sigEff_n[i] = data(c++);
  kp_n = data(c++); etmax_n = data(c++);
  kdt1_n = data(c++); kdt2_n = data(c++);
  kdc_n = data(c++); kdc1_n = data(c++); kdc2_n = data(c++);
  sigtmax_n = data(c++); sigcmax_n = data(c++);   // P2g monotone drive history
  cEps22 = data(c++);
  implex = (data(c++) != 0.0);
  eta = data(c++);
  ctTemper = (int)data(c++);                        // P2h compression->tension damage temper mode
  wt_n = data(c++); wc_n = data(c++); dwt_n = data(c++); dwc_n = data(c++); dtn_n = data(c++);
  for (int i = 0; i < 6; i++) depl_n[i] = data(c++);
  hoopK = data(c++); hoopFy = data(c++);            // P5 confined-fiber hoop spring (DIM_BEAMFIBER)
  tensionLaw = (int)data(c++); epsFcUser = data(c++); gcTabReady = (data(c++) != 0.0);
  for (int k = 0; k < 8; k++) gcEfc[k] = data(c++);
  for (int k = 0; k < 8; k++) gcG[k] = data(c++);
  flowPotential = (int)data(c++);
  compDrive = (int)data(c++); verbose = (data(c++) != 0.0); eqc_n = data(c++); etp_n = data(c++);   // B2
  tcTemper = (int)data(c++);                        // PV20 tension->compression damage temper
  subIncrMode = (int)data(c++);                     // sub-incrementation mode
  omegaDead = data(c++);                            // dead-point threshold
  implexControl = (data(c++) != 0.0); implexTol = data(c++); implexTmin = data(c++);   // WP-289 (ADR-288 D4)
  implexDt0 = data(c++); implexCommitted = (data(c++) != 0.0); implexErr = data(c++);
  gcLch = -1.0; gcWarned = false;

  this->setupDim();             // rebuild vmap/ncomp/condense + resize the return buffers
  this->revertToLastCommit();   // sync trial buffers + tangent to the received committed state
  return 0;
}

// ===========================================================================
//  print
// ===========================================================================
void LadrunoConcrete3D::Print(OPS_Stream& s, int)
{
  s << endln;
  s << "LadrunoConcrete3D (CDPM2-grade solid concrete, 3D)" << endln;
  s << "  tag      : " << this->getTag() << endln;
  s << "  E, nu    : " << E << ", " << nu << endln;
  s << "  fc, ft   : " << fc << ", " << ft << "   (e=" << ecc << ", m0=" << m0 << ")" << endln;
  s << "  Gf, Gc   : " << Gf << ", " << Gc << "   (lch=" << lchFixed
    << (autoReg ? ", auto-regularized" : "") << ")" << endln;
  s << "  Df, As   : " << Df << ", " << As << endln;
  s << "  c-drive  : " << (compDrive == 1 ? "CDPM2 (E kappa_dc vs ft, Eq.47-49/53/55)" : "legacy (-sigma_min vs fc)")
    << "   returns: " << nSub << " sub-incremented, " << nFail << " failed" << endln;
  s << "  tc-temper: " << (tcTemper == 2 ? "proj (crack-opening plastic strain / crack stress shielded from wc)"
                                          : "none (literal CDPM2 Eq.47/48)") << endln;
  s << "  flow     : " << (flowPotential == 1 ? "CDPM2 plastic potential (Eq.22-29), sub-incremented return" : "legacy v1 flow") << endln;
  s << "  tension  : " << (tensionLaw == 1 ? "CDPM2 bilinear (Eq.58, wf = 4.444 Gf/ft)" : "legacy exponential") << endln;
  if (epsFcUser > 0.0) s << "  compr.   : raw eps_fc = " << epsFcUser << " (-epsFc; Gc ignored)" << endln;
  else if (epsFcUser < 0.0) s << "  compr.   : legacy eps_fc = Gc/(fc*lch) (-gcLegacy)" << endln;
  else s << "  compr.   : Gc = physical energy/area; eps_fc(lch=" << gcLch << ") = " << gcEpsFc << endln;
  s << "  harden   : qh0=" << qh0 << " Hp=" << Hp
    << "   ductility Ah=" << Ah << " Bh=" << Bh << " Ch=" << Ch << " Dh=" << Dh << endln;
  s << "  damage   : omega_t=" << omegaT << " omega_c=" << omegaC << "   kappa_p=" << kp_t << endln;
  s << "  rho      : " << rho << endln;
}

// ===========================================================================
//  recordable responses
// ===========================================================================
Response* LadrunoConcrete3D::setResponse(const char** argv, int argc, OPS_Stream& s)
{
  if (argc < 1) return NDMaterial::setResponse(argv, argc, s);
  const char* a = argv[0];

  if (strcmp(a, "stress") == 0 || strcmp(a, "stresses") == 0)
    return new MaterialResponse(this, 1, this->getStress());
  if (strcmp(a, "strain") == 0 || strcmp(a, "strains") == 0)
    return new MaterialResponse(this, 2, this->getStrain());
  if (strcmp(a, "tangent") == 0 || strcmp(a, "Tangent") == 0)
    return new MaterialResponse(this, 3, this->getTangent());
  if (strcmp(a, "effectiveStress") == 0 || strcmp(a, "sigEff") == 0)
    return new MaterialResponse(this, 4, Vector(ncomp));
  if (strcmp(a, "damage") == 0 || strcmp(a, "omega") == 0)
    return new MaterialResponse(this, 5, Vector(2));
  if (strcmp(a, "kappaP") == 0 || strcmp(a, "kappa_p") == 0 || strcmp(a, "kappaPlastic") == 0)
    return new MaterialResponse(this, 6, Vector(1));
  if (strcmp(a, "plasticStrain") == 0 || strcmp(a, "plasticStrains") == 0)
    return new MaterialResponse(this, 7, Vector(ncomp));
  if (strcmp(a, "substeps") == 0)                // B2: returns rescued by sub-incrementation (cumulative)
    return new MaterialResponse(this, 8, Vector(1));
  if (strcmp(a, "returnFailures") == 0)          // B2: FINAL return failures = elastic-trial fallbacks (cumulative)
    return new MaterialResponse(this, 9, Vector(1));
  if (strcmp(a, "tangentForms") == 0)            // WP-260c2: [kernel trials, tangents formed] (cumulative)
    return new MaterialResponse(this, 10, Vector(2));
  if (strcmp(a, "implexFallbacks") == 0)         // WP-289: explicit commits (a failed companion at commit; cumulative)
    return new MaterialResponse(this, 11, Vector(1));
  if (strcmp(a, "implexError") == 0)             // WP-289: max|omega_impl - omega~| of the last commit (+inf = explicit commit)
    return new MaterialResponse(this, 12, Vector(1));
  if (strcmp(a, "implexErrorRefusals") == 0)     // WP-289: -implexControl trial refusals on the error rule (cumulative)
    return new MaterialResponse(this, 13, Vector(1));

  return NDMaterial::setResponse(argv, argc, s);
}

int LadrunoConcrete3D::getResponse(int responseID, Information& matInfo)
{
  switch (responseID) {
    case 1:
      if (matInfo.theVector) *(matInfo.theVector) = this->getStress();
      return 0;
    case 2:
      if (matInfo.theVector) *(matInfo.theVector) = this->getStrain();
      return 0;
    case 3:
      if (matInfo.theMatrix) *(matInfo.theMatrix) = this->getTangent();
      return 0;
    case 4:                                   // effective (undamaged) stress, reduced view
      if (matInfo.theVector) {
        Vector& v = *(matInfo.theVector);
        for (int a = 0; a < ncomp; a++) v(a) = sigEff6[vmap[a]];   // stress unscaled
      }
      return 0;
    case 5:                                   // dual damage [omega_t, omega_c]
      if (matInfo.theVector) {
        Vector& v = *(matInfo.theVector);
        v(0) = omegaT; v(1) = omegaC;
      }
      return 0;
    case 6:                                   // hardening variable kappa_p
      if (matInfo.theVector) (*(matInfo.theVector))(0) = kp_t;
      return 0;
    case 7:                                   // plastic strain eps - C^-1 sigEff (engineering shear, reduced view)
      if (matInfo.theVector) {
        Vector& v = *(matInfo.theVector);
        double epl[6];
        Params p; p.E = E; p.nu = nu;
        Ladruno::Concrete3D::plasticStrain6(sigEff6, strain6, p, epl);
        for (int a = 0; a < ncomp; a++) {
          int full = vmap[a];
          v(a) = (full >= 3) ? 2.0 * epl[full] : epl[full];
        }
      }
      return 0;
    case 8:
      if (matInfo.theVector) (*(matInfo.theVector))(0) = nSub;
      return 0;
    case 9:
      if (matInfo.theVector) (*(matInfo.theVector))(0) = nFail;
      return 0;
    case 10:
      if (matInfo.theVector) { (*(matInfo.theVector))(0) = nKernelTrial; (*(matInfo.theVector))(1) = nTanForm; }
      return 0;
    case 11:
      if (matInfo.theVector) (*(matInfo.theVector))(0) = nImplexFallback;
      return 0;
    case 12:
      if (matInfo.theVector) (*(matInfo.theVector))(0) = implexErr;
      return 0;
    case 13:
      if (matInfo.theVector) (*(matInfo.theVector))(0) = nImplexErrRefusal;
      return 0;
    default:
      return -1;
  }
}
