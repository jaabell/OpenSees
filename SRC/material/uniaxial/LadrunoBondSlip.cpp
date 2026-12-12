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

// Ladruno: 1D bond-slip tau-s UniaxialMaterial. See LadrunoBondSlip.h and
// Ladruno_implementation/20_ladruno_embedded_reinforcement_adr.md (D4).
// Written: N. Mora-Bowen (Ladruno), 2026.

#include <LadrunoBondSlip.h>
#include <Vector.h>
#include <Channel.h>
#include <FEM_ObjectBroker.h>
#include <Information.h>
#include <MaterialResponse.h>
#include <Parameter.h>
#include <OPS_Globals.h>
#include <OPS_Stream.h>
#include <string.h>
#include <math.h>
#include <elementAPI.h>

// ===========================================================================
//  OPS parser
//   uniaxialMaterial LadrunoBondSlip tag tau_max s1 s2 s3 tau_f alpha
//                    <-Gf Gf> <-s0 s0>
//                    <-cyclic> <-cycFric r> <-cycE0 E0> <-implex> <-capTangent r>
//   (the last five: J.A. Abell, ladruño; see LadrunoBondSlip.h)
// ===========================================================================
void* OPS_LadrunoBondSlip(void)
{
  if (OPS_GetNumRemainingInputArgs() < 7) {
    opserr << "WARNING: insufficient args\n"
           << "Want: uniaxialMaterial LadrunoBondSlip tag? tau_max? s1? s2? s3? "
           << "tau_f? alpha? <-Gf Gf?> <-s0 s0?> <-cyclic> <-cycFric r?> <-cycE0 E0?>"
           << " <-implex> <-capTangent r?>\n";
    return 0;
  }

  int tag;
  int numData = 1;
  if (OPS_GetIntInput(&numData, &tag) < 0) {
    opserr << "WARNING invalid LadrunoBondSlip tag\n";
    return 0;
  }

  double d[6];                 // tau_max, s1, s2, s3, tau_f, alpha
  numData = 6;
  if (OPS_GetDoubleInput(&numData, d) < 0) {
    opserr << "WARNING invalid LadrunoBondSlip backbone (tau_max s1 s2 s3 tau_f alpha)\n";
    return 0;
  }

  double Gf = 0.0;             // 0 => use s3 as given; >0 => override s3
  double s0 = 0.0;             // 0 => default 0.1*s1
  bool cyclic = false, implex = false;
  double cycFric = 1.0, cycE0 = 0.0, capTan = 1.0;

  while (OPS_GetNumRemainingInputArgs() > 0) {
    const char* flag = OPS_GetString();
    if (strcmp(flag, "-Gf") == 0) {
      numData = 1;
      if (OPS_GetDoubleInput(&numData, &Gf) < 0) {
        opserr << "WARNING LadrunoBondSlip: -Gf wants a value\n";
        return 0;
      }
    }
    else if (strcmp(flag, "-s0") == 0) {
      numData = 1;
      if (OPS_GetDoubleInput(&numData, &s0) < 0) {
        opserr << "WARNING LadrunoBondSlip: -s0 wants a value\n";
        return 0;
      }
    }
    else if (strcmp(flag, "-cyclic") == 0) {
      cyclic = true;
    }
    else if (strcmp(flag, "-implex") == 0) {
      implex = true;
    }
    else if (strcmp(flag, "-cycFric") == 0 || strcmp(flag, "-cycE0") == 0 ||
             strcmp(flag, "-capTangent") == 0) {
      double v;
      numData = 1;
      if (OPS_GetDoubleInput(&numData, &v) < 0) {
        opserr << "WARNING LadrunoBondSlip: " << flag << " wants a value\n";
        return 0;
      }
      if (strcmp(flag, "-cycFric") == 0) cycFric = v;
      else if (strcmp(flag, "-cycE0") == 0) cycE0 = v;
      else capTan = v;
      if (v < 0.0) {
        opserr << "WARNING LadrunoBondSlip: " << flag << " must be >= 0\n";
        return 0;
      }
    }
    else {
      opserr << "WARNING LadrunoBondSlip: unknown option '" << flag << "'\n";
      return 0;
    }
  }
  if ((cycFric != 1.0 || cycE0 != 0.0) && !cyclic)
    opserr << "WARNING LadrunoBondSlip " << tag << ": -cycFric/-cycE0 have no effect without -cyclic\n";
  if (capTan != 1.0 && !cyclic && !implex)
    opserr << "WARNING LadrunoBondSlip " << tag << ": -capTangent has no effect without -cyclic or -implex\n";

  UniaxialMaterial* m = new LadrunoBondSlip(tag, d[0], d[1], d[2], d[3],
                                            d[4], d[5], Gf, s0);
  if (m == 0) {
    opserr << "WARNING could not create LadrunoBondSlip\n";
    return 0;
  }
  LadrunoBondSlip* b = (LadrunoBondSlip*)m;
  b->setCyclic(cyclic, cycFric, cycE0);
  b->setImplex(implex);
  b->setCapTangent(capTan);
  return m;
}

// ===========================================================================
//  construction
// ===========================================================================
LadrunoBondSlip::LadrunoBondSlip(int tag, double tau_max_, double s1_, double s2_,
                                 double s3_, double tau_f_, double alpha_,
                                 double Gf_, double s0_)
  : UniaxialMaterial(tag, MAT_TAG_LadrunoBondSlip),
    tau_max(tau_max_), s1(s1_), s2(s2_), s3(s3_), tau_f(tau_f_), alpha(alpha_),
    Gf(Gf_), s0(s0_), k0(0.0),
    tau_max_u(tau_max_), s1_u(s1_), s2_u(s2_), s3_u(s3_), tau_f_u(tau_f_), alpha_u(alpha_),
    Gf_u(Gf_), s0_u(s0_), derivedTwice(false), ddmBranchWarned(false),
    Cslip(0.0), Cstress(0.0), CslipMaxAbs(0.0), Cwork(0.0),
    Tslip(0.0), Tstress(0.0), Ttangent(0.0), TslipMaxAbs(0.0), Twork(0.0),
    parameterID(0),
    cyclic(false), implex(false), cycFric(1.0), cycE0_u(0.0), E0(0.0), capTan(1.0),
    CspP(0.0), CspN(0.0), CspPprev(0.0), CspNprev(0.0), Cdt(0.0), Cdiss(0.0), Cdam(0.0), Tdam(0.0),
    TspP(0.0), TspN(0.0), Tdt(0.0), Tdiss(0.0), ddmModeWarned(false), snap(0)
{
  setDerived();
  Ttangent = k0;
}

LadrunoBondSlip::LadrunoBondSlip()
  : UniaxialMaterial(0, MAT_TAG_LadrunoBondSlip),
    tau_max(0.0), s1(1.0), s2(1.0), s3(1.0), tau_f(0.0), alpha(1.0),
    Gf(0.0), s0(0.0), k0(0.0),
    tau_max_u(0.0), s1_u(1.0), s2_u(1.0), s3_u(1.0), tau_f_u(0.0), alpha_u(1.0),
    Gf_u(0.0), s0_u(0.0), derivedTwice(false), ddmBranchWarned(false),
    Cslip(0.0), Cstress(0.0), CslipMaxAbs(0.0), Cwork(0.0),
    Tslip(0.0), Tstress(0.0), Ttangent(0.0), TslipMaxAbs(0.0), Twork(0.0),
    parameterID(0),
    cyclic(false), implex(false), cycFric(1.0), cycE0_u(0.0), E0(0.0), capTan(1.0),
    CspP(0.0), CspN(0.0), CspPprev(0.0), CspNprev(0.0), Cdt(0.0), Cdiss(0.0), Cdam(0.0), Tdam(0.0),
    TspP(0.0), TspN(0.0), Tdt(0.0), Tdiss(0.0), ddmModeWarned(false), snap(0)
{
}

LadrunoBondSlip::~LadrunoBondSlip()
{
  if (snap != 0) delete snap;
}

void LadrunoBondSlip::setCyclic(bool on, double fric, double E0user)
{
  cyclic = on; cycFric = fric; cycE0_u = E0user;
  computeE0();
}

void LadrunoBondSlip::setImplex(bool on) { implex = on; }

void LadrunoBondSlip::setCapTangent(double r) { capTan = r; }

// fill s0 default, k0, and apply the Gf override of s3
// WP-267: LadrunoBondSlipKernel.h::setDerived (double instantiation)
void LadrunoBondSlip::setDerived(void)
{
  // WP-267: derive the effective values from the RAW inputs. At construction the
  // raws are the constructor arguments, so this is the former one pass on them
  // (bit-identical). A getCopy'd instance derives twice (see derivedTwice).
  ladruno_bond_slip::ParamsT<double> p;
  p.tau_max = tau_max_u; p.s1 = s1_u; p.s2 = s2_u; p.s3 = s3_u;
  p.tau_f = tau_f_u; p.alpha = alpha_u; p.Gf = Gf_u; p.s0 = s0_u; p.k0 = 0.0;
  ladruno_bond_slip::setDerived(p);
  if (derivedTwice) ladruno_bond_slip::setDerived(p);
  tau_max = p.tau_max; s1 = p.s1; s2 = p.s2; s3 = p.s3;
  tau_f = p.tau_f; alpha = p.alpha; Gf = p.Gf; s0 = p.s0; k0 = p.k0;
  computeE0();
}

void LadrunoBondSlip::fillKernelParams(ladruno_bond_slip::ParamsT<double>& p) const
{
  p.tau_max = tau_max; p.s1 = s1; p.s2 = s2; p.s3 = s3;
  p.tau_f = tau_f; p.alpha = alpha; p.Gf = Gf; p.s0 = s0;
  p.k0 = k0;
}

// ===========================================================================
//  backbone (a = |slip| >= 0): LadrunoBondSlipKernel.h
// ===========================================================================
double LadrunoBondSlip::envelope(double a) const
{
  ladruno_bond_slip::ParamsT<double> p;
  fillKernelParams(p);
  return ladruno_bond_slip::envelope(p, a);
}

double LadrunoBondSlip::envelopeTangent(double a) const
{
  ladruno_bond_slip::ParamsT<double> p;
  fillKernelParams(p);
  return ladruno_bond_slip::envelopeTangent(p, a);
}

// ===========================================================================
//  state update: backbone on loading past the peak |slip|; inside it, elastic
//  (k0) from the committed point, with |tau| limited to the envelope at the peak
//  (friction slider; since envelope(a) <= k0*a, the path reaches +-peak already
//  on the cap, so it rejoins the backbone without a jump). WP-267: the update
//  lives in LadrunoBondSlipKernel.h::trialState; this is its double
//  instantiation, which performs exactly the operations of the former code.
// ===========================================================================
int LadrunoBondSlip::setTrialStrain(double strain, double)
{
  if (extended()) {
    Tslip = strain;
    trialExtended(strain);           // also Tdiss, Tdam
    Twork = Cwork + 0.5 * (Cstress + Tstress) * (Tslip - Cslip);
    return 0;
  }
  Tslip = strain;
  ladruno_bond_slip::ParamsT<double> p;
  fillKernelParams(p);
  ladruno_bond_slip::StateT<double> C;
  C.slip = Cslip; C.stress = Cstress; C.slipMaxAbs = CslipMaxAbs;
  ladruno_bond_slip::trialState(p, Tslip, C, TslipMaxAbs, Tstress, Ttangent);
  // cumulative bond work per unit interface area, W = ∫ tau ds, accumulated
  // from the committed point by the trapezoidal rule (ADR 20 §10.2b — the
  // PHYSICAL bond energy the embedded element nets against the artificial
  // penalty energy). Path-dependent: committed in commitState.
  Twork = Cwork + 0.5 * (Cstress + Tstress) * (Tslip - Cslip);
  return 0;
}

// ===========================================================================
//  J.A. Abell (ladruño): opt-in -cyclic and -implex (see LadrunoBondSlip.h).
//  Eligehausen, Popov & Bertero (1983), UCB/EERC-83/23: the damaged envelope,
//  the frictional plateau and the reload into the previous peak; damage from
//  the dissipated energy with their exponent law. Oliver, Huespe & Cante
//  (2008), CMAME 197: IMPL-EX.
// ===========================================================================
void LadrunoBondSlip::computeE0(void)
{
  if (cycE0_u > 0.0) { E0 = cycE0_u; return; }
  // area under the backbone from 0 to s3: linear, power law, plateau, softening
  double A = 0.5 * k0 * s0 * s0;
  if (s1 > s0)
    A += tau_max * s1 / (alpha + 1.0) *
         (1.0 - pow(s0 / s1, alpha + 1.0));
  A += tau_max * (s2 - s1);
  A += 0.5 * (tau_max + tau_f) * (s3 - s2);
  E0 = (A > 0.0) ? A : 1.0;
}

double LadrunoBondSlip::damageOf(double diss) const
{
  if (!cyclic || diss <= 0.0 || E0 <= 0.0) return 0.0;
  return 1.0 - exp(-1.2 * pow(diss / E0, 1.1));
}

double LadrunoBondSlip::damageSlope(double diss) const
{
  if (!cyclic || diss <= 0.0 || E0 <= 0.0) return 0.0;
  const double x = diss / E0;
  return 1.32 * pow(x, 0.1) * exp(-1.2 * pow(x, 1.1)) / E0;
}

double LadrunoBondSlip::capValue(double a, double peak, double om, double tfr0,
                                 double& tan, bool& virgin, double& dom, bool& env) const
{
  const double tfr = om * tfr0;
  virgin = (a >= peak);           // as the default model
  env = false;
  if (virgin) {
    if (implex && a > s2) {          // softening: cap held at the (extrapolated) peak
      tan = 0.0;
      env = true;
      dom = envelope(peak > s2 ? peak : s2);
      return om * dom;
    }
    double e = om * envelope(a);
    if (cyclic && tfr > e) {         // friction carried onto a fresh side: it joins
      tan = 0.0;                     // the envelope where that rises above tau_fr
      dom = tfr0;
      return tfr;
    }
    tan = om * envelopeTangent(a);
    env = true;
    dom = envelope(a);
    return e;
  }
  if (!cyclic) {                     // the default slider: cap at the peak stress
    tan = 0.0;
    dom = 0.0;
    return envelope(peak);
  }
  double line = om * envelope(peak) + k0 * (a - peak);
  if (line > tfr) { tan = k0; dom = envelope(peak); return line; }
  tan = 0.0;
  dom = tfr0;
  return tfr;
}

void LadrunoBondSlip::branchAt(double slip, double om, double pP, double pN, double tfr0,
                               Branch& b) const
{
  double tanUp, tanDn, domUp, domDn;
  bool virUp, virDn, envUp, envDn;
  const double up = capValue(slip, pP, om, tfr0, tanUp, virUp, domUp, envUp);
  const double dn = capValue(-slip, pN, om, tfr0, tanDn, virDn, domDn, envDn);   // magnitude

  const double tauStar = Cstress + k0 * (slip - Cslip);
  b.spP = CspP; b.spN = CspN;
  // Without -cyclic, past the peak the bond is on the envelope (the default
  // model). With -cyclic a fresh side starts at max(tau_fr, envelope), so it is
  // reached elastically from the other side's friction: going straight onto it
  // would make the stress jump at a reversal (Newton stalls on such points).
  const bool onUp = cyclic ? (tauStar >= up) : (virUp || tauStar >= up);
  const bool onDn = cyclic ? (tauStar <= -dn) : (virDn || tauStar <= -dn);
  if (onUp) {
    b.tau = up; b.Ts = tanUp; b.Tom = domUp; b.env = envUp;
    if (slip > CspP) b.spP = slip;   // loading: the peak follows the converged slip
  }
  else if (onDn) {
    b.tau = -dn; b.Ts = tanDn; b.Tom = -domDn; b.env = envDn;
    if (-slip > CspN) b.spN = -slip;
  }
  else {
    b.tau = tauStar; b.Ts = k0; b.Tom = 0.0; b.env = false;
  }
}

void LadrunoBondSlip::trialExtended(double slip)
{
  // peaks used in this step (IMPL-EX: extrapolated once in softening)
  double pP = CspP, pN = CspN;
  Tdt = Cdt;
  if (implex) {
    Tdt = ops_Dt;
    double r = (Cdt > 0.0 && Tdt > 0.0) ? Tdt / Cdt : 1.0;
    double eP = CspP + r * (CspP - CspPprev);
    double eN = CspN + r * (CspN - CspNprev);
    if (eP > s2 && eP > pP) pP = eP;
    if (eN > s2 && eN > pN) pN = eN;
  }
  if (!cyclic) {                     // symmetric damage memory, as the default
    double p = (pP > pN) ? pP : pN;
    pP = pN = p;
  }
  double tfr0 = 0.0;                 // friction stress per unit (1 - d)
  if (cyclic) {
    double pk = (pP > pN) ? pP : pN;
    double ratio = envelope(pk < s1 ? pk : s1) / (tau_max > 0.0 ? tau_max : 1.0);
    if (ratio > 1.0) ratio = 1.0;
    tfr0 = cycFric * tau_f * ratio;
  }

  // dissipated = work - recoverable (unloading at k0); zero on elastic steps.
  // The part off the virgin envelope drives the damage.
  const double ds = slip - Cslip;
  Branch b;
  double dd = 0.0, ddTau = 0.0;
  auto evalAt = [&](double om) {
    branchAt(slip, om, pP, pN, tfr0, b);
    dd = 0.5 * (Cstress + b.tau) * ds - (b.tau * b.tau - Cstress * Cstress) / (2.0 * k0);
    ddTau = 0.5 * ds - b.tau / k0;
    return Cdam + ((dd > 0.0 && !b.env) ? dd : 0.0);
  };

  // J.A. Abell (ladruño): the damage is solved with the trial state,
  // om = 1 - d(Edam(om)), so a converged state is in equilibrium with the damage
  // it commits (it used to be the damage of the last committed step, which
  // dropped the stress at commit and made the response depend on the step size).
  // With -implex it stays that of the last committed step.
  const double omC = 1.0 - damageOf(Cdam);
  double om = omC;
  double E = evalAt(om);
  if (cyclic && !implex) {
    double h = om - 1.0 + damageOf(E);           // >= 0 at omC (E >= Cdam)
    if (h > 1.0e-15) {
      double lo = 0.0, hi = omC;                 // h(lo) < 0 <= h(hi)
      for (int it = 0; it < 60 && fabs(h) > 1.0e-15; it++) {
        if (h > 0.0) hi = om; else lo = om;
        const double dE = (dd > 0.0 && !b.env) ? ddTau * b.Tom : 0.0;
        const double hp = 1.0 + damageSlope(E) * dE;
        double next = (hp > 0.0) ? om - h / hp : -1.0;
        if (!(next > lo && next < hi)) next = 0.5 * (lo + hi);   // bisection safeguard
        om = next;
        E = evalAt(om);
        h = om - 1.0 + damageOf(E);
      }
    }
  }

  Tstress = b.tau;
  double tan = b.Ts;
  if (tan == 0.0)
    tan = capTan * k0;               // flat cap: finite pivot (default k0)
  // consistent tangent: + dtau/dom dom/ds, from om = 1 - d(Edam(slip, om))
  if (cyclic && !implex && dd > 0.0 && !b.env && b.Tom != 0.0) {
    const double dp = damageSlope(E);
    const double ddS = 0.5 * (Cstress + b.tau);
    const double den = 1.0 + dp * ddTau * b.Tom;
    if (den > 0.0) tan += b.Tom * (-dp * (ddTau * b.Ts + ddS) / den);
  }
  Ttangent = tan;
  TspP = b.spP; TspN = b.spN;
  if (!cyclic) {
    double p = (TspP > TspN) ? TspP : TspN;
    TspP = TspN = p;
  }
  TslipMaxAbs = (TspP > TspN) ? TspP : TspN;
  Tdiss = Cdiss + (dd > 0.0 ? dd : 0.0);
  Tdam = E;
}

// ===========================================================================
//  commit cycle
// ===========================================================================
int LadrunoBondSlip::commitState(void)
{
  Cslip = Tslip;
  Cstress = Tstress;
  CslipMaxAbs = TslipMaxAbs;
  Cwork = Twork;
  if (extended()) {
    CspPprev = CspP; CspNprev = CspN;
    CspP = TspP; CspN = TspN;
    Cdt = Tdt;
    Cdiss = Tdiss;
    Cdam = Tdam;
  }
  return 0;
}

int LadrunoBondSlip::revertToLastCommit(void)
{
  Tslip = Cslip;
  Tstress = Cstress;
  TslipMaxAbs = CslipMaxAbs;
  Twork = Cwork;
  Ttangent = k0;
  TspP = CspP; TspN = CspN; Tdt = Cdt; Tdiss = Cdiss; Tdam = Cdam;
  return 0;
}

int LadrunoBondSlip::revertToStart(void)
{
  SHV.clear();                       // WP-267: history sensitivities
  Cslip = Cstress = CslipMaxAbs = Cwork = 0.0;
  Tslip = Tstress = TslipMaxAbs = Twork = 0.0;
  CspP = CspN = CspPprev = CspNprev = Cdt = Cdiss = 0.0;
  TspP = TspN = Tdt = Tdiss = 0.0;
  Cdam = Tdam = 0.0;
  Ttangent = k0;
  return 0;
}

UniaxialMaterial* LadrunoBondSlip::getCopy(void)
{
  LadrunoBondSlip* c = new LadrunoBondSlip(this->getTag(), tau_max, s1, s2, s3,
                                           tau_f, alpha, Gf, s0);
  c->Cslip = Cslip; c->Cstress = Cstress; c->CslipMaxAbs = CslipMaxAbs;
  c->Tslip = Tslip; c->Tstress = Tstress; c->TslipMaxAbs = TslipMaxAbs;
  c->Ttangent = Ttangent;
  c->Cwork = Cwork; c->Twork = Twork;
  c->parameterID = parameterID;      // WP-267: DDM
  // the constructor above derived the copy from this instance's EFFECTIVE values
  // (unchanged pre-WP-267 behaviour, kept bit-identical); record what that means
  // in terms of the raws, so updateParameter and the DDM re-derive the same way
  c->tau_max_u = tau_max_u; c->s1_u = s1_u; c->s2_u = s2_u; c->s3_u = s3_u;
  c->tau_f_u = tau_f_u; c->alpha_u = alpha_u; c->Gf_u = Gf_u; c->s0_u = s0_u;
  c->derivedTwice = true;
  c->SHV = SHV;
  c->cyclic = cyclic; c->implex = implex; c->cycFric = cycFric; c->cycE0_u = cycE0_u;
  c->capTan = capTan; c->E0 = E0;
  c->CspP = CspP; c->CspN = CspN; c->CspPprev = CspPprev; c->CspNprev = CspNprev;
  c->Cdt = Cdt; c->Cdiss = Cdiss;
  c->TspP = TspP; c->TspN = TspN; c->Tdt = Tdt; c->Tdiss = Tdiss;
  c->Cdam = Cdam; c->Tdam = Tdam;
  return c;
}

// ===========================================================================
//  serialization:  tag + 8 params + 4 committed state (incl. Cwork) = 13 doubles,
//  then the opt-in modes: cyclic implex cycFric cycE0 capTan and their committed
//  state CspP CspN CspPprev CspNprev Cdt Cdiss = 11 more, Cdam (25 in all)
// ===========================================================================
int LadrunoBondSlip::sendSelf(int commitTag, Channel& theChannel)
{
  static Vector data(25);
  data(0)  = this->getTag();
  data(1)  = tau_max; data(2) = s1; data(3) = s2; data(4) = s3;
  data(5)  = tau_f;   data(6) = alpha; data(7) = Gf; data(8) = s0;
  data(9)  = Cslip;   data(10) = Cstress; data(11) = CslipMaxAbs;
  data(12) = Cwork;
  data(13) = cyclic ? 1.0 : 0.0; data(14) = implex ? 1.0 : 0.0;
  data(15) = cycFric; data(16) = cycE0_u; data(17) = capTan;
  data(18) = CspP; data(19) = CspN; data(20) = CspPprev; data(21) = CspNprev;
  data(22) = Cdt;  data(23) = Cdiss; data(24) = Cdam;
  if (theChannel.sendVector(this->getDbTag(), commitTag, data) < 0) {
    opserr << "LadrunoBondSlip::sendSelf - failed to send\n";
    return -1;
  }
  return 0;
}

int LadrunoBondSlip::recvSelf(int commitTag, Channel& theChannel,
                              FEM_ObjectBroker& theBroker)
{
  static Vector data(25);
  if (theChannel.recvVector(this->getDbTag(), commitTag, data) < 0) {
    opserr << "LadrunoBondSlip::recvSelf - failed to recv\n";
    return -1;
  }
  this->setTag((int)data(0));
  tau_max = data(1); s1 = data(2); s2 = data(3); s3 = data(4);
  tau_f = data(5); alpha = data(6); Gf = data(7); s0 = data(8);
  // WP-267: the raws are not serialized; the sent effective values become the
  // raws (one more derive pass on them, as before WP-267)
  tau_max_u = tau_max; s1_u = s1; s2_u = s2; s3_u = s3;
  tau_f_u = tau_f; alpha_u = alpha; Gf_u = Gf; s0_u = s0;
  derivedTwice = false;
  cyclic = (data(13) != 0.0); implex = (data(14) != 0.0);
  cycFric = data(15); cycE0_u = data(16); capTan = data(17);
  setDerived();
  CspP = data(18); CspN = data(19); CspPprev = data(20); CspNprev = data(21);
  Cdt = data(22); Cdiss = data(23); Cdam = data(24);
  TspP = CspP; TspN = CspN; Tdt = Cdt; Tdiss = Cdiss; Tdam = Cdam;
  Cslip = data(9); Cstress = data(10); CslipMaxAbs = data(11);
  Cwork = data(12);
  Tslip = Cslip; Tstress = Cstress; TslipMaxAbs = CslipMaxAbs;
  Twork = Cwork;
  Ttangent = k0;
  return 0;
}

void LadrunoBondSlip::Print(OPS_Stream& s, int flag)
{
  s << "LadrunoBondSlip, tag: " << this->getTag() << "\n";
  s << "  tau_max: " << tau_max << "  s1: " << s1 << "  s2: " << s2
    << "  s3: " << s3 << "  tau_f: " << tau_f << "  alpha: " << alpha << "\n";
  s << "  Gf: " << Gf << "  s0: " << s0 << "  k0: " << k0 << "\n";
  if (cyclic)
    s << "  cyclic: fric " << cycFric << "  E0 " << E0 << "  damage " << damageOf(Cdam) << "\n";
  if (implex)
    s << "  implex\n";
  if (extended())
    s << "  capTangent: " << capTan << "\n";
}

// ===========================================================================
//  responses: stress/strain/tangent (slip alias) + bondStress / slip
// ===========================================================================
Response* LadrunoBondSlip::setResponse(const char** argv, int argc, OPS_Stream& s)
{
  if (argc < 1) return 0;
  if (strcmp(argv[0], "stress") == 0 || strcmp(argv[0], "bondStress") == 0)
    return new MaterialResponse(this, 1, 0.0);
  if (strcmp(argv[0], "strain") == 0 || strcmp(argv[0], "slip") == 0)
    return new MaterialResponse(this, 2, 0.0);
  if (strcmp(argv[0], "tangent") == 0)
    return new MaterialResponse(this, 3, 0.0);
  // cumulative bond work per unit interface area, W = ∫ tau ds (ADR 20 §10.2b;
  // the physical bond energy, the standard UniaxialMaterial "energy" channel).
  if (strcmp(argv[0], "energy") == 0 || strcmp(argv[0], "dissipatedEnergy") == 0)
    return new MaterialResponse(this, 4, 0.0);
  // J.A. Abell (ladruño): -cyclic damage d, the dissipated bond energy that
  // drives it (work minus the recoverable tau^2/2k0) and the peak slips (+, -)
  if (strcmp(argv[0], "damage") == 0)
    return new MaterialResponse(this, 5, 0.0);
  if (strcmp(argv[0], "bondDissipation") == 0)
    return new MaterialResponse(this, 6, 0.0);
  if (strcmp(argv[0], "peakSlip") == 0)
    return new MaterialResponse(this, 7, Vector(2));
  return this->UniaxialMaterial::setResponse(argv, argc, s);
}

int LadrunoBondSlip::getResponse(int responseID, Information& matInfo)
{
  switch (responseID) {
  case 1: matInfo.setDouble(Tstress);  return 0;
  case 2: matInfo.setDouble(Tslip);    return 0;
  case 3: matInfo.setDouble(Ttangent); return 0;
  case 4: matInfo.setDouble(Twork);    return 0;
  case 5: matInfo.setDouble(cyclic ? damageOf(Tdam) : 0.0);  return 0;
  case 6: matInfo.setDouble(extended() ? Tdiss : 0.0);       return 0;
  case 7: {
    static Vector pk(2);
    if (extended()) { pk(0) = TspP; pk(1) = TspN; }
    else            { pk(0) = TslipMaxAbs; pk(1) = TslipMaxAbs; }
    matInfo.setVector(pk);
    return 0;
  }
  default: return -1;
  }
}

// ===========================================================================
//  WP-267: parameters and DDM sensitivities by dual numbers
//  (the WP-262 LadrunoUniaxialJ2 recipe)
//
//  Parameters: 1 tau_max, 2 s1, 3 s2, 4 s3, 5 tau_f, 6 alpha, 7 Gf, 8 s0.
//
//  updateParameter sets the RAW input and re-derives every effective value from
//  the raws, as the constructor does. So a defaulted s0 (none given) follows s1
//  as 0.1*s1, a clamped s2/s3 is re-clamped from the raw value, and a Gf > 0
//  keeps overriding s3 (s3 is then inert). Seeding s0 while it is defaulted
//  makes it user-set at its effective value, as updateParameter(s0) does.
//
//  The DDM pass derives in Dual<1> from the same raws, the same number of
//  times. So it is the derivative of what updateParameter + the run would do,
//  and of a model rebuilt at theta +/- h. After recvSelf the sent effective
//  values become the raws, so a defaulted s0 is frozen at its sent value.
//
//  At a clamp boundary (s2 == s1, s3 == s2, s0 == s1) the derivative is
//  one-sided: it is the one of the branch the value test selects.
//
//  OpenSees DDM contract (computeSensitivities BEFORE commit):
//  getStressSensitivity(g) is d tau/d theta at the CURRENT trial slip held
//  fixed, given the committed state and its stored sensitivities;
//  commitSensitivity(d slip/d theta, g, n) advances them with the converged
//  slip derivative. The history is (Cslip, Cstress, CslipMaxAbs): the slider
//  reads all three.
//
//  VALID RANGE: the structural DDM solve uses the tangent the material reports.
//  That is the consistent one on the ascending branch, the softening branch, the
//  residual branch and elastic unload/reload off the cap. On the plateau and
//  while sliding at the cap it is k0, not the consistent 0 (kept so the pivot
//  stays finite), so dU/dtheta is wrong from such a step on. Measured: 80% on an
//  MC2010 plateau, 39-54% of scale on cyclic sliding. The first sensitivity
//  pass that lands there prints a one-time warning per instance.
// ===========================================================================
int LadrunoBondSlip::setParameter(const char** argv, int argc, Parameter& param)
{
  if (argc < 1) return -1;
  // ladrunoSnapshot: ladrunoSaveState / ladrunoRestoreState / ladrunoClearState [slot]
  int snapOp = LadrunoStateSlots<SnapSaved>::claim(snap, argv, argc);
  if (snapOp != 0)
    return param.addObject(LadrunoStateSlots<SnapSaved>::ID0 + snapOp, this);
  // the value is the RAW input (what updateParameter sets); a defaulted s0 reports
  // its effective 0.1*s1
  if (strcmp(argv[0], "tau_max") == 0 || strcmp(argv[0], "tauMax") == 0) { param.setValue(tau_max_u); return param.addObject(1, this); }
  if (strcmp(argv[0], "s1") == 0)    { param.setValue(s1_u);    return param.addObject(2, this); }
  if (strcmp(argv[0], "s2") == 0)    { param.setValue(s2_u);    return param.addObject(3, this); }
  if (strcmp(argv[0], "s3") == 0)    { param.setValue(s3_u);    return param.addObject(4, this); }
  if (strcmp(argv[0], "tau_f") == 0 || strcmp(argv[0], "tauF") == 0) { param.setValue(tau_f_u); return param.addObject(5, this); }
  if (strcmp(argv[0], "alpha") == 0) { param.setValue(alpha_u); return param.addObject(6, this); }
  if (strcmp(argv[0], "Gf") == 0)    { param.setValue(Gf_u);    return param.addObject(7, this); }
  if (strcmp(argv[0], "s0") == 0)    { param.setValue(s0_u > 0.0 ? s0_u : s0); return param.addObject(8, this); }
  return -1;
}

int LadrunoBondSlip::updateParameter(int paramID, Information& info)
{
  const int id0 = LadrunoStateSlots<SnapSaved>::ID0;
  if (snap != 0 && paramID > id0 && paramID <= id0 + 3) {
    if (paramID == id0 + LadrunoStateSlots<SnapSaved>::SAVE) {
      SnapSaved& v = snap->saveSlot();
      v.Cslip = Cslip; v.Cstress = Cstress; v.CslipMaxAbs = CslipMaxAbs; v.Cwork = Cwork;
      v.CspP = CspP; v.CspN = CspN; v.CspPprev = CspPprev; v.CspNprev = CspNprev;
      v.Cdt = Cdt; v.Cdiss = Cdiss;
      v.Tslip = Tslip; v.Tstress = Tstress; v.Ttangent = Ttangent; v.TslipMaxAbs = TslipMaxAbs;
      v.Twork = Twork; v.TspP = TspP; v.TspN = TspN; v.Tdt = Tdt; v.Tdiss = Tdiss;
      v.Cdam = Cdam; v.Tdam = Tdam;
      return 0;
    }
    if (paramID == id0 + LadrunoStateSlots<SnapSaved>::RESTORE) {
      const SnapSaved* v = snap->find();
      if (v == 0) {
        opserr << "LadrunoBondSlip (tag " << this->getTag() << ") ladrunoRestoreState: no saved state '"
               << snap->slot().c_str() << "'\n";
        return -1;
      }
      Cslip = v->Cslip; Cstress = v->Cstress; CslipMaxAbs = v->CslipMaxAbs; Cwork = v->Cwork;
      CspP = v->CspP; CspN = v->CspN; CspPprev = v->CspPprev; CspNprev = v->CspNprev;
      Cdt = v->Cdt; Cdiss = v->Cdiss;
      Tslip = v->Tslip; Tstress = v->Tstress; Ttangent = v->Ttangent; TslipMaxAbs = v->TslipMaxAbs;
      Twork = v->Twork; TspP = v->TspP; TspN = v->TspN; Tdt = v->Tdt; Tdiss = v->Tdiss;
      Cdam = v->Cdam; Tdam = v->Tdam;
      return 0;
    }
    snap->clear();
    return 0;
  }
  switch (paramID) {
    case 1: tau_max_u = info.theDouble; break;
    case 2: s1_u      = info.theDouble; break;
    case 3: s2_u      = info.theDouble; break;
    case 4: s3_u      = info.theDouble; break;
    case 5: tau_f_u   = info.theDouble; break;
    case 6: alpha_u   = info.theDouble; break;
    case 7: Gf_u      = info.theDouble; break;
    case 8: s0_u      = info.theDouble; break;
    default: return -1;
  }
  setDerived();
  return 0;
}

int LadrunoBondSlip::activateParameter(int paramID)
{
  parameterID = paramID;
  return 0;
}

void LadrunoBondSlip::seededParams(ladruno_bond_slip::ParamsT<ladruno_dual::Dual<1> >& p) const
{
  // the raws, exactly as setDerived reads them
  p.tau_max = tau_max_u; p.s1 = s1_u; p.s2 = s2_u; p.s3 = s3_u;
  p.tau_f = tau_f_u; p.alpha = alpha_u; p.Gf = Gf_u; p.s0 = s0_u;
  p.k0 = 0.0;
  // seeding a defaulted s0 makes it user-set at its effective value, as
  // updateParameter(s0) does
  if (parameterID == 8 && s0_u <= 0.0) p.s0 = s0;
  switch (parameterID) {
    case 1: p.tau_max.d[0] = 1.0; break;
    case 2: p.s1.d[0]      = 1.0; break;
    case 3: p.s2.d[0]      = 1.0; break;
    case 4: p.s3.d[0]      = 1.0; break;
    case 5: p.tau_f.d[0]   = 1.0; break;
    case 6: p.alpha.d[0]   = 1.0; break;
    case 7: p.Gf.d[0]      = 1.0; break;
    case 8: p.s0.d[0]      = 1.0; break;
    default: break;                  // not this material's parameter
  }
  ladruno_bond_slip::setDerived(p);  // k0, a defaulted s0 and a Gf-driven s3 carry
  if (derivedTwice)                  // their derivatives; values == the members
    ladruno_bond_slip::setDerived(p);
}

void LadrunoBondSlip::sensitivityPass(int gradIndex, double strainGradient,
                                      double& dStress, double& dTangent, double* dTrialState)
{
  typedef ladruno_dual::Dual<1> D1;
  if (extended() && !ddmModeWarned) {
    ddmModeWarned = true;
    opserr << "WARNING LadrunoBondSlip tag " << this->getTag() << ": DDM sensitivities "
           << "follow the default model, not -cyclic/-implex (printed once)\n";
  }
  ladruno_bond_slip::ParamsT<D1> p;
  seededParams(p);

  ladruno_bond_slip::StateT<D1> C;
  C.slip = Cslip; C.stress = Cstress; C.slipMaxAbs = CslipMaxAbs;
  const size_t base = (size_t)gradIndex * SHV_N;
  if (gradIndex >= 0 && SHV.size() >= base + SHV_N) {
    C.slip.d[0]       = SHV[base];
    C.stress.d[0]     = SHV[base + 1];
    C.slipMaxAbs.d[0] = SHV[base + 2];
  }

  D1 slip(Tslip);
  slip.d[0] = strainGradient;
  D1 smax, stress, tangent;
  const int branch = ladruno_bond_slip::trialState(p, slip, C, smax, stress, tangent);
  if ((branch == ladruno_bond_slip::BR_PLATEAU || branch == ladruno_bond_slip::BR_SLIDE) &&
      !ddmBranchWarned) {
    ddmBranchWarned = true;
    opserr << "WARNING LadrunoBondSlip tag " << this->getTag() << ": DDM sensitivity on the "
           << (branch == ladruno_bond_slip::BR_SLIDE ? "friction slider" : "plateau")
           << ", where the reported tangent is k0, not the consistent 0: the response "
           << "sensitivities are not exact from this step on (printed once)\n";
  }

  dStress  = stress.d[0];
  dTangent = tangent.d[0];
  if (dTrialState) {                 // commitState: Cslip, Cstress, CslipMaxAbs = trial
    dTrialState[0] = slip.d[0];
    dTrialState[1] = stress.d[0];
    dTrialState[2] = smax.d[0];
  }
}

double LadrunoBondSlip::getStressSensitivity(int gradIndex, bool)
{
  double dS = 0.0, dT = 0.0;
  this->sensitivityPass(gradIndex, 0.0, dS, dT, 0);
  return dS;
}

double LadrunoBondSlip::getTangentSensitivity(int gradIndex)
{
  double dS = 0.0, dT = 0.0;
  this->sensitivityPass(gradIndex, 0.0, dS, dT, 0);
  return dT;
}

double LadrunoBondSlip::getInitialTangentSensitivity(int)
{
  ladruno_bond_slip::ParamsT<ladruno_dual::Dual<1> > p;
  seededParams(p);
  return p.k0.d[0];                  // getInitialTangent() == k0
}

int LadrunoBondSlip::commitSensitivity(double strainGradient, int gradIndex, int numGrads)
{
  if (gradIndex < 0 || numGrads <= gradIndex) return -1;
  if (SHV.size() < (size_t)numGrads * SHV_N) SHV.resize((size_t)numGrads * SHV_N, 0.0);
  double dTr[SHV_N];
  double dS = 0.0, dT = 0.0;
  this->sensitivityPass(gradIndex, strainGradient, dS, dT, dTr);
  for (int i = 0; i < SHV_N; i++) SHV[(size_t)gradIndex * SHV_N + i] = dTr[i];
  return 0;
}
