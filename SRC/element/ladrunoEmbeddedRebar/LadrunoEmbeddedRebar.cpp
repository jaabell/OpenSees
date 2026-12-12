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

// Ladruno: embedded-reinforcement coupling element. See LadrunoEmbeddedRebar.h
// and Ladruno_implementation/20_ladruno_embedded_reinforcement_adr.md.
// Written: N. Mora-Bowen (Ladruno), 2026.

#include <LadrunoEmbeddedRebar.h>
#include <LadrunoEmbeddedKernel.h>   // ADR 23 §D1 — shared coupling-kernel (Phase 0)
#include <Domain.h>
#include <Node.h>
#include <UniaxialMaterial.h>
#include <Channel.h>
#include <FEM_ObjectBroker.h>
#include <Information.h>
#include <ElementResponse.h>
#include <LadrunoResponseTokens.h>   // Ladruno — shared recorder-token aliases
#include <Renderer.h>
#include <OPS_Globals.h>
#include <elementAPI.h>
#include <math.h>
#include <string.h>
#include <Parameter.h>

// ===========================================================================
//  construction
// ===========================================================================
LadrunoEmbeddedRebar::LadrunoEmbeddedRebar(int tag, int ndm_, int rebarNode,
        const ID& hostNodes, const Vector& shape, const Vector& dir_,
        double kt_, double bondScale_, UniaxialMaterial* bm, double kAxialPerfect_,
        int hostEleTag_, bool ktAuto_, double ktAlpha_, bool corot_,
        const Vector* shapeB, int enforce_,
        bool bipenalty_, int bpMode_, double bpDt_, double bpBeta_)
  : LadrunoUndampedElement(tag, ELE_TAG_LadrunoEmbeddedRebar),
    ndm(ndm_), nHost(hostNodes.Size()), nDOF((1 + hostNodes.Size()) * ndm_),
    connectedNodes(1 + hostNodes.Size()), Nshape(shape), dir(ndm_),
    corot(corot_), NshapeB(), dirCur(ndm_),
    kt(kt_), bondScale(bondScale_), kAxialPerfect(kAxialPerfect_),
    bondMat(0),
    enforce(enforce_), lambda(ndm_),
    hostEleTag(hostEleTag_), ktAuto(ktAuto_), ktAlpha(ktAlpha_), ktResolved(false),
    bipenalty(bipenalty_), bpMode(bpMode_), bpDt(bpDt_), bpBeta(bpBeta_),
    mPenalty(0.0), bpResolved(false),
    theNodes(0), K(0), P(0), M0(0), bondEnergyResp(0),
    nBar(0), ypEpsY(0.0), ypEpsSu(0.0), ypEpsMax(0.0), ypOmega(1.0), ypOmegaT(1.0), ypDOmega(0.0), ypJarg(-1), snap(0)
{
  connectedNodes(0) = rebarNode;
  for (int i = 0; i < nHost; i++)
    connectedNodes(1 + i) = hostNodes(i);

  // normalize the bar axis
  double nrm = 0.0;
  for (int k = 0; k < ndm; k++) nrm += dir_(k) * dir_(k);
  nrm = (nrm > 0.0) ? sqrt(nrm) : 1.0;
  for (int k = 0; k < ndm; k++) dir(k) = dir_(k) / nrm;
  dirCur = dir;                       // reference until the first co-rotation

  if (corot && shapeB != 0)
    NshapeB = *shapeB;                // weights at point B along the bar
  else
    corot = false;                    // no B point => cannot co-rotate

  if (bm != 0)
    bondMat = bm->getCopy();

  this->allocateNodes();
}

void LadrunoEmbeddedRebar::allocateNodes(void)
{
  const int nn = 1 + nHost + nBar;
  nDOF = nn * ndm;
  if (theNodes != 0) delete[] theNodes;
  theNodes = new Node*[nn];
  for (int i = 0; i < nn; i++) theNodes[i] = 0;
  if (K != 0) delete K;   K  = new Matrix(nDOF, nDOF);
  if (P != 0) delete P;   P  = new Vector(nDOF);
  if (M0 != 0) delete M0; M0 = new Matrix(nDOF, nDOF);   // stays zero
}

void LadrunoEmbeddedRebar::setYieldPenetration(double epsY, double epsSu, const ID& barNodes)
{
  ypEpsY = epsY;
  ypEpsSu = epsSu;
  ypEpsMax = 0.0;
  ypOmega = 1.0;
  nBar = barNodes.Size();
  ID cn(1 + nHost + nBar);
  for (int i = 0; i < 1 + nHost; i++) cn(i) = connectedNodes(i);
  for (int j = 0; j < nBar; j++) cn(1 + nHost + j) = barNodes(j);
  connectedNodes = cn;
  this->allocateNodes();
}

// fib MC2010 eq. 6.1-6: Omega_y = 1 - 0.85 (1 - exp(-5 a^0.8)),
// a = (eps - eps_y)/(eps_su - eps_y), for eps > eps_y
double LadrunoEmbeddedRebar::omegaOf(double eps) const
{
  if (nBar == 0 || eps <= ypEpsY) return 1.0;
  double a = (eps - ypEpsY) / (ypEpsSu - ypEpsY);
  return 1.0 - 0.85 * (1.0 - exp(-5.0 * pow(a, 0.8)));
}

// dOmega/deps = -0.85 * 5 * 0.8 a^-0.2 exp(-5 a^0.8) / (eps_su - eps_y); the a^-0.2
// singularity at first yield is cut at a = 1e-8 (slope there ~ -1e2/(eps_su - eps_y))
double LadrunoEmbeddedRebar::omegaSlope(double eps) const
{
  if (nBar == 0 || eps <= ypEpsY) return 0.0;
  double a = (eps - ypEpsY) / (ypEpsSu - ypEpsY);
  if (a < 1.0e-8) a = 1.0e-8;
  return -3.4 * pow(a, -0.2) * exp(-5.0 * pow(a, 0.8)) / (ypEpsSu - ypEpsY);
}

// J.A. Abell (ladruño): Omega_y is evaluated at the trial state, from
// max(committed max strain, current strain). It used to be updated in
// commitState only (lagging one step): every commit then dropped the bond
// force at an unchanged slip, so each converged state left an out-of-balance
// force that no step size could remove. Now the converged state is in
// equilibrium with the Omega_y it commits, and the tangent carries dOmega/deps.
void LadrunoEmbeddedRebar::trialOmega(void)
{
  ypOmegaT = ypOmega; ypDOmega = 0.0; ypJarg = -1;
  if (nBar == 0) return;
  int j = -1;
  double e = this->barStrain(&j);
  if (e > ypEpsMax) {
    ypOmegaT = this->omegaOf(e);
    ypDOmega = this->omegaSlope(e);
    ypJarg = j;
  }
}

// axial strain of the bar segments rebar node -> neighbour (small strain,
// along the reference segment); the largest one
double LadrunoEmbeddedRebar::barStrain(int* jarg)
{
  double emax = -1.0e300;
  if (jarg != 0) *jarg = -1;
  if (nBar == 0 || theNodes == 0 || theNodes[0] == 0) return 0.0;
  const Vector& X0 = theNodes[0]->getCrds();
  const Vector& u0 = theNodes[0]->getTrialDisp();
  for (int j = 0; j < nBar; j++) {
    Node* nb = theNodes[1 + nHost + j];
    if (nb == 0) continue;
    const Vector& X1 = nb->getCrds();
    const Vector& u1 = nb->getTrialDisp();
    double L2 = 0.0, du = 0.0;
    for (int k = 0; k < ndm; k++) {
      double dx = X1(k) - X0(k);
      L2 += dx * dx;
      du += (u1(k) - u0(k)) * dx;
    }
    if (L2 <= 0.0) continue;
    double e = du / L2;               // (du . dX/L)/L
    if (e > emax) { emax = e; if (jarg != 0) *jarg = j; }
  }
  return (emax > -1.0e300) ? emax : 0.0;
}

LadrunoEmbeddedRebar::LadrunoEmbeddedRebar()
  : LadrunoUndampedElement(0, ELE_TAG_LadrunoEmbeddedRebar),
    ndm(0), nHost(0), nDOF(0), connectedNodes(0), Nshape(), dir(),
    corot(false), NshapeB(), dirCur(),
    kt(0.0), bondScale(1.0), kAxialPerfect(0.0),
    bondMat(0),
    enforce(0), lambda(),
    hostEleTag(-1), ktAuto(false), ktAlpha(0.0), ktResolved(false),
    bipenalty(false), bpMode(0), bpDt(0.0), bpBeta(0.0),
    mPenalty(0.0), bpResolved(false),
    theNodes(0), K(0), P(0), M0(0), bondEnergyResp(0),
    nBar(0), ypEpsY(0.0), ypEpsSu(0.0), ypEpsMax(0.0), ypOmega(1.0), ypOmegaT(1.0), ypDOmega(0.0), ypJarg(-1), snap(0)
{
}

LadrunoEmbeddedRebar::~LadrunoEmbeddedRebar()
{
  if (bondMat != 0) delete bondMat;
  if (theNodes != 0) delete[] theNodes;
  if (K != 0) delete K;
  if (P != 0) delete P;
  if (M0 != 0) delete M0;
  if (bondEnergyResp != 0) delete bondEnergyResp;
  if (snap != 0) delete snap;
}

// ===========================================================================
//  domain
// ===========================================================================
int LadrunoEmbeddedRebar::getNumExternalNodes(void) const { return 1 + nHost + nBar; }
const ID& LadrunoEmbeddedRebar::getExternalNodes(void) { return connectedNodes; }
Node** LadrunoEmbeddedRebar::getNodePtrs(void) { return theNodes; }
int LadrunoEmbeddedRebar::getNumDOF(void) { return nDOF; }

void LadrunoEmbeddedRebar::setDomain(Domain* theDomain)
{
  if (theDomain == 0) {
    for (int i = 0; i < 1 + nHost + nBar; i++) theNodes[i] = 0;
    return;
  }
  for (int i = 0; i < 1 + nHost + nBar; i++) {
    theNodes[i] = theDomain->getNode(connectedNodes(i));
    if (theNodes[i] == 0) {
      opserr << "LadrunoEmbeddedRebar::setDomain - node " << connectedNodes(i)
             << " not found\n";
      return;
    }
    if (theNodes[i]->getNumberDOF() < ndm) {
      opserr << "LadrunoEmbeddedRebar::setDomain - node " << connectedNodes(i)
             << " has fewer than ndm=" << ndm << " DOFs\n";
      return;
    }
  }
  // J.A. Abell (ladruno): couple the first ndm DOFs (translations) of each node;
  // any further DOFs (rotations of a beam bar node) get zero force and stiffness.
  const int nn = 1 + nHost + nBar;
  int total = 0;
  for (int i = 0; i < nn; i++) total += theNodes[i]->getNumberDOF();
  if (total == nn * ndm) {
    dofMap = ID();
    nDOF = nn * ndm;
  } else {
    dofMap.resize(nn * ndm);
    int off = 0;
    for (int i = 0; i < nn; i++) {
      for (int k = 0; k < ndm; k++) dofMap(i * ndm + k) = off + k;
      off += theNodes[i]->getNumberDOF();
    }
    nDOF = total;
    Kx.resize(nDOF, nDOF);
    Mx.resize(nDOF, nDOF);
    Px.resize(nDOF);
  }
  this->DomainComponent::setDomain(theDomain);
}

// ADR 20 §10.2a — resolve the auto transverse penalty from the host element's
// own initial stiffness:  kt = ktAlpha * max_i |K_host(i,i)|  (~ ktAlpha*E*lch).
// Done lazily (first assembly) so the host has already setDomain'd — element
// setDomain order is not guaranteed, so we must NOT touch the host's K here.
void LadrunoEmbeddedRebar::resolveAutoKt(void)
{
  if (!ktAuto || ktResolved) return;
  Domain* theDomain = this->getDomain();
  if (theDomain == 0) return;                 // not in a domain yet; retry later
  if (hostEleTag < 0) {
    opserr << "WARNING LadrunoEmbeddedRebar " << this->getTag()
           << ": -kt auto needs the -host form; keeping kt=" << kt << "\n";
    ktResolved = true;
    return;
  }
  Element* host = theDomain->getElement(hostEleTag);
  if (host == 0) {
    opserr << "WARNING LadrunoEmbeddedRebar " << this->getTag()
           << ": -kt auto host element " << hostEleTag
           << " not found; keeping kt=" << kt << "\n";
    ktResolved = true;
    return;
  }
  // max abs diagonal ~ E_host*lch (shared kernel, ADR 23 §D1).
  double scale = LadrunoEmbedded::maxAbsDiagonal(host->getInitialStiff());
  if (scale <= 0.0) {
    opserr << "WARNING LadrunoEmbeddedRebar " << this->getTag()
           << ": -kt auto host " << hostEleTag
           << " gave a zero stiffness scale; keeping kt=" << kt << "\n";
    ktResolved = true;
    return;
  }
  kt = ktAlpha * scale;
  ktResolved = true;
}

// k_eff = max(k_axial0, kt): the stiffest coupled spring, which sets the bounded
// bipenalty frequency. Axial uses the bond law's INITIAL tangent (representative,
// stable pre-analysis) or the perfect-bond penalty. ADR 20 §10.6 (D-bp-1).
double LadrunoEmbeddedRebar::effectiveCouplingStiffness(void)
{
  double kAxial0 = (bondMat != 0) ? fabs(bondMat->getInitialTangent() * bondScale)
                                  : fabs(kAxialPerfect);
  return LadrunoEmbedded::effectiveCouplingStiffness(kAxial0, kt);
}

// ADR 20 §10.6 — resolve the mass penalty m_p (lazily, after kt). Lumped on the
// REBAR node only (getMass writes it onto the first ndm diagonal entries), so the
// global mass stays diagonal (DiagonalSOE-safe). Two budgets:
//   bpMode 0 (-dtcr dt): m_p = k_eff·(dt/2)²            — explicit, no host query.
//   bpMode 1 (-wcap β):  m_p = k_eff/(β·ω_host)²,
//                        ω_host² ≈ ‖K_host‖_∞ / ‖M_host‖_∞ (max abs diagonals).
void LadrunoEmbeddedRebar::resolveBipenalty(void)
{
  if (!bipenalty || bpResolved) return;
  this->resolveAutoKt();                 // m_p needs the final kt
  double kEff = this->effectiveCouplingStiffness();
  if (kEff <= 0.0) {
    opserr << "WARNING LadrunoEmbeddedRebar " << this->getTag()
           << ": -bipenalty got a zero coupling stiffness; m_p=0\n";
    mPenalty = 0.0; bpResolved = true; return;
  }

  if (bpMode == 0) {                      // -dtcr explicit budget
    if (bpDt <= 0.0) {
      opserr << "WARNING LadrunoEmbeddedRebar " << this->getTag()
             << ": -dtcr needs a positive step; m_p=0\n";
      mPenalty = 0.0; bpResolved = true; return;
    }
    mPenalty = LadrunoEmbedded::massPenaltyDtcr(kEff, bpDt); // k_eff·(dt/2)²
    bpResolved = true;
    return;
  }

  // bpMode 1 — -wcap β: derive ω_host from the host element (needs -host).
  Domain* theDomain = this->getDomain();
  if (theDomain == 0) return;            // not in a domain yet; retry on next call
  if (hostEleTag < 0) {
    opserr << "WARNING LadrunoEmbeddedRebar " << this->getTag()
           << ": -wcap needs the -host form for ω_host; use -dtcr; m_p=0\n";
    mPenalty = 0.0; bpResolved = true; return;
  }
  Element* host = theDomain->getElement(hostEleTag);
  if (host == 0) {
    opserr << "WARNING LadrunoEmbeddedRebar " << this->getTag()
           << ": -wcap host element " << hostEleTag << " not found; m_p=0\n";
    mPenalty = 0.0; bpResolved = true; return;
  }
  // Read the stiffness scale FULLY before fetching the host mass: getInitialStiff()
  // and getMass() may return a reference to the same shared static buffer (D8). Each
  // maxAbsDiagonal() call consumes its reference and returns a double before the next
  // is fetched, so the two reads can't alias.
  double kScale = LadrunoEmbedded::maxAbsDiagonal(host->getInitialStiff());
  double mScale = LadrunoEmbedded::maxAbsDiagonal(host->getMass());
  if (mScale <= 0.0 || kScale <= 0.0) {
    opserr << "WARNING LadrunoEmbeddedRebar " << this->getTag()
           << ": -wcap host " << hostEleTag << " has no mass (or no stiffness); "
           << "use -dtcr instead; m_p=0\n";
    mPenalty = 0.0; bpResolved = true; return;
  }
  double omega2_host = kScale / mScale;            // ω_host²
  if (bpBeta <= 0.0) bpBeta = 2.0;                 // safe default ratio
  mPenalty = LadrunoEmbedded::massPenaltyWcap(kEff, bpBeta, omega2_host);
  bpResolved = true;
}

// ADR 20 §10.6 (D-bp-5): a penalty coupling carries no physical Rayleigh damping.
// setRayleighDampingFactors (refused, so dt_cr never shrinks) / getDamp (zero):
// inherited from LadrunoUndampedElement (WP-123).

// ADR 20 §10.6.1 — self-reported explicit critical step. The per-element
// CriticalTimeStep eigensolve sees this coupling element as λ_max=0 (the massless
// free host slaves out the constraint), so the bipenalty bound is invisible to it.
// Report it directly: dt = 2√(m_p/k_eff). Returns -1 ("no opinion") when bipenalty
// is off (or unresolved), so the default eigensolve path is unchanged.
double LadrunoEmbeddedRebar::getExplicitCriticalTimeStep(void)
{
  if (!bipenalty) return -1.0;
  this->resolveBipenalty();
  double kEff = this->effectiveCouplingStiffness();
  return LadrunoEmbedded::criticalTimeStep(mPenalty, kEff);
}

// ===========================================================================
//  state
// ===========================================================================
int LadrunoEmbeddedRebar::commitState(void)
{
  // Augmented-Lagrangian per-step Uzawa update (ADR 20 §10.4): at the converged
  // state, accumulate the PERFECT-BOND penalty traction into the multiplier.
  // Transverse (kt*g_t) always; axial (kAxialPerfect*s) ONLY for perfect bond —
  // with a bond law the axial τ–s force is physical and must NOT be driven to 0.
  // lambda is piecewise-constant per step (mutated only here), so within a solve
  // the tangent is exact and CTest sees a frozen multiplier.
  if (enforce == 1) {
    this->resolveAutoKt();   // ensure an auto kt is resolved before the Uzawa step
    Vector g(ndm), gt(ndm);
    double s, Faxial, kAxial;
    this->formBandTraction(g, s, gt, Faxial, kAxial);   // converged; sets dirCur
    for (int k = 0; k < ndm; k++) lambda(k) += kt * gt(k);
    if (bondMat == 0) {
      for (int k = 0; k < ndm; k++) lambda(k) += kAxialPerfect * s * dirCur(k);
    } else {
      // bond-slip: the AL constraint is PURELY transverse (the axial τ–s force is
      // physical). Re-project lambda onto the current transverse plane so that a
      // rotating dirCur (-corot) cannot leak the accumulated transverse multiplier
      // into a spurious axial force on the bond slot. No-op when dirCur is frozen
      // (lambda already ⊥ dir). Review finding (AL + corot + bond-slip).
      double la = 0.0;
      for (int k = 0; k < ndm; k++) la += lambda(k) * dirCur(k);
      for (int k = 0; k < ndm; k++) lambda(k) -= la * dirCur(k);
    }
  }
  int ok = this->Element::commitState();
  if (bondMat != 0) ok += bondMat->commitState();
  if (nBar > 0) {                     // yield penetration: irreversible (= the trial Omega_y)
    double e = this->barStrain();
    if (e > ypEpsMax) ypEpsMax = e;
    ypOmega = this->omegaOf(ypEpsMax);
  }
  return ok;
}

int LadrunoEmbeddedRebar::revertToLastCommit(void)
{
  return (bondMat != 0) ? bondMat->revertToLastCommit() : 0;
}

int LadrunoEmbeddedRebar::revertToStart(void)
{
  lambda.Zero();   // AL multiplier accumulates only via commitState's Uzawa step
  ypEpsMax = 0.0;
  ypOmega = 1.0;
  return (bondMat != 0) ? bondMat->revertToStart() : 0;
}

// ADR 20 §10.5 — the working bar axis: the frozen reference `dir`, or (with
// -corot) the CURRENT secant between the embed point and point B from current
// host node positions, so the axial/transverse split co-rotates with the host.
void LadrunoEmbeddedRebar::currentBarAxis(Vector& d)
{
  d.resize(ndm);
  if (!corot || theNodes[0] == 0) { d = dir; return; }
  Vector xA(ndm), xB(ndm); xA.Zero(); xB.Zero();
  for (int i = 0; i < nHost; i++) {
    Node* nd = theNodes[1 + i];
    if (nd == 0) { d = dir; return; }
    const Vector& X = nd->getCrds();
    const Vector& u = nd->getTrialDisp();
    for (int k = 0; k < ndm; k++) {
      double xk = X(k) + u(k);
      xA(k) += Nshape(i)  * xk;
      xB(k) += NshapeB(i) * xk;
    }
  }
  double nrm = 0.0;
  for (int k = 0; k < ndm; k++) { double dk = xB(k) - xA(k); d(k) = dk; nrm += dk * dk; }
  // threshold at unit-vector scale (|secant| > 1e-10), not the subnormal 1e-300:
  // a near-coincident A/B would otherwise normalize numerical noise.
  if (nrm > 1.0e-20) { nrm = sqrt(nrm); for (int k = 0; k < ndm; k++) d(k) /= nrm; }
  else d = dir;                       // degenerate secant -> fall back to reference
}

// gap g, axial slip s, transverse gt, and the axial force/tangent
void LadrunoEmbeddedRebar::formBandTraction(Vector& g, double& s, Vector& gt,
                                            double& Faxial, double& kAxial)
{
  this->currentBarAxis(dirCur);       // working axis (dir if not corot)
  LadrunoEmbedded::computeGap(theNodes, Nshape, nHost, ndm, g);  // g = u_r − Σ N_i u_host,i
  s = 0.0;
  for (int k = 0; k < ndm; k++) s += g(k) * dirCur(k);
  gt.resize(ndm);
  for (int k = 0; k < ndm; k++) gt(k) = g(k) - s * dirCur(k);

  if (bondMat != 0) {
    bondMat->setTrialStrain(s);
    this->trialOmega();                                       // ypOmegaT = 1 without -yieldPen
    Faxial = bondMat->getStress()  * bondScale * ypOmegaT;
    kAxial = bondMat->getTangent() * bondScale * ypOmegaT;
  } else {
    Faxial = kAxialPerfect * s;
    kAxial = kAxialPerfect;
  }
}

int LadrunoEmbeddedRebar::update(void)
{
  this->resolveAutoKt();
  Vector g(ndm), gt(ndm);
  double s, Faxial, kAxial;
  this->formBandTraction(g, s, gt, Faxial, kAxial);
  return 0;
}

const Matrix& LadrunoEmbeddedRebar::expandMatrix(const Matrix& A, Matrix& B)
{
  if (dofMap.Size() == 0) return A;
  B.Zero();
  const int n = dofMap.Size();
  for (int i = 0; i < n; i++)
    for (int j = 0; j < n; j++)
      B(dofMap(i), dofMap(j)) = A(i, j);
  return B;
}

const Vector& LadrunoEmbeddedRebar::expandVector(const Vector& a)
{
  if (dofMap.Size() == 0) return a;
  Px.Zero();
  const int n = dofMap.Size();
  for (int i = 0; i < n; i++) Px(dofMap(i)) = a(i);
  return Px;
}

// ===========================================================================
//  matrices / forces:  P = B^T t,  K = B^T D B,  coeff c = [1, -N_1, ..., -N_M]
// ===========================================================================
const Vector& LadrunoEmbeddedRebar::getResistingForce(void)
{
  this->resolveAutoKt();
  P->Zero();
  Vector g(ndm), gt(ndm);
  double s, Faxial, kAxial;
  this->formBandTraction(g, s, gt, Faxial, kAxial);

  // traction t = Faxial*dirCur + kt*gt  (dirCur set by formBandTraction above),
  // plus the augmented-Lagrangian multiplier when enforce==AL (lambda is constant
  // within an inner solve — updated only at commitState — so the tangent is
  // unchanged). ADR 20 §10.4.
  Vector t(ndm);
  for (int k = 0; k < ndm; k++) t(k) = Faxial * dirCur(k) + kt * gt(k);
  if (enforce == 1)
    for (int k = 0; k < ndm; k++) t(k) += lambda(k);

  // P = Bᵀt: block 0 (rebar) +t, block (1+i) -N_i t (shared kernel, ADR 23 §D1).
  LadrunoEmbedded::assembleResistingForce(*P, Nshape, t, ndm);
  return this->expandVector(*P);
}

const Vector& LadrunoEmbeddedRebar::getResistingForceIncInertia(void)
{
  this->getResistingForce();          // fills *P with the coupling force
  // ADR 20 §10.6 — add the bipenalty inertia m_p·a on the rebar node only (the
  // lumped mass lives on the first ndm DOFs). No Rayleigh term: the element
  // refuses damping factors (D-bp-5). Zero-mass / no-bipenalty ⇒ unchanged.
  if (bipenalty) {
    this->resolveBipenalty();
    if (mPenalty != 0.0 && theNodes[0] != 0) {
      const Vector& aR = theNodes[0]->getTrialAccel();
      for (int k = 0; k < ndm; k++) (*P)(k) += mPenalty * aR(k);
    }
  }
  return this->expandVector(*P);
}

const Matrix& LadrunoEmbeddedRebar::getTangentStiff(void)
{
  this->resolveAutoKt();
  K->Zero();
  Vector g(ndm), gt(ndm);
  double s, Faxial, kAxial;
  this->formBandTraction(g, s, gt, Faxial, kAxial);

  // D = kAxial dirCur(x)dirCur + kt (I - dirCur(x)dirCur)  (dirCur from
  // formBandTraction; co-rotated under -corot, the frozen dir otherwise).
  // v1 omits the ∂dirCur/∂u geometric term (EICR: exact for explicit).
  Matrix D(ndm, ndm);
  for (int a = 0; a < ndm; a++)
    for (int b = 0; b < ndm; b++) {
      double dd = dirCur(a) * dirCur(b);
      D(a, b) = kAxial * dd + kt * ((a == b ? 1.0 : 0.0) - dd);
    }

  // K = Bᵀ D B (shared kernel, ADR 23 §D1; c = [1, -N_1, ..., -N_M]).
  LadrunoEmbedded::assembleTangent(*K, Nshape, D, ndm);

  // -yieldPen while the bar strain grows past its max: F = tau(s) A Omega_y(e),
  // e = (u_b - u_0).dX/L^2 of segment ypJarg -> dF/du = tau A Omega_y' de/du
  // (rows c_p dirCur, columns rebar node and bar node; unsymmetric)
  if (bondMat != 0 && ypDOmega != 0.0 && ypJarg >= 0) {
    Node* nb = theNodes[1 + nHost + ypJarg];
    const Vector& X0 = theNodes[0]->getCrds();
    const Vector& X1 = nb->getCrds();
    double L2 = 0.0;
    Vector dx(ndm);
    for (int k = 0; k < ndm; k++) { dx(k) = X1(k) - X0(k); L2 += dx(k) * dx(k); }
    if (L2 > 0.0) {
      const double f = bondMat->getStress() * bondScale * ypDOmega / L2;
      const int cb = (1 + nHost + ypJarg) * ndm;
      for (int p = 0; p < 1 + nHost; p++) {
        const double cp = (p == 0) ? 1.0 : -Nshape(p - 1);
        for (int a = 0; a < ndm; a++) {
          const double r = cp * dirCur(a) * f;
          for (int k = 0; k < ndm; k++) {
            (*K)(p * ndm + a, k)      -= r * dx(k);
            (*K)(p * ndm + a, cb + k) += r * dx(k);
          }
        }
      }
    }
  }
  return this->expandMatrix(*K, Kx);
}

const Matrix& LadrunoEmbeddedRebar::getInitialStiff(void)
{
  this->resolveAutoKt();
  K->Zero();
  double kAxial0 = (bondMat != 0) ? bondMat->getInitialTangent() * bondScale
                                  : kAxialPerfect;
  Matrix D(ndm, ndm);
  for (int a = 0; a < ndm; a++)
    for (int b = 0; b < ndm; b++) {
      double dd = dir(a) * dir(b);
      D(a, b) = kAxial0 * dd + kt * ((a == b ? 1.0 : 0.0) - dd);
    }
  // K = Bᵀ D B against the REFERENCE axis (shared kernel, ADR 23 §D1).
  LadrunoEmbedded::assembleTangent(*K, Nshape, D, ndm);
  return this->expandMatrix(*K, Kx);
}

const Matrix& LadrunoEmbeddedRebar::getMass(void)
{
  M0->Zero();
  // ADR 20 §10.6 — bipenalty: lump the mass penalty m_p on the REBAR node only
  // (the first ndm diagonal entries). Host blocks stay zero ⇒ M is diagonal and
  // DiagonalSOE-safe. This gives the rebar node a CONTROLLED mass so the GLOBALLY
  // ASSEMBLED explicit critical step — where the host nodes carry real mass from the
  // host element — is bounded (≈ 2√(m_p/k_eff)) instead of collapsing on a near-
  // massless rebar. NOTE (adversarial-review correction): this does NOT make the
  // element visible to the PER-ELEMENT CriticalTimeStep scan. In that BC-blind,
  // host-mass-blind eigenproblem the host DOFs are massless and free, so they slave
  // out the constraint (Schur complement on the rebar block = 0 ⇒ every finite
  // generalized eigenvalue is 0 ⇒ λ_max=0 ⇒ the element contributes nothing). The
  // bound is delivered by the GLOBAL stability above + the self-reported eleResponse
  // "dtcr". §10.6.1: getExplicitCriticalTimeStep() feeds that self-report into
  // CriticalTimeStep, so an explicit integrator's -cfl reported dt_cr and the
  // -cflAbort stability guard now account for this tie (CDL still uses the user's
  // dt — it reports/guards, it does not auto-replace it).
  if (bipenalty) {
    this->resolveBipenalty();
    for (int k = 0; k < ndm; k++) (*M0)(k, k) = mPenalty;
  }
  return this->expandMatrix(*M0, Mx);
}

// ===========================================================================
//  serialization
// ===========================================================================
// A FileDatastore keeps ONE record per (dbTag, vector size): the header and the
// payload vectors must never have the same size, or the second overwrites the
// first (an 8-node host gives a 22-entry payload). Pad the payload when needed.
static const int HDR_SIZE = 22;
static int payloadSize(int nHost, int ndm)
{
  int n = 2 * nHost + 2 * ndm;
  return (n == HDR_SIZE) ? n + 1 : n;
}

int LadrunoEmbeddedRebar::sendSelf(int commitTag, Channel& theChannel)
{
  int dbTag = this->getDbTag();
  // header: tag, ndm, nHost, kt, bondScale, kAxialPerfect, hasBond, bondClassTag,
  //         bondDbTag, hostEleTag, ktAuto, ktAlpha, corot, enforce,
  //         bipenalty, bpMode, bpDt, bpBeta
  static Vector hdr(HDR_SIZE);
  hdr(0) = this->getTag();
  hdr(1) = ndm;
  hdr(2) = nHost;
  hdr(3) = kt;
  hdr(4) = bondScale;
  hdr(5) = kAxialPerfect;
  hdr(6) = (bondMat != 0) ? 1.0 : 0.0;
  int bondClassTag = 0, bondDbTag = 0;
  if (bondMat != 0) {
    bondClassTag = bondMat->getClassTag();
    bondDbTag = bondMat->getDbTag();
    if (bondDbTag == 0) {
      bondDbTag = theChannel.getDbTag();
      bondMat->setDbTag(bondDbTag);
    }
  }
  hdr(7) = bondClassTag;
  hdr(8) = bondDbTag;
  hdr(9) = hostEleTag;
  hdr(10) = ktAuto ? 1.0 : 0.0;
  hdr(11) = ktAlpha;
  hdr(12) = corot ? 1.0 : 0.0;
  hdr(13) = enforce;
  hdr(14) = bipenalty ? 1.0 : 0.0;
  hdr(15) = bpMode;
  hdr(16) = bpDt;
  hdr(17) = bpBeta;
  hdr(18) = nBar;
  hdr(19) = ypEpsY;
  hdr(20) = ypEpsSu;
  hdr(21) = ypEpsMax;
  if (theChannel.sendVector(dbTag, commitTag, hdr) < 0) {
    opserr << "LadrunoEmbeddedRebar::sendSelf - header failed\n";
    return -1;
  }
  // payload: connectedNodes (1+nHost ints) via an ID, then Nshape + dir + NshapeB
  // (corot point-B weights; zeros when !corot) + lambda (AL multiplier) via a Vector.
  if (theChannel.sendID(dbTag, commitTag, connectedNodes) < 0) {
    opserr << "LadrunoEmbeddedRebar::sendSelf - ID failed\n";
    return -1;
  }
  Vector payload(payloadSize(nHost, ndm));
  for (int i = 0; i < nHost; i++) payload(i) = Nshape(i);
  for (int k = 0; k < ndm; k++) payload(nHost + k) = dir(k);
  for (int i = 0; i < nHost; i++)
    payload(nHost + ndm + i) = (corot && NshapeB.Size() == nHost) ? NshapeB(i) : 0.0;
  for (int k = 0; k < ndm; k++)
    payload(2 * nHost + ndm + k) = (lambda.Size() == ndm) ? lambda(k) : 0.0;
  if (theChannel.sendVector(dbTag, commitTag, payload) < 0) {
    opserr << "LadrunoEmbeddedRebar::sendSelf - payload failed\n";
    return -1;
  }
  if (bondMat != 0 && bondMat->sendSelf(commitTag, theChannel) < 0) {
    opserr << "LadrunoEmbeddedRebar::sendSelf - bondMat failed\n";
    return -1;
  }
  return 0;
}

int LadrunoEmbeddedRebar::recvSelf(int commitTag, Channel& theChannel,
                                   FEM_ObjectBroker& theBroker)
{
  int dbTag = this->getDbTag();
  static Vector hdr(HDR_SIZE);
  if (theChannel.recvVector(dbTag, commitTag, hdr) < 0) {
    opserr << "LadrunoEmbeddedRebar::recvSelf - header failed\n";
    return -1;
  }
  this->setTag((int)hdr(0));
  ndm = (int)hdr(1);
  nHost = (int)hdr(2);
  kt = hdr(3);
  bondScale = hdr(4);
  kAxialPerfect = hdr(5);
  bool hasBond = (hdr(6) != 0.0);
  int bondClassTag = (int)hdr(7);
  int bondDbTag = (int)hdr(8);
  hostEleTag = (int)hdr(9);
  ktAuto = (hdr(10) != 0.0);
  ktAlpha = hdr(11);
  corot = (hdr(12) != 0.0);
  enforce = (int)hdr(13);
  bipenalty = (hdr(14) != 0.0);
  bpMode = (int)hdr(15);
  bpDt = hdr(16);
  bpBeta = hdr(17);
  nBar = (int)hdr(18);
  ypEpsY = hdr(19);
  ypEpsSu = hdr(20);
  ypEpsMax = hdr(21);
  mPenalty = 0.0;
  bpResolved = false;   // re-resolve m_p against the host on first assembly
  ktResolved = false;   // re-resolve against the host on first assembly

  nDOF = (1 + nHost + nBar) * ndm;
  connectedNodes.resize(1 + nHost + nBar);
  if (theChannel.recvID(dbTag, commitTag, connectedNodes) < 0) {
    opserr << "LadrunoEmbeddedRebar::recvSelf - ID failed\n";
    return -1;
  }
  Vector payload(payloadSize(nHost, ndm));
  if (theChannel.recvVector(dbTag, commitTag, payload) < 0) {
    opserr << "LadrunoEmbeddedRebar::recvSelf - payload failed\n";
    return -1;
  }
  Nshape.resize(nHost);
  for (int i = 0; i < nHost; i++) Nshape(i) = payload(i);
  dir.resize(ndm);
  for (int k = 0; k < ndm; k++) dir(k) = payload(nHost + k);
  dirCur = dir;
  if (corot) {
    NshapeB.resize(nHost);
    for (int i = 0; i < nHost; i++) NshapeB(i) = payload(nHost + ndm + i);
  } else {
    NshapeB = Vector();
  }
  lambda.resize(ndm);
  for (int k = 0; k < ndm; k++) lambda(k) = payload(2 * nHost + ndm + k);

  if (bondEnergyResp != 0) { delete bondEnergyResp; bondEnergyResp = 0; }
  if (bondMat != 0) { delete bondMat; bondMat = 0; }
  if (hasBond) {
    bondMat = theBroker.getNewUniaxialMaterial(bondClassTag);
    if (bondMat == 0) {
      opserr << "LadrunoEmbeddedRebar::recvSelf - broker no mat " << bondClassTag << "\n";
      return -1;
    }
    bondMat->setDbTag(bondDbTag);
    if (bondMat->recvSelf(commitTag, theChannel, theBroker) < 0) {
      opserr << "LadrunoEmbeddedRebar::recvSelf - bondMat recv failed\n";
      return -1;
    }
  }

  ypOmega = this->omegaOf(ypEpsMax);
  this->allocateNodes();
  // J.A. Abell (ladruño): `database ... restore` refills an element that is
  // already in the domain (no new setDomain call follows), so look the nodes up
  // again; a fresh element (OpenSeesSP) gets them from setDomain as before.
  Domain* theDomain = this->getDomain();
  if (theDomain != 0)
    this->setDomain(theDomain);
  return 0;
}

void LadrunoEmbeddedRebar::Print(OPS_Stream& s, int flag)
{
  s << "LadrunoEmbeddedRebar, tag: " << this->getTag() << "\n";
  s << "  rebar node: " << connectedNodes(0) << "  host nodes: ";
  for (int i = 0; i < nHost; i++) s << connectedNodes(1 + i) << " ";
  s << "\n  mode: " << (bondMat != 0 ? "bond-slip" : "perfect(penalty)")
    << "  kt: " << kt << "  bondScale: " << bondScale << "\n";
  if (nBar > 0) {
    s << "  yield penetration: epsY " << ypEpsY << "  epsSu " << ypEpsSu << "  bar nodes:";
    for (int j = 0; j < nBar; j++) s << " " << connectedNodes(1 + nHost + j);
    s << "  max bar strain " << ypEpsMax << "  Omega_y " << ypOmega << "\n";
  }
}

// ===========================================================================
//  responses: slip / bondStress / force
// ===========================================================================
Response* LadrunoEmbeddedRebar::setResponse(const char** argv, int argc, OPS_Stream& s)
{
  if (argc < 1) return 0;
  if (strcmp(argv[0], "slip") == 0)
    return new ElementResponse(this, 1, 0.0);
  if (strcmp(argv[0], "bondStress") == 0)
    return new ElementResponse(this, 2, 0.0);
  if (strcmp(argv[0], "axialForce") == 0)
    return new ElementResponse(this, 3, 0.0);
  // Ladruno — GLOBAL-component tie traction (F_ax*dirCur + kt*g_t). It used to
  // also answer to "localForce"; that spelling is reserved family-wide for a
  // genuine local/interface frame, which this element does not have.
  if (LadrunoResp::is(argv[0], "force"))
    return new ElementResponse(this, 4, Vector(ndm));
  // ADR 20 §10.2b diagnostics — the ARTIFICIAL penalty energy currently stored
  // (transverse 1/2 kt|gt|^2, plus the perfect-bond axial 1/2 k s^2 when there
  // is no bond law), the transverse constraint violation |gt|, and the resolved
  // transverse penalty (useful with -kt auto). These let the user net the
  // artificial penalty energy out of a global EnergyBalance and audit the tie.
  if (LadrunoResp::is(argv[0], "penaltyEnergy"))
    return new ElementResponse(this, 5, 0.0);
  if (LadrunoResp::is(argv[0], "constraintViolation"))
    return new ElementResponse(this, 6, 0.0);
  if (LadrunoResp::is(argv[0], "penalty"))      // kt / k / penalty
    return new ElementResponse(this, 7, 0.0);
  // physical bond energy = perimeter*L_trib * (cumulative material bond work),
  // single-sourced from the bond law's own "energy" response (bond-law-agnostic;
  // 0 for perfect bond, where the axial energy is artificial and lives in
  // penaltyEnergy instead). ADR 20 §10.2b.
  if (LadrunoResp::is(argv[0], "bondEnergy")) {
    if (bondEnergyResp != 0) { delete bondEnergyResp; bondEnergyResp = 0; }
    if (bondMat != 0) {
      const char* a[1] = {"energy"};
      bondEnergyResp = bondMat->setResponse(a, 1, s);
    }
    return new ElementResponse(this, 8, 0.0);
  }
  // current working bar axis (the co-rotated dirCur under -corot; the frozen
  // reference dir otherwise) — ADR 20 §10.5.
  if (LadrunoResp::is(argv[0], "barAxis"))      // dir / barAxis
    return new ElementResponse(this, 9, Vector(ndm));
  // AL multiplier and the raw constraint gap (ADR 20 §10.4 diagnostics).
  if (LadrunoResp::is(argv[0], "lambda"))
    return new ElementResponse(this, 10, Vector(ndm));
  if (LadrunoResp::is(argv[0], "gap"))
    return new ElementResponse(this, 11, Vector(ndm));
  // ADR 20 §10.6 bipenalty diagnostics: the resolved mass penalty m_p, and the
  // element's self-reported critical step dt = 2√(m_p/k_eff) (the bounded penalty
  // mode — 0 when bipenalty is off). This closed-form report is also what
  // getExplicitCriticalTimeStep() feeds into CriticalTimeStep (§10.6.1), since the
  // per-element eigensolve alone sees this coupling element as λ_max=0 (see getMass).
  if (LadrunoResp::is(argv[0], "massPenalty"))
    return new ElementResponse(this, 12, 0.0);
  if (LadrunoResp::is(argv[0], "dtCritical"))
    return new ElementResponse(this, 13, 0.0);
  // J.A. Abell (ladruño): the bond law's own responses (e.g. LadrunoBondSlip
  // damage, bondDissipation, peakSlip), per unit interface area
  // J.A. Abell (ladruño): yield penetration [current bar strain, max committed
  // bar strain, committed Omega_y]
  if (strcmp(argv[0], "yieldPenetration") == 0 || strcmp(argv[0], "barStrain") == 0)
    return new ElementResponse(this, 14, Vector(3));
  if (bondMat != 0 && (strcmp(argv[0], "damage") == 0 || strcmp(argv[0], "bondDissipation") == 0 ||
                       strcmp(argv[0], "peakSlip") == 0))
    return bondMat->setResponse(argv, argc, s);
  return this->Element::setResponse(argv, argc, s);
}

int LadrunoEmbeddedRebar::getResponse(int responseID, Information& eleInfo)
{
  this->resolveAutoKt();
  Vector g(ndm), gt(ndm);
  double s, Faxial, kAxial;
  this->formBandTraction(g, s, gt, Faxial, kAxial);
  switch (responseID) {
  case 1: return eleInfo.setDouble(s);
  case 2: return eleInfo.setDouble((bondMat != 0) ? bondMat->getStress() * ypOmegaT
                                                  : kAxialPerfect * s);
  case 3: return eleInfo.setDouble(Faxial);
  case 4: {
    Vector t(ndm);
    for (int k = 0; k < ndm; k++) t(k) = Faxial * dirCur(k) + kt * gt(k);
    return eleInfo.setVector(t);
  }
  case 5: {
    // artificial penalty energy currently stored (recoverable). The transverse
    // hold is always artificial; the axial slot is artificial ONLY for perfect
    // bond (with a bond law the axial tau-s energy is physical, owned by bondMat).
    double gt2 = 0.0;
    for (int k = 0; k < ndm; k++) gt2 += gt(k) * gt(k);
    double E = 0.5 * kt * gt2;
    if (bondMat == 0) E += 0.5 * kAxialPerfect * s * s;
    return eleInfo.setDouble(E);
  }
  case 6: {
    double gt2 = 0.0;
    for (int k = 0; k < ndm; k++) gt2 += gt(k) * gt(k);
    return eleInfo.setDouble(sqrt(gt2));
  }
  case 7: return eleInfo.setDouble(kt);
  case 8: {
    double w = 0.0;
    if (bondMat != 0 && bondEnergyResp != 0) {
      if (bondEnergyResp->getResponse() == 0)
        w = bondEnergyResp->getInformation().theDouble;
    }
    return eleInfo.setDouble(bondScale * w);
  }
  case 9: return eleInfo.setVector(dirCur);  // dirCur refreshed by formBandTraction above
  case 10: return eleInfo.setVector(lambda);
  case 11: return eleInfo.setVector(g);
  case 12: { this->resolveBipenalty(); return eleInfo.setDouble(mPenalty); }
  case 13: {
    // same closed-form as getExplicitCriticalTimeStep (single source); 0 when off.
    double dt = this->getExplicitCriticalTimeStep();
    return eleInfo.setDouble(dt > 0.0 ? dt : 0.0);
  }
  case 14: {
    Vector v(3);
    v(0) = this->barStrain();
    v(1) = ypEpsMax;
    v(2) = ypOmega;
    return eleInfo.setVector(v);
  }
  default: return this->Element::getResponse(responseID, eleInfo);
  }
}

// ===========================================================================
//  J.A. Abell (ladruño): ladrunoSnapshot hooks
// ===========================================================================
int LadrunoEmbeddedRebar::setParameter(const char** argv, int argc, Parameter& param)
{
  int snapOp = LadrunoStateSlots<SnapSaved>::claim(snap, argv, argc);
  if (snapOp == 0)
    return -1;
  int res = -1;
  if (enforce == 1 || corot || nBar > 0)   // path-dependent element state of its own
    res = param.addObject(LadrunoStateSlots<SnapSaved>::ID0 + snapOp, this);
  if (bondMat != 0) {
    int r = bondMat->setParameter(argv, argc, param);
    if (r != -1) res = r;
  }
  return res;
}

int LadrunoEmbeddedRebar::updateParameter(int parameterID, Information& info)
{
  const int id0 = LadrunoStateSlots<SnapSaved>::ID0;
  if (snap == 0 || parameterID <= id0 || parameterID > id0 + 3)
    return -1;
  if (parameterID == id0 + LadrunoStateSlots<SnapSaved>::SAVE) {
    SnapSaved& v = snap->saveSlot();
    v.lambda = lambda;
    v.dirCur = dirCur;
    v.ypEpsMax = ypEpsMax;
    v.ypOmega = ypOmega;
    return 0;
  }
  if (parameterID == id0 + LadrunoStateSlots<SnapSaved>::RESTORE) {
    const SnapSaved* v = snap->find();
    if (v == 0) {
      opserr << "LadrunoEmbeddedRebar " << this->getTag() << " ladrunoRestoreState: no saved state '"
             << snap->slot().c_str() << "'\n";
      return -1;
    }
    lambda = v->lambda;
    dirCur = v->dirCur;
    ypEpsMax = v->ypEpsMax;
    ypOmega = v->ypOmega;
    return 0;
  }
  snap->clear();
  return 0;
}
