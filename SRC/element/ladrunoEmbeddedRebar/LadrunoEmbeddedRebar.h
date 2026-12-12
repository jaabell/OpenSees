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

// Ladruno: embedded-reinforcement COUPLING element (ADR 20, v2 slice 2).
//
//   Ties ONE rebar node to a host solid element's nodes through precomputed
//   shape-function weights N_i, so a rebar mesh can be embedded in a NON-matching
//   concrete mesh. The element is a pure COUPLING (bond): the rebar's own axial
//   stiffness lives on a separate rebar element (corotTruss/beam) along the bar;
//   this element only enforces the bar<->concrete attachment.
//
//   External nodes: [ rebarNode, hostNode_1, ..., hostNode_M ].
//   Gap (relative displacement of the rebar point):
//       g = u_rebar - sum_i N_i u_host_i        (ndm-vector)
//   Decompose along the bar axis `dir` (unit): s = g . dir  (axial slip),
//   g_t = g - s*dir (transverse). Coupling traction:
//       t = F_axial(s) * dir + kt * g_t
//   F_axial = perfect: kAxial*s ; bond: bondMat->stress(s) * bondScale
//   (bondScale = perimeter * L_trib converts the tau-s law to a nodal force).
//   Resisting force  P = B^T t,  tangent  K = B^T D B,  with
//       B = [ I | -N_1 I | ... | -N_M I ],
//       D = (dF_axial/ds) dir(x)dir + kt (I - dir(x)dir)   (anisotropic, ADR D6).
//
//   MODE (ADR D2): this is MODE P (penalty coupling) — works in BOTH implicit and
//   explicit (it adds stiffness only, mass stays where it is). Perfect bond is
//   Mode P with a large axial penalty; bond-slip plugs LadrunoBondSlip into the
//   axial slot. MODE T (transformation / DOF-elimination, no penalty) is DEFERRED:
//   it needs a MULTI-retained constraint (u_rebar = sum N_i u_host_i), which the
//   stock single-retained MP_Constraint cannot express — a separate larger lift.
//
//   Element type of the REBAR itself (truss vs beam, ADR D6) is the user's choice
//   on the rebar mesh; this coupling element is identical for both (it couples
//   translations only). The host shape functions N_i are precomputed by the
//   generator (apeGmsh) from the host type + reference-config natural coords, so
//   the element is HOST-AGNOSTIC (it never needs to know the host element type).
//
//   classTag ELE_TAG_LadrunoEmbeddedRebar = 33005 (Ladruno private element band).
//   See Ladruno_implementation/20_ladruno_embedded_reinforcement_adr.md.
//   Written: N. Mora-Bowen (Ladruno), 2026.

#ifndef LadrunoEmbeddedRebar_h
#define LadrunoEmbeddedRebar_h

#include <LadrunoStateSlots.h>   // ladrunoSnapshot
#include <LadrunoUndampedElement.h>   // WP-123: refuses Rayleigh, zero getDamp
#include <ID.h>
#include <Vector.h>
#include <Matrix.h>

class Node;
class UniaxialMaterial;
class Channel;
class FEM_ObjectBroker;
class Response;

class LadrunoEmbeddedRebar : public LadrunoUndampedElement
{
 public:
  LadrunoEmbeddedRebar(int tag, int ndm, int rebarNode, const ID& hostNodes,
                       const Vector& shape, const Vector& dir,
                       double kt, double bondScale,
                       UniaxialMaterial* bondMat, double kAxialPerfect,
                       int hostEleTag = -1, bool ktAuto = false,
                       double ktAlpha = 0.0, bool corot = false,
                       const Vector* shapeB = 0, int enforce = 0,
                       bool bipenalty = false, int bpMode = 0,
                       double bpDt = 0.0, double bpBeta = 0.0);
  LadrunoEmbeddedRebar();
  ~LadrunoEmbeddedRebar();

  const char* getClassType(void) const { return "LadrunoEmbeddedRebar"; }

  // domain
  int getNumExternalNodes(void) const;
  const ID& getExternalNodes(void);
  Node** getNodePtrs(void);
  int getNumDOF(void);
  void setDomain(Domain* theDomain);

  // state
  int commitState(void);
  int revertToLastCommit(void);
  int revertToStart(void);
  int update(void);

  // matrices / forces
  const Matrix& getTangentStiff(void);
  const Matrix& getInitialStiff(void);
  const Matrix& getMass(void);
  const Vector& getResistingForce(void);
  const Vector& getResistingForceIncInertia(void);

  // ADR 20 §10.6 (D-bp-5) — this is a pure penalty COUPLING element; it must
  // carry NO physical Rayleigh damping. A stiffness-proportional βK applied to
  // the artificial (bipenalty-bounded) penalty mode would spuriously shrink the
  // reported damped dt_cr (CriticalTimeStep.cpp:249-255). The factors are refused
  // (getRayleighDampingFactors then returns the zero vector) and getDamp is zero:
  // both inherited from LadrunoUndampedElement (WP-123).

  // ADR 20 §10.6.1 — self-reported explicit critical step `2√(m_p/k_eff)` so a
  // -cfl explicit integrator (CriticalTimeStep) honors the bipenalty bound, which
  // the per-element eigensolve cannot see (λ_max=0; the massless free host slaves
  // out the constraint). Returns -1 ("no opinion") when bipenalty is off.
  double getExplicitCriticalTimeStep(void);

  // parallel
  int sendSelf(int commitTag, Channel& theChannel);
  int recvSelf(int commitTag, Channel& theChannel, FEM_ObjectBroker& theBroker);

  void Print(OPS_Stream& s, int flag = 0);

  Response* setResponse(const char** argv, int argc, OPS_Stream& s);
  int getResponse(int responseID, Information& eleInfo);

  // J.A. Abell (ladruño): ladrunoSnapshot (ladrunoSaveState / ladrunoRestoreState /
  // ladrunoClearState [slot]) reaches the bond law and, under -enforce al or
  // -corot, the element's own AL multiplier and bar axis
  int setParameter(const char** argv, int argc, Parameter& param);
  int updateParameter(int parameterID, Information& info);

  // J.A. Abell (ladruño): yield penetration, fib MC2010 6.1.1.3. The bond stress
  // is scaled by Omega_y(max committed bar strain); the bar strain is that of the
  // segments from the rebar node to the given neighbouring bar nodes, which become
  // extra (zero-stiffness) external nodes so the tie stays partition-safe.
  void setYieldPenetration(double epsY, double epsSu, const ID& barNodes);

 private:
  int ndm;                  // 2 or 3
  int nHost;                // number of host nodes M
  int nDOF;                 // element DOFs: (1 + M) * ndm, or the sum of the node ndf
                            // when a node has more than ndm DOFs (see dofMap)
  ID connectedNodes;        // [rebar, host_1..host_M]
  Vector Nshape;            // host shape-function weights N_i (size M)
  Vector dir;               // REFERENCE unit bar-axis direction (size ndm, frozen)

  // ADR 20 §10.5 — co-rotated bar axis. With `-corot`, the axial/transverse split
  // is taken against the CURRENT bar direction instead of the frozen reference
  // `dir`, so the coupling traction stays frame-objective under large host
  // rotation (the only true large-rotation defect — the gap g and the weights
  // N_i(ξ) are already objective). Direction = secant between the embed point
  // (weights Nshape) and a second point B along the bar (weights NshapeB), using
  // CURRENT host node positions: dirCur = normalize(Σ NshapeB_i x_i − Σ Nshape_i x_i).
  // v1 drops the ∂dir/∂u consistent-tangent term (EICR practice: exact for
  // explicit, converges for moderate per-step rotation under step-halving).
  bool corot;               // -corot: recompute the bar axis each step
  Vector NshapeB;           // weights at point B along the bar (size M; corot only)
  Vector dirCur;            // last co-rotated unit bar axis (reported by "dir")
  void currentBarAxis(Vector& d);  // fill d with the working bar axis (dir or secant)
  double kt;                // transverse penalty stiffness (resolved value)
  double bondScale;         // perimeter * L_trib (tau -> axial force)
  double kAxialPerfect;     // perfect-bond axial penalty (used when bondMat==0)
  UniaxialMaterial* bondMat;// optional axial bond-slip law (owns a getCopy)

  // ADR 20 §10.1/§10.4 — constraint-enforcement strategy (the `-enforce` flag).
  // 0 = penalty (Mode P, default); 1 = augmented Lagrangian (AL). nitsche /
  // transformation are not built (parser rejects them). AL adds a per-element
  // multiplier `lambda` to the traction (t = penalty/bond traction + lambda) with
  // the SAME tangent K = BᵀDB (lambda is constant within an inner solve), and a
  // per-step Uzawa update lambda += Δλ in commitState() — Δλ is the PERFECT-BOND
  // penalty traction (transverse kt·g_t always; axial kAxialPerfect·s only when
  // there is no bond law), so the physical τ–s bond slip is never driven to zero.
  // Drives the constraint gap → 0 at MODERATE kt (no kt→∞), fixing conditioning
  // and netting the artificial penalty energy → 0. No analysis-core change
  // (commitState is driver-called once per converged step). EXPLICIT (E=PENALTY=0,
  // E=AL=1).
  int enforce;              // 0 = penalty, 1 = augmented Lagrangian
  Vector lambda;            // AL multiplier (size ndm); committed, Uzawa-updated

  // ADR 20 §10.2a — auto-scaled transverse penalty. With `-kt auto`, kt is
  // resolved (lazily, on first stiffness/force assembly) from the host's own
  // initial stiffness so conditioning is mesh/material-independent:
  //     kt = ktAlpha * max_i |K_host(i,i)|   ( ~ ktAlpha * E_host * lch ).
  // Lazy (not at setDomain) to dodge element setDomain-ordering: by first
  // assembly the host has setDomain'd and getInitialStiff() is valid.
  int hostEleTag;           // -host element tag (>=0) for auto-kt; -1 if none
  bool ktAuto;              // -kt auto: resolve kt from the host stiffness
  double ktAlpha;           // dimensionless multiplier for the auto kt
  bool ktResolved;          // transient: auto kt already resolved this run
  void resolveAutoKt(void); // resolve kt from the host element if needed

  // ADR 20 §10.6 — bipenalty critical-time-step control (Askes & Hetherington
  // 2010). A stiffness-only penalty makes the spurious constraint frequency
  // ω_p ≈ √(k_eff/m_min) blow up dt_cr (and on this zero-mass element it is
  // INVISIBLE to CriticalTimeStep — a false-safe). Bipenalty pairs k_eff with a
  // mass penalty m_p lumped on the REBAR (slave) node only, bounding ω_p and
  // making the limit both visible (DGGEV self-reports λ_max=k_eff/m_p) and
  // user-tunable. Lumped-on-slave is a HARD constraint: the faithful m_p·BᵀB has
  // host N_iN_j off-diagonals that would densify M and corrupt DiagonalSOE.
  //   k_eff = max(k_axial0, kt)  (the stiffest coupled spring sets the bound).
  //   bpMode 0 (-dtcr dt):  m_p = k_eff·(dt/2)²        — explicit budget, no host.
  //   bpMode 1 (-wcap β):   m_p = k_eff/(β·ω_host)²    — ω_host=√(‖K_host‖/‖M_host‖).
  // Resolved lazily (first getMass) like auto-kt. Default OFF ⇒ m_p≡0 (mass stays
  // zero, bit-identical). Gated on -enforce penalty (AL needs no m_p). For
  // EXPLICIT analysis: in implicit transient the added m_p pollutes inertia — do
  // not enable there.
  bool bipenalty;           // -bipenalty: add the mass penalty m_p
  int bpMode;               // 0 = -dtcr budget, 1 = -wcap β (auto ω_host)
  double bpDt;              // -dtcr target step (bpMode 0)
  double bpBeta;            // -wcap penalty-frequency ratio β (bpMode 1)
  double mPenalty;          // resolved mass penalty m_p (per rebar DOF)
  bool bpResolved;          // transient: m_p already resolved this run
  double effectiveCouplingStiffness(void); // k_eff = max(k_axial0, kt)
  void resolveBipenalty(void);             // resolve m_p (after kt) if needed

  Node** theNodes;          // size 1 + M
  Matrix* K;                // nDOF x nDOF
  Vector* P;                // nDOF
  Matrix* M0;               // zero mass (nDOF x nDOF)
  Response* bondEnergyResp; // cached bondMat "energy" sub-response (ADR §10.2b)

  // committed/trial scalar slip is held by bondMat; nothing else is path-dep.
  // yield penetration (-yieldPen); nBar = 0 when off
  int nBar;                 // neighbouring bar nodes (0, 1 or 2), after the hosts
  double ypEpsY, ypEpsSu;   // yield and ultimate bar strain
  double ypEpsMax;          // max committed tensile bar strain (irreversible)
  double ypOmega;           // committed bond reduction factor Omega_y (1 = none)
  double ypOmegaT;          // trial Omega_y = Omega(max(ypEpsMax, current bar strain))
  double ypDOmega;          // dOmega_y/d(bar strain) at the trial state (0 unless loading past ypEpsMax)
  int ypJarg;               // bar node whose segment gives the max strain (-1 none)
  double barStrain(int* jarg = 0);   // current max strain of the bar segments at the tie
  double omegaOf(double eps) const;
  double omegaSlope(double eps) const;   // dOmega/deps
  void trialOmega(void);    // sets ypOmegaT, ypDOmega, ypJarg from the trial displacements
  void allocateNodes(void); // size theNodes, K, P, M0 for 1 + nHost + nBar nodes

  // J.A. Abell (ladruno): nodes with ndf > ndm (e.g. 6-DOF beam bar nodes in a
  // 3-DOF brick mesh). K, P and M0 stay in the compact layout (ndm per node, the
  // translations); the matrices handed out are scattered into the element layout
  // (all DOFs of every node, extra DOFs zero). dofMap is empty when every node has
  // exactly ndm DOFs, and the compact objects are returned as before.
  ID dofMap;                // compact index -> element index
  Matrix Kx, Mx;            // element-layout copies (only when dofMap is set)
  Vector Px;
  const Matrix& expandMatrix(const Matrix& A, Matrix& B);
  const Vector& expandVector(const Vector& a);

  struct SnapSaved { Vector lambda, dirCur; double ypEpsMax, ypOmega; };
  LadrunoStateSlots<SnapSaved>* snap;   // null until a snapshot is taken

  void formBandTraction(Vector& g, double& s, Vector& gt,
                        double& Faxial, double& kAxial); // helper
};

#endif
