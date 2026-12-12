/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
**                                                                    **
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

// Authors: Nicolas Mora Bowen, Guppi (Ladruño)
// Created: 11/2026  (WP-271, dual-number program #1174)
//
// LadrunoUPSensKernel — the parameter-seeded pass of LadrunoUP's DDM
// sensitivities (getResistingForceSensitivity / getDampSensitivity / ...).
//
// One ladruno_dual::Dual<1> pass of the SAME block kernels the element
// assembles with (LadrunoUPKernel.h addQ / addH / addS / addFseep and
// LadrunoUPHypoKernel.h gpPoroPerm / addQcur / addHScur / addFseepCur /
// addForceUHypo), seeded on the active ELEMENT parameter:
//
//   ID  setParameter name    seeds
//    3  xPerm                k̄_x
//    4  yPerm                k̄_y
//    5  zPerm (3D)           k̄_z
//    6  perm                 every k̄_i = θ at once (isotropic k̄ only: refused otherwise)
//    7  biotAlpha            α      (Q, 1/Q̄, the hypo coupling and −αp·m)
//    8  poro | porosity      n₀     (1/Q̄; hypo n(J; n₀) and the Kozeny–Carman n₀ normalisation)
//    9  Kf                   K_f    (1/Q̄)
//   10  Ks                   K_s    (1/Q̄; K_s <= 0 = incompressible grains, zero slope)
//
// The pass starts from the element's RAW inputs (α, n₀, K_f, K_s, k̄), never from
// a stored derived constant (the WP-267 lesson, quirk
// WP-267-defaulted-constant-frozen-by-derive): 1/Q̄ = n/K_f + (α − n)/K_s is
// re-derived as a dual, and so are hypo's n(J) = 1 − (1 − n₀)/J and the
// Kozeny–Carman scale kc(n; n₀). The auto stabilization α_stab = α₀h²/(K + 4G/3)
// depends on none of these parameters (h is geometry, K and G come from the
// skeleton material's initial tangent), so its element-parameter derivative is
// exactly zero.
//
// Every function here is header-only, OpenSees-free and value-consistent: the
// value part of each dual block equals the double block the element assembles,
// bit for bit (tests/ladruno_up_ddm_check.cpp gate A2), so the derivative is the
// derivative of the residual the element actually returns.

#ifndef LadrunoUPSensKernel_h
#define LadrunoUPSensKernel_h

#include <LadrunoDual.h>
#include <LadrunoUPKernel.h>
#include <LadrunoUPHypoKernel.h>

namespace ladruno_up_sens {

typedef ladruno_dual::Dual<1> D1;
using ladruno_dual::value;

// LadrunoUP parameter IDs (setParameter → Parameter::addObject id). 1 is the
// updateMaterialStage co-registration (not a differentiable parameter).
enum ParamID {
  PID_STAGE = 1,
  PID_XPERM = 3, PID_YPERM = 4, PID_ZPERM = 5, PID_PERM = 6,
  PID_BIOT_ALPHA = 7, PID_PORO = 8, PID_KF = 9, PID_KS = 10
};

inline bool isElementParam(int pid) { return pid >= PID_XPERM && pid <= PID_KS; }

// One Parameter may hold SEVERAL of an element's ids (`parameter 1 element 1
// xPerm` + `addToParameter 1 element 1 yPerm`): Parameter::activate calls
// activateParameter once per id, so the element keeps a MASK of active ids
// (bit pid), never just the last one. Every id sets its input to θ in
// updateParameter, so each seeds a derivative of exactly 1 (not a sum).
inline unsigned maskBit(int pid) { return isElementParam(pid) ? (1u << pid) : 0u; }

// The element's raw scalar inputs, on scalar P.
template <class P>
struct Params {
  P alpha, n0, Kf, Ks;
  P kbar[3];
};

// The raw inputs as Dual<1>, derivative 1 on the active parameter (none if pid
// is not an element parameter: then every derivative below is zero).
inline Params<D1> seedMask(unsigned mask, int ndm, double alpha, double n0,
                           double Kf, double Ks, const double kbar[3])
{
  Params<D1> q;
  q.alpha = D1(alpha);
  q.n0 = D1(n0);
  q.Kf = D1(Kf);
  q.Ks = D1(Ks);
  for (int i = 0; i < 3; i++) q.kbar[i] = D1(kbar[i]);
  if (mask & maskBit(PID_XPERM)) q.kbar[0].d[0] = 1.0;
  if (mask & maskBit(PID_YPERM)) q.kbar[1].d[0] = 1.0;
  if ((mask & maskBit(PID_ZPERM)) && ndm == 3) q.kbar[2].d[0] = 1.0;
  if (mask & maskBit(PID_PERM))
    for (int i = 0; i < ndm; i++) q.kbar[i].d[0] = 1.0;
  if (mask & maskBit(PID_BIOT_ALPHA)) q.alpha.d[0] = 1.0;
  if (mask & maskBit(PID_PORO)) q.n0.d[0] = 1.0;
  if (mask & maskBit(PID_KF))   q.Kf.d[0] = 1.0;
  if (mask & maskBit(PID_KS))   q.Ks.d[0] = 1.0;
  return q;
}

// One id (the check's entry point): seedMask with that id's bit.
inline Params<D1> seed(int pid, int ndm, double alpha, double n0, double Kf,
                       double Ks, const double kbar[3])
{
  return seedMask(maskBit(pid), ndm, alpha, n0, Kf, Ks, kbar);
}

// 1/Q̄ with the element constructor's guard (K_f <= 0 => storage 0).
template <class P>
inline P storage(const Params<P> &q)
{
  if (q.Kf > 0.0)
    return ladruno_up::oneOverQbar(q.n0, q.Kf, q.alpha, q.Ks);
  return P(0.0);
}

// --------------------------------------------------------------------------- //
//  -geom linear | corot: the geometry-fixed blocks (LadrunoUP::buildStaticBlocks)
//  as functions of the parameters. Same kernel calls in the same order.
//    dNu    nGP·nNodes·ndm   per-GP solid gradients
//    dNuBar nNodes·ndm       element-mean gradients (B-bar Q), or null (std)
//    Np     nGP·nP, dNp nGP·nP·ndm, dv nGP
//  Q (nU·nP), H, S (nP·nP) are ZEROED here.
// --------------------------------------------------------------------------- //
template <class P>
inline void linearBlocks(int nGP, int nNodes, int nP, int ndm,
                         const double *dNu, const double *dNuBar,
                         const double *Np, const double *dNp, const double *dv,
                         const Params<P> &q, P *Q, P *H, P *S)
{
  const int nU = nNodes * ndm;
  for (int k = 0; k < nU * nP; k++) Q[k] = 0.0;
  for (int k = 0; k < nP * nP; k++) { H[k] = 0.0; S[k] = 0.0; }
  const P invQ = storage(q);
  for (int gp = 0; gp < nGP; gp++) {
    const double *dNuQ = dNuBar ? dNuBar : dNu + gp * nNodes * ndm;
    const double *Npg = Np + gp * nP;
    const double *dNpg = dNp + gp * nP * ndm;
    ladruno_up::addQ(dNuQ, Npg, nNodes, nP, ndm, q.alpha, dv[gp], Q, nP);
    ladruno_up::addH(dNpg, nP, ndm, q.kbar, dv[gp], H, nP);
    ladruno_up::addS(Npg, nP, invQ, dv[gp], S, nP);
  }
}

// The seepage source of LadrunoUP::getResistingForce (linear | corot):
// drive[gp·3 + i] is the per-GP drive the residual used (fluid body − ü under
// -dynSeepage, pulled back by Rᵀ under corot). fseep (nP) is ZEROED here.
template <class P>
inline void linearSeep(int nGP, int nP, int ndm, const double *dNp,
                       const double *dv, const Params<P> &q, double rhoF,
                       const double *drive, P *fseep)
{
  for (int k = 0; k < nP; k++) fseep[k] = 0.0;
  for (int gp = 0; gp < nGP; gp++)
    ladruno_up::addFseep(dNp + gp * nP * ndm, nP, ndm, q.kbar, rhoF,
                         drive + gp * 3, dv[gp], fseep);
}

// --------------------------------------------------------------------------- //
//  -geom hypo: the parameter-dependent pieces of ONE Gauss point at the
//  element's cached trial kinematics (LadrunoUP::updateHypo's R₁, J₁, ∇ₓN,
//  dv_cur, tr(Δε)), ACCUMULATED into
//    fu   (3·nNodes)  ∫ ∇ₓNᵀ (R₁ σ̂ R₁ᵀ − α p m) dv     (u-rows, no body load)
//    Q    (3·nNodes·nP) current-config coupling (getDamp's velocity fallback)
//    H, S (nP·nP)     current-config Darcy (Kozeny–Carman) and storage 1/Q̄(n(J; n₀))
//    fseep (nP)       ∫ ∇ₓNᵀ k_sp ρ_f drive dv
//    cpl  (nP)        Σ N_p α tr(Δε) dv                 (the incremental coupling)
//  sMat is the material stress in the unrotated frame as P (value: getStress;
//  derivative: the material's conditional stress sensitivity, zero if none).
//  The kinematics are held fixed: this is ∂r/∂θ at fixed trial and committed
//  states (LadrunoUP.h documents what that leaves out on hypo).
// --------------------------------------------------------------------------- //
template <class P>
inline void hypoGP(int nNodes, int nP, const double R1[9], double J1,
                   const double *gU, const double *gP, double dvCur, double trDeps,
                   const double *Np, const P sMat[6], double p,
                   const Params<P> &q, bool kozenyCarman, double rhoF,
                   const double drive[3],
                   P *fu, P *Q, P *H, P *S, P *fseep, P *cpl)
{
  using namespace ladruno_up_hypo;
  P R[9], gUP[MAXU], gPP[MAXP * 3];
  for (int c = 0; c < 9; c++) R[c] = R1[c];
  for (int k = 0; k < 3 * nNodes; k++) gUP[k] = gU[k];
  for (int k = 0; k < 3 * nP; k++) gPP[k] = gP[k];
  const P J(J1), dv(dvCur), pp(p);

  P invQ, ksp[9];
  gpPoroPerm(J, R, q.n0, q.Kf, q.alpha, q.Ks, q.kbar, kozenyCarman, invQ, ksp);
  addQcur(nNodes, nP, gUP, Np, q.alpha, dv, Q);
  addHScur(nP, gPP, ksp, Np, invQ, dv, H, S);
  addFseepCur(nP, gPP, ksp, rhoF, drive, dv, fseep);
  addForceUHypo(nNodes, R, sMat, pp, gUP, dv, q.alpha, fu);
  for (int bb = 0; bb < nP; bb++)
    cpl[bb] += Np[bb] * q.alpha * trDeps * dv;
}

// Derivative part of a Dual<1> array.
inline void deriv(const D1 *x, int n, double *out)
{
  for (int k = 0; k < n; k++) out[k] = x[k].d[0];
}

} // namespace ladruno_up_sens

#endif
