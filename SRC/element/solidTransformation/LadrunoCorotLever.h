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
// Created: 11/2026  (WP-276)
//
// LadrunoCorotLever — the ROTATIONAL LEVER term of the corotational solid
// tangent, Γᵀ W Γ, in closed form (double), header-only and OpenSees-free so
// the g++ gate (tests/ladruno_corot_dual_check.cpp, leg H) runs the exact
// arithmetic SolidTransformationCorot::globalizeStiff ships.
//
// The corot force is f_b = R f_d,b − (1/n) Σ_a R f_d,a − Γ_{:,b}ᵀ m with
// m = Σ_a x_a⁰ × (R f_d,a). Its lever-arm derivative −Γᵀ ∂m/∂x at fixed f_d has
// two parts: Γᵀ spin(R f_d,b), which is G1ᵀ (v2.0 assembles G1 + G1ᵀ), and
//
//     Γᵀ W Γ ,   W = Σ_a spin(x_a⁰) spin(R f_d,a)
//                  = Σ_a (R f_d,a) ⊗ x_a⁰ − (Σ_a x_a⁰ · R f_d,a) I ,
//
// (spin(a) spin(b) = b aᵀ − (a·b) I). W is the element's total-stress virial,
// so the term scales with the STRESS, not the strain (WP-269 quirk
// WP-269-corot-v2-drops-rotational-lever; issue #1186). With f_d = 0, W = 0.
//
// x_a⁰ are the CURRENT centred coordinates (SolidTransformationCorot::xrel),
// Γ the spatial spin map of the same frame. NOT symmetric: W − Wᵀ = spin(m),
// m = Σ_a x_a⁰ × R f_d,a the force moment (zero only when the element force is
// in moment balance); not symmetrised, and nothing downstream assumes a
// symmetric corot tangent.
//
// Who ships it (WP-276, owner option B): -corotTangent lever (METHOD_COROT_LEVER
// = 5), the LadrunoUP default; opt-in on LadrunoBrick and BezierTet10, whose
// default stays v2 (no lever).

#ifndef LadrunoCorotLever_h
#define LadrunoCorotLever_h

#include <LadrunoCorotKernel.h>   // MAXN / MAXDOF, matvec3 (read-only use)

namespace ladruno_corot {

// The 3x3 virial W (row-major) of the rotated core force about the centroid.
inline void corotLeverW(int n, const double R[9], const double (*xrel)[3],
                        const double *fd, double W[9])
{
  for (int i = 0; i < 9; i++) W[i] = 0.0;
  double tr = 0.0;
  for (int a = 0; a < n; a++) {
    const double f[3] = { fd[3*a], fd[3*a+1], fd[3*a+2] };
    double Rf[3]; matvec3(R, f, Rf);
    for (int k = 0; k < 3; k++)
      for (int l = 0; l < 3; l++)
        W[3*k + l] += Rf[k] * xrel[a][l];
    tr += xrel[a][0]*Rf[0] + xrel[a][1]*Rf[1] + xrel[a][2]*Rf[2];
  }
  W[0] -= tr; W[4] -= tr; W[8] -= tr;
}

// L = Γᵀ W Γ  (ndof x ndof, row-major, ndof = 3n), the term the v2.0 tangent
// dropped. Written, not accumulated: the caller adds it to its K.
inline void corotRotationalLever(int n, const double R[9], const double (*xrel)[3],
                                 const double (*Gamma)[MAXDOF], const double *fd,
                                 double *L)
{
  const int ndof = 3 * n;
  double W[9];
  corotLeverW(n, R, xrel, fd, W);
  double WG[3][MAXDOF];                         // W Γ  (3 x ndof)
  for (int k = 0; k < 3; k++)
    for (int c = 0; c < ndof; c++)
      WG[k][c] = W[3*k]*Gamma[0][c] + W[3*k+1]*Gamma[1][c] + W[3*k+2]*Gamma[2][c];
  for (int r = 0; r < ndof; r++)
    for (int c = 0; c < ndof; c++)
      L[r*ndof + c] = Gamma[0][r]*WG[0][c] + Gamma[1][r]*WG[1][c] + Gamma[2][r]*WG[2][c];
}

}  // namespace ladruno_corot

#endif
