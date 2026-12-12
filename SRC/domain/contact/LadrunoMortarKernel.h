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

// ADR-41 C1 — LadrunoMortarKernel: header-only, OpenSees-free segment-to-segment
// MORTAR integration. The clip → sub-triangle Gauss → mortar matrices D_IJ, M_IK and
// the weighted gap g̃_I, for ONE slave/master facet pair. NO OpenSees types — raw arrays of
// a scalar T (double, or a ladruno_dual::Dual since WP-270) + <cmath> + LadrunoDual.h (and
// the SHIPPED LadrunoContactProjection); numpy-oracle-testable without building OpenSees.
// Mirrors the LadrunoJ2Kernel.h / LadrunoFrictionKernel.h discipline.
//
// This is the first NET-NEW mortar mechanics in the fork (A1/A2 were extractions). The
// hard part is the OVERLAP CLIP — the only genuinely new algorithm (Sutherland-Hodgman
// of slave∩master on a common auxiliary plane, fan-triangulated). The projection of each
// Gauss point onto the master facet is LadrunoContactProjection::projectFull's algorithm;
// since WP-270 it runs through a VERBATIM T-transcription (projectFullT below, so a dual
// can pass through it), held equal to the shipped projectFull bit for bit by the PROJ leg
// of tests/ladruno_mortar_dual_check.cpp (the one-projection / no-staleness rule, now
// enforced by a gate instead of by a call; follow-up #1198: template the projection header itself).
//
// STANDARD (not dual) basis — ADR-47 owns the dual/biorthogonal basis:
//   D_IJ += w·J · N_I^s · N_J^s              (slave–slave mortar matrix)
//   M_IK += w·J · N_I^s · φ_K^m              (slave–master mortar matrix)
//   g̃_I += w·J · N_I^s · ( (x_s − x_m)·n )   (weighted gap, NORMAL INSIDE the integral —
//                                             ADR-41 fixed D1's flat-facet factoring)
// with J = A_aux / |n_s·n0|  (flat-facet area ratio: aux-plane cell → slave-surface area;
// for a flat slave facet this ratio is constant and exact). C1 is geometry + the patch
// test ONLY: it returns D, M, g̃ and the per-GP geometry — NO traction, NO λ, NO ALM
// (enforcement = C2; friction via LadrunoFrictionKernel = C3).
//
// SCOPE / known limitations (ADR-41 C1 adversarial review — see [[LEDGER_quirks]]):
//   - FLAT, CONVEX tri/quad facets only. Non-convex (concave/bow-tie) facets are REFUSED
//     (integratePair returns -1 via isConvex2) — they would otherwise integrate over the
//     convex hull / truncate the clip. A NON-PLANAR (warped) slave facet is NOT refused
//     but the constant `J = A_aux/|n_s·n0|` then biases the area measure (≈0.7% at a
//     0.3·edge out-of-plane lift); the partition-of-unity and patch-test gates still pass
//     because they reduce to Σφ=1 (measure-independent). The exact fix — a per-sub-triangle
//     slave Jacobian |g1×g2| — is C2/ADR-47 work; flagged, not solved, in C1.
//
// Gates (proved oracle-first in contact_prototypes/proto_c1_mortar.py, 24/24):
//   - Sutherland-Hodgman clip area vs known cases (incl. the 2(√2−1) octagon).
//   - partition of unity  Σ_K M_IK == Σ_J D_IJ  to 1e-12 (matched AND non-matched).
//   - CONSTANT-pressure patch test on a NON-MATCHED 2-block mesh: P=D⁻¹M transfers a
//     uniform field to ≤1e-6 (THE headline falsifier).
//   - clip is EXACT at low order (M(o2)==M(o4)); the clip-blind rule is O(40%) biased and
//     only converges under heavy refinement — why the clip is in the MVP, not deferred.
//   - weighted gap g̃ linear-exact (uniform + tilted-plane gap); FD d g̃/d(coord) check.
//
// ADR-78 (quadratic mortar facets): the kernel additionally accepts SERENDIPITY facets —
// quad8 (nps 8) and tri6 (nps 6), corners-first node ordering (gmsh / OpenSees 20-node-
// brick face convention). ALL GEOMETRY stays on the CORNER polygon (aux plane, clip,
// inverse isomap, projectFull — the shipped, gated code paths); only the BASIS EVALUATION
// changes: shapeFull() evaluates the full serendipity N/φ at the mapped Gauss points.
// Exact (not approximate) in scope, because a flat facet with midsides AT the edge
// midpoints has a serendipity map that reduces IDENTICALLY to the corner map — and that
// precondition is a GUARD: a curved / midside-displaced quadratic facet returns the new
// status -2 (INVALID GEOMETRY — the caller must hard-error, never silently skip; -1 stays
// "empty overlap, skip"). Oracle: kinematic_tie_validation/proto_p2_2_quad8_mortar.py.
//
// See Ladruno_implementation/{41_ladruno_mortar_alm_contact,48_ladruno_contact_capstone,
// 78_ladruno_quadratic_mortar_tie}_adr.md and _adr41_c1_design.md.
//
// WP-270 (D-MORTAR, dual-number program #1174): every geometry helper and the pair
// integration are templated on the scalar T (rule 1: template, don't fork). T = double is
// the shipped path, bit-identical to the pre-WP header (tests/ladruno_mortar_dual_check.cpp
// BITS/DUMP legs, -ffp-contract=off). T = ladruno_dual::Dual<N> carries exact derivatives
// through the clip, the auxiliary plane, the inverse isomap and the master projection, so
// linearizePair() returns the exact dD, dM, dg~, dn and dxi of the pair that C1 left as a
// stub, and pairNormalTangent() assembles the consistent normal-contact tangent behind the
// mortar `-geomtan` option (LadrunoContactFE::addMortarTang). The two local Newton solves
// (the quad inverse isomap, the master projection) take one implicit-function step at the
// converged point with the EXACT Jacobian (rule 4; the projection's Gauss-Newton matrix
// lacks the d.x_,xi-eta curvature term, so the IFT step adds it).
//
// KINKS (rule 6). The derivative is exact for a FIXED clip topology. The topology changes
// when a slave corner crosses a master edge line (or a master corner a slave edge line), when
// two clip vertices coincide (dedupe), when a fan sub-triangle degenerates, or when a GP's
// back-map / projection fails. There the derivative is one-sided (the dual returns the side
// the value branches select), and for a NON-AFFINE pair (a non-parallelogram quad) the
// residual itself jumps by the quadrature error, because the fan centroid is the vertex mean
// and a vertex appears or disappears. The oracle keeps its states off those events and reports
// the kink states separately (KINK lines). Quirk: WP-270-mortar-clip-topology-kinks.md.

#ifndef LadrunoMortarKernel_h
#define LadrunoMortarKernel_h

#include <cmath>
#include <type_traits>
#include <LadrunoDual.h>                 // WP-262: forward-mode dual numbers (WP-270 linearization)
#include "LadrunoContactProjection.h"

namespace LadrunoMortarKernel {

namespace LP = LadrunoContactProjection;   // shipped projection (projectFull, shape, ...)

// WP-270: unqualified math (ADL picks ladruno_dual::sqrt/fabs for a Dual; std:: for double).
using std::sqrt;
using std::fabs;

// limits: a facet has ≤8 nodes (serendipity, ADR-78) but its CORNER polygon has ≤4; the
// clip runs on corner polygons, so a convex tri/quad ∩ tri/quad clip still has ≤8
// vertices and ≤8 fan sub-triangles; the GP rule has ≤12 points per sub-triangle
// (degree-6 Dunavant for quadratic pairs, ADR-78 D4).
static const int MAXN  = 8;    // max facet nodes (serendipity quad8)
static const int MAXV  = 8;    // max clip-polygon vertices
static const int MAXGP = 12;   // max Gauss points per sub-triangle
static const int MAXGPPAIR = MAXV * MAXGP;   // WP-270: max GPs of one pair (trace sizes)

// corner count of a facet: tri3/quad4 are all corners; tri6/quad8 are corners-first.
inline int ncorner(int nps) { return (nps <= 4) ? nps : nps / 2; }

// WP-270: the plain double under a (possibly dual) scalar; branches and tolerances read it.
template <class T> inline double vv(const T& x) { return ladruno_dual::value(x); }

// ------------------------------------------------------------------ result of one pair
template <class T>
struct PairResultT {
    int    status;     // 0 accumulated, -1 empty/degenerate overlap (skip),
                       // -2 INVALID quadratic facet geometry (caller must hard-error)
    int    ngp;        // number of Gauss points integrated (0 ⇒ no contribution)
    T      area;       // ∫ dΓ over the overlap (slave-surface measure)
    T      gapL1;      // ∫ |g_N| dΓ over the overlap (the ADR-78 sign-free gap guard)
    T      D[MAXN][MAXN]; // slave–slave mortar  D_IJ   (rows/cols = slave nodes)
    T      M[MAXN][MAXN]; // slave–master mortar M_IK   (rows = slave, cols = master nodes)
    T      g[MAXN];    // weighted gap g̃_I           (one per slave node)
};
typedef PairResultT<double> PairResult;   // the shipped (double) result

// WP-270: optional per-GP record of one pair integration (the dxi / dn the linearization
// reports). Large for a Dual T: allocate it statically or on the heap.
template <class T>
struct GPTrace {
    int n;                       // GPs recorded (== PairResult::ngp)
    T   xiS[MAXGPPAIR][2];       // slave parent coords of the GP (inverse isomap)
    T   xiM[MAXGPPAIR][2];       // master parent coords of its projection
    T   nrm[MAXGPPAIR][3];       // projection normal p.n (the normal inside g̃)
    T   gN[MAXGPPAIR];           // the GP normal gap
    T   wJ[MAXGPPAIR];           // the GP weight × slave-surface Jacobian
};

// =============================================================== small 3-vector helpers
// verbatim transcriptions of LP::dot3/cross3/norm3 (identical operation order), on T.
template <class A, class B> inline A dot3(const A a[3], const B b[3]) {
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
}
template <class T> inline void cross3(const T a[3], const T b[3], T c[3]) {
    c[0] = a[1]*b[2] - a[2]*b[1];
    c[1] = a[2]*b[0] - a[0]*b[2];
    c[2] = a[0]*b[1] - a[1]*b[0];
}
template <class T> inline T norm3(const T a[3]) { return sqrt(dot3(a, a)); }

// =============================================================== small 2D helpers
template <class T> inline T signedArea2(const T P[][2], int n) {
    T a = 0.0;
    for (int i = 0; i < n; i++) { int j = (i + 1) % n; a += P[i][0]*P[j][1] - P[j][0]*P[i][1]; }
    return 0.5 * a;
}

// reverse the winding of an n-vertex polygon in place (to enforce CCW).
template <class T> inline void reverse2(T P[][2], int n) {
    for (int i = 0, j = n - 1; i < j; i++, j--) {
        T tx = P[i][0], ty = P[i][1];
        P[i][0] = P[j][0]; P[i][1] = P[j][1];
        P[j][0] = tx;      P[j][1] = ty;
    }
}
template <class T> inline void ensureCCW(T P[][2], int n) { if (signedArea2(P, n) < 0.0) reverse2(P, n); }

// convexity test for a CCW polygon: every consecutive turn must be a (weak) left turn.
// The mortar path REQUIRES convex projected facets — Sutherland-Hodgman needs a convex
// CLIP polygon, and a non-convex SUBJECT would be silently integrated over its convex
// hull (wrong area) / truncate the clip buffer (diverging from the oracle). A flat,
// convex tri/quad facet always projects to a convex polygon; a concave/bow-tie or
// strongly-warped facet does not ⇒ the caller REFUSES the pair (gate, ADR-41 C1 review).
template <class T> inline bool isConvex2(const T P[][2], int n, double tol = 1e-12) {
    if (n < 3) return false;
    T scale = 0.0;                               // edge-length scale for a relative tol
    for (int i = 0; i < n; i++) {
        int j = (i + 1) % n;
        T ex = P[j][0]-P[i][0], ey = P[j][1]-P[i][1];
        T e = sqrt(ex*ex + ey*ey);
        if (e > scale) scale = e;
    }
    if (scale < 1e-300) return false;
    for (int i = 0; i < n; i++) {
        int j = (i + 1) % n, k = (i + 2) % n;
        T ax = P[j][0]-P[i][0], ay = P[j][1]-P[i][1];
        T bx = P[k][0]-P[j][0], by = P[k][1]-P[j][1];
        if (ax*by - ay*bx < -tol * scale * scale) return false;   // a right turn ⇒ concave
    }
    return true;
}

// intersection of segment S->E with the infinite line A->B (Sutherland-Hodgman edge).
template <class T> inline void iline(const T S[2], const T E[2], const T A[2],
                                     const T B[2], T out[2]) {
    T d1x = E[0]-S[0], d1y = E[1]-S[1];
    T d2x = B[0]-A[0], d2y = B[1]-A[1];
    T den = d1x*d2y - d1y*d2x;
    if (fabs(den) < 1e-300) { out[0] = S[0]; out[1] = S[1]; return; }
    T t = ((A[0]-S[0])*d2y - (A[1]-S[1])*d2x) / den;
    out[0] = S[0] + t*d1x;  out[1] = S[1] + t*d1y;
}

// Sutherland-Hodgman: subject ∩ clip, both CCW, CLIP CONVEX (tri/quad ⇒ convex). Writes
// the (convex) intersection into out[][2], returns its vertex count (≤ ns+nc, ≤ MAXV).
template <class T> inline int clipPolygon(const T subj[][2], int ns, const T clip[][2], int nc,
                                          T out[][2]) {
    T buf[2][MAXV + 4][2];
    int cur = 0, n = ns;
    for (int i = 0; i < ns; i++) { buf[cur][i][0] = subj[i][0]; buf[cur][i][1] = subj[i][1]; }
    for (int e = 0; e < nc; e++) {
        const T *A = clip[e];
        const T *B = clip[(e + 1) % nc];
        T ex = B[0]-A[0], ey = B[1]-A[1];
        int nxt = 1 - cur, m = 0;
        if (n == 0) { cur = nxt; break; }
        const T *S = buf[cur][n - 1];
        T sS = ex*(S[1]-A[1]) - ey*(S[0]-A[0]);        // >0 ⇒ inside (left of A->B)
        for (int i = 0; i < n && m < MAXV + 3; i++) {
            const T *E = buf[cur][i];
            T sE = ex*(E[1]-A[1]) - ey*(E[0]-A[0]);
            if (sE >= 0.0) {
                if (sS < 0.0) { iline(S, E, A, B, buf[nxt][m]); m++; }
                buf[nxt][m][0] = E[0]; buf[nxt][m][1] = E[1]; m++;
            } else if (sS >= 0.0) {
                iline(S, E, A, B, buf[nxt][m]); m++;
            }
            S = E; sS = sE;
        }
        cur = nxt; n = m;
    }
    if (n > MAXV) n = MAXV;
    for (int i = 0; i < n; i++) { out[i][0] = buf[cur][i][0]; out[i][1] = buf[cur][i][1]; }
    return n;
}

// merge near-coincident consecutive vertices; returns the surviving count.
template <class T> inline int dedupe(T P[][2], int n, double tol = 1e-12) {
    T tmp[MAXV][2]; int m = 0;
    for (int i = 0; i < n; i++) {
        int j = (i + 1) % n;
        T dx = P[i][0]-P[j][0], dy = P[i][1]-P[j][1];
        if (sqrt(dx*dx + dy*dy) > tol) { tmp[m][0] = P[i][0]; tmp[m][1] = P[i][1]; m++; }
    }
    for (int i = 0; i < m; i++) { P[i][0] = tmp[i][0]; P[i][1] = tmp[i][1]; }
    return m;
}

// =============================================================== facet geometry
// unit normal of a (flat) facet, oriented so n·refDir > 0. quad: cross of the diagonals.
template <class T>
inline bool facetNormal(int nps, const T X[4][3], const double refDir[3], T n[3]) {
    T a[3], b[3], raw[3];
    if (nps == 3) {
        for (int d = 0; d < 3; d++) { a[d] = X[1][d]-X[0][d]; b[d] = X[2][d]-X[0][d]; }
    } else {
        for (int d = 0; d < 3; d++) { a[d] = X[2][d]-X[0][d]; b[d] = X[3][d]-X[1][d]; }
    }
    cross3(a, b, raw);
    T j = norm3(raw);
    if (j < 1e-300) return false;
    for (int d = 0; d < 3; d++) n[d] = raw[d] / j;
    if (dot3(n, refDir) < 0.0) for (int d = 0; d < 3; d++) n[d] = -n[d];
    return true;
}

// auxiliary plane from the MASTER facet: origin x0=centroid, normal n0, orthonormal axes.
template <class T>
inline bool auxPlane(int nps, const T X[4][3], const double refDir[3],
                     T x0[3], T n0[3], T e1[3], T e2[3]) {
    for (int d = 0; d < 3; d++) {
        x0[d] = 0.0;
        for (int i = 0; i < nps; i++) x0[d] += X[i][d];
        x0[d] /= nps;
    }
    if (!facetNormal(nps, X, refDir, n0)) return false;
    T t[3];
    for (int d = 0; d < 3; d++) t[d] = X[1][d] - X[0][d];
    T tn = dot3(t, n0);
    for (int d = 0; d < 3; d++) e1[d] = t[d] - tn * n0[d];
    T e1n = norm3(e1);
    if (e1n < 1e-300) return false;
    for (int d = 0; d < 3; d++) e1[d] /= e1n;
    cross3(n0, e1, e2);
    return true;
}

template <class T>
inline void to2d(const T X[3], const T x0[3], const T e1[3], const T e2[3], T uv[2]) {
    T d[3] = { X[0]-x0[0], X[1]-x0[1], X[2]-x0[2] };
    uv[0] = dot3(d, e1);  uv[1] = dot3(d, e2);
}

// verbatim transcription of LP::shape on T (bilinear quad / linear tri + parent derivatives).
template <class T>
inline void shapeT(int nps, const T& xi, const T& eta, T N[4], T dNxi[4], T dNeta[4]) {
    if (nps == 4) {
        N[0] = 0.25*(1-xi)*(1-eta);  N[1] = 0.25*(1+xi)*(1-eta);
        N[2] = 0.25*(1+xi)*(1+eta);  N[3] = 0.25*(1-xi)*(1+eta);
        dNxi[0] = -0.25*(1-eta);  dNxi[1] =  0.25*(1-eta);
        dNxi[2] =  0.25*(1+eta);  dNxi[3] = -0.25*(1+eta);
        dNeta[0] = -0.25*(1-xi);  dNeta[1] = -0.25*(1+xi);
        dNeta[2] =  0.25*(1+xi);  dNeta[3] =  0.25*(1-xi);
    } else { // tri-3
        N[0] = 1 - xi - eta;  N[1] = xi;  N[2] = eta;  N[3] = 0.0;
        dNxi[0] = -1.0;  dNxi[1] = 1.0;  dNxi[2] = 0.0;  dNxi[3] = 0.0;
        dNeta[0] = -1.0; dNeta[1] = 0.0; dNeta[2] = 1.0; dNeta[3] = 0.0;
    }
}

// recover ξ_s s.t. Σ N_I(ξ_s)·UV_I = q  (UV = slave nodes in aux 2D). tri-3: affine;
// quad: bounded inverse-bilinear Newton (same pattern as LadrunoContactProjection).
// Returns TRUE on convergence (residual < tolR / non-degenerate affine map); FALSE lets
// the caller SKIP that GP instead of integrating a wrong root (ADR-41 C1 review). With
// the convex-facet guard in integratePair this cannot fail in C1, but the de-risk flag
// mirrors LadrunoContactProjection::project — no silent last-iterate.
template <class T>
inline bool inverseIsomap2D(int nps, const T UV[4][2], const T q[2],
                            T &xi, T &eta, double tolR = 1e-13, int maxIt = 20) {
    if (nps == 3) {
        T a00 = UV[1][0]-UV[0][0], a01 = UV[2][0]-UV[0][0];
        T a10 = UV[1][1]-UV[0][1], a11 = UV[2][1]-UV[0][1];
        T det = a00*a11 - a01*a10;
        T scale = sqrt((a00*a00+a10*a10)*(a01*a01+a11*a11));
        if (fabs(det) < 1e-14 * (scale + 1e-300)) { xi = eta = 0.0; return false; }
        T rx = q[0]-UV[0][0], ry = q[1]-UV[0][1];
        xi  = ( a11*rx - a01*ry) / det;
        eta = (-a10*rx + a00*ry) / det;
        return true;
    }
    bool conv = false;
    if constexpr (ladruno_dual::is_dual<T>::value) {
        static_assert(std::is_same<decltype(T().v), double>::value,
                      "WP-273: the value-iterated local solve takes a first-order Dual only");
        // WP-273: iterate on the VALUES (the double instantiation: the same operations, so
        // the same ξ bit for bit), then take only the implicit-function step below in Dual.
        // The IFT step's lanes are −J⁻¹ ∂r/∂p whatever lanes ξ carried in, so iterating
        // the lanes was pure cost; a non-converged solve is skipped by the caller either way.
        double UVv[4][2], qv[2] = { vv(q[0]), vv(q[1]) }, xv = 0.0, ev = 0.0;
        for (int i = 0; i < 4; i++) { UVv[i][0] = vv(UV[i][0]); UVv[i][1] = vv(UV[i][1]); }
        conv = inverseIsomap2D<double>(nps, UVv, qv, xv, ev, tolR, maxIt);
        xi = T(xv); eta = T(ev);
    } else {
    T N[4], dNxi[4], dNeta[4];
    xi = 0.0; eta = 0.0;
    for (int it = 0; it < maxIt; it++) {
        shapeT(4, xi, eta, N, dNxi, dNeta);
        T rx = -q[0], ry = -q[1], j00 = 0, j01 = 0, j10 = 0, j11 = 0;
        for (int i = 0; i < 4; i++) {
            rx += N[i]*UV[i][0];  ry += N[i]*UV[i][1];
            j00 += dNxi[i]*UV[i][0];  j01 += dNeta[i]*UV[i][0];
            j10 += dNxi[i]*UV[i][1];  j11 += dNeta[i]*UV[i][1];
        }
        if (sqrt(vv(rx)*vv(rx) + vv(ry)*vv(ry)) < tolR) { conv = true; break; }
        T det = j00*j11 - j01*j10;
        if (fabs(det) < 1e-300) break;
        T dxi  = ( j11*rx - j01*ry) / det;
        T deta = (-j10*rx + j00*ry) / det;
        xi  -= dxi;
        eta -= deta;
        // contact-review fix (2026-07, the PR-1 project() pattern): the absolute tolR
        // (1e-13) operates on a LENGTH-unit residual (aux-plane UV ~ facet size h) whose
        // noise floor is ~eps·h — for facet edges ≳2000 length units it was UNREACHABLE,
        // the caller silently SKIPped the GP, and mortar contact / `-mortar` ties quietly
        // lost most of their integration (378/400 GPs dead at h=5e4). The parametric step
        // is scale-free (parent coords are O(1)); step-converged returns the identical
        // (ξ,η) as residual-converged one iteration later for the affine-dominated maps
        // the convex-facet guard admits.
        if (fabs(dxi) + fabs(deta) < 1e-10) { conv = true; break; }
    }
    }
    if constexpr (ladruno_dual::is_dual<T>::value) {
        // WP-270 rule 4: one implicit-function step at the converged root, the EXACT Jacobian
        // (the bilinear map's), its value zeroed so ξ stays bit-identical to the double path.
        if (conv) {
            // WP-273: ξ carries no lanes here, so N and ∂N are double constants.
            double Nv[4], dNxv[4], dNev[4];
            shapeT<double>(4, vv(xi), vv(eta), Nv, dNxv, dNev);
            T rx = -q[0], ry = -q[1];
            double j00 = 0, j01 = 0, j10 = 0, j11 = 0;
            for (int i = 0; i < 4; i++) {
                rx += Nv[i]*UV[i][0];  ry += Nv[i]*UV[i][1];
                j00 += dNxv[i]*vv(UV[i][0]);  j01 += dNev[i]*vv(UV[i][0]);
                j10 += dNxv[i]*vv(UV[i][1]);  j11 += dNev[i]*vv(UV[i][1]);
            }
            double det = j00*j11 - j01*j10;
            T cxi  = ( j11*rx - j01*ry) / det;
            T ceta = (-j10*rx + j00*ry) / det;
            ladruno_dual::zero_value(cxi);  ladruno_dual::zero_value(ceta);
            xi -= cxi;  eta -= ceta;
        }
    }
    return conv;
}

// =============================================================== master projection on T
// WP-270: verbatim transcriptions of LP::project / normalOriented / projectFull on T (the
// mortar path reads status, (ξ,η), n and φ only). The check's PROJ leg proves projectFullT<double>
// == LP::projectFull bit for bit, so a change to the shipped projection fails it.
template <class T>
struct ProjectionT {
    int status;          // 0 conv in-bounds, 1 conv out-of-bounds, -1 no valid projection
    T   xi, eta;         // master parametric coords at the closest point
    T   n[3];            // oriented unit normal (toward refDir)
    T   phi[4];          // master shape fns at the projection (φ[3]=0 for tri-3)
};

template <class T>
inline void interpT(int nps, const T N[4], const T X[4][3], T xbar[3]) {
    for (int d = 0; d < 3; d++) {
        xbar[d] = 0.0;
        for (int i = 0; i < nps; i++) xbar[d] += N[i] * X[i][d];
    }
}
template <class T>
inline void tangentsT(int nps, const T dNxi[4], const T dNeta[4], const T X[4][3],
                      T g1[3], T g2[3]) {
    for (int d = 0; d < 3; d++) {
        g1[d] = 0.0; g2[d] = 0.0;
        for (int i = 0; i < nps; i++) { g1[d] += dNxi[i]*X[i][d]; g2[d] += dNeta[i]*X[i][d]; }
    }
}

template <class T>
inline int projectT(int nps, const T X[4][3], const T xs[3], T &xi, T &eta,
                    double tolR, int maxIt, double tolP = 1e-8) {
    T xbar[3], g1[3], g2[3];
    bool converged = false;
    if constexpr (ladruno_dual::is_dual<T>::value) {
        static_assert(std::is_same<decltype(T().v), double>::value,
                      "WP-273: the value-iterated local solve takes a first-order Dual only");
        // WP-273: the Gauss-Newton loop on the VALUES (bit-identical ξ, see inverseIsomap2D);
        // only the IFT step below runs in Dual.
        double Xv[4][3], xsv[3] = { vv(xs[0]), vv(xs[1]), vv(xs[2]) }, xv = 0.0, ev = 0.0;
        for (int i = 0; i < 4; i++) for (int k = 0; k < 3; k++) Xv[i][k] = vv(X[i][k]);
        int rv = projectT<double>(nps, Xv, xsv, xv, ev, tolR, maxIt, tolP);
        xi = T(xv); eta = T(ev);
        if (rv < 0) return rv;
        converged = true;
    } else {
    T N[4], dNxi[4], dNeta[4];
    xi = (nps == 4) ? 0.0 : (1.0/3.0);
    eta = (nps == 4) ? 0.0 : (1.0/3.0);
    for (int it = 0; it < maxIt; it++) {
        shapeT(nps, xi, eta, N, dNxi, dNeta);
        interpT(nps, N, X, xbar);
        tangentsT(nps, dNxi, dNeta, X, g1, g2);
        T d[3] = { xs[0]-xbar[0], xs[1]-xbar[1], xs[2]-xbar[2] };
        T R0 = dot3(d, g1), R1 = dot3(d, g2);
        if (sqrt(vv(R0)*vv(R0) + vv(R1)*vv(R1)) < tolR) { converged = true; break; }
        T K00 = dot3(g1,g1), K01 = dot3(g1,g2), K11 = dot3(g2,g2);
        T detK = K00*K11 - K01*K01;
        if (fabs(detK) < 1e-14 * (K00*K11 + 1e-300)) return -1;  // degenerate (angle test)
        T dxi  = ( K11*R0 - K01*R1) / detK;
        T deta = (-K01*R0 + K00*R1) / detK;
        xi += dxi; eta += deta;
        if (fabs(dxi) + fabs(deta) < tolP) { converged = true; break; }
    }
    }
    if (!converged) return -1;
    if constexpr (ladruno_dual::is_dual<T>::value) {
        // WP-270 rule 4: IFT step with the EXACT Jacobian of R_a = d·g_a, A = K − H with
        // H_12 = H_21 = d·x_,ξη (the Gauss-Newton loop above drops it; it is 0 in value on a
        // flat master and nonzero on a warped one). Value zeroed: ξ stays bit-identical.
        // WP-273: ξ carries no lanes here (the loop ran on values), so N and ∂N are
        // constants: they are evaluated in double, x̄ and g_a are Dual×double sums, and A is
        // formed from the double x̄, g_a (the same values the Dual path read through vv()).
        double Nv[4], dNxv[4], dNev[4], Xv[4][3], xbv[3], g1v[3], g2v[3];
        shapeT<double>(nps, vv(xi), vv(eta), Nv, dNxv, dNev);
        for (int i = 0; i < 4; i++) for (int k = 0; k < 3; k++) Xv[i][k] = vv(X[i][k]);
        interpT<double>(nps, Nv, Xv, xbv);
        tangentsT<double>(nps, dNxv, dNev, Xv, g1v, g2v);
        T d[3];
        for (int k = 0; k < 3; k++) {
            xbar[k] = 0.0; g1[k] = 0.0; g2[k] = 0.0;
            for (int i = 0; i < nps; i++) { xbar[k] += Nv[i] * X[i][k];
                                            g1[k] += dNxv[i] * X[i][k]; g2[k] += dNev[i] * X[i][k]; }
            d[k] = xs[k] - xbar[k];
        }
        T R0 = dot3(d, g1), R1 = dot3(d, g2);
        double h12 = 0.0;
        if (nps == 4)
            for (int k = 0; k < 3; k++)
                h12 += (vv(xs[k]) - xbv[k]) * 0.25 * (Xv[0][k] - Xv[1][k] + Xv[2][k] - Xv[3][k]);
        double A00 = dot3(g1v,g1v), A01 = dot3(g1v,g2v) - h12, A11 = dot3(g2v,g2v);
        double detA = A00*A11 - A01*A01;
        T cxi  = ( A11*R0 - A01*R1) / detA;
        T ceta = (-A01*R0 + A00*R1) / detA;
        ladruno_dual::zero_value(cxi);  ladruno_dual::zero_value(ceta);
        xi += cxi;  eta += ceta;
        return LP::inBounds(nps, vv(xi), vv(eta)) ? 0 : 1;
    }
    return LP::inBounds(nps, vv(xi), vv(eta)) ? 0 : 1;
}

template <class T>
inline bool normalOrientedT(int nps, const T& xi, const T& eta, const T X[4][3],
                            const double refDir[3], T n[3]) {
    T N[4], dNxi[4], dNeta[4], xbar[3], g1[3], g2[3], raw[3];
    shapeT(nps, xi, eta, N, dNxi, dNeta);
    interpT(nps, N, X, xbar);
    tangentsT(nps, dNxi, dNeta, X, g1, g2);
    cross3(g1, g2, raw);
    T j = norm3(raw);
    if (j < 1e-300) return false;
    for (int d = 0; d < 3; d++) n[d] = raw[d] / j;
    T proj = dot3(n, refDir);
    if (fabs(proj) < 1e-12 * (LP::norm3(refDir) + 1e-300)) return false;
    if (proj < 0.0) for (int d = 0; d < 3; d++) n[d] = -n[d];
    return true;
}

template <class T>
inline int projectFullT(int nps, const T X[4][3], const T xs[3], const double refDir[3],
                        ProjectionT<T> &p, double tolR = 1e-12, int maxIt = 10) {
    for (int d = 0; d < 3; d++) p.n[d] = 0.0;
    for (int i = 0; i < 4; i++) p.phi[i] = 0.0;
    int st = projectT(nps, X, xs, p.xi, p.eta, tolR, maxIt);
    p.status = st;
    if (st < 0) return st;                            // no valid projection (sentinel)
    T dNxi[4], dNeta[4];
    shapeT(nps, p.xi, p.eta, p.phi, dNxi, dNeta);
    if constexpr (ladruno_dual::is_dual<T>::value) {
        // WP-273: normalOrientedT's own operations on the ∂N just computed (it would
        // re-evaluate shapeT at the same (ξ,η) and an x̄ it never reads): same values,
        // same lanes, one shapeT and one interpolation fewer in Dual.
        T g1[3], g2[3], raw[3];
        tangentsT(nps, dNxi, dNeta, X, g1, g2);
        cross3(g1, g2, raw);
        T j = norm3(raw);
        if (j < 1e-300) { p.status = -1; return -1; }
        for (int d = 0; d < 3; d++) p.n[d] = raw[d] / j;
        T proj = dot3(p.n, refDir);
        if (fabs(proj) < 1e-12 * (LP::norm3(refDir) + 1e-300)) { p.status = -1; return -1; }
        if (proj < 0.0) for (int d = 0; d < 3; d++) p.n[d] = -p.n[d];
        return st;
    }
    if (!normalOrientedT(nps, p.xi, p.eta, X, refDir, p.n)) { p.status = -1; return -1; }
    return st;                                        // 0 in-bounds, 1 out-of-bounds
}

// =============================================================== full (serendipity) basis
// ADR-78: evaluate the FULL facet basis at parent (ξ,η) — tri3/quad4 delegate to LP::shape
// (byte-identical values on the linear path); tri6/quad8 are the standard serendipity
// functions, corners-first. N must hold MAXN entries. Derivatives are NOT provided — all
// geometry (tangents/normals/isomaps) runs on the corner polygon by design (ADR-78 D1).
template <class T>
inline void shapeFull(int nps, const T& xi, const T& eta, T N[MAXN]) {
    if (nps <= 4) {
        T dNxi[4], dNeta[4];
        shapeT(nps, xi, eta, N, dNxi, dNeta);
        for (int i = nps; i < MAXN; i++) N[i] = 0.0;
        return;
    }
    if (nps == 8) {
        const double xs[4] = {-1.0, 1.0, 1.0, -1.0};
        const double es[4] = {-1.0, -1.0, 1.0, 1.0};
        for (int i = 0; i < 4; i++)
            N[i] = 0.25 * (1 + xi*xs[i]) * (1 + eta*es[i]) * (xi*xs[i] + eta*es[i] - 1);
        N[4] = 0.5 * (1 - xi*xi) * (1 - eta);    // mid 0-1
        N[5] = 0.5 * (1 + xi) * (1 - eta*eta);   // mid 1-2
        N[6] = 0.5 * (1 - xi*xi) * (1 + eta);    // mid 2-3
        N[7] = 0.5 * (1 - xi) * (1 - eta*eta);   // mid 3-0
        return;
    }
    // tri6: area coords λ0=1-ξ-η, λ1=ξ, λ2=η; corners λ(2λ-1), mids 4λaλb.
    T l0 = 1 - xi - eta, l1 = xi, l2 = eta;
    N[0] = l0 * (2*l0 - 1);  N[1] = l1 * (2*l1 - 1);  N[2] = l2 * (2*l2 - 1);
    N[3] = 4*l0*l1;          N[4] = 4*l1*l2;          N[5] = 4*l2*l0;
    N[6] = 0.0;              N[7] = 0.0;
}

// ADR-78 D1 guard: a quadratic facet is admissible ONLY when every midside node sits at
// its edge midpoint (3D distance ≤ tol · max corner-edge length — this catches a midside
// lifted off its straight edge, i.e. a genuinely curved EDGE). It deliberately does NOT
// check corner coplanarity: the serendipity map reduces identically to the corner
// (bilinear) map for midpoint midsides EVEN WITH warped corners (adversarial review
// 2026-08-04, verified numerically to ~1e-15 over random non-planar corner sets), so a
// warped quad8 degrades exactly like the shipped warped quad4 — the documented ~0.7%
// constant-J area bias (ADR-41 C1 scope note), no new wrongness. Linear facets are
// trivially valid. A violation must surface as status -2 (hard error at the caller),
// never a silent skip.
template <class T>
inline bool validQuadraticFacet(int nps, const T X[MAXN][3], double tol = 1e-6) {
    int npc = ncorner(nps);
    if (npc == nps) return true;
    T scale = 0.0;
    for (int a = 0; a < npc; a++) {
        int b = (a + 1) % npc;
        T e[3] = { X[b][0]-X[a][0], X[b][1]-X[a][1], X[b][2]-X[a][2] };
        T L = norm3(e);
        if (L > scale) scale = L;
    }
    if (scale < 1e-300) return false;
    for (int k = 0; k < npc; k++) {                     // midside k lies on edge (k, k+1)
        int a = k, b = (k + 1) % npc;
        T d[3] = { X[npc+k][0] - 0.5*(X[a][0]+X[b][0]),
                   X[npc+k][1] - 0.5*(X[a][1]+X[b][1]),
                   X[npc+k][2] - 0.5*(X[a][2]+X[b][2]) };
        if (norm3(d) > tol * scale) return false;
    }
    return true;
}

// barycentric triangle Gauss rule, weights SUM TO 1 (area applied separately). order<=2
// ⇒ 3-pt (degree 2); order<=4 ⇒ the 6-pt degree-4 rule; else the 12-pt degree-6
// Dunavant rule (ADR-78 D4 — serendipity N·φ products reach degree 6). Returns the count.
inline int triQuadrature(int order, double bary[MAXGP][3], double w[MAXGP]) {
    if (order <= 2) {
        const double b[3][3] = {{2./3,1./6,1./6},{1./6,2./3,1./6},{1./6,1./6,2./3}};
        for (int i = 0; i < 3; i++) { for (int k = 0; k < 3; k++) bary[i][k] = b[i][k]; w[i] = 1./3; }
        return 3;
    }
    if (order <= 4) {
        const double a1 = 0.445948490915965, b1 = 0.108103018168070, w1 = 0.223381589678011;
        const double a2 = 0.091576213509771, b2 = 0.816847572980459, w2 = 0.109951743655322;
        const double b[6][3] = {{b1,a1,a1},{a1,b1,a1},{a1,a1,b1},{b2,a2,a2},{a2,b2,a2},{a2,a2,b2}};
        const double ww[6]   = {w1,w1,w1,w2,w2,w2};
        for (int i = 0; i < 6; i++) { for (int k = 0; k < 3; k++) bary[i][k] = b[i][k]; w[i] = ww[i]; }
        return 6;
    }
    // Dunavant degree-6, 12 points, weights sum to 1 (oracle-verified exact to p+q≤6).
    const double p1 = 0.501426509658179, q1 = 0.249286745170910, w1 = 0.116786275726379;
    const double p2 = 0.873821971016996, q2 = 0.063089014491502, w2 = 0.050844906370207;
    const double p3 = 0.053145049844817, q3 = 0.310352451033784;
    const double r3 = 1.0 - p3 - q3,     w3 = 0.082851075618374;
    const double b[12][3] = {
        {p1,q1,q1},{q1,p1,q1},{q1,q1,p1},
        {p2,q2,q2},{q2,p2,q2},{q2,q2,p2},
        {p3,q3,r3},{p3,r3,q3},{q3,p3,r3},{q3,r3,p3},{r3,p3,q3},{r3,q3,p3}};
    const double ww[12] = {w1,w1,w1,w2,w2,w2,w3,w3,w3,w3,w3,w3};
    for (int i = 0; i < 12; i++) { for (int k = 0; k < 3; k++) bary[i][k] = b[i][k]; w[i] = ww[i]; }
    return 12;
}

// =============================================================== the mortar pair
// Integrate ONE slave/master facet pair (the ADR-39 broad phase supplies the pairing).
// Accumulates D, M, g̃, area, gapL1 into `out` (zeroed here). Returns 0 if a contribution
// was added, -1 if the overlap is empty / a sliver / degenerate (caller simply skips it),
// -2 if a QUADRATIC facet violates the midside-at-midpoint guard (ADR-78 D1 — the caller
// MUST hard-error with a named message; silently skipping -2 would drop the bond).
//
// ADR-78: quadratic (tri6/quad8, corners-first) facets are admitted; all geometry below
// runs on the CORNER polygon (counts ncs/ncm) and only the basis evaluation (shapeFull)
// sees the full node set — exact in scope because the guard pins midsides to midpoints.
//
// WP-270: templated on T; `trace` (optional) records the per-GP ξ_s, ξ_m, n, g_N, wJ.
template <class T>
inline int integratePairT(int nps_s, const T Xs[MAXN][3],
                          int nps_m, const T Xm[MAXN][3],
                          const double refDir[3], PairResultT<T> &out, int order = 2,
                          GPTrace<T> *trace = 0) {
    out.status = -1; out.ngp = 0; out.area = 0.0; out.gapL1 = 0.0;
    for (int i = 0; i < MAXN; i++) { out.g[i] = 0.0;
        for (int j = 0; j < MAXN; j++) { out.D[i][j] = 0.0; out.M[i][j] = 0.0; } }
    if (trace != 0) trace->n = 0;

    if (!validQuadraticFacet(nps_s, Xs) || !validQuadraticFacet(nps_m, Xm)) {
        out.status = -2;
        return -2;                                      // invalid quadratic geometry
    }
    const int ncs = ncorner(nps_s), ncm = ncorner(nps_m);

    T x0[3], n0[3], e1[3], e2[3], n_s[3];
    if (!auxPlane(ncm, Xm, refDir, x0, n0, e1, e2)) return -1;
    if (!facetNormal(ncs, Xs, refDir, n_s)) return -1;
    T cos_t = fabs(dot3(n_s, n0));
    if (cos_t < 1e-12) return -1;                       // slave ⟂ aux plane: ill-posed

    // slave CORNERS in aux 2D — NODE order (for the GP back-map) and a CCW copy (clip subj)
    T UVs[4][2], subj[4][2], clip[4][2];
    for (int i = 0; i < ncs; i++) { to2d(Xs[i], x0, e1, e2, UVs[i]);
        subj[i][0] = UVs[i][0]; subj[i][1] = UVs[i][1]; }
    for (int i = 0; i < ncm; i++) to2d(Xm[i], x0, e1, e2, clip[i]);
    ensureCCW(subj, ncs);
    ensureCCW(clip, ncm);
    // C1 scope = flat, CONVEX facets (corner polygons). A concave/bow-tie or strongly-
    // warped facet projects to a non-convex polygon ⇒ Sutherland-Hodgman would silently
    // integrate the slave over its convex hull and truncate the clip buffer (diverging
    // from the oracle). REFUSE the pair rather than return a wrong area (ADR-41 C1 review).
    if (!isConvex2(subj, ncs) || !isConvex2(clip, ncm)) return -1;

    T poly[MAXV][2];
    int np = clipPolygon(subj, ncs, clip, ncm, poly);
    np = dedupe(poly, np);
    if (np < 3) return -1;

    T A_s = fabs(signedArea2(subj, ncs));
    T A_m = fabs(signedArea2(clip, ncm));
    T A_min = (A_s < A_m) ? A_s : A_m;
    T A_poly = fabs(signedArea2(poly, np));
    if (A_poly < 1e-12 * A_min) return -1;              // sliver guard

    T cen[2] = {0.0, 0.0};
    for (int i = 0; i < np; i++) { cen[0] += poly[i][0]; cen[1] += poly[i][1]; }
    cen[0] /= np; cen[1] /= np;

    double bary[MAXGP][3], w[MAXGP];
    int ngpr = triQuadrature(order, bary, w);

    // fan from the centroid → sub-triangles; Gauss each
    for (int s = 0; s < np; s++) {
        const T *V1 = poly[s];
        const T *V2 = poly[(s + 1) % np];
        T triP[3][2] = { {cen[0],cen[1]}, {V1[0],V1[1]}, {V2[0],V2[1]} };
        T A_aux = fabs(signedArea2(triP, 3));
        if (A_aux < 1e-12 * A_min) continue;
        T A_phys = A_aux / cos_t;                       // aux-plane area → slave-surface area
        for (int gp = 0; gp < ngpr; gp++) {
            T q[2] = {
                bary[gp][0]*triP[0][0] + bary[gp][1]*triP[1][0] + bary[gp][2]*triP[2][0],
                bary[gp][0]*triP[0][1] + bary[gp][1]*triP[1][1] + bary[gp][2]*triP[2][1] };
            T xi_s, eta_s;
            if (!inverseIsomap2D(ncs, UVs, q, xi_s, eta_s)) continue;    // back-map failed
            T Ns[MAXN];
            shapeFull(nps_s, xi_s, eta_s, Ns);          // full slave basis at the mapped GP
            T x_s[3] = {0,0,0};
            for (int i = 0; i < nps_s; i++) for (int d = 0; d < 3; d++) x_s[d] += Ns[i]*Xs[i][d];

            ProjectionT<T> p;
            int st = projectFullT(ncm, Xm, x_s, refDir, p);
            if (st < 0) continue;                        // no valid projection: skip GP
            // master basis at the projection: linear masters use p.phi verbatim (the
            // shipped path, byte-identical); quadratic masters evaluate the serendipity
            // basis at the SAME corner-map (ξ,η) — exact under the midside guard.
            T phi[MAXN];
            if (nps_m <= 4) { for (int k = 0; k < 4; k++) phi[k] = p.phi[k]; }
            else            shapeFull(nps_m, p.xi, p.eta, phi);
            T x_m[3] = {0,0,0};
            for (int k = 0; k < nps_m; k++) for (int d = 0; d < 3; d++) x_m[d] += phi[k]*Xm[k][d];
            T dx[3] = { x_s[0]-x_m[0], x_s[1]-x_m[1], x_s[2]-x_m[2] };
            T gN = dot3(p.n, dx);

            T wJ = w[gp] * A_phys;
            out.area += wJ;
            out.gapL1 += wJ * fabs(gN);
            for (int i = 0; i < nps_s; i++) {
                // WP-273: wJ*Ns[i] once per row. C++ evaluates wJ * Ns[i] * x as
                // (wJ * Ns[i]) * x, so this is the same arithmetic, bit for bit, in
                // double and in every Dual lane; in Dual<N> it saves 2·nps N-lane products.
                const T wNi = wJ * Ns[i];
                out.g[i] += wNi * gN;
                for (int j = 0; j < nps_s; j++) out.D[i][j] += wNi * Ns[j];
                for (int k = 0; k < nps_m; k++) out.M[i][k] += wNi * phi[k];
            }
            if (trace != 0 && trace->n < MAXGPPAIR) {
                int t = trace->n++;
                trace->xiS[t][0] = xi_s;  trace->xiS[t][1] = eta_s;
                trace->xiM[t][0] = p.xi;  trace->xiM[t][1] = p.eta;
                for (int d = 0; d < 3; d++) trace->nrm[t][d] = p.n[d];
                trace->gN[t] = gN;  trace->wJ[t] = wJ;
            }
            out.ngp++;
        }
    }
    out.status = (out.ngp > 0) ? 0 : -1;
    return out.status;
}

// the shipped double entry point: old name, old signature, every caller unchanged.
inline int integratePair(int nps_s, const double Xs[MAXN][3],
                         int nps_m, const double Xm[MAXN][3],
                         const double refDir[3], PairResult &out, int order = 2) {
    return integratePairT<double>(nps_s, Xs, nps_m, Xm, refDir, out, order, 0);
}

// =============================================================== linearization (C2, WP-270)
// Exact first derivatives of one pair by dual numbers, w.r.t. the 3·(nps_s+nps_m) nodal
// coordinates (current positions x = X + u, so ∂/∂u = ∂/∂x). Direction k = 3a+e: node a
// (a < nps_s a slave node, else master node a−nps_s), component e. Seeded in chunks of
// LIN_CHUNK directions (a quad-quad pair, 24 directions, is one chunk; quad8-quad8 is two).
// Fills the values (bit-identical to integratePair), dD, dM, dg̃, darea, the per-facet master
// normal n (facetNormal on the master corners, the n the contact force uses) with dn, and the
// per-GP ξ_s, ξ_m, projection normal and g_N with their derivatives. Exact for a fixed clip
// topology; one-sided at the kinks listed in the header. Returns the integratePair status
// (-1/-2 ⇒ nothing filled beyond `status`). PairLinearization is ~0.35 MB: allocate it
// statically or on the heap.
static const int LIN_MAXDIR = 3 * 2 * MAXN;   // 48
static const int LIN_CHUNK  = 24;

struct PairLinearization {
    int    implemented;                 // 1 once filled (WP-270)
    int    status;                      // the integratePair status
    int    ndir;                        // 3·(nps_s + nps_m)
    PairResult val;                     // D, M, g̃, area, gapL1, ngp (values)
    double dD[MAXN][MAXN][LIN_MAXDIR];
    double dM[MAXN][MAXN][LIN_MAXDIR];
    double dg[MAXN][LIN_MAXDIR];
    double dArea[LIN_MAXDIR];
    int    nOK;                         // facetNormal of the master succeeded
    double n[3], dn[3][LIN_MAXDIR];     // per-facet master normal (the force direction)
    int    ngp;
    double xiS[MAXGPPAIR][2], dXiS[MAXGPPAIR][2][LIN_MAXDIR];
    double xiM[MAXGPPAIR][2], dXiM[MAXGPPAIR][2][LIN_MAXDIR];
    double gpN[MAXGPPAIR][3], dGpN[MAXGPPAIR][3][LIN_MAXDIR];
    double gN[MAXGPPAIR],     dGN[MAXGPPAIR][LIN_MAXDIR];
};

namespace detail {
typedef ladruno_dual::Dual<LIN_CHUNK> DualC;
// x seeded along directions [c0, c0+LIN_CHUNK): dual chunk lane k ↔ direction c0+k.
inline void seedPair(int nps_s, const double Xs[MAXN][3], int nps_m, const double Xm[MAXN][3],
                     int c0, DualC XsD[MAXN][3], DualC XmD[MAXN][3]) {
    for (int a = 0; a < MAXN; a++)
        for (int e = 0; e < 3; e++) {
            XsD[a][e] = DualC(a < nps_s ? Xs[a][e] : 0.0);
            XmD[a][e] = DualC(a < nps_m ? Xm[a][e] : 0.0);
        }
    for (int a = 0; a < nps_s + nps_m; a++)
        for (int e = 0; e < 3; e++) {
            int k = 3 * a + e - c0;
            if (k < 0 || k >= LIN_CHUNK) continue;
            if (a < nps_s) XsD[a][e].d[k] = 1.0;
            else           XmD[a - nps_s][e].d[k] = 1.0;
        }
}
} // namespace detail

inline int linearizePair(int nps_s, const double Xs[MAXN][3],
                         int nps_m, const double Xm[MAXN][3],
                         const double refDir[3], PairLinearization &lin, int order = 2) {
    using detail::DualC;
    lin.implemented = 1;
    lin.ndir = 3 * (nps_s + nps_m);
    lin.status = integratePair(nps_s, Xs, nps_m, Xm, refDir, lin.val, order);
    lin.ngp = 0; lin.nOK = 0;
    if (lin.status != 0) return lin.status;
    static thread_local GPTrace<DualC> tr;     // ~0.5 MB: not on the stack
    for (int c0 = 0; c0 < lin.ndir; c0 += LIN_CHUNK) {
        DualC XsD[MAXN][3], XmD[MAXN][3];
        detail::seedPair(nps_s, Xs, nps_m, Xm, c0, XsD, XmD);
        PairResultT<DualC> r;
        int st = integratePairT<DualC>(nps_s, XsD, nps_m, XmD, refDir, r, order, &tr);
        if (st != lin.status || r.ngp != lin.val.ngp) return -3;   // cannot happen: same branches
        DualC nD[3];
        lin.nOK = facetNormal(ncorner(nps_m), XmD, refDir, nD) ? 1 : 0;
        int kmax = lin.ndir - c0; if (kmax > LIN_CHUNK) kmax = LIN_CHUNK;
        for (int k = 0; k < kmax; k++) {
            int dir = c0 + k;
            for (int i = 0; i < MAXN; i++) {
                lin.dg[i][dir] = r.g[i].d[k];
                for (int j = 0; j < MAXN; j++) { lin.dD[i][j][dir] = r.D[i][j].d[k];
                                                 lin.dM[i][j][dir] = r.M[i][j].d[k]; }
            }
            lin.dArea[dir] = r.area.d[k];
            for (int e = 0; e < 3; e++) lin.dn[e][dir] = nD[e].d[k];
            for (int t = 0; t < tr.n; t++) {
                for (int e = 0; e < 2; e++) { lin.dXiS[t][e][dir] = tr.xiS[t][e].d[k];
                                              lin.dXiM[t][e][dir] = tr.xiM[t][e].d[k]; }
                for (int e = 0; e < 3; e++) lin.dGpN[t][e][dir] = tr.nrm[t][e].d[k];
                lin.dGN[t][dir] = tr.gN[t].d[k];
            }
        }
        if (c0 == 0) {
            for (int e = 0; e < 3; e++) lin.n[e] = nD[e].v;
            lin.ngp = tr.n;
            for (int t = 0; t < tr.n; t++) {
                for (int e = 0; e < 2; e++) { lin.xiS[t][e] = tr.xiS[t][e].v;
                                              lin.xiM[t][e] = tr.xiM[t][e].v; }
                for (int e = 0; e < 3; e++) lin.gpN[t][e] = tr.nrm[t][e].v;
                lin.gN[t] = tr.gN[t].v;
            }
        }
    }
    return 0;
}

// =============================================================== consistent normal tangent
// WP-270: the consistent tangent of ONE linear (tri3/quad4) pair's frictionless normal
// contact force, as LadrunoContactFE assembles it (C2.2):
//     R^s_K = −Σ_I D_KI p_I n ,   R^m_L = +Σ_I M_IL p_I n ,
//     p_I = law(λ_I + εN·g̃_I/a_I),  a_I = Σ_J D_IJ,  n = facetNormal(master),
// K = −∂R/∂x at the frozen multiplier λ and the frozen active set (the residual's branch).
// The caller passes the residual's own pressures p_I (values) and the law slopes c_I =
// dp_I/dpr_I (1 active / 0 open on the shipped law, P'(x) on the ADR-159 smoothed one; c_I
// == a_I·W_I of the penalty Gram). K layout [3A+dA][3B+dB], A,B over [slave | master] nodes
// (the LadrunoContactFE `tang` layout). Unlike the penalty Gram εN·B̃ᵀdiag(c/a)B̃ ⊗ n⊗n
// it keeps p·dD, p·dM, p·dn, the exact d(g̃/a) (curvature, the area variation, the GP motion)
// — NOT symmetric in general. Returns the integratePair status (K untouched unless 0;
// see the WP-273 note at the entry point for the eqn mask and the inactive-pair exit).
// `drop` (oracle only, 0 in production): a break-the-gate mutant mask (DROP_* below).
enum { DROP_DN = 1, DROP_DDM = 2, DROP_DA = 4 };

namespace detail {
// WP-273: the tangent on NL lanes, lane k ↔ global direction dirs[k] (3A+e over
// [slave | master] nodes). Every LadrunoDual operation is lane-wise (lane k reads only
// lane k of its operands and the values), so column dirs[k] here is BIT-IDENTICAL to
// column dirs[k] of the all-24-direction pass; unlisted columns are 0.
template <int NL>
inline int pairNormalTangentLanes(int nps_s, const double Xs[4][3], int nps_m, const double Xm[4][3],
                                  const double refDir[3], const double p[4], const double c[4],
                                  double epsN, double K[24][24], int order, int drop,
                                  const int *dirs, int nl) {
    typedef ladruno_dual::Dual<NL> DL;
    DL XsD[MAXN][3], XmD[MAXN][3];
    for (int a = 0; a < MAXN; a++)
        for (int e = 0; e < 3; e++) {
            XsD[a][e] = DL(a < nps_s ? Xs[a][e] : 0.0);
            XmD[a][e] = DL(a < nps_m ? Xm[a][e] : 0.0);
        }
    for (int k = 0; k < nl; k++) {
        const int a = dirs[k] / 3, e = dirs[k] % 3;
        if (a < nps_s) XsD[a][e].d[k] = 1.0;
        else           XmD[a - nps_s][e].d[k] = 1.0;
    }
    PairResultT<DL> r;
    int st = integratePairT<DL>(nps_s, XsD, nps_m, XmD, refDir, r, order, 0);
    if (st != 0) return st;
    DL n[3];
    if (!facetNormal(nps_m, XmD, refDir, n)) return -1;
    if (drop & DROP_DN) for (int e = 0; e < 3; e++) n[e] = DL(n[e].v);
    DL pd[4];
    for (int I = 0; I < nps_s; I++) {
        DL a = 0.0;
        for (int J = 0; J < nps_s; J++) a += r.D[I][J];
        pd[I] = DL(p[I]);
        if (a.v <= 1e-300) continue;                    // unreferenced (the FE skips it too)
        if (drop & DROP_DA) a = DL(a.v);
        DL gb = r.g[I] / a;                             // d(g̃/a): every variation of the gap
        for (int k = 0; k < NL; k++) pd[I].d[k] = c[I] * epsN * gb.d[k];
    }
    if (drop & DROP_DDM)
        for (int I = 0; I < nps_s; I++) {
            for (int J = 0; J < nps_s; J++) r.D[I][J] = DL(r.D[I][J].v);
            for (int L = 0; L < nps_m; L++) r.M[I][L] = DL(r.M[I][L].v);
        }
    for (int i = 0; i < 24; i++) for (int j = 0; j < 24; j++) K[i][j] = 0.0;
    for (int Kn = 0; Kn < nps_s; Kn++) {                // slave block: R = −(D·p)_K n
        DL Dp = 0.0;
        for (int I = 0; I < nps_s; I++) Dp += r.D[Kn][I] * pd[I];
        for (int d = 0; d < 3; d++) {
            DL R = -Dp * n[d];
            for (int k = 0; k < nl; k++) K[3 * Kn + d][dirs[k]] = -R.d[k];
        }
    }
    for (int L = 0; L < nps_m; L++) {                   // master block: R = +(Mᵀ·p)_L n
        DL Mp = 0.0;
        for (int I = 0; I < nps_s; I++) Mp += r.M[I][L] * pd[I];
        for (int d = 0; d < 3; d++) {
            DL R = Mp * n[d];
            for (int k = 0; k < nl; k++) K[3 * (nps_s + L) + d][dirs[k]] = -R.d[k];
        }
    }
    return 0;
}
} // namespace detail

// `eqn` (WP-273, optional): the caller's equation numbers of the nd = 3·(nps_s+nps_m) columns.
// A column with eqn < 0 (a constrained dof the system never assembles) is not seeded and
// returns 0; the others are bit-identical to the full pass. With ≤ 12 live columns (one side
// fixed, the deck's rigid master) the pass runs on Dual<12> lanes instead of Dual<24>.
// A pair with every p_I = c_I = 0 (no active node: R ≡ 0 at the frozen branch), or with no live
// column, returns K = 0 WITHOUT integrating: status 0 then no longer says the pair integrates
// (before WP-273 a non-overlapping inactive pair returned -1). The FE's Gram with W ≡ 0 adds
// nothing either, so what LadrunoContactFE assembles is unchanged.
// Lane widths: Dual<12> (<= 12 live columns), Dual<18> (<= 18: tri3-tri3), else Dual<24>.
// A non-finite entry anywhere in K returns -4 (the caller falls back), K then undefined.
inline int pairNormalTangent(int nps_s, const double Xs[4][3], int nps_m, const double Xm[4][3],
                             const double refDir[3], const double p[4], const double c[4],
                             double epsN, double K[24][24], int order = 2, int drop = 0,
                             const int *eqn = 0) {
    if (nps_s > 4 || nps_m > 4) return -2;             // linear facets only (the contact FE)
    bool live = false;
    for (int I = 0; I < nps_s; I++) if (p[I] != 0.0 || c[I] != 0.0) live = true;
    if (!live) {
        for (int i = 0; i < 24; i++) for (int j = 0; j < 24; j++) K[i][j] = 0.0;
        return 0;
    }
    const int nd = 3 * (nps_s + nps_m);
    int dirs[24], nl = 0;
    for (int j = 0; j < nd; j++) if (eqn == 0 || eqn[j] >= 0) dirs[nl++] = j;
    if (nl == 0) {                                     // every dof constrained: nothing assembles
        for (int i = 0; i < 24; i++) for (int j = 0; j < 24; j++) K[i][j] = 0.0;
        return 0;
    }
    int st;
    if (nl <= 12)
        st = detail::pairNormalTangentLanes<12>(nps_s, Xs, nps_m, Xm, refDir, p, c, epsN, K,
                                                order, drop, dirs, nl);
    else if (nl <= 18)                                 // tri3-tri3, or quads with a few fixed dofs
        st = detail::pairNormalTangentLanes<18>(nps_s, Xs, nps_m, Xm, refDir, p, c, epsN, K,
                                                order, drop, dirs, nl);
    else
        st = detail::pairNormalTangentLanes<LIN_CHUNK>(nps_s, Xs, nps_m, Xm, refDir, p, c, epsN, K,
                                                       order, drop, dirs, nl);
    if (st != 0) return st;
    // WP-273 (second review): the IFT steps divide by the exact Jacobians' determinants, which
    // are not guarded (a warped master with the gap near its centre of curvature drives
    // A = K - H singular). A non-finite tangent must not reach the system: report it, and the
    // contact FE assembles its penalty Gram instead (its fallback for any non-zero status).
    for (int i = 0; i < 24; i++)
        for (int j = 0; j < 24; j++)
            if (!std::isfinite(K[i][j])) return -4;
    return 0;
}

} // namespace LadrunoMortarKernel

#endif
