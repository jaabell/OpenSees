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

// LadrunoAEMKernel2D.h — header-only, OpenSees-free 2D Applied Element Method kernel.
//
// Shared single source of truth for BOTH:
//   - Mode A: LadrunoAEMInterface2D (2-node 6-DOF OpenSees Element, implicit + explicit)
//   - Mode F: LadrunoAEMPattern (LoadPattern-hosted native explicit collapse driver)
//
// No OpenSees types — raw double[] + STL + <cmath> only, so the C++ kernel is
// bit-for-bit oracle-tested against aem_prototypes/aem2d_oracle.py without building OpenSees.
//
// Formulation grounded in:
//   - Meguro & Tagel-Din (2000), JSCE 17(1), 21s-35s
//   - Meguro & Tagel-Din (2002), JNDS 24(1), 25-34
//   - ELS Theoretical Manual V9 (ASI, 2004-2022), §2.5-2.6, §3.1/3.5

#ifndef LadrunoAEMKernel2D_h
#define LadrunoAEMKernel2D_h

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace LadrunoAEMKernel2D {

// ---------------------------------------------------------------------------
// 1. Exact 2D polygon mass & rotational inertia about centroid
// ---------------------------------------------------------------------------

struct PolygonMassProps {
    double cx = 0.0;
    double cy = 0.0;
    double area = 0.0;
    double mass = 0.0;
    double iz = 0.0;
};

// verts: flat [x0, y0, x1, y1, ...], nVerts >= 3.
// Ensures positive area regardless of CW/CCW winding; writes CCW local vertices if outLocal != nullptr.
inline PolygonMassProps computePolygonMassProperties(
    const double* verts,
    int nVerts,
    double thickness,
    double rho,
    std::vector<double>* outLocalCCW = nullptr)
{
    PolygonMassProps out;
    if (nVerts < 3 || verts == nullptr) return out;

    double signedArea2 = 0.0;
    for (int i = 0; i < nVerts; ++i) {
        int j = (i + 1) % nVerts;
        signedArea2 += verts[2 * i] * verts[2 * j + 1] - verts[2 * j] * verts[2 * i + 1];
    }
    const bool flip = (signedArea2 < 0.0);
    std::vector<double> v(2 * nVerts);
    for (int i = 0; i < nVerts; ++i) {
        int src = flip ? (nVerts - 1 - i) : i;
        v[2 * i] = verts[2 * src];
        v[2 * i + 1] = verts[2 * src + 1];
    }

    double area = 0.0;
    double cxSum = 0.0;
    double cySum = 0.0;
    for (int i = 0; i < nVerts; ++i) {
        int j = (i + 1) % nVerts;
        double xi = v[2 * i], yi = v[2 * i + 1];
        double xj = v[2 * j], yj = v[2 * j + 1];
        double cr = xi * yj - xj * yi;
        area += cr;
        cxSum += (xi + xj) * cr;
        cySum += (yi + yj) * cr;
    }
    area *= 0.5;
    if (area <= 0.0) return out;

    double cx = cxSum / (6.0 * area);
    double cy = cySum / (6.0 * area);

    double jz = 0.0;
    for (int i = 0; i < nVerts; ++i) {
        int j = (i + 1) % nVerts;
        double lxi = v[2 * i] - cx, lyi = v[2 * i + 1] - cy;
        double lxj = v[2 * j] - cx, lyj = v[2 * j + 1] - cy;
        double lcr = lxi * lyj - lxj * lyi;
        jz += lcr * (lxi * lxi + lxi * lxj + lxj * lxj + lyi * lyi + lyi * lyj + lyj * lyj);
    }
    jz /= 12.0;

    out.cx = cx;
    out.cy = cy;
    out.area = area;
    out.mass = rho * area * thickness;
    out.iz = rho * thickness * jz;

    if (outLocalCCW != nullptr) {
        outLocalCCW->resize(2 * nVerts);
        for (int i = 0; i < nVerts; ++i) {
            (*outLocalCCW)[2 * i] = v[2 * i] - cx;
            (*outLocalCCW)[2 * i + 1] = v[2 * i + 1] - cy;
        }
    }
    return out;
}

// ---------------------------------------------------------------------------
// 2. Material & Spring State Structures
// ---------------------------------------------------------------------------

enum MatrixMatKind {
    MAT_ELASTIC = 0,
    MAT_CONCRETE = 1
};

struct MatrixMat2D {
    double E = 25.0e9;
    double G = 10.4e9;
    int kind = MAT_ELASTIC;
    double ft = 2.5e6;
    double fc = 30.0e6;
    double eps_c0 = 0.002;
    double eps_cu = 0.006;
    double tau0 = 3.0e6;
    double mu = 0.7;
    double res_shear_factor = 0.25;
    double eps_sep = 0.10;
    double min_stiff_factor = 1.0e-4;
    double tension_softening_eps = 0.002;
    // Mesh-objective Mode-I fracture energy G_f (J/m^2, Ibrahimbegovic 2009 §8.4).
    // When Gf > 0, overrides strain-based tension_softening_eps with
    //   sigma(w) = ft * exp(-w / w_c),  w_c = Gf/ft - ft*L/(2*E) > 0.
    double Gf = 0.0;
    // Physical opening-jump separation threshold w_sep (m).
    // When w_sep > 0, overrides strain-based eps_sep using sqrt(max(dn,0)^2 + ds^2) >= w_sep.
    double w_sep = 0.0;
};

// Irwin / Bazant snap-back monotonicity check: L < 2 * E * G_f / ft^2.
inline bool checkSnapBackGuard2D(
    double L, double E, double ft, double Gf, double* lMaxOut = nullptr)
{
    if (!(E > 0.0) || !(ft > 0.0) || !(Gf > 0.0) || !(L > 0.0)) {
        if (lMaxOut != nullptr) *lMaxOut = 0.0;
        return false;
    }
    const double lMax = (2.0 * E * Gf) / (ft * ft);
    if (lMaxOut != nullptr) *lMaxOut = lMax;
    return (Gf / ft - 0.5 * (ft * L / E)) > 0.0;
}

struct RebarMat2D {
    double Es = 200.0e9;
    double Gs = 77.0e9;
    double fy = 420.0e6;
    double fu = 550.0e6;
    double hardening = 0.01;
    double eps_u = 0.12;
    double shear_weight = 0.2;
    double softening_factor = 0.1;
};

struct MatrixSpringState {
    bool cracked = false;
    bool cut = false;
    double eps_max_t = 0.0;
    double eps_max_c = 0.0;
    double eps_p_c = 0.0;
    double eps_cut_c = 0.0;  // exact compressive onset strain when cut (0 if cut in tension/shear)
    double sig_c = 0.0;
    double tau_c = 0.0;
};

struct RebarSpringState {
    bool cut = false;
    double eps_p = 0.0;
    double alpha_back = 0.0;
    double sig_c = 0.0;
    double tau_c = 0.0;
    double soften_rem = 1.0;
    double eps_cut = 0.0;
    double eps_max_cut = 0.0;
};

struct MatrixSpring2D {
    double r1_0[2] = {0.0, 0.0};
    double r2_0[2] = {0.0, 0.0};
    double area = 0.0;
    double L = 1.0;
    double shear_cf = 1.0;
    MatrixSpringState state;
    MatrixSpringState trial;
};

struct RebarSpring2D {
    double r1_0[2] = {0.0, 0.0};
    double r2_0[2] = {0.0, 0.0};
    double area = 0.0;
    double L = 1.0;
    double axis0[2] = {1.0, 0.0};
    RebarMat2D mat;
    RebarSpringState state;
    RebarSpringState trial;
};

struct Interface2DData {
    int bi = -1;
    int bj = -1;
    double n0[2] = {1.0, 0.0};
    double t0[2] = {0.0, 1.0};
    double L = 1.0;
    double b = 1.0;
    MatrixMat2D mat;
    std::vector<MatrixSpring2D> springs;
    std::vector<RebarSpring2D> rebars;
    bool separated = false;
    bool cut_rebar_on_matrix_sep = true;
};

// Build uniform face springs between block i (ci) and block j (cj) along segment [p0, p1].
inline Interface2DData makeInterface2D(
    int bi,
    int bj,
    const double ci[2],
    const double cj[2],
    const double p0[2],
    const double p1[2],
    double thickness,
    int nSprings,
    const MatrixMat2D& mat,
    bool useShearLockingCF = false,
    bool cutRebarOnMatrixSep = true)
{
    Interface2DData iface;
    iface.bi = bi;
    iface.bj = bj;
    iface.mat = mat;
    iface.cut_rebar_on_matrix_sep = cutRebarOnMatrixSep;

    double sx = p1[0] - p0[0];
    double sy = p1[1] - p0[1];
    double bLen = std::hypot(sx, sy);
    iface.b = bLen;

    double t0x = sx / bLen;
    double t0y = sy / bLen;
    double n0x = t0y;
    double n0y = -t0x;

    double dcx = cj[0] - ci[0];
    double dcy = cj[1] - ci[1];
    if (dcx * n0x + dcy * n0y < 0.0) {
        n0x = -n0x;
        n0y = -n0y;
        t0x = -t0x;
        t0y = -t0y;
    }
    iface.n0[0] = n0x;
    iface.n0[1] = n0y;
    iface.t0[0] = t0x;
    iface.t0[1] = t0y;

    double L = dcx * n0x + dcy * n0y;
    if (L < 1.0e-9) L = 1.0e-9;
    iface.L = L;

    double cf = 1.0;
    if (useShearLockingCF && mat.E > 0.0 && bLen > 0.0) {
        cf = 1.0 / ((mat.G * L * L) / (mat.E * bLen * bLen) + 0.5);
        if (cf > 1.0) cf = 1.0;
    }

    double d = bLen / static_cast<double>(nSprings);
    double As = d * thickness;
    iface.springs.resize(static_cast<size_t>(nSprings));
    for (int s = 0; s < nSprings; ++s) {
        double xi = (static_cast<double>(s) + 0.5) / static_cast<double>(nSprings);
        double px = p0[0] + xi * sx;
        double py = p0[1] + xi * sy;
        MatrixSpring2D& sp = iface.springs[static_cast<size_t>(s)];
        sp.r1_0[0] = px - ci[0];
        sp.r1_0[1] = py - ci[1];
        sp.r2_0[0] = px - cj[0];
        sp.r2_0[1] = py - cj[1];
        sp.area = As;
        sp.L = L;
        sp.shear_cf = cf;
    }
    return iface;
}

inline void addRebarSpring2D(
    Interface2DData& iface,
    const double ci[2],
    const double cj[2],
    const double pt[2],
    double area,
    const double axis[2],
    const RebarMat2D& rmat)
{
    double alen = std::hypot(axis[0], axis[1]);
    if (alen <= 0.0) return;
    RebarSpring2D rb;
    rb.r1_0[0] = pt[0] - ci[0];
    rb.r1_0[1] = pt[1] - ci[1];
    rb.r2_0[0] = pt[0] - cj[0];
    rb.r2_0[1] = pt[1] - cj[1];
    rb.area = area;
    rb.L = iface.L;
    rb.axis0[0] = axis[0] / alen;
    rb.axis0[1] = axis[1] / alen;
    rb.mat = rmat;
    iface.rebars.push_back(rb);
}

// ---------------------------------------------------------------------------
// 3. Spring Constitutive Evaluators (stateless trial from committed state)
// ---------------------------------------------------------------------------

struct SpringResponse {
    double sig = 0.0;
    double tau = 0.0;
    double Et = 0.0;         // d(sig)/d(eps)
    double dSig_dGam = 0.0;  // d(sig)/d(gam)
    double dTau_dEps = 0.0;  // d(tau)/d(eps) (e.g., Mohr-Coulomb cross-term)
    double Gt = 0.0;         // d(tau)/d(gam)
};

inline SpringResponse evalMatrixSpring(
    double eps,
    double gam,
    const MatrixMat2D& mat,
    const MatrixSpringState& comm,
    MatrixSpringState& tr,
    bool compressionContactAfterCut = false,
    double springL = 1.0,
    double cutCompBarrierRatio = 0.0)
{
    tr = comm;
    SpringResponse out;

    if (mat.kind == MAT_ELASTIC) {
        out.sig = mat.E * eps;
        out.tau = mat.G * gam;
        out.Et = mat.E;
        out.Gt = mat.G;
        tr.sig_c = out.sig;
        tr.tau_c = out.tau;
        return out;
    }

    auto cutResponse = [&]() -> SpringResponse {
        tr.cracked = true;
        tr.cut = true;
        SpringResponse res;
        if (compressionContactAfterCut && eps < 0.0) {
            // Mode-A local compression-only penalty prevents block interpenetration
            // after crushing/separation without requiring runtime contact search.
            res.sig = mat.E * eps;
            res.Et = mat.E;
        } else if (cutCompBarrierRatio > 0.0 && eps < 0.0) {
            // Mode-F continuous solid-body compression barrier on cut springs while
            // the parent interface is still bonded (before ContactEngine2D takes over).
            // Starts at exact zero stress at the recorded cut onset (-tr.eps_cut_c):
            //   - crushing cut: eps_cut_c = -eps at the cut step (zero jump even on overshoot)
            //   - tension/shear cut: eps_cut_c = 0.0 (resists closure at eps = 0)
            const double eOver = (-eps) - tr.eps_cut_c;
            if (eOver > 0.0) {
                const double eBar = cutCompBarrierRatio * mat.E;
                res.sig = -eBar * eOver;
                res.Et = eBar;
            }
        }
        tr.sig_c = res.sig;
        tr.tau_c = 0.0;
        return res;
    };

    if (comm.cut) {
        return cutResponse();
    }

    const double epsPos = (eps > 0.0) ? eps : 0.0;
    const double sepNorm = std::hypot(epsPos, gam);
    const bool sepReached = (mat.w_sep > 0.0)
        ? (sepNorm * springL >= mat.w_sep)
        : (sepNorm >= mat.eps_sep);
    if (sepReached || (-eps) >= 2.5 * mat.eps_cu) {
        if ((-eps) >= 2.5 * mat.eps_cu) {
            tr.eps_cut_c = -eps;
            if (tr.eps_max_c < -eps) {
                tr.eps_max_c = -eps;
            }
        } else {
            tr.eps_cut_c = 0.0;
        }
        return cutResponse();
    }

    const double eps_cr = mat.ft / mat.E;

    double sig = 0.0;
    double Et = 0.0;

    if (eps >= 0.0) {
        if (eps > tr.eps_max_t) tr.eps_max_t = eps;
        if (!comm.cracked && eps < eps_cr) {
            sig = mat.E * eps;
            Et = mat.E;
        } else {
            tr.cracked = true;
            if (mat.Gf > 0.0 && mat.ft > 0.0) {
                // Unified Ibrahimbegovic §8.4 mesh-objective Mode-I fracture law:
                //   sigma(w) = ft * exp(-w / w_c),  w = (eps - eps_cr) * L,
                //   w_c = G_f / ft - ft * L / (2 * E) > 0.
                const double dnCr = eps_cr * springL;
                const double wc = mat.Gf / mat.ft - 0.5 * dnCr;
                if (wc > 0.0) {
                    const bool onEnvelope = (!comm.cracked || eps >= comm.eps_max_t) && (eps >= eps_cr);
                    if (onEnvelope) {
                        const double wCur = (eps - eps_cr) * springL;
                        const double envSig = mat.ft * std::exp(-wCur / wc);
                        sig = envSig;
                        Et = -(envSig / wc) * springL;
                    } else {
                        const double epsRef = std::max(comm.eps_max_t, eps_cr);
                        const double wMax = (epsRef > eps_cr)
                            ? ((epsRef - eps_cr) * springL)
                            : 0.0;
                        const double envSig = mat.ft * std::exp(-wMax / wc);
                        if (epsRef <= 1.0e-12) {
                            sig = 0.0;
                            Et = 0.0;
                        } else {
                            const double sec = envSig / epsRef;
                            sig = sec * eps;
                            Et = sec;
                        }
                    }
                } else {
                    sig = 0.0;
                    Et = 0.0;
                }
            } else if (mat.tension_softening_eps > 0.0) {
                const bool onEnvelope = (!comm.cracked || eps >= comm.eps_max_t) && (eps >= eps_cr);
                if (onEnvelope) {
                    const double uOpen = eps - eps_cr;
                    const double envSig = mat.ft * std::exp(-3.0 * uOpen / mat.tension_softening_eps);
                    if (envSig < 1.0e-4 * mat.ft) {
                        sig = 0.0;
                        Et = 0.0;
                    } else {
                        sig = envSig;
                        Et = -(3.0 / mat.tension_softening_eps) * envSig;
                    }
                } else {
                    const double epsRef = std::max(comm.eps_max_t, eps_cr);
                    const double uOpen = (epsRef > eps_cr) ? (epsRef - eps_cr) : 0.0;
                    const double envSig = mat.ft * std::exp(-3.0 * uOpen / mat.tension_softening_eps);
                    if (envSig < 1.0e-4 * mat.ft || epsRef <= 1.0e-12) {
                        sig = 0.0;
                        Et = 0.0;
                    } else {
                        const double sec = envSig / epsRef;
                        sig = sec * eps;
                        Et = sec;
                    }
                }
            } else {
                sig = 0.0;
                Et = 0.0;
            }
        }
    } else {
        const double ec = -eps;
        if (ec > tr.eps_max_c) {
            tr.eps_max_c = ec;
            double r = ec / mat.eps_c0;
            double pRatio = r - 0.85 * (1.0 - std::exp(-1.2 * r));
            tr.eps_p_c = mat.eps_c0 * ((pRatio > 0.0) ? pRatio : 0.0);
        }

        auto compEnv = [&](double eMag, double& sMag, double& etOut) {
            if (eMag <= mat.eps_c0) {
                double r = eMag / mat.eps_c0;
                sMag = mat.fc * (2.0 * r - r * r);
                etOut = mat.fc * (2.0 / mat.eps_c0) * (1.0 - r);
            } else if (eMag < mat.eps_cu) {
                double denom = mat.eps_cu - mat.eps_c0;
                if (denom < 1.0e-9) denom = 1.0e-9;
                double frac = (eMag - mat.eps_c0) / denom;
                sMag = mat.fc * (1.0 - 0.85 * frac);
                etOut = -0.85 * mat.fc / denom;
            } else {
                sMag = 0.15 * mat.fc;
                etOut = 0.0;
            }
        };

        if (ec >= comm.eps_max_c) {
            double sMag = 0.0;
            compEnv(ec, sMag, Et);
            sig = -sMag;
        } else {
            double sPeak = 0.0, dummyEt = 0.0;
            compEnv(comm.eps_max_c, sPeak, dummyEt);
            double denom = comm.eps_max_c - comm.eps_p_c;
            if (denom < 1.0e-12) denom = 1.0e-12;
            double kUn = sPeak / denom;
            if (kUn > mat.E) kUn = mat.E;
            if (ec <= comm.eps_p_c) {
                sig = 0.0;
                Et = 0.0;
            } else {
                sig = -kUn * (ec - comm.eps_p_c);
                Et = kUn;
            }
        }
    }

    // Mohr-Coulomb shear-normal envelope (ELS §3.1.14-3.1.15)
    const double tauTrial = mat.G * gam;
    if (!tr.cracked) {
        double tauLim = 0.0;
        if (sig <= 0.0) {
            tauLim = mat.tau0 + mat.mu * (-sig);
        } else if (mat.ft > 0.0) {
            double f = 1.0 - sig / mat.ft;
            tauLim = mat.tau0 * ((f > 0.0) ? f : 0.0);
        }
        if (std::fabs(tauTrial) > tauLim) {
            tr.cracked = true;
        }
    }

    double tau = 0.0;
    double Gt = 0.0;
    double dTau_dEps = 0.0;
    if (!tr.cracked) {
        tau = tauTrial;
        Gt = mat.G;
    } else if (sig >= 0.0) {
        tau = 0.0;
        Gt = 0.0;
    } else {
        double tauRes = mat.res_shear_factor * mat.tau0 + mat.mu * (-sig);
        if (std::fabs(tauTrial) <= tauRes) {
            tau = tauTrial;
            Gt = mat.G;
        } else {
            const double sgn = (tauTrial >= 0.0) ? 1.0 : -1.0;
            tau = sgn * tauRes;
            Gt = 0.0;
            // Exact coupled Mohr-Coulomb derivative: d(tau)/d(eps) = sgn * (-mu * d(sig)/d(eps))
            dTau_dEps = sgn * (-mat.mu * Et);
        }
    }

    tr.sig_c = sig;
    tr.tau_c = tau;
    out.sig = sig;
    out.tau = tau;
    out.Et = Et;
    out.dSig_dGam = 0.0;
    out.dTau_dEps = dTau_dEps;
    out.Gt = Gt;
    return out;
}

inline SpringResponse evalRebarSpring(
    double eps,
    double gam,
    const RebarMat2D& mat,
    const RebarSpringState& comm,
    RebarSpringState& tr)
{
    tr = comm;
    SpringResponse out;
    if (comm.cut && comm.soften_rem <= 1.0e-9) {
        tr.sig_c = 0.0;
        tr.tau_c = 0.0;
        return out;
    }

    double oneMinusB = 1.0 - mat.hardening;
    if (oneMinusB < 1.0e-9) oneMinusB = 1.0e-9;
    double H = mat.hardening * mat.Es / oneMinusB;

    double sigTrial = mat.Es * (eps - comm.eps_p);
    double xi = sigTrial - comm.alpha_back;
    double fyTest = std::fabs(xi) - mat.fy;

    double sig = sigTrial;
    double Et = mat.Es;
    if (fyTest > 0.0) {
        double dgam = fyTest / (mat.Es + H);
        double sgn = (xi >= 0.0) ? 1.0 : -1.0;
        tr.eps_p = comm.eps_p + sgn * dgam;
        tr.alpha_back = comm.alpha_back + sgn * H * dgam;
        sig = sigTrial - sgn * mat.Es * dgam;
        Et = mat.hardening * mat.Es;
    }

    double tauTrial = mat.Gs * gam;
    double tauCap = 0.6 * mat.fu;
    double tau = tauTrial;
    double Gt = mat.Gs;
    if (std::fabs(tauTrial) > tauCap) {
        tau = std::copysign(tauCap, tauTrial);
        Gt = 0.0;
    }

    double dTau_dEps = 0.0;
    const double eqSig = std::hypot(sig, mat.shear_weight * tau);
    if (comm.cut || eqSig >= mat.fu || std::fabs(eps) >= mat.eps_u) {
        const double epsAbs = std::fabs(eps);
        if (!comm.cut) {
            tr.cut = true;
            // Exact step-size-independent rupture onset strain (eliminates discrete overshoot):
            double epsOnset = epsAbs;
            if (epsAbs >= mat.eps_u) {
                epsOnset = std::min(epsOnset, mat.eps_u);
            }
            if (eqSig >= mat.fu && Et > 0.0) {
                const double wTau = mat.shear_weight * tau;
                const double sigLim2 = mat.fu * mat.fu - wTau * wTau;
                const double sigLim = (sigLim2 > 0.0) ? std::sqrt(sigLim2) : 0.0;
                const double over = std::fabs(sig) - sigLim;
                if (over > 0.0) {
                    const double epsSig = epsAbs - over / Et;
                    if (epsSig >= 0.0 && epsSig < epsOnset) epsOnset = epsSig;
                }
            }
            tr.eps_cut = epsOnset;
            tr.eps_max_cut = epsAbs;
        }
        // Step-size-independent strain ramp over wRamp = softening_factor * eps_u.
        const double wRamp = (mat.softening_factor >= 1.0)
            ? 0.0
            : std::max(mat.softening_factor * mat.eps_u, 1.0e-4);
        const bool activeRamp = (!comm.cut) || (epsAbs > comm.eps_max_cut);
        const double epsEff = (epsAbs > tr.eps_max_cut) ? epsAbs : tr.eps_max_cut;
        tr.eps_max_cut = epsEff;

        double rem = 0.0;
        if (wRamp > 0.0) {
            rem = 1.0 - (epsEff - tr.eps_cut) / wRamp;
            if (rem < 0.0) rem = 0.0;
            if (rem > 1.0) rem = 1.0;
        }
        tr.soften_rem = rem;

        if (rem <= 0.0) {
            sig = 0.0;
            tau = 0.0;
            Et = 0.0;
            Gt = 0.0;
            dTau_dEps = 0.0;
        } else {
            double dRem_dEps = 0.0;
            if (activeRamp && rem < 1.0 && wRamp > 0.0) {
                dRem_dEps = ((eps >= 0.0) ? -1.0 : 1.0) / wRamp;
            }
            dTau_dEps = dRem_dEps * tau;
            Et = rem * Et + dRem_dEps * sig;
            Gt = rem * Gt;
            sig *= rem;
            tau *= rem;
        }
    }

    tr.sig_c = sig;
    tr.tau_c = tau;
    out.sig = sig;
    out.tau = tau;
    out.Et = Et;
    out.dSig_dGam = 0.0;
    out.dTau_dEps = dTau_dEps;
    out.Gt = Gt;
    return out;
}

// ---------------------------------------------------------------------------
// 4. Interface Internal Force & Exact Symmetric Tangent (K_M + optional K_G)
// ---------------------------------------------------------------------------

// q_i = [ux_i, uy_i, th_i], q_j = [ux_j, uy_j, th_j]
// fOut[6]: resisting force on [qi, qj]
// kOut[36]: row-major 6x6 tangent (pass nullptr for forces-only fast path)
// compressionContactAfterCut: when true (Mode A), cut/separated matrix springs retain
// a local compression-only penalty (dun < 0) to prevent interpenetration without contact search.
inline void interfaceResidualAndTangent(
    Interface2DData& iface,
    const double qi[3],
    const double qj[3],
    double fOut[6],
    double* kOut,
    bool includeKg = true,
    bool corotational = true,
    bool compressionContactAfterCut = false,
    double cutCompBarrierRatio = 0.0)
{
    for (int i = 0; i < 6; ++i) fOut[i] = 0.0;
    if (kOut != nullptr) {
        for (int i = 0; i < 36; ++i) kOut[i] = 0.0;
    }
    if (iface.separated && !compressionContactAfterCut) return;

    const double uix = qi[0], uiy = qi[1], thi = qi[2];
    const double ujx = qj[0], ujy = qj[1], thj = qj[2];
    const double dux = ujx - uix;
    const double duy = ujy - uiy;

    double ci = 1.0, si = 0.0, cj = 1.0, sj = 0.0, cb = 1.0, sb = 0.0;
    if (corotational) {
        ci = std::cos(thi); si = std::sin(thi);
        cj = std::cos(thj); sj = std::sin(thj);
        double thBar = 0.5 * (thi + thj);
        cb = std::cos(thBar); sb = std::sin(thBar);
    }

    // Helper lambda to scatter one spring (shared by matrix & rebar springs)
    auto scatterSpring = [&](
        double ncx, double ncy,
        double tcx, double tcy,
        double dun, double dus,
        double r1x, double r1y,
        double r2x, double r2y,
        double fn, double fs,
        double kn, double kns,
        double ksn, double ks,
        bool addKg)
    {
        const double fgx = ncx * fn + tcx * fs;
        const double fgy = ncy * fn + tcy * fs;

        fOut[0] -= fgx;
        fOut[1] -= fgy;
        fOut[3] += fgx;
        fOut[4] += fgy;
        const double mSpin = corotational ? (0.5 * (dus * fn - dun * fs)) : 0.0;
        fOut[2] += -(r1x * fgy - r1y * fgx) + mSpin;
        fOut[5] += (r2x * fgy - r2y * fgx) + mSpin;

        if (kOut == nullptr) return;

        // B_dp columns for [u1x, u1y, th1, u2x, u2y, th2]:
        //   row 0: [-1, 0, +r1y, +1, 0, -r2y]
        //   row 1: [ 0,-1, -r1x,  0,+1, +r2x]
        // Project into [nc, tc] -> Bn[6], Bs[6]
        double Bn[6] = {
            -ncx,
            -ncy,
            ncx * r1y - ncy * r1x,
            ncx,
            ncy,
            -ncx * r2y + ncy * r2x
        };
        double Bs[6] = {
            -tcx,
            -tcy,
            tcx * r1y - tcy * r1x,
            tcx,
            tcy,
            -tcx * r2y + tcy * r2x
        };
        if (corotational) {
            // spin_vec = -0.5 * J * [dun, dus] = [+0.5*dus, -0.5*dun]
            Bn[2] += 0.5 * dus;
            Bn[5] += 0.5 * dus;
            Bs[2] -= 0.5 * dun;
            Bs[5] -= 0.5 * dun;
        }

        // Material tangent K_M = B^T D_loc B (full 2x2 including cross terms kns, ksn)
        for (int r = 0; r < 6; ++r) {
            const double colN = kn * Bn[r] + ksn * Bs[r];
            const double colS = kns * Bn[r] + ks * Bs[r];
            double* row = kOut + 6 * r;
            for (int c = 0; c < 6; ++c) {
                row[c] += colN * Bn[c] + colS * Bs[c];
            }
        }

        if (corotational && addKg) {
            // Exact geometric stiffness K_G = d(B^T f_loc)/dq at fixed f_loc
            kOut[2 * 6 + 2] += r1x * fgx + r1y * fgy;
            kOut[5 * 6 + 5] -= r2x * fgx + r2y * fgy;

            // J * f_glob = [-fgy, +fgx]
            const double jfx = -fgy;
            const double jfy = fgx;
            // g_col = 0.5 * B_dp^T * (J f_glob)
            const double gCol[6] = {
                -0.5 * jfx,
                -0.5 * jfy,
                0.5 * (r1y * jfx - r1x * jfy),
                0.5 * jfx,
                0.5 * jfy,
                0.5 * (-r2y * jfx + r2x * jfy)
            };
            for (int i = 0; i < 6; ++i) {
                kOut[i * 6 + 2] += gCol[i];
                kOut[i * 6 + 5] += gCol[i];
                kOut[2 * 6 + i] += gCol[i];
                kOut[5 * 6 + i] += gCol[i];
            }
            const double cSpin = -0.25 * (dun * fn + dus * fs);
            kOut[2 * 6 + 2] += cSpin;
            kOut[2 * 6 + 5] += cSpin;
            kOut[5 * 6 + 2] += cSpin;
            kOut[5 * 6 + 5] += cSpin;
        }
    };

    // --- Matrix springs ---
    const double ncx = cb * iface.n0[0] - sb * iface.n0[1];
    const double ncy = sb * iface.n0[0] + cb * iface.n0[1];
    const double tcx = cb * iface.t0[0] - sb * iface.t0[1];
    const double tcy = sb * iface.t0[0] + cb * iface.t0[1];

    for (size_t s = 0; s < iface.springs.size(); ++s) {
        MatrixSpring2D& sp = iface.springs[s];
        if (sp.state.cut && !compressionContactAfterCut && !(cutCompBarrierRatio > 0.0)) {
            sp.trial = MatrixSpringState();
            sp.trial.cracked = true;
            sp.trial.cut = true;
            continue;
        }

        double r1x, r1y, r2x, r2y, dpx, dpy;
        if (corotational) {
            r1x = ci * sp.r1_0[0] - si * sp.r1_0[1];
            r1y = si * sp.r1_0[0] + ci * sp.r1_0[1];
            r2x = cj * sp.r2_0[0] - sj * sp.r2_0[1];
            r2y = sj * sp.r2_0[0] + cj * sp.r2_0[1];
            dpx = dux + (r2x - sp.r2_0[0]) - (r1x - sp.r1_0[0]);
            dpy = duy + (r2y - sp.r2_0[1]) - (r1y - sp.r1_0[1]);
        } else {
            r1x = sp.r1_0[0]; r1y = sp.r1_0[1];
            r2x = sp.r2_0[0]; r2y = sp.r2_0[1];
            dpx = dux - r2y * thj + r1y * thi;
            dpy = duy + r2x * thj - r1x * thi;
        }

        const double dun = ncx * dpx + ncy * dpy;
        const double dus = tcx * dpx + tcy * dpy;
        const double invL = 1.0 / sp.L;
        SpringResponse sr = evalMatrixSpring(
            dun * invL, dus * invL, iface.mat, sp.state, sp.trial,
            compressionContactAfterCut, sp.L, cutCompBarrierRatio);

        if (sp.trial.cut && sr.sig == 0.0 && sr.Et == 0.0) {
            continue;
        }

        const double fn = sr.sig * sp.area;
        const double fs = sr.tau * sp.shear_cf * sp.area;
        const double kn = sr.Et * sp.area * invL;
        const double kns = sr.dSig_dGam * sp.area * invL;
        const double ksn = sr.dTau_dEps * sp.shear_cf * sp.area * invL;
        const double ks = sr.Gt * sp.shear_cf * sp.area * invL;

        scatterSpring(ncx, ncy, tcx, tcy, dun, dus,
                      r1x, r1y, r2x, r2y, fn, fs, kn, kns, ksn, ks, includeKg);
    }

    if (iface.separated) return;

    // --- Rebar springs (aligned along bar axis0) ---
    for (size_t r = 0; r < iface.rebars.size(); ++r) {
        RebarSpring2D& rb = iface.rebars[r];
        if (rb.state.cut && rb.state.soften_rem <= 1.0e-9) {
            rb.trial = RebarSpringState();
            rb.trial.cut = true;
            rb.trial.soften_rem = 0.0;
            continue;
        }

        const double dcx = cb * rb.axis0[0] - sb * rb.axis0[1];
        const double dcy = sb * rb.axis0[0] + cb * rb.axis0[1];
        const double tbx = -dcy;
        const double tby = dcx;

        double r1x, r1y, r2x, r2y, dpx, dpy;
        if (corotational) {
            r1x = ci * rb.r1_0[0] - si * rb.r1_0[1];
            r1y = si * rb.r1_0[0] + ci * rb.r1_0[1];
            r2x = cj * rb.r2_0[0] - sj * rb.r2_0[1];
            r2y = sj * rb.r2_0[0] + cj * rb.r2_0[1];
            dpx = dux + (r2x - rb.r2_0[0]) - (r1x - rb.r1_0[0]);
            dpy = duy + (r2y - rb.r2_0[1]) - (r1y - rb.r1_0[1]);
        } else {
            r1x = rb.r1_0[0]; r1y = rb.r1_0[1];
            r2x = rb.r2_0[0]; r2y = rb.r2_0[1];
            dpx = dux - r2y * thj + r1y * thi;
            dpy = duy + r2x * thj - r1x * thi;
        }

        const double dun = dcx * dpx + dcy * dpy;
        const double dus = tbx * dpx + tby * dpy;
        const double invL = 1.0 / rb.L;
        SpringResponse sr = evalRebarSpring(dun * invL, dus * invL, rb.mat, rb.state, rb.trial);

        const double fn = sr.sig * rb.area;
        const double fs = sr.tau * rb.area;
        const double kn = sr.Et * rb.area * invL;
        const double kns = sr.dSig_dGam * rb.area * invL;
        const double ksn = sr.dTau_dEps * rb.area * invL;
        const double ks = sr.Gt * rb.area * invL;

        scatterSpring(dcx, dcy, tbx, tby, dun, dus,
                      r1x, r1y, r2x, r2y, fn, fs, kn, kns, ksn, ks, includeKg);
    }
}

// Commit trial spring states; returns true if the interface JUST transitioned to separated.
inline bool commitInterface(Interface2DData& iface)
{
    if (iface.separated) return false;

    bool allMatCut = true;
    for (size_t s = 0; s < iface.springs.size(); ++s) {
        iface.springs[s].state = iface.springs[s].trial;
        if (!iface.springs[s].state.cut) allMatCut = false;
    }

    bool allRbCut = true;
    for (size_t r = 0; r < iface.rebars.size(); ++r) {
        iface.rebars[r].state = iface.rebars[r].trial;
        if (!(iface.rebars[r].state.cut && iface.rebars[r].state.soften_rem <= 1.0e-9)) {
            allRbCut = false;
        }
    }

    if (allMatCut && (iface.cut_rebar_on_matrix_sep || allRbCut)) {
        iface.separated = true;
        for (size_t r = 0; r < iface.rebars.size(); ++r) {
            iface.rebars[r].state.cut = true;
            iface.rebars[r].state.soften_rem = 0.0;
        }
        return true;
    }
    return false;
}

inline void revertInterfaceTrial(Interface2DData& iface)
{
    for (size_t s = 0; s < iface.springs.size(); ++s) {
        iface.springs[s].trial = iface.springs[s].state;
    }
    for (size_t r = 0; r < iface.rebars.size(); ++r) {
        iface.rebars[r].trial = iface.rebars[r].state;
    }
}

inline void revertInterfaceToStart(Interface2DData& iface)
{
    iface.separated = false;
    for (size_t s = 0; s < iface.springs.size(); ++s) {
        iface.springs[s].state = MatrixSpringState();
        iface.springs[s].trial = MatrixSpringState();
    }
    for (size_t r = 0; r < iface.rebars.size(); ++r) {
        iface.rebars[r].state = RebarSpringState();
        iface.rebars[r].trial = RebarSpringState();
    }
}

inline double interfaceDamageRatio(const Interface2DData& iface)
{
    if (iface.separated) return 1.0;
    if (iface.springs.empty()) return 0.0;
    int dmg = 0;
    for (size_t s = 0; s < iface.springs.size(); ++s) {
        if (iface.springs[s].state.cracked || iface.springs[s].state.cut) ++dmg;
    }
    return static_cast<double>(dmg) / static_cast<double>(iface.springs.size());
}

// ---------------------------------------------------------------------------
// 5. Contract 2 Minor-4 Diagnostics & Recoverable Elastic Strain Energy
// ---------------------------------------------------------------------------

struct RebarDiag2D {
    double strain = 0.0;
    double stress = 0.0;
    uint8_t stateCode = 0;  // 0=elastic, 1=yielded, 2=ruptured
};

// Maximum non-negative normal opening across all matrix springs (m).
inline double computeInterfaceCrackWidth(
    const Interface2DData& iface,
    const double qi[3],
    const double qj[3],
    bool corotational = true)
{
    if (iface.springs.empty()) return 0.0;
    const double uix = qi[0], uiy = qi[1], thi = qi[2];
    const double ujx = qj[0], ujy = qj[1], thj = qj[2];
    const double dux = ujx - uix;
    const double duy = ujy - uiy;

    double ci = 1.0, si = 0.0, cj = 1.0, sj = 0.0, cb = 1.0, sb = 0.0;
    if (corotational) {
        ci = std::cos(thi); si = std::sin(thi);
        cj = std::cos(thj); sj = std::sin(thj);
        const double thBar = 0.5 * (thi + thj);
        cb = std::cos(thBar); sb = std::sin(thBar);
    }
    const double ncx = cb * iface.n0[0] - sb * iface.n0[1];
    const double ncy = sb * iface.n0[0] + cb * iface.n0[1];

    double wMax = 0.0;
    for (size_t s = 0; s < iface.springs.size(); ++s) {
        const MatrixSpring2D& sp = iface.springs[s];
        double dpx, dpy;
        if (corotational) {
            const double r1x = ci * sp.r1_0[0] - si * sp.r1_0[1];
            const double r1y = si * sp.r1_0[0] + ci * sp.r1_0[1];
            const double r2x = cj * sp.r2_0[0] - sj * sp.r2_0[1];
            const double r2y = sj * sp.r2_0[0] + cj * sp.r2_0[1];
            dpx = dux + (r2x - sp.r2_0[0]) - (r1x - sp.r1_0[0]);
            dpy = duy + (r2y - sp.r2_0[1]) - (r1y - sp.r1_0[1]);
        } else {
            dpx = dux - sp.r2_0[1] * thj + sp.r1_0[1] * thi;
            dpy = duy + sp.r2_0[0] * thj - sp.r1_0[0] * thi;
        }
        const double dun = ncx * dpx + ncy * dpy;
        if (dun > wMax) wMax = dun;
    }
    return wMax;
}

// Section resultant [N, V, M] in the deformed mid-plane frame (nc, tc), directed
// bi -> bj with N > 0 in tension and M about the deformed interface midpoint.
inline void computeInterfaceResultantForce(
    const Interface2DData& iface,
    const double qi[3],
    const double qj[3],
    double fMid[3],
    bool corotational = true)
{
    fMid[0] = 0.0;
    fMid[1] = 0.0;
    fMid[2] = 0.0;
    if (iface.springs.empty() && iface.rebars.empty()) return;

    const double thi = qi[2];
    const double thj = qj[2];
    double ci = 1.0, si = 0.0, cj = 1.0, sj = 0.0, cb = 1.0, sb = 0.0;
    if (corotational) {
        ci = std::cos(thi); si = std::sin(thi);
        cj = std::cos(thj); sj = std::sin(thj);
        const double thBar = 0.5 * (thi + thj);
        cb = std::cos(thBar); sb = std::sin(thBar);
    }
    const double ncx = cb * iface.n0[0] - sb * iface.n0[1];
    const double ncy = sb * iface.n0[0] + cb * iface.n0[1];
    const double tcx = cb * iface.t0[0] - sb * iface.t0[1];
    const double tcy = sb * iface.t0[0] + cb * iface.t0[1];

    // Cancellation-free deformed midpoint reference from mean of spring arms
    double r1Mean[2] = {0.0, 0.0};
    double r2Mean[2] = {0.0, 0.0};
    if (!iface.springs.empty()) {
        for (size_t s = 0; s < iface.springs.size(); ++s) {
            const MatrixSpring2D& sp = iface.springs[s];
            const double r1x = corotational ? (ci * sp.r1_0[0] - si * sp.r1_0[1]) : sp.r1_0[0];
            const double r1y = corotational ? (si * sp.r1_0[0] + ci * sp.r1_0[1]) : sp.r1_0[1];
            const double r2x = corotational ? (cj * sp.r2_0[0] - sj * sp.r2_0[1]) : sp.r2_0[0];
            const double r2y = corotational ? (sj * sp.r2_0[0] + cj * sp.r2_0[1]) : sp.r2_0[1];
            r1Mean[0] += r1x; r1Mean[1] += r1y;
            r2Mean[0] += r2x; r2Mean[1] += r2y;
        }
        const double invN = 1.0 / static_cast<double>(iface.springs.size());
        r1Mean[0] *= invN; r1Mean[1] *= invN;
        r2Mean[0] *= invN; r2Mean[1] *= invN;
    }

    double sumN = 0.0, sumV = 0.0, sumM = 0.0;
    for (size_t s = 0; s < iface.springs.size(); ++s) {
        const MatrixSpring2D& sp = iface.springs[s];
        const double fn = sp.state.sig_c * sp.area;
        const double fs = sp.state.tau_c * sp.shear_cf * sp.area;
        if (fn == 0.0 && fs == 0.0) continue;

        const double fgx = ncx * fn + tcx * fs;
        const double fgy = ncy * fn + tcy * fs;
        const double r1x = corotational ? (ci * sp.r1_0[0] - si * sp.r1_0[1]) : sp.r1_0[0];
        const double r1y = corotational ? (si * sp.r1_0[0] + ci * sp.r1_0[1]) : sp.r1_0[1];
        const double r2x = corotational ? (cj * sp.r2_0[0] - sj * sp.r2_0[1]) : sp.r2_0[0];
        const double r2y = corotational ? (sj * sp.r2_0[0] + cj * sp.r2_0[1]) : sp.r2_0[1];
        const double armX = 0.5 * ((r1x - r1Mean[0]) + (r2x - r2Mean[0]));
        const double armY = 0.5 * ((r1y - r1Mean[1]) + (r2y - r2Mean[1]));

        sumN += fn;
        sumV += fs;
        sumM += armX * fgy - armY * fgx;
    }

    if (!iface.separated) {
        for (size_t r = 0; r < iface.rebars.size(); ++r) {
            const RebarSpring2D& rb = iface.rebars[r];
            if (rb.state.cut && rb.state.soften_rem <= 1.0e-9) continue;
            const double fn = rb.state.sig_c * rb.area;
            const double fs = rb.state.tau_c * rb.area;
            if (fn == 0.0 && fs == 0.0) continue;

            const double dcx = cb * rb.axis0[0] - sb * rb.axis0[1];
            const double dcy = sb * rb.axis0[0] + cb * rb.axis0[1];
            const double tbx = -dcy;
            const double tby = dcx;
            const double fgx = dcx * fn + tbx * fs;
            const double fgy = dcy * fn + tby * fs;

            const double r1x = corotational ? (ci * rb.r1_0[0] - si * rb.r1_0[1]) : rb.r1_0[0];
            const double r1y = corotational ? (si * rb.r1_0[0] + ci * rb.r1_0[1]) : rb.r1_0[1];
            const double r2x = corotational ? (cj * rb.r2_0[0] - sj * rb.r2_0[1]) : rb.r2_0[0];
            const double r2y = corotational ? (sj * rb.r2_0[0] + cj * rb.r2_0[1]) : rb.r2_0[1];
            const double armX = 0.5 * ((r1x - r1Mean[0]) + (r2x - r2Mean[0]));
            const double armY = 0.5 * ((r1y - r1Mean[1]) + (r2y - r2Mean[1]));

            sumN += ncx * fgx + ncy * fgy;
            sumV += tcx * fgx + tcy * fgy;
            sumM += armX * fgy - armY * fgx;
        }
    }

    fMid[0] = sumN;
    fMid[1] = sumV;
    fMid[2] = sumM;
}

// Categorical interface state code (priority 4 > 3 > 2 > 1 > 0; (code==4) == separated):
//   0 = intact, 1 = cracked, 2 = shear_slip, 3 = crushed, 4 = separated.
inline uint8_t computeInterfaceStateCode(const Interface2DData& iface)
{
    if (iface.separated) return 4;
    if (iface.mat.kind == MAT_ELASTIC) return 0;

    uint8_t code = 0;
    const double epsCr = (iface.mat.E > 0.0) ? (iface.mat.ft / iface.mat.E) : 0.0;
    for (size_t s = 0; s < iface.springs.size(); ++s) {
        const MatrixSpringState& st = iface.springs[s].state;
        if (st.eps_cut_c > 0.0 ||
            (iface.mat.eps_cu > 0.0 && st.eps_max_c >= iface.mat.eps_cu)) {
            return 3;
        }
        if (st.cracked) {
            bool shearSlip = false;
            if (st.sig_c < 0.0) {
                const double tauRes = iface.mat.res_shear_factor * iface.mat.tau0
                    + iface.mat.mu * (-st.sig_c);
                const double tol = 1.0e-5 * std::max(1.0, tauRes);
                if (tauRes > 0.0 && std::fabs(st.tau_c) >= tauRes - tol) {
                    shearSlip = true;
                }
            }
            if (epsCr > 0.0 && st.eps_max_t < epsCr * (1.0 - 1.0e-9)) {
                shearSlip = true;
            }
            if (shearSlip) {
                if (code < 2) code = 2;
            } else {
                if (code < 1) code = 1;
            }
        } else if (st.cut) {
            if (code < 1) code = 1;
        }
    }
    return code;
}

// Per-rebar axial strain, committed axial stress, and categorical state code (0..2).
inline void computeRebarStates(
    const Interface2DData& iface,
    const double qi[3],
    const double qj[3],
    std::vector<RebarDiag2D>& out,
    bool corotational = true)
{
    out.resize(iface.rebars.size());
    if (iface.rebars.empty()) return;

    const double uix = qi[0], uiy = qi[1], thi = qi[2];
    const double ujx = qj[0], ujy = qj[1], thj = qj[2];
    const double dux = ujx - uix;
    const double duy = ujy - uiy;
    double ci = 1.0, si = 0.0, cj = 1.0, sj = 0.0, cb = 1.0, sb = 0.0;
    if (corotational) {
        ci = std::cos(thi); si = std::sin(thi);
        cj = std::cos(thj); sj = std::sin(thj);
        const double thBar = 0.5 * (thi + thj);
        cb = std::cos(thBar); sb = std::sin(thBar);
    }

    for (size_t r = 0; r < iface.rebars.size(); ++r) {
        const RebarSpring2D& rb = iface.rebars[r];
        const double dcx = cb * rb.axis0[0] - sb * rb.axis0[1];
        const double dcy = sb * rb.axis0[0] + cb * rb.axis0[1];
        double dpx, dpy;
        if (corotational) {
            const double r1x = ci * rb.r1_0[0] - si * rb.r1_0[1];
            const double r1y = si * rb.r1_0[0] + ci * rb.r1_0[1];
            const double r2x = cj * rb.r2_0[0] - sj * rb.r2_0[1];
            const double r2y = sj * rb.r2_0[0] + cj * rb.r2_0[1];
            dpx = dux + (r2x - rb.r2_0[0]) - (r1x - rb.r1_0[0]);
            dpy = duy + (r2y - rb.r2_0[1]) - (r1y - rb.r1_0[1]);
        } else {
            dpx = dux - rb.r2_0[1] * thj + rb.r1_0[1] * thi;
            dpy = duy + rb.r2_0[0] * thj - rb.r1_0[0] * thi;
        }
        const double dun = dcx * dpx + dcy * dpy;
        RebarDiag2D d;
        d.strain = (rb.L > 0.0) ? (dun / rb.L) : 0.0;
        d.stress = rb.state.sig_c;
        if (iface.separated || rb.state.cut) {
            d.stateCode = 2;
        } else if (std::fabs(rb.state.eps_p) > 0.0 ||
                   (rb.mat.fy > 0.0 && std::fabs(rb.state.sig_c) >= rb.mat.fy * (1.0 - 1.0e-9))) {
            d.stateCode = 1;
        } else {
            d.stateCode = 0;
        }
        out[r] = d;
    }
}

// Instantaneous recoverable elastic strain energy stored in active (uncut) springs.
inline double interfaceElasticEnergy(const Interface2DData& iface)
{
    if (iface.separated) return 0.0;
    double U = 0.0;
    const double invE = (iface.mat.E > 0.0) ? (1.0 / iface.mat.E) : 0.0;
    const double invG = (iface.mat.G > 0.0) ? (1.0 / iface.mat.G) : 0.0;
    for (size_t s = 0; s < iface.springs.size(); ++s) {
        const MatrixSpring2D& sp = iface.springs[s];
        if (sp.state.cut) continue;
        const double vol = sp.area * sp.L;
        U += 0.5 * vol * (sp.state.sig_c * sp.state.sig_c * invE
                        + sp.shear_cf * sp.state.tau_c * sp.state.tau_c * invG);
    }
    for (size_t r = 0; r < iface.rebars.size(); ++r) {
        const RebarSpring2D& rb = iface.rebars[r];
        if (rb.state.cut && rb.state.soften_rem <= 1.0e-9) continue;
        const double vol = rb.area * rb.L;
        const double invEs = (rb.mat.Es > 0.0) ? (1.0 / rb.mat.Es) : 0.0;
        const double invGs = (rb.mat.Gs > 0.0) ? (1.0 / rb.mat.Gs) : 0.0;
        U += 0.5 * vol * (rb.state.sig_c * rb.state.sig_c * invEs
                        + rb.state.tau_c * rb.state.tau_c * invGs);
    }
    return U;
}

}  // namespace LadrunoAEMKernel2D

#endif  // LadrunoAEMKernel2D_h
