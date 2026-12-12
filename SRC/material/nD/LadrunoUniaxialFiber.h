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

// Ladruno WP-245 (program #1131, rcbf-3): a UniaxialMaterial as an NDFiber
// beam fibre.
//
//   nDMaterial LadrunoUniaxialFiber $tag $uniTag [-rho $rho]
//
// NDFiber sections take only nD materials, so a reinforcing bar (Steel02,
// ReinforcingSteel, LadrunoRebarBuckling, ...) cannot sit in the same section
// as the concrete. This adapter is the bar: the axial strain drives the
// uniaxial law, and the bar carries NO shear (no dowel action, as Model C,
// 06 §1.4):
//
//   BeamFiber   (order 3): strain (eps, gxy, gxz) -> stress (sig(eps), 0, 0),
//                          tangent diag(E_t, 0, 0)
//   BeamFiber2d (order 2): strain (eps, gxy)      -> stress (sig(eps), 0)
//
// WP-257, opt-in: -dowel $fc $fy $db $ls [-dowelK $kd] [-dowelSlip $su] gives the bar a
// dowel shear stress per shear component from the crack slip s = |gamma| ls, capped by
// kd (4/pi) sqrt(fc fy) sqrt(1 - (sigma/fy)^2) (Dulacska; Vintzeleou & Tassios), with an
// origin-oriented secant unloading and an optional cyclic decay -dowelDecay $Cd
// (LadrunoDowelKernel.h). Off (the default) = no shear.
//
// Any other view (ThreeDimensional, PlaneStress, PlateFiber, ...) is refused:
// a bar has no meaning there. The fibre's area should be the bar area; the
// concrete fibre it sits in should be net of it (Model C subtracts each bar's
// area from the nearest strip).

#ifndef LadrunoUniaxialFiber_h
#define LadrunoUniaxialFiber_h

#include <NDMaterial.h>
#include <Vector.h>
#include <Matrix.h>
#include "LadrunoDowelKernel.h"

class UniaxialMaterial;

class LadrunoUniaxialFiber : public NDMaterial
{
  public:
    LadrunoUniaxialFiber(int tag, UniaxialMaterial& theUni, int order = 3, double rho = -1.0);
    // WP-257: switch the dowel term on (before use); the parameters must be valid()
    void setDowel(const ladruno_dowel::Params& P);
    LadrunoUniaxialFiber();
    ~LadrunoUniaxialFiber();

    const char *getClassType(void) const {return "LadrunoUniaxialFiber";};

    int setTrialStrain(const Vector& strain);
    int setTrialStrain(const Vector& strain, const Vector& rate);
    int setTrialStrainIncr(const Vector& strain);
    int setTrialStrainIncr(const Vector& strain, const Vector& rate);
    const Matrix& getTangent(void);
    const Matrix& getInitialTangent(void);
    const Vector& getStress(void);
    const Vector& getStrain(void);
    double getRho(void);

    int commitState(void);

    // Ladruno WP-260f (260f_ladruno_element_threading.md section 5): the wrapper's own state
    // is per instance (eps, sig, D, the WP-257 dowel memory; LadrunoDowelKernel.h is pure),
    // setTrialStrainIncr's scratch is thread_local and its print is guarded, so the answer
    // is the held uniaxial material's.
    bool ladrunoThreadSafeUpdate(void) const;
    bool ladrunoThreadSafeForm(void) const;
    int revertToLastCommit(void);
    int revertToStart(void);

    NDMaterial* getCopy(void);
    NDMaterial* getCopy(const char* type);
    const char* getType(void) const;
    int getOrder(void) const;

    Response* setResponse(const char** argv, int argc, OPS_Stream& s);
    int getResponse(int responseID, Information& matInfo);

    int sendSelf(int commitTag, Channel& theChannel);
    int recvSelf(int commitTag, Channel& theChannel, FEM_ObjectBroker& theBroker);
    void Print(OPS_Stream& s, int flag = 0);

  private:
    UniaxialMaterial* theUni;
    int order;          // 3 = BeamFiber, 2 = BeamFiber2d
    double rho;         // < 0: use the uniaxial material's own getRho()
    Vector eps3, sig3, eps2, sig2;
    Matrix D3, D2;
    // WP-257 dowel action (off unless -dowel)
    bool dowel;
    ladruno_dowel::Params dp;
    double smaxC[2];    // committed maximum slip, gxy and gxz
    double scC[2];      // committed slip (decay)
    double DC[2];       // committed cumulative re-slip / su (decay)
    ladruno_dowel::Out dowelOut(int k);   // component k of the trial strain
};

#endif
