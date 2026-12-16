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

// Ladruno: LadrunoHS -- Hardening Soil (Schanz, Vermeer & Bonnier 1999) and
// Hardening Soil with Small-Strain Stiffness (HSsmall, Benz 2007) nDMaterial
// with selectable Lode-angle cross-section (-lodeShape mc vs -lodeShape mn,
// Panteghini & Lagioia 2014).
//
// See LadrunoHS.h, LadrunoHSKernel.h, and Ladruno_implementation/210_ladruno_hs_plan.md.
// Written: N. Mora-Bowen (Ladruno), 2026.

#include <LadrunoHS.h>
#include <LadrunoMaterialStatus.h>
#include <Channel.h>
#include <FEM_ObjectBroker.h>
#include <Information.h>
#include <Parameter.h>
#include <MaterialResponse.h>
#include <OPS_Globals.h>
#include <elementAPI.h>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <mutex>
#include <atomic>   // Ladruno WP-258
#include <unordered_map>

using namespace LadrunoHSKernel;

namespace {

// Ladruno ADR-92 P2-7c pattern: upstream MaterialStageParameter::setDomain()
// exits its element loop after the FIRST matching element, so only eid=1
// receives updateParameter(1, info). Storing the stage keyed by material tag
// (with reference-counted cleanup in ~LadrunoHS() when ops.wipe() destroys all
// instances of a tag, guarded by an immortal mutex) allows every other element's
// Gauss point to lazily run applyStageTransition() via syncStageFromRegistry().
std::mutex& ladrunoHSTagMutex() {
  // ladruno-lint: thread-ok immortal registry object, written only on the main thread under ladrunoHSTagMutex; worker threads read it through the WP-258 generation fast path
  static auto* s_mutex = new std::mutex();
  return *s_mutex;
}

std::unordered_map<int, int>& ladrunoHSTagStageMap() {
  // ladruno-lint: thread-ok immortal registry object, written only on the main thread under ladrunoHSTagMutex; worker threads read it through the WP-258 generation fast path
  static auto* s_map = new std::unordered_map<int, int>();
  return *s_map;
}

std::unordered_map<int, int>& ladrunoHSTagRefCountMap() {
  // ladruno-lint: thread-ok immortal registry object, written only on the main thread under ladrunoHSTagMutex; worker threads read it through the WP-258 generation fast path
  static auto* s_refs = new std::unordered_map<int, int>();
  return *s_refs;
}

// Ladruno WP-258: generation of the tag registry. Every writer of the two maps
// (and of the WP-282 guard map below, whose writes change no stage, so a bump
// from it only costs each instance one locked no-op sync)
// bumps it while holding ladrunoHSTagMutex(); syncStageFromRegistry() skips the
// lock when nothing was written since this instance's last sync. Invariant: if
// the generation is unchanged since an instance synced, its stage_ already
// equals the registry's entry (every other writer of stage_ -- the constructor,
// recvSelf, updateParameter -- also writes the map and bumps). So the lazy
// transition runs at exactly the same calls as before (serial bit-identity),
// and a threaded loop -- where no writer runs -- reads one shared atomic instead
// of taking a process-wide mutex 3-25 times per Gauss point (WP-192 trap 4).
std::atomic<unsigned long long>& ladrunoHSTagGen() {
  static std::atomic<unsigned long long> s_gen(1);
  return s_gen;
}

// Ladruno WP-282 (G22): the parameter-guard verdict (paramGuardVerdict) last reported per
// material tag. Diagnostic, not material state (never serialized): it only stops a runtime
// update from printing the same warning at every Gauss point of the tag. Written only on the
// main thread (parser, updateParameter, destructor, recvSelf) under ladrunoHSTagMutex with a
// generation bump (WP-258 rule), erased with the stage map when the tag's last instance goes,
// and never read on a worker thread (syncStageFromRegistry reads only the stage map).
std::unordered_map<int, int>& ladrunoHSTagGuardMap() {
  // ladruno-lint: thread-ok immortal registry object, written only on the main thread under ladrunoHSTagMutex; never read on a worker thread
  static auto* s_guard = new std::unordered_map<int, int>();
  return *s_guard;
}

// Ladruno WP-282 (G22): verdict bit for an inert HSsmall overlay. The CALIB bits of
// HSParams::CalibFlag are 1/2/4/8, so 16 is free.
constexpr int kGuardInertSmallStrain = 16;

int inertSmallStrainBit(const HSParams& p) {
  // The kernel's own gate (LadrunoHSKernel.h hssmall_predictor; applyStageTransition and
  // evalSmallStrainModuli here): with G0ref <= Gurref the overlay is skipped and the material
  // runs as plain HS. Warned, not refused: refusing it would change implexTangentIsSymmetric.
  return (p.use_small_strain && p.G0_ref <= p.Gur_ref) ? kGuardInertSmallStrain : 0;
}

// The guards a runtime update reports. The calib bits count only when the closed-form cap
// calibration ran: finalize sets CALIB_K0_AT_LIMIT before the user-cap branch, so a material
// with -alphaCap/-betaCap can carry that bit although nothing was calibrated.
int paramGuardVerdict(const HSParams& p) {
  const bool autoCap = (p.user_alpha_cap <= 0.0 || p.user_beta_cap <= 0.0);
  return (autoCap ? p.calib_flags : 0) | inertSmallStrainBit(p);
}

// Prints the guards named in `flags` (calib bits and/or kGuardInertSmallStrain). The calib
// text is the parser's, verbatim; `when` goes after "(tag N)" and is "" from the parser, so
// the parser's calib line is byte-identical to before.
void reportParamGuards(int tag, const HSParams& p, int flags, const char* when) {
  const int calib = flags & (HSParams::CALIB_ALPHA_CLAMPED | HSParams::CALIB_AV_FLOORED |
                             HSParams::CALIB_AQ_FLOORED | HSParams::CALIB_K0_AT_LIMIT);
  if (calib != 0) {
    opserr << "WARNING LadrunoHS (tag " << tag << ")" << when << ": cap auto-calibration hit a guard"
           << " (alpha = " << p.alpha_cap << ", beta = " << p.beta_cap << "):";
    if (calib & HSParams::CALIB_ALPHA_CLAMPED) opserr << " alpha clipped to [0.2, 5];";
    if (calib & HSParams::CALIB_AV_FLOORED)    opserr << " volumetric cap rate floored;";
    if (calib & HSParams::CALIB_AQ_FLOORED)    opserr << " deviatoric cap rate floored;";
    if (calib & HSParams::CALIB_K0_AT_LIMIT)   opserr << " K0nc at the shear limit;";
    opserr << " the oedometer will NOT reproduce Eoedref / K0nc exactly."
           << " Check Eoedref against E50ref/Eurref, or give -alphaCap/-betaCap.\n";
  }
  if (flags & kGuardInertSmallStrain) {
    opserr << "WARNING LadrunoHS (tag " << tag << ")" << when << ": G0ref = " << p.G0_ref
           << " <= Gurref = Eurref / (2 (1 + nu_ur)) = " << p.Gur_ref
           << ": the small-strain overlay is inert and the material runs as plain HS (WP-282)\n";
  }
}

// The hint the parser prints after a finalize failure caused by the K0nc shear limit; a
// runtime update refused for the same reason prints it too (WP-282, G22).
void reportK0ncAtLimit(const HSParams& p) {
  opserr << "         K0nc = " << p.K0nc << " puts the K0nc path at the hyperbolic shear limit "
         << "(Rf (1-K0nc) / (K0nc kf) >= 0.99): raise K0nc or give -alphaCap/-betaCap\n";
}

// Ladruno WP-282 (G04): the runtime initial-stress tokens and their setParameter ids (15-22),
// one table for setParameter and LadrunoHS::isInitialStressToken, so the MPM refusal (WP-232k
// D6) cannot drift from the names the material answers. Namespace-scope const (no static).
struct InitialStressToken {
  const char* name;
  int id;
};
constexpr InitialStressToken kInitialStressTokens[] = {
    {"K0y", 15},          {"K0z", 16},          {"initStress11", 17},
    {"initStress22", 18}, {"initStress33", 19}, {"initStress12", 20},
    {"initStress23", 21}, {"initStress13", 22}, {"initStress31", 22}};

int initialStressTokenId(const char* s) {
  if (s == nullptr) return -1;
  for (const InitialStressToken& t : kInitialStressTokens)
    if (std::strcmp(s, t.name) == 0) return t.id;
  return -1;
}

const char* initialStressTokenName(int id) {
  for (const InitialStressToken& t : kInitialStressTokens)
    if (t.id == id) return t.name;
  return "initStress";
}

// Ladruno WP-282 (G19): runtime material-property ids, after G04's 15-22 (G06's Msf takes 30;
// append after PID_RESET_SS). Names must not contain "material" or "damp": vanilla quad and
// stdBrick route any name holding those substrings (strstr) to the Gauss-point selector or the
// damping, so such a name aimed at the element would reach no material.
enum RuntimeParamId : int {
  PID_M         = 23,
  PID_NU        = 24,
  PID_RF        = 25,
  PID_K0NC      = 26,
  PID_SIGMAT    = 27,
  PID_PMINRATIO = 28,
  PID_RESET_SS  = 29,
  PID_MSF       = 30,   // Ladruno WP-282 G06: strength reduction (strengthReductionUpdate)
  PID_LAST      = PID_MSF
};

struct RuntimeParamToken {
  const char* name;
  int id;
};
constexpr RuntimeParamToken kRuntimeParamTokens[] = {
    {"m", PID_M},           {"nu", PID_NU},         {"nu_ur", PID_NU},
    {"nuur", PID_NU},       {"Rf", PID_RF},         {"rf", PID_RF},
    {"K0nc", PID_K0NC},     {"k0nc", PID_K0NC},     {"sigmat", PID_SIGMAT},
    {"sigma_t", PID_SIGMAT}, {"pMinRatio", PID_PMINRATIO}, {"resetSmallStrain", PID_RESET_SS},
    // Ladruno WP-282 G06: PLAXIS SumMsf (strengthReductionUpdate).
    {"Msf", PID_MSF},       {"SRF", PID_MSF},       {"strengthReductionFactor", PID_MSF}};

int runtimeParamTokenId(const char* s) {
  if (s == nullptr) return -1;
  for (const RuntimeParamToken& t : kRuntimeParamTokens)
    if (std::strcmp(s, t.name) == 0) return t.id;
  return -1;
}

// The name a warning shows for a setParameter id (the first alias).
const char* runtimeParamName(int id) {
  switch (id) {
    case 2:  return "E50";
    case 3:  return "Eoed";
    case 4:  return "Eur";
    case 5:  return "c";
    case 6:  return "phi";
    case 7:  return "psi";
    case 8:  return "G0";
    case 9:  return "gamma07";
    case 10: return "OCR";
    case 11: return "pop";
    case 12: return "rho";
    case 13: return "stage";
    case 14: return "cornerSens";
    default: break;
  }
  for (const RuntimeParamToken& t : kRuntimeParamTokens)
    if (t.id == id) return t.name;
  return initialStressTokenName(id);
}

// Ladruno WP-282 G06: what a runtime update may do while a strength reduction is on (Msf; the
// srf state is not 0). Default-deny: an id of this material not listed here is refused, so an id
// added later cannot bypass the freeze until it is placed.
//   allowed, stiffness: E50 2, Eur 4, G0 8, gamma07 9, m, nu_ur, Rf, pMinRatio; re-finalized
//     WITHOUT resetting the frozen cap and K0nc;
//   allowed, state and switches: the stage 1 / 13, OCR 10, pop 11, rho 12, cornerSens 14, the
//     initial-stress writes 15-22 (stage 0 only anyway), resetSmallStrain, Msf itself;
//   refused, strengths (reduced through Msf only): c 5, phi 6, psi 7, sigma_t;
//   refused, frozen (they only calibrate the cap): Eoed 3, K0nc.
enum SrfRule : int { SRF_ALLOW = 0, SRF_REFUSE_STRENGTH = 1, SRF_REFUSE_FROZEN = 2 };

SrfRule srfRule(int id) {
  switch (id) {
    case 1: case 13: case 2: case 4: case 8: case 9: case 10: case 11: case 12: case 14:
    case 15: case 16: case 17: case 18: case 19: case 20: case 21: case 22:
    case PID_M: case PID_NU: case PID_RF: case PID_PMINRATIO: case PID_RESET_SS: case PID_MSF:
      return SRF_ALLOW;
    case 5: case 6: case 7: case PID_SIGMAT:
      return SRF_REFUSE_STRENGTH;
    default:
      return SRF_REFUSE_FROZEN;
  }
}

// Ladruno WP-282 (G04): project an initial stress (kernel sign, compression positive) onto the
// admissible set of return_map_3d_comp: the tension cutoff p >= p_cut = max(p_min - a, -sigma_t)
// ("Tension cutoff on the MEAN stress" there) and the failure surface f_fail = Theta q -
// M_c (p + a) <= 0 (the same 1e-12 bar). Radial in the deviatoric plane, so the Lode angle and
// Theta are kept, and at constant p unless p < p_cut. Returns 0 and leaves sig untouched when it
// is admissible, else REGIME_TENSION (p raised to p_cut) or REGIME_FAILURE. Pure: no statics, no
// output, deterministic -- it runs inside the lazy stage flip, i.e. on worker threads (WP-258).
int projectInitialStress(const HSParams& p, double sig[6]) {
  double pm = 0.0, q = 0.0, x = 1.0, Th = 1.0, dq[6], dTh[6];
  invariants_and_lode_grad(p, sig, pm, q, x, Th, dq, dTh);
  const double p_cut = std::max(p.p_min - p.a_apex, -p.sigma_t);
  double p_new = pm;
  int code = 0;
  if (pm < p_cut) {
    p_new = p_cut;
    code  = REGIME_TENSION;
  }
  double scale = 1.0;
  if (Th * q - p.M_c * (p_new + p.a_apex) > 1.0e-12) {
    const double q_max = std::max(0.0, p.M_c * (p_new + p.a_apex) / Th);
    scale = (q > 1.0e-12) ? q_max / q : 0.0;
    if (code == 0) code = REGIME_FAILURE;
  }
  if (code == 0) return 0;
  for (int i = 0; i < 3; ++i) sig[i] = p_new + scale * (sig[i] - pm);
  for (int i = 3; i < 6; ++i) sig[i] = scale * sig[i];
  return code;
}

static void* parseLadrunoHSCommon(bool presetSmallStrain) {
  const int minArgs = presetSmallStrain ? 10 : 8;
  if (OPS_GetNumRemainingInputArgs() < minArgs) {
    opserr << "WARNING LadrunoHS: insufficient arguments. Want: "
           << (presetSmallStrain
                   ? "nDMaterial LadrunoHSSmall tag E50ref Eoedref Eurref m c phi psi G0ref gamma07 <options...>\n"
                   : "nDMaterial LadrunoHS tag E50ref Eoedref Eurref m c phi psi <options...>\n");
    return nullptr;
  }

  int tag = 0;
  int numData = 1;
  if (OPS_GetIntInput(&numData, &tag) < 0) {
    opserr << "WARNING LadrunoHS: invalid material tag\n";
    return nullptr;
  }

  double core[7];
  numData = 7;
  if (OPS_GetDoubleInput(&numData, core) < 0) {
    opserr << "WARNING LadrunoHS (tag " << tag
           << "): expected 7 core parameters: E50ref Eoedref Eurref m c phi psi\n";
    return nullptr;
  }

  HSParams p;
  p.E50_ref  = core[0];
  p.Eoed_ref = core[1];
  p.Eur_ref  = core[2];
  p.m        = core[3];
  p.c        = core[4];
  p.phi_deg  = core[5];
  p.psi_deg  = core[6];
  // Ladruno WP-282 (G22): finalize refuses c < 0 too; this names the parameter.
  if (!(p.c >= 0.0)) {
    opserr << "WARNING LadrunoHS (tag " << tag << "): c = " << p.c
           << "; cohesion wants c >= 0 (WP-282)\n";
    return nullptr;
  }

  if (presetSmallStrain) {
    double ss[2];
    numData = 2;
    if (OPS_GetDoubleInput(&numData, ss) < 0) {
      opserr << "WARNING LadrunoHSSmall (tag " << tag
             << "): expected G0ref gamma07 after psi\n";
      return nullptr;
    }
    p.use_small_strain = true;
    p.G0_ref           = ss[0];
    p.gamma_07         = ss[1];
  }

  double rho = 0.0;
  int stage = 1;
  bool implex = false;
  int implexOpts = 0;          // Ladruno WP-260c2 / WP-291: LadrunoHS::IMPLEX_FREEZE_GE | IMPLEX_CLOCK_PSEUDO
  bool hasSig0 = false;
  double sig0Comp[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  bool ocrPathAuto = true;   // Ladruno WP-282 (G03): -ocrPath absent or `auto`

  while (OPS_GetNumRemainingInputArgs() > 0) {
    const char* flag = OPS_GetString();
    if (flag == nullptr) {
      opserr << "WARNING LadrunoHS (tag " << tag << "): null option flag\n";
      return nullptr;
    }

    if (std::strcmp(flag, "-nu") == 0 || std::strcmp(flag, "-nu_ur") == 0) {
      numData = 1;
      if (OPS_GetDoubleInput(&numData, &p.nu_ur) < 0) {
        opserr << "WARNING LadrunoHS (tag " << tag << "): -nu wants nu_ur\n";
        return nullptr;
      }
    } else if (std::strcmp(flag, "-pref") == 0 || std::strcmp(flag, "-p_ref") == 0) {
      numData = 1;
      if (OPS_GetDoubleInput(&numData, &p.p_ref) < 0) {
        opserr << "WARNING LadrunoHS (tag " << tag << "): -pref wants p_ref\n";
        return nullptr;
      }
    } else if (std::strcmp(flag, "-Rf") == 0 || std::strcmp(flag, "-rf") == 0) {
      numData = 1;
      if (OPS_GetDoubleInput(&numData, &p.Rf) < 0) {
        opserr << "WARNING LadrunoHS (tag " << tag << "): -Rf wants Rf\n";
        return nullptr;
      }
    } else if (std::strcmp(flag, "-K0nc") == 0 || std::strcmp(flag, "-k0nc") == 0) {
      numData = 1;
      if (OPS_GetDoubleInput(&numData, &p.K0nc) < 0 || p.K0nc <= 0.0) {
        opserr << "WARNING LadrunoHS (tag " << tag << "): -K0nc wants K0nc > 0\n";
        return nullptr;
      }
      p.user_K0nc = p.K0nc;   // Ladruno WP-282 G06: user-set, does not follow a phi update
    } else if (std::strcmp(flag, "-sigmat") == 0 || std::strcmp(flag, "-sigma_t") == 0) {
      numData = 1;
      if (OPS_GetDoubleInput(&numData, &p.sigma_t) < 0 || p.sigma_t < 0.0) {
        opserr << "WARNING LadrunoHS (tag " << tag << "): -sigmat wants sigma_t >= 0\n";
        return nullptr;
      }
    } else if (std::strcmp(flag, "-OCR") == 0 || std::strcmp(flag, "-ocr") == 0) {
      numData = 1;
      if (OPS_GetDoubleInput(&numData, &p.OCR) < 0 || p.OCR < 1.0) {
        opserr << "WARNING LadrunoHS (tag " << tag << "): -OCR wants OCR >= 1.0\n";
        return nullptr;
      }
    } else if (std::strcmp(flag, "-pop") == 0 || std::strcmp(flag, "-POP") == 0) {
      numData = 1;
      if (OPS_GetDoubleInput(&numData, &p.pop) < 0 || p.pop < 0.0) {
        opserr << "WARNING LadrunoHS (tag " << tag << "): -pop wants pop >= 0.0\n";
        return nullptr;
      }
    } else if (std::strcmp(flag, "-ocrPath") == 0) {
      // Ladruno WP-282 (G03): how OCR / POP build the initial p_p and gamma_p.
      //   k0nc   PLAXIS: sigma_p = max(OCR sigma_v, sigma_v + POP) on the K0nc line, with the
      //          shear memory of that pre-state (every route); sigma_v = sigma_1 unless the
      //          vertical axis is named (-vertical, or a K0y / K0z write): wrong when K0 > 1;
      //   radial FLAC3D-like: p_p = max(OCR, 1 + POP / sigma_1) p_eq(current), no shear memory;
      //   auto   (default) at an isotropic -sig0/-sig03 start (-sig03 100 100 100 is isotropic,
      //          100 100 99.9 is not) the pre-WP-282 arithmetic p_p = max(OCR p_eq, p_eq + POP)
      //          (review finding 3), k0nc at the stage 0 -> 1 flip and everywhere else.
      if (OPS_GetNumRemainingInputArgs() < 1) {
        opserr << "WARNING LadrunoHS (tag " << tag << "): -ocrPath wants k0nc, radial or auto\n";
        return nullptr;
      }
      const char* s = OPS_GetString();
      if (s != nullptr && std::strcmp(s, "k0nc") == 0) {
        p.ocr_path  = OCR_PATH_K0NC;
        ocrPathAuto = false;
      } else if (s != nullptr && std::strcmp(s, "radial") == 0) {
        p.ocr_path  = OCR_PATH_RADIAL;
        ocrPathAuto = false;
      } else if (s != nullptr && std::strcmp(s, "auto") == 0) {
        ocrPathAuto = true;
      } else {
        opserr << "WARNING LadrunoHS (tag " << tag << "): -ocrPath '" << (s ? s : "")
               << "' (want k0nc, radial or auto)\n";
        return nullptr;
      }
    } else if (std::strcmp(flag, "-vertical") == 0) {
      // Ladruno WP-282 review (finding 1): the vertical axis, named as -sig03's s22 / s33 (the axes
      // of K0y / K0z). The K0nc-line construction then takes sigma_v = that normal stress (PLAXIS
      // sigma'_yy0) on every route instead of sigma_1, which is horizontal when K0 > 1.
      int ax = 0;
      numData = 1;
      if (OPS_GetNumRemainingInputArgs() < 1 || OPS_GetIntInput(&numData, &ax) < 0 ||
          (ax != 2 && ax != 3)) {
        opserr << "WARNING LadrunoHS (tag " << tag << "): -vertical wants 2 (y) or 3 (z), the "
               << "vertical axis as -sig03's s22 / s33 and K0y / K0z name it (WP-282)\n";
        return nullptr;
      }
      p.vertical_axis = ax - 1;   // kernel stress index: 1 y, 2 z
    } else if (std::strcmp(flag, "-e0") == 0) {
      numData = 1;
      if (OPS_GetDoubleInput(&numData, &p.e0) < 0 || p.e0 <= 0.0) {
        opserr << "WARNING LadrunoHS (tag " << tag << "): -e0 wants e0 > 0\n";
        return nullptr;
      }
    } else if (std::strcmp(flag, "-emax") == 0) {
      numData = 1;
      if (OPS_GetDoubleInput(&numData, &p.emax) < 0 || p.emax <= 0.0) {
        opserr << "WARNING LadrunoHS (tag " << tag << "): -emax wants emax > 0\n";
        return nullptr;
      }
    } else if (std::strcmp(flag, "-smallStrain") == 0 || std::strcmp(flag, "-hssmall") == 0) {
      double ss[2];
      numData = 2;
      if (OPS_GetDoubleInput(&numData, ss) < 0) {
        opserr << "WARNING LadrunoHS (tag " << tag << "): -smallStrain wants G0ref gamma07\n";
        return nullptr;
      }
      p.use_small_strain = true;
      p.G0_ref           = ss[0];
      p.gamma_07         = ss[1];
    } else if (std::strcmp(flag, "-lodeShape") == 0 || std::strcmp(flag, "-lode") == 0) {
      if (OPS_GetNumRemainingInputArgs() < 1) {
        opserr << "WARNING LadrunoHS (tag " << tag << "): -lodeShape wants mc or mn\n";
        return nullptr;
      }
      const char* s = OPS_GetString();
      if (std::strcmp(s, "mc") == 0 || std::strcmp(s, "MC") == 0 ||
          std::strcmp(s, "mohr-coulomb") == 0) {
        p.lode_shape = LODE_MC;
      } else if (std::strcmp(s, "mn") == 0 || std::strcmp(s, "MN") == 0 ||
                 std::strcmp(s, "matsuoka-nakai") == 0) {
        p.lode_shape = LODE_MN;
      } else {
        opserr << "WARNING LadrunoHS (tag " << tag << "): unknown -lodeShape '" << s
               << "' (expected 'mc' or 'mn')\n";
        return nullptr;
      }
    } else if (std::strcmp(flag, "-stiffStress") == 0) {
      if (OPS_GetNumRemainingInputArgs() < 1) {
        opserr << "WARNING LadrunoHS (tag " << tag << "): -stiffStress wants sigma3 or p\n";
        return nullptr;
      }
      const char* s = OPS_GetString();
      if (std::strcmp(s, "sigma3") == 0 || std::strcmp(s, "sig3") == 0) {
        p.stiff_stress = STIFF_SIGMA3;
      } else if (std::strcmp(s, "p") == 0 || std::strcmp(s, "mean") == 0) {
        p.stiff_stress = STIFF_MEAN_P;
      } else {
        opserr << "WARNING LadrunoHS (tag " << tag << "): unknown -stiffStress '" << s
               << "' (expected 'sigma3' or 'p')\n";
        return nullptr;
      }
    } else if (std::strcmp(flag, "-alphaCap") == 0) {
      numData = 1;
      if (OPS_GetDoubleInput(&numData, &p.alpha_cap) < 0 || p.alpha_cap <= 0.0) {
        opserr << "WARNING LadrunoHS (tag " << tag << "): -alphaCap wants alpha > 0\n";
        return nullptr;
      }
      p.user_alpha_cap = p.alpha_cap;
    } else if (std::strcmp(flag, "-betaCap") == 0) {
      numData = 1;
      if (OPS_GetDoubleInput(&numData, &p.beta_cap) < 0 || p.beta_cap <= 0.0) {
        opserr << "WARNING LadrunoHS (tag " << tag << "): -betaCap wants beta > 0\n";
        return nullptr;
      }
      p.user_beta_cap = p.beta_cap;
    } else if (std::strcmp(flag, "-pMinRatio") == 0) {
      numData = 1;
      if (OPS_GetDoubleInput(&numData, &p.p_min_ratio) < 0 || p.p_min_ratio <= 0.0) {
        opserr << "WARNING LadrunoHS (tag " << tag << "): -pMinRatio wants ratio > 0\n";
        return nullptr;
      }
    } else if (std::strcmp(flag, "-sig0") == 0) {
      double p0 = 0.0;
      numData = 1;
      if (OPS_GetDoubleInput(&numData, &p0) < 0 || p0 < 0.0) {
        opserr << "WARNING LadrunoHS (tag " << tag << "): -sig0 wants compressive pressure p0 >= 0\n";
        return nullptr;
      }
      hasSig0 = true;
      sig0Comp[0] = sig0Comp[1] = sig0Comp[2] = p0;
      sig0Comp[3] = sig0Comp[4] = sig0Comp[5] = 0.0;
    } else if (std::strcmp(flag, "-sig03") == 0) {
      double s3[3];
      numData = 3;
      if (OPS_GetDoubleInput(&numData, s3) < 0) {
        opserr << "WARNING LadrunoHS (tag " << tag << "): -sig03 wants s11 s22 s33 (compressive > 0)\n";
        return nullptr;
      }
      // Ladruno WP-282 (G22): the same sign rule as -sig0 (a tensile component was taken as
      // given: -sig03 -50 100 100 started at sigma11 = +50).
      if (!(s3[0] >= 0.0) || !(s3[1] >= 0.0) || !(s3[2] >= 0.0)) {
        opserr << "WARNING LadrunoHS (tag " << tag << "): -sig03 " << s3[0] << " " << s3[1] << " "
               << s3[2] << ": -sig03 wants compressive s11 s22 s33 >= 0 (WP-282)\n";
        return nullptr;
      }
      hasSig0 = true;
      sig0Comp[0] = s3[0];
      sig0Comp[1] = s3[1];
      sig0Comp[2] = s3[2];
      sig0Comp[3] = sig0Comp[4] = sig0Comp[5] = 0.0;
    } else if (std::strcmp(flag, "-stage") == 0) {
      numData = 1;
      if (OPS_GetIntInput(&numData, &stage) < 0 || (stage != 0 && stage != 1)) {
        opserr << "WARNING LadrunoHS (tag " << tag << "): -stage wants 0 (elastic) or 1 (plastic)\n";
        return nullptr;
      }
    } else if (std::strcmp(flag, "-implex") == 0) {
      implex = true;
    } else if (std::strcmp(flag, "-implexGe") == 0) {       // Ladruno WP-260c2 (G-OPT): secant (default) | frozen
      if (OPS_GetNumRemainingInputArgs() < 1) {
        opserr << "WARNING LadrunoHS (tag " << tag << "): -implexGe wants secant or frozen\n";
        return nullptr;
      }
      const char* s = OPS_GetString();
      if (std::strcmp(s, "frozen") == 0) {
        implexOpts |= LadrunoHS::IMPLEX_FREEZE_GE;
      } else if (std::strcmp(s, "secant") == 0) {
        implexOpts &= ~LadrunoHS::IMPLEX_FREEZE_GE;
      } else {
        opserr << "WARNING LadrunoHS (tag " << tag << "): -implexGe '" << s << "' (want secant or frozen)\n";
        return nullptr;
      }
    } else if (std::strcmp(flag, "-implexClock") == 0) {
      // Ladruno WP-291 (G16): the IMPL-EX step ratio, the shared WP-217 clock (LadrunoImplexClock.h). step
      // (default): the previous step's plastic correction as is, bit for bit as before. pseudo: scaled by
      // f = dt/dt_n (ops_Dt, latched per step, no cap: the clock is built with NO_CAP). Needs -implex, as -implexGe.
      int m = LadrunoImplexClock::STEP;
      const char* s = (OPS_GetNumRemainingInputArgs() > 0) ? OPS_GetString() : nullptr;
      if (!LadrunoImplexClock::parse(s, m)) {
        opserr << "WARNING LadrunoHS (tag " << tag << "): -implexClock '" << (s ? s : "")
               << "' (want step or pseudo)\n";
        return nullptr;
      }
      if (m == LadrunoImplexClock::PSEUDO) implexOpts |= LadrunoHS::IMPLEX_CLOCK_PSEUDO;
      else implexOpts &= ~LadrunoHS::IMPLEX_CLOCK_PSEUDO;
    } else if (std::strcmp(flag, "-cornerSens") == 0) {
      // WP-268: corner-regime (shear+cap, failure+cap) sensitivity: fd (default) | dual
      if (OPS_GetNumRemainingInputArgs() < 1) {
        opserr << "WARNING LadrunoHS (tag " << tag << "): -cornerSens wants fd or dual\n";
        return nullptr;
      }
      const char* s = OPS_GetString();
      if (std::strcmp(s, "fd") == 0) {
        p.corner_sens = CORNER_SENS_FD;
      } else if (std::strcmp(s, "dual") == 0) {
        p.corner_sens = CORNER_SENS_DUAL;
      } else {
        opserr << "WARNING LadrunoHS (tag " << tag << "): -cornerSens '" << s << "' (want fd or dual)\n";
        return nullptr;
      }
    } else if (std::strcmp(flag, "-substep") == 0) {
      // Ladruno WP-285 (G14): modified-Euler substepping of the stiffness scale with local error
      // control, tol = 10^-k for an integer k in 1..12 (the wire carries k in slot-30 bits 5-8).
      double tol = 0.0;
      numData = 1;
      int k = 0;
      bool ok = OPS_GetNumRemainingInputArgs() >= 1 && OPS_GetDoubleInput(&numData, &tol) >= 0 &&
                std::isfinite(tol) && tol > 0.0;
      if (ok) {
        const double lg = -std::log10(tol);
        k  = static_cast<int>(std::lround(lg));
        ok = k >= 1 && k <= 12 && std::fabs(lg - k) < 1.0e-9;
      }
      if (!ok) {
        opserr << "WARNING LadrunoHS (tag " << tag << "): -substep wants 1e-1 ... 1e-12 (a power of ten)\n";
        return nullptr;
      }
      p.substep_exp = k;
    } else if (std::strcmp(flag, "-rho") == 0) {
      numData = 1;
      if (OPS_GetDoubleInput(&numData, &rho) < 0 || rho < 0.0) {
        opserr << "WARNING LadrunoHS (tag " << tag << "): -rho wants rho >= 0\n";
        return nullptr;
      }
    } else {
      opserr << "WARNING LadrunoHS (tag " << tag << "): unknown option '" << flag << "'\n";
      return nullptr;
    }
  }

  // Ladruno WP-285 (G14): -substep integrates the implicit return map; IMPL-EX has no such map in
  // its predictor. Refused in either option order (recvSelf refuses the pair as well).
  if (implex && p.substep_exp > 0) {
    opserr << "WARNING LadrunoHS (tag " << tag << "): -substep and -implex are exclusive (WP-285)\n";
    return nullptr;
  }

  if (implexOpts != 0 && !implex) {
    // WP-291 review round 1: name both options when both are given.
    const bool ge = (implexOpts & LadrunoHS::IMPLEX_FREEZE_GE) != 0;
    const bool clk = (implexOpts & LadrunoHS::IMPLEX_CLOCK_PSEUDO) != 0;
    opserr << "WARNING LadrunoHS (tag " << tag << "): "
           << ((ge && clk) ? "-implexGe and -implexClock pseudo need"
                           : (ge ? "-implexGe needs" : "-implexClock pseudo needs"))
           << " -implex\n";
    return nullptr;
  }
  // Ladruno WP-282 (G03): `-ocrPath auto` is resolved here, once, on the stress as given (the
  // condensed copies inherit it; recvSelf of a pre-WP-282 database uses the same rule).
  if (ocrPathAuto) p.ocr_path = ocr_path_default(hasSig0, sig0Comp);

  // Ladruno WP-282 review (finding 1): a hint, results unchanged. An overconsolidated -sig03 on the
  // K0nc line without -vertical takes sigma_v = sigma_1. When the two largest components are equal
  // and the third is smaller, that is the K0 > 1 shape (sigma_h > sigma_v on both horizontal
  // axes), where sigma_1 is a horizontal stress and sigma_p comes out too high.
  if (hasSig0 && p.overconsolidated() && p.ocr_path == OCR_PATH_K0NC && p.vertical_axis == 0) {
    const double* s = sig0Comp;
    int lo = -1;
    if (s[0] == s[1] && s[2] < s[0]) lo = 2;
    else if (s[0] == s[2] && s[1] < s[0]) lo = 1;
    else if (s[1] == s[2] && s[0] < s[1]) lo = 0;
    if (lo >= 0) {
      opserr << "WARNING LadrunoHS (tag " << tag << "): -sig03 " << s[0] << " " << s[1] << " " << s[2]
             << " with -OCR/-pop: the K0nc-line construction takes sigma_v = sigma_1 = "
             << std::max(s[0], std::max(s[1], s[2])) << ", a horizontal stress if s" << (lo + 1)
             << (lo + 1) << " = " << s[lo] << " is the vertical one (K0 > 1); name the vertical axis"
             << (lo == 0 ? " (y or z) with -vertical 2|3, or" : (lo == 1 ? " with -vertical 2, or"
                                                                         : " with -vertical 3, or"))
             << " use -ocrPath radial (WP-282)\n";
    }
  }

  // Ladruno WP-282 (G22): the dilatancy cut-off (psi_m = 0 once e >= emax) must not act from
  // the first step. emax <= 0 (no -emax) keeps the cut-off disabled.
  if (p.emax > 0.0 && !(p.emax > p.e0)) {
    opserr << "WARNING LadrunoHS (tag " << tag << "): -emax " << p.emax << " <= e0 " << p.e0
           << " (e0 is 0.50 unless -e0 is given): the dilatancy cut-off would act from the first"
           << " step; want emax > e0 (WP-282)\n";
    return nullptr;
  }

  if (!p.finalize()) {
    opserr << "WARNING LadrunoHS (tag " << tag
           << "): invalid material parameter combination (check E50ref, Eoedref, Eurref, m, phi, nu, Rf, G0ref, gamma07)\n";
    if (p.calib_flags & HSParams::CALIB_K0_AT_LIMIT) reportK0ncAtLimit(p);
    return nullptr;
  }
  // Ladruno WP-282 (G22): the parser prints the calib guard on calib_flags != 0, as before
  // (byte-identical), plus the inert-overlay warning; the runtime path reports through the
  // same function, de-duplicated per tag (paramGuardVerdict, ladrunoHSTagGuardMap).
  reportParamGuards(tag, p, p.calib_flags | inertSmallStrainBit(p), "");
  // Ladruno WP-260c2 (with WP-282 G22's inert-overlay guard): -implexGe frozen freezes the HSsmall Ge; without an
  // active overlay (no -smallStrain, or G0ref <= Gurref) Ge is already constant and the option changes nothing.
  // Warned, not refused, like the inert overlay itself.
  if ((implexOpts & LadrunoHS::IMPLEX_FREEZE_GE) && !(p.use_small_strain && p.G0_ref > p.Gur_ref))
    opserr << "WARNING LadrunoHS (tag " << tag << "): -implexGe frozen has no effect without an active"
           << " small-strain overlay (-smallStrain with G0ref > Gurref); the material runs as -implex (WP-260c2)\n";

  {
    std::lock_guard<std::mutex> lock(ladrunoHSTagMutex());
    ladrunoHSTagGen().fetch_add(1, std::memory_order_release);   // Ladruno WP-258
    ladrunoHSTagStageMap()[tag] = stage;
    ladrunoHSTagGuardMap()[tag] = paramGuardVerdict(p);          // Ladruno WP-282 (G22)
  }
  return new LadrunoHS(tag, p, rho, LadrunoHS::DIM_3D, stage, implex, hasSig0, sig0Comp, implexOpts);
}

}  // namespace

void* OPS_LadrunoHS(void) {
  return parseLadrunoHSCommon(false);
}

void* OPS_LadrunoHSSmall(void) {
  return parseLadrunoHSCommon(true);
}

// ===========================================================================
//  Constructors & Destructor
// ===========================================================================
LadrunoHS::LadrunoHS()
  : NDMaterial(0, ND_TAG_LadrunoHS),
    params_(),
    rho_(0.0),
    dim_(DIM_3D),
    ncomp_(6),
    condense_(false),
    stage_(1),
    implex_(false),
    has_sig0_(false),
    sig0_written_(false),   // Ladruno WP-282 (G04): set before initStartState runs
    sig0_vaxis_(0),
    regime_n_(REGIME_ELASTIC),
    regime_trial_(REGIME_ELASTIC),
    cEps22_comp_(0.0),
    d22Slope_(0.0),
    refused_(false),
    implexFreezeGe_(false),
    implexError_(0.0),
    implexClock_(LadrunoImplexClock::NO_CAP),   // Ladruno WP-291 (G16): STEP; no cap (owner decision 2026-12-11)
    implexDtCommit_(0.0),
    implexFactor_(1.0),
    stage1Committed_(false),   // Ladruno WP-282 (G19)
    srf_state_(0),             // Ladruno WP-282 G06
    srf_factor_(1.0),
    srf_phi_ref_(0.0),
    srf_c_ref_(0.0),
    srf_psi_ref_(0.0),
    srf_sigt_ref_(0.0),
    nUpdateRefusals_(0),
    lastRefusedParam_(0),
    registered_in_tag_map_(false),
    stageGenSeen_(0) {   // Ladruno WP-258: 0 is never a generation -> first call syncs
  params_.finalize();
  for (int i = 0; i < 6; ++i) {
    sig0_comp_[i]      = 0.0;
    dsig_p_n_[i]       = 0.0;
    dsig_p_trial_[i]   = 0.0;
    sig_impl_trial_[i] = 0.0;
  }
  this->setupDim();
  this->initStartState();   // Ladruno WP-282 (G02): not revertToStart (a no-op while ISA is on)
}

LadrunoHS::LadrunoHS(int tag,
                     const HSParams& params,
                     double rho,
                     int dimMode,
                     int stage,
                     bool implex,
                     bool hasSig0,
                     const double sig0Comp[6],
                     int implexOpts)
  : NDMaterial(tag, ND_TAG_LadrunoHS),
    params_(params),
    rho_(rho),
    dim_(dimMode),
    ncomp_(6),
    condense_(false),
    stage_(stage),
    implex_(implex),
    has_sig0_(hasSig0),
    sig0_written_(false),   // Ladruno WP-282 (G04): set before initStartState runs
    sig0_vaxis_(0),
    regime_n_(REGIME_ELASTIC),
    regime_trial_(REGIME_ELASTIC),
    cEps22_comp_(0.0),
    d22Slope_(0.0),
    refused_(false),
    implexFreezeGe_(implex && (implexOpts & IMPLEX_FREEZE_GE) != 0),
    implexError_(0.0),
    implexClock_(LadrunoImplexClock::NO_CAP),   // Ladruno WP-291 (G16): no cap; the mode is set in the body
    implexDtCommit_(0.0),
    implexFactor_(1.0),
    stage1Committed_(false),   // Ladruno WP-282 (G19)
    srf_state_(0),             // Ladruno WP-282 G06
    srf_factor_(1.0),
    srf_phi_ref_(0.0),
    srf_c_ref_(0.0),
    srf_psi_ref_(0.0),
    srf_sigt_ref_(0.0),
    nUpdateRefusals_(0),
    lastRefusedParam_(0),
    registered_in_tag_map_(true),
    stageGenSeen_(0) {   // Ladruno WP-258: 0 is never a generation -> first call syncs
  params_.finalize();
  if (implex && (implexOpts & IMPLEX_CLOCK_PSEUDO) != 0)   // Ladruno WP-291 (G16)
    implexClock_.mode = LadrunoImplexClock::PSEUDO;
  for (int i = 0; i < 6; ++i) {
    sig0_comp_[i]      = (hasSig0 && sig0Comp != nullptr) ? sig0Comp[i] : 0.0;
    dsig_p_n_[i]       = 0.0;
    dsig_p_trial_[i]   = 0.0;
    sig_impl_trial_[i] = 0.0;
  }
  this->setupDim();
  if (condense_) {
    sig0_comp_[2] = 0.0;
  }
  {
    std::lock_guard<std::mutex> lock(ladrunoHSTagMutex());
    ladrunoHSTagGen().fetch_add(1, std::memory_order_release);   // Ladruno WP-258
    ladrunoHSTagStageMap()[this->getTag()] = stage_;
    ladrunoHSTagRefCountMap()[this->getTag()] += 1;
  }
  this->initStartState();   // Ladruno WP-282 (G02): not revertToStart (a no-op while ISA is on)
}

LadrunoHS::~LadrunoHS() {
  if (registered_in_tag_map_) {
    int t = this->getTag();
    std::lock_guard<std::mutex> lock(ladrunoHSTagMutex());
    ladrunoHSTagGen().fetch_add(1, std::memory_order_release);   // Ladruno WP-258
    auto& refs = ladrunoHSTagRefCountMap();
    auto it = refs.find(t);
    if (it != refs.end()) {
      it->second -= 1;
      if (it->second <= 0) {
        refs.erase(it);
        ladrunoHSTagStageMap().erase(t);
        ladrunoHSTagGuardMap().erase(t);   // Ladruno WP-282 (G22)
      }
    }
  }
}

void LadrunoHS::setupDim(void) {
  // Full 6-component ordering: 0:11, 1:22, 2:33, 3:12, 4:23, 5:31
  switch (dim_) {
    case DIM_PSTRAIN:
      ncomp_ = 3;
      vmap_[0] = 0; vmap_[1] = 1; vmap_[2] = 3;
      condense_ = false;
      break;
    case DIM_AXISYM:
      ncomp_ = 4;
      vmap_[0] = 0; vmap_[1] = 1; vmap_[2] = 2; vmap_[3] = 3;
      condense_ = false;
      break;
    case DIM_PLATEFIBER:
      ncomp_ = 5;
      vmap_[0] = 0; vmap_[1] = 1; vmap_[2] = 3; vmap_[3] = 4; vmap_[4] = 5;
      condense_ = true;
      break;
    case DIM_PSTRESS:
      ncomp_ = 3;
      vmap_[0] = 0; vmap_[1] = 1; vmap_[2] = 3;
      condense_ = true;
      break;
    case DIM_3D:
    default:
      ncomp_ = 6;
      for (int a = 0; a < 6; ++a) vmap_[a] = a;
      condense_ = false;
      break;
  }
  stressOut_.resize(ncomp_);
  strainOut_.resize(ncomp_);
  tangentOut_.resize(ncomp_, ncomp_);
  initTangentOut_.resize(ncomp_, ncomp_);
}

void LadrunoHS::condenseTangent(double D[6][6]) const {
  double d22 = D[2][2];
  if (std::abs(d22) < 1.0e-30) return;
  double col[6], row[6];
  for (int i = 0; i < 6; ++i) {
    col[i] = D[i][2];
    row[i] = D[2][i];
  }
  for (int i = 0; i < 6; ++i) {
    for (int j = 0; j < 6; ++j) {
      D[i][j] -= col[i] * row[j] / d22;
    }
  }
}

void LadrunoHS::buildInitialTangent6x6(double Kt[6][6]) const {
  double s0 = 1.0;
  if (has_sig0_) {
    double p_n = 0.0, q_n = 0.0, x_n = 1.0, Th_n = 1.0, dTh_dx_n = 0.0;
    double k3_n = 1.0 / 3.0, dk3_dx_n = 0.0, Th_sig_n = 1.0, dTh_sig_dx_n = 0.0;
    double dq[6], dTh[6];
    invariants_and_lode_grad(params_, sig0_comp_, p_n, q_n, x_n, Th_n, dq, dTh);
    lode_factors_and_derivs(params_, x_n, Th_n, dTh_dx_n, k3_n, dk3_dx_n, Th_sig_n, dTh_sig_dx_n);
    double ds_dp = 0.0, ds_dq = 0.0;
    stiffness_scale_and_derivs(params_, p_n, q_n, s0, ds_dp, ds_dq, k3_n);
  }
  double norm_sig_n = 0.0;
  for (int i = 0; i < 6; ++i) norm_sig_n += st_n_.sig[i] * st_n_.sig[i];
  if (norm_sig_n > 1.0e-24) {
    double p_n = 0.0, q_n = 0.0, x_n = 1.0, Th_n = 1.0, dTh_dx_n = 0.0;
    double k3_n = 1.0 / 3.0, dk3_dx_n = 0.0, Th_sig_n = 1.0, dTh_sig_dx_n = 0.0;
    double dq[6], dTh[6];
    invariants_and_lode_grad(params_, st_n_.sig, p_n, q_n, x_n, Th_n, dq, dTh);
    lode_factors_and_derivs(params_, x_n, Th_n, dTh_dx_n, k3_n, dk3_dx_n, Th_sig_n, dTh_sig_dx_n);
    double s_n = 1.0, ds_dp = 0.0, ds_dq = 0.0;
    stiffness_scale_and_derivs(params_, p_n, q_n, s_n, ds_dp, ds_dq, k3_n);
    s0 = std::max(s0, s_n);
  }
  double G0 = (params_.use_small_strain && params_.G0_ref > params_.Gur_ref)
                  ? (params_.G0_ref * s0)
                  : (params_.Gur_ref * s0);
  double K0 = (params_.Kur_ref / params_.Gur_ref) * G0;
  build_isotropic_elastic_tangent(K0, G0, Kt);
  if (condense_) {
    this->condenseTangent(Kt);
  }
}

// ===========================================================================
//  Constitutive Integration (Stage 0 Elastic / Stage 1 HS / IMPL-EX)
// ===========================================================================
void LadrunoHS::syncStageFromRegistry(void) {
  // Ladruno WP-258: nothing written since this instance last synced -> its
  // stage_ is current; skip the process-wide lock (see ladrunoHSTagGen()).
  if (ladrunoHSTagGen().load(std::memory_order_acquire) == stageGenSeen_)
    return;
  int regStage = stage_;
  {
    std::lock_guard<std::mutex> lock(ladrunoHSTagMutex());
    auto it = ladrunoHSTagStageMap().find(this->getTag());
    if (it != ladrunoHSTagStageMap().end()) {
      regStage = it->second;
    }
    stageGenSeen_ = ladrunoHSTagGen().load(std::memory_order_relaxed);   // Ladruno WP-258
  }
  if (regStage != stage_) {
    this->applyStageTransition(regStage);
  }
}

void LadrunoHS::applyStageTransition(int newStage) {
  if (stage_ == 0 && newStage == 1) {
    // Transition from elastic gravity stage (0) to elastoplastic HS (1):
    // Initialize p_p and gamma_p from the committed gravity stress st_n_.sig
    // while preserving the committed strain st_n_.eps, deviatoric strain e_dev, and void_ratio!
    // The HSsmall history (H, is_virgin, gamma_hist_max) restarts here, and so does its strain
    // origin: e_dev_ref = dev(eps) at the flip (WP-285 G08), so the Masing rejoin never loads
    // the stage-0 strain into H.
    double eps_saved[6];
    for (int i = 0; i < 6; ++i) eps_saved[i] = st_n_.eps[i];
    double e_saved = st_n_.void_ratio;
    // Ladruno WP-282 (G04): a point written at runtime (ids 15-22) is projected onto the
    // admissible set (failure surface, tension cutoff) BEFORE p_p and gamma_p are seeded, and a
    // K0y / K0z write hands its vertical axis to the OC construction (sigma_1 is horizontal when
    // K0 > 1), as does -vertical on every point (review finding 1). Unwritten points (-sig0/-sig03,
    // stage-0 gravity) without -vertical: proj = 0 and sig_v = -1, the G03 call exactly.
    const int proj = sig0_written_ ? projectInitialStress(params_, st_n_.sig) : 0;
    const double sig_v = this->verticalStressOf(st_n_.sig);
    // Ladruno WP-282 (G03): the start route's OCR/POP construction (PLAXIS K0nc line by default,
    // -ocrPath radial for the FLAC3D-like one); it replaces the flip-only p_pre / eta_k0nc seed.
    initialize_state_with_history(params_, st_n_.sig, st_n_, ocr_path_for_route(params_.ocr_path, true),
                                  sig_v);
    for (int i = 0; i < 6; ++i) {
      st_n_.eps[i]       = eps_saved[i];
      sig_impl_trial_[i] = st_n_.sig[i];
      dsig_p_n_[i]       = 0.0;
      dsig_p_trial_[i]   = 0.0;
    }
    double eps_v_mean = (eps_saved[0] + eps_saved[1] + eps_saved[2]) / 3.0;
    st_n_.e_dev[0][0] = eps_saved[0] - eps_v_mean;
    st_n_.e_dev[1][1] = eps_saved[1] - eps_v_mean;
    st_n_.e_dev[2][2] = eps_saved[2] - eps_v_mean;
    st_n_.e_dev[0][1] = st_n_.e_dev[1][0] = 0.5 * eps_saved[3];
    st_n_.e_dev[1][2] = st_n_.e_dev[2][1] = 0.5 * eps_saved[4];
    st_n_.e_dev[0][2] = st_n_.e_dev[2][0] = 0.5 * eps_saved[5];
    // Ladruno WP-285 (G08): the small-strain origin. initialize_state_with_history zeroed H,
    // is_virgin and gamma_hist_max; the Masing rejoin norm and its H re-seed start here too.
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j) st_n_.e_dev_ref[i][j] = st_n_.e_dev[i][j];
    st_n_.void_ratio = e_saved;
    st_trial_ = st_n_;
    if (proj != 0)   // Ladruno WP-282 (G04): a projected point reports where it sits (2 or 6)
      regime_n_ = regime_trial_ = static_cast<ActiveRegime>(proj);

    double p_n = 0.0, q_n = 0.0, x_n = 1.0, Th_n = 1.0, dTh_dx_n = 0.0;
    double k3_n = 1.0 / 3.0, dk3_dx_n = 0.0, Th_sig_n = 1.0, dTh_sig_dx_n = 0.0;
    double dq[6], dTh[6];
    invariants_and_lode_grad(params_, st_n_.sig, p_n, q_n, x_n, Th_n, dq, dTh);
    lode_factors_and_derivs(params_, x_n, Th_n, dTh_dx_n, k3_n, dk3_dx_n, Th_sig_n, dTh_sig_dx_n);
    double s_n = 1.0, ds1 = 0.0, ds2 = 0.0;
    if (!params_.overconsolidated() && q_n > 1.0e-12) {
      double p_hat_n = std::max(params_.p_min, p_n + params_.a_apex);
      double q_cap   = std::min(q_n, params_.M_c * p_hat_n / Th_n);
      double Phi_cap = 0.0;
      phi_shear(params_, p_n, q_cap, Phi_cap, ds1, ds2, k3_n, Th_sig_n);
      st_n_.gamma_p     = std::min(st_n_.gamma_p, std::max(0.0, Phi_cap));
      st_trial_.gamma_p = st_n_.gamma_p;
    }
    stiffness_scale_and_derivs(params_, p_n, q_n, s_n, ds1, ds2, k3_n);
    double G_s1 = (params_.use_small_strain && params_.G0_ref > params_.Gur_ref)
                      ? (params_.G0_ref * s_n)
                      : (params_.Gur_ref * s_n);
    double K_s1 = (params_.Kur_ref / params_.Gur_ref) * G_s1;
    build_isotropic_elastic_tangent(K_s1, G_s1, Dtan_);
    for (int i = 0; i < 6; ++i) {
      for (int j = 0; j < 6; ++j) Dtan_n_[i][j] = Dtan_[i][j];
    }
  }
  stage_ = newStage;
}

// Ladruno WP-282 (G19): PLAXIS "Reset small strain" at this Gauss point (id 29,
// `resetSmallStrain`, main thread, from updateParameter). Zeroes the HSsmall strain history H,
// sets is_virgin and clears gamma_hist_max in the committed and trial states: the three fields
// initialize_state_from_stress zeroes (LadrunoHSKernel.h), i.e. what the 0 -> 1 flip already
// resets. The origin is reset with H (WP-285 G08): e_dev_ref = the committed e_dev, so the Masing
// rejoin measures and re-seeds H with the deviatoric strain since this reset, as after the flip.
// Nothing else moves: stress, strain, e_dev (already dev(eps) in both stages), gamma_p, p_p and the
// void ratio stay; Dtan_ / Dtan_n_ and the IMPL-EX buffers are rebuilt by the next setTrialStrain
// (converged results do not depend on them). A no-op on plain HS and at stage 0, where H is not
// used (a stage-0 reset is superseded by the flip, which sets the origin again).
void LadrunoHS::resetSmallStrainHistory(void) {
  this->syncStageFromRegistry();   // a pending lazy flip first (it resets the same fields)
  for (HSState* st : {&st_n_, &st_trial_}) {
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j) {
        st->H_hist[i][j]    = 0.0;
        st->e_dev_ref[i][j] = st_n_.e_dev[i][j];   // Ladruno WP-285 (G08): the committed e_dev
      }
    st->is_virgin      = true;
    st->gamma_hist_max = 0.0;
  }
}

int LadrunoHS::integrate3D(const double epsComp[6]) {
  this->syncStageFromRegistry();
  substepInfo_ = LadrunoHSKernel::HSSubstepInfo();   // Ladruno WP-285 (G14): this call's diagnostics
  if (stage_ == 0) {
    // Stage 0: pressure-independent linear elastic gravity initialization
    for (int i = 0; i < 6; ++i) {
      if (!std::isfinite(epsComp[i])) return -1;
    }
    st_trial_ = st_n_;
    double deps[6];
    for (int i = 0; i < 6; ++i) {
      st_trial_.eps[i] = epsComp[i];
      deps[i]          = epsComp[i] - st_n_.eps[i];
    }
    double deps_v = deps[0] + deps[1] + deps[2];
    st_trial_.void_ratio = st_n_.void_ratio - (1.0 + st_n_.void_ratio) * deps_v;

    double eps_v_mean = (epsComp[0] + epsComp[1] + epsComp[2]) / 3.0;
    st_trial_.e_dev[0][0] = epsComp[0] - eps_v_mean;
    st_trial_.e_dev[1][1] = epsComp[1] - eps_v_mean;
    st_trial_.e_dev[2][2] = epsComp[2] - eps_v_mean;
    st_trial_.e_dev[0][1] = st_trial_.e_dev[1][0] = 0.5 * epsComp[3];
    st_trial_.e_dev[1][2] = st_trial_.e_dev[2][1] = 0.5 * epsComp[4];
    st_trial_.e_dev[0][2] = st_trial_.e_dev[2][0] = 0.5 * epsComp[5];

    double nu_s0 = std::max(params_.nu_ur, std::min(0.49, params_.K0nc / (1.0 + params_.K0nc)));
    double K_s0  = params_.Gur_ref * (2.0 * (1.0 + nu_s0)) / (3.0 * (1.0 - 2.0 * nu_s0));
    build_isotropic_elastic_tangent(K_s0, params_.Gur_ref, Dtan_);
    for (int i = 0; i < 6; ++i) {
      double dsig_i = 0.0;
      for (int j = 0; j < 6; ++j) dsig_i += Dtan_[i][j] * deps[j];
      st_trial_.sig[i]   = st_n_.sig[i] + dsig_i;
      sig_impl_trial_[i] = st_trial_.sig[i];
      dsig_p_trial_[i]   = 0.0;
    }
    regime_trial_ = REGIME_ELASTIC;
    d22Slope_     = Dtan_[2][2];
    return 0;
  }

  // Stage 1: Elastoplastic Hardening Soil (HS / HSsmall)
  double deps_norm_sq = 0.0;
  for (int i = 0; i < 6; ++i) {
    double di = epsComp[i] - st_n_.eps[i];
    deps_norm_sq += di * di;
  }
  // Ladruno WP-285 (G14): -substep integrates the same map in substeps (never with -implex, refused
  // at parse and in recvSelf, so the driver always forms the tangent); off, the default map as before.
  // WP-260c2: under -implex the implicit tangent is never reported (the IMPL-EX one replaces it below): skip it
  ActiveRegime reg = params_.substep_exp > 0
      ? return_map_3d_comp_substep(params_, st_n_, epsComp, st_trial_, Dtan_, &substepInfo_)
      : return_map_3d_comp(params_, st_n_, epsComp, st_trial_, Dtan_, !implex_);
  if (reg == REGIME_REFUSED) {
    return -1;
  }
  regime_trial_ = (reg == REGIME_ELASTIC && deps_norm_sq <= 1.0e-30) ? regime_n_ : reg;
  d22Slope_     = Dtan_[2][2];

  for (int i = 0; i < 6; ++i) {
    sig_impl_trial_[i] = st_trial_.sig[i];
    dsig_p_trial_[i]   = 0.0;
  }

  if (implex_) {
    // Oliver et al. (2008) IMPL-EX:
    //   1. Evaluate the paraelastic secant C_e(sig_n, Ge) at the committed state st_n_, preserving
    //      the constant Poisson's ratio nu_ur via Ke = (Kur_ref / Gur_ref) * Ge. For HS, Ge = Gur s_n
    //      and C_e is symmetric. For HSsmall Ge = G_sec depends on the trial strain, so the tangent
    //      reported below is the exact derivative of the extrapolated map, UNSYMMETRIC (WP-268);
    //      symmetric again with -implexGe frozen (WP-260c2). (Before WP-291 this said 'SPD'.)
    //   2. Compute elastic predictor stress sig_tr = sig_n + C_e(sig_n, Ge) : deps.
    //   3. Record current step's plastic stress correction dsig_p_trial_ = sig_tr - sig_impl_trial_.
    //   4. Expose extrapolated stress sig_tilde = sig_tr - dsig_p_n_ as st_trial_.sig for global
    //      equilibrium while committing sig_impl_trial_ into st_n_.sig at commitState().
    //      WP-291 (G16), -implexClock pseudo: sig_tilde = sig_tr - f dsig_p_n_, f = dt/dt_n.
    // The predictor lives in the kernel (moved verbatim, WP-268) so the IMPL-EX identity
    // gate differentiates the code that runs here (tests/ladruno_hs_dual_check.cpp).
    double sig_tr[6], C_exact[6][6];
    implex_predictor_3d_comp(params_, st_n_, epsComp, sig_tr, Dtan_, C_exact, implexFreezeGe_);
    if (implexClock_.mode == LadrunoImplexClock::PSEUDO) {
      // Ladruno WP-291 (G16): f latched at the first trial of the step (no cap, 1 with no ratio),
      // so dsig_p_n_ and f are constant in the step and the tangent below is unchanged. A trial with
      // ops_Dt == 0 does not latch: Domain::revertToLastCommit reverts the materials (reopen) and
      // THEN re-evaluates the committed state with dT = 0, and a latch there would give the retried
      // step f = 1 (quirk WP-291-implex-clock-latches-the-revert-update). A hold (dt = 0 all along)
      // gets f = 1 and records dt = 0, as the clock would.
      double f = 1.0;
      if (implexClock_.latched || ops_Dt != 0.0) f = implexClock_.factor(implexDtCommit_);
      implexFactor_ = f;
      for (int i = 0; i < 6; ++i) {
        dsig_p_trial_[i] = sig_tr[i] - sig_impl_trial_[i];
        st_trial_.sig[i] = sig_tr[i] - f * dsig_p_n_[i];
      }
    } else {
      for (int i = 0; i < 6; ++i) {   // step (default): the expression as before WP-291, bit for bit
        dsig_p_trial_[i] = sig_tr[i] - sig_impl_trial_[i];
        st_trial_.sig[i] = sig_tr[i] - dsig_p_n_[i];
      }
    }
    // Ladruno WP-268: the tangent is the exact derivative of the extrapolated map. For
    // HSsmall, G_sec depends on the trial strain and the old C_e(G_sec) dropped
    // (kappa deps_v m + 2 deps_dev) (x) dG_sec/deps. The stress above is unchanged, and so
    // is the plane-stress / plate-fiber sigma_33 Newton: it keeps the C_e(G_sec) slope.
    d22Slope_ = Dtan_[2][2];
    for (int i = 0; i < 6; ++i)
      for (int j = 0; j < 6; ++j) Dtan_[i][j] = C_exact[i][j];
  }

  for (int i = 0; i < 6; ++i) {
    if (!std::isfinite(st_trial_.sig[i])) return -1;
    for (int j = 0; j < 6; ++j) {
      if (!std::isfinite(Dtan_[i][j])) return -1;
    }
  }
  return 0;
}

int LadrunoHS::setTrialStrain(const Vector& v) {
  if (v.Size() != ncomp_) {
    refused_ = true;
    return LADRUNO_MATERIAL_REFUSED;
  }

  double epsComp[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  if (condense_) {
    epsComp[2] = cEps22_comp_;
  }
  // OpenSees continuum strain is tension-positive; kernel is compression-positive:
  for (int a = 0; a < ncomp_; ++a) {
    double val = v(a);
    if (!std::isfinite(val)) {
      refused_ = true;
      return LADRUNO_MATERIAL_REFUSED;
    }
    epsComp[vmap_[a]] = -val;
  }

  if (!condense_) {
    if (this->integrate3D(epsComp) < 0) {
      refused_ = true;
      return LADRUNO_MATERIAL_REFUSED;
    }
    refused_ = false;
    return 0;
  }

  // Condensed modes (DIM_PSTRESS / DIM_PLATEFIBER): enforce sig_22 == 0 via Newton on epsComp[2]:
  const int maxIt = 25;
  bool conv = false;
  for (int it = 0; it < maxIt; ++it) {
    if (this->integrate3D(epsComp) < 0) {
      refused_ = true;
      return LADRUNO_MATERIAL_REFUSED;
    }
    double d22 = d22Slope_;  // Dtan_[2][2] before the WP-268 IMPL-EX tangent correction
    double smag = 0.0;
    for (int i = 0; i < 6; ++i) smag += st_trial_.sig[i] * st_trial_.sig[i];
    smag = std::sqrt(smag);
    double tol22 = 1.0e-10 * std::max(1.0, smag);
    if (std::abs(st_trial_.sig[2]) <= tol22) {
      conv = true;
      break;
    }
    if (std::abs(d22) < 1.0e-30) break;
    epsComp[2] -= st_trial_.sig[2] / d22;
  }
  if (!conv) {
    refused_ = true;
    return LADRUNO_MATERIAL_REFUSED;
  }
  this->condenseTangent(Dtan_);
  refused_ = false;
  return 0;
}

int LadrunoHS::setTrialStrain(const Vector& v, const Vector&) {
  return this->setTrialStrain(v);
}

int LadrunoHS::setTrialStrainIncr(const Vector& v) {
  if (v.Size() != ncomp_) {
    refused_ = true;
    return LADRUNO_MATERIAL_REFUSED;
  }
  Vector ne(ncomp_);
  for (int a = 0; a < ncomp_; ++a) {
    ne(a) = -st_trial_.eps[vmap_[a]] + v(a);
  }
  return this->setTrialStrain(ne);
}

int LadrunoHS::setTrialStrainIncr(const Vector& v, const Vector&) {
  return this->setTrialStrainIncr(v);
}

// ===========================================================================
//  Element-Facing Stress, Strain & Tangent Getters (OpenSees Sign Convention)
// ===========================================================================
const Vector& LadrunoHS::getStress(void) {
  this->syncStageFromRegistry();
  for (int a = 0; a < ncomp_; ++a) {
    stressOut_(a) = -st_trial_.sig[vmap_[a]];
  }
  return stressOut_;
}

double LadrunoHS::getStressZZ(void) {
  this->syncStageFromRegistry();
  if (dim_ == DIM_PSTRAIN) {
    return -st_trial_.sig[2];
  }
  return NDMaterial::getStressZZ();
}

const Vector& LadrunoHS::getStrain(void) {
  this->syncStageFromRegistry();
  for (int a = 0; a < ncomp_; ++a) {
    strainOut_(a) = -st_trial_.eps[vmap_[a]];
  }
  return strainOut_;
}

const Matrix& LadrunoHS::getTangent(void) {
  this->syncStageFromRegistry();
  for (int a = 0; a < ncomp_; ++a) {
    for (int b = 0; b < ncomp_; ++b) {
      tangentOut_(a, b) = Dtan_[vmap_[a]][vmap_[b]];
    }
  }
  return tangentOut_;
}

const Matrix& LadrunoHS::getInitialTangent(void) {
  this->syncStageFromRegistry();
  double Kt[6][6];
  this->buildInitialTangent6x6(Kt);
  for (int a = 0; a < ncomp_; ++a) {
    for (int b = 0; b < ncomp_; ++b) {
      initTangentOut_(a, b) = Kt[vmap_[a]][vmap_[b]];
    }
  }
  return initTangentOut_;
}

const char* LadrunoHS::getType(void) const {
  switch (dim_) {
    case DIM_PSTRAIN:    return "PlaneStrain";
    case DIM_AXISYM:     return "AxiSymmetric";
    case DIM_PLATEFIBER: return "PlateFiber";
    case DIM_PSTRESS:    return "PlaneStress";
    default:             return "ThreeDimensional";
  }
}

// ===========================================================================
//  State Commit / Revert Cycle
// ===========================================================================
int LadrunoHS::commitState(void) {
  this->syncStageFromRegistry();
  if (refused_) {
    ladrunoNoteCommitRefusal();
    return LADRUNO_MATERIAL_REFUSED;
  }
  if (implex_ && stage_ == 1) {     // WP-260c2: getImplexError()
    // Ladruno WP-291 (G16): under pseudo the correction the step ran on is f dsig_p_n_ (D-6: implexError =
    // |sigma reported - sigma implicit| / |sigma implicit|); step keeps the expression as before.
    const bool pseudo = (implexClock_.mode == LadrunoImplexClock::PSEUDO);
    double num = 0.0, den = 0.0;
    for (int i = 0; i < 6; ++i) {
      const double d = pseudo ? dsig_p_trial_[i] - implexFactor_ * dsig_p_n_[i] : dsig_p_trial_[i] - dsig_p_n_[i];
      num += d * d;
      den += sig_impl_trial_[i] * sig_impl_trial_[i];
    }
    const double floorS = 1.0e-6 * params_.p_ref;
    implexError_ = std::sqrt(num) / std::max(std::sqrt(den), floorS > 0.0 ? floorS : 1.0e-30);
  }
  st_n_        = st_trial_;
  if (implex_) {
    for (int i = 0; i < 6; ++i) {
      st_n_.sig[i] = sig_impl_trial_[i];
      dsig_p_n_[i] = dsig_p_trial_[i];
    }
  } else {
    for (int i = 0; i < 6; ++i) {
      dsig_p_n_[i] = 0.0;
    }
  }
  for (int i = 0; i < 6; ++i) {
    for (int j = 0; j < 6; ++j) {
      Dtan_n_[i][j] = Dtan_[i][j];
    }
  }
  regime_n_    = regime_trial_;
  cEps22_comp_ = st_trial_.eps[2];
  implexDtCommit_ = implexClock_.commitDt();   // Ladruno WP-291 (G16): dt of this step; closes the latch
  // Ladruno WP-282 (G19): a committed stage-1 step (stage_ is current: synced above; a refused
  // commit returned before) arms the stage 1 -> 0 refusal (updateParameter ids 1 / 13).
  if (stage_ == 1) stage1Committed_ = true;
  return 0;
}

int LadrunoHS::revertToLastCommit(void) {
  this->syncStageFromRegistry();
  st_trial_     = st_n_;
  regime_trial_ = regime_n_;
  if (condense_) {
    st_trial_.eps[2] = cEps22_comp_;
  }
  for (int i = 0; i < 6; ++i) {
    sig_impl_trial_[i] = st_n_.sig[i];
    dsig_p_trial_[i]   = dsig_p_n_[i];
    for (int j = 0; j < 6; ++j) {
      Dtan_[i][j] = Dtan_n_[i][j];
    }
  }
  refused_ = false;
  implexClock_.reopen();   // Ladruno WP-291 (G16): the retried step latches its own dt
  implexFactor_ = 1.0;
  return 0;
}

// Ladruno WP-282 review (finding 1): sigma_v of G03's K0nc-line construction (PLAXIS sigma'_yy0),
// from the stress s (kernel sign) about to seed p_p / gamma_p. The axis is the one a K0y / K0z
// write named on this point, else the material's -vertical, else none (-1: the kernel takes
// sigma_1, wrong when K0 > 1). A tensile vertical stress counts as 0 (sigma_p = POP).
double LadrunoHS::verticalStressOf(const double s[6]) const {
  const int ax = (sig0_written_ && sig0_vaxis_ > 0) ? sig0_vaxis_ : params_.vertical_axis;
  return (ax > 0) ? std::max(0.0, s[ax]) : -1.0;
}

// Ladruno WP-282 (G02): the start state, i.e. the body revertToStart had before the ISA
// guard, verbatim. Both constructors call it (revertToStart is a no-op while the
// InitialStateAnalysis flag is on, so an instance built under ISA would otherwise start from
// the HSState defaults with an uninitialised Dtan_), and revertToStart calls it on a real
// revert. This is THE start-state function of the WP-282 chain: later changes to the start
// state (a new init call, a sig0 projection, a flag clear, the IMPL-EX window resets of PR
// #1233) go HERE, never into revertToStart's ISA branch, which must keep everything. It must
// not depend on the IMPL-EX options.
void LadrunoHS::initStartState(void) {
  // Ladruno WP-282 (G03): one OCR/POP construction for every route (initialize_state_with_history;
  // the stage 0 -> 1 flip calls it too). `auto` at an isotropic -sig0/-sig03 is the pre-WP-282
  // arithmetic here (review finding 3).
  int proj = 0;
  if (has_sig0_) {
    // Ladruno WP-282 (G04): a sig0_comp_ WRITTEN at runtime (ids 15-22) is a geostatic state. In
    // stage 1 it is projected onto the admissible set first, as at the flip, and it always takes
    // the flip's OCR/POP route with its vertical axis, so a stage-1 revertToStart gives the
    // flip's stress, p_p and gamma_p (the flip's gamma_p cap at the failure line is a no-op on a
    // projected or admissible point, to round-off). stage_ is read without a sync (a reset before a pending
    // lazy flip re-initialises unprojected, and that flip then projects: the same state). An
    // unwritten point (-sig0/-sig03): the G03 call exactly (s0 is a copy, sig_v = -1 unless
    // -vertical names the axis, review finding 1).
    double s0[6];
    for (int i = 0; i < 6; ++i) s0[i] = sig0_comp_[i];
    if (sig0_written_ && stage_ == 1) proj = projectInitialStress(params_, s0);
    const double sig_v = this->verticalStressOf(s0);
    initialize_state_with_history(params_, s0, st_n_, ocr_path_for_route(params_.ocr_path, sig0_written_),
                                  sig_v);
  } else {
    // Stress-free start (no -sig0): the material has no stress history except an explicit
    // -pop. sigma_v = 0, so sigma_p = POP: the cap sits at the K0nc state sigma_1 = POP (p_min when
    // POP = 0), as before G03, and gamma_p is that pre-state's mobilised shear (0 before G03).
    // Loading from zero (stage-1 gravity) follows normally consolidated cap hardening. Previously
    // p_p was taken from a hidden sigma_1 = p_ref K0nc state, which made every stress-free Gauss
    // point overconsolidated to ~p_ref regardless of depth. OCR has no meaning without a stress to
    // multiply: it is applied at the stage 0 -> 1 transition (applyStageTransition) or with
    // -sig0/-sig03. Nothing to scale radially, so every -ocrPath takes the K0nc line here.
    const double zero[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    initialize_state_with_history(params_, zero, st_n_, OCR_PATH_K0NC);
  }
  st_trial_     = st_n_;
  regime_n_     = (proj != 0) ? static_cast<ActiveRegime>(proj) : REGIME_ELASTIC;   // WP-282 (G04)
  regime_trial_ = regime_n_;
  cEps22_comp_  = 0.0;
  refused_      = false;
  implexError_   = 0.0;           // WP-260c2
  implexDtCommit_ = 0.0;          // Ladruno WP-291 (G16): no step yet (the mode is a parse option)
  implexFactor_   = 1.0;
  implexClock_.reopen();
  // Ladruno WP-282 (G19): the point is re-initialised, so stage 0 is allowed again (`reset` /
  // `mpm reset` followed by stage 0). Never cleared on revertToStart's ISA branch, which keeps
  // the history.
  stage1Committed_ = false;
  for (int i = 0; i < 6; ++i) {
    dsig_p_n_[i]       = 0.0;
    dsig_p_trial_[i]   = 0.0;
    sig_impl_trial_[i] = st_n_.sig[i];
  }
  this->buildInitialTangent6x6(Dtan_);
  for (int i = 0; i < 6; ++i) {
    for (int j = 0; j < 6; ++j) {
      Dtan_n_[i][j] = Dtan_[i][j];
    }
  }
}

int LadrunoHS::revertToStart(void) {
  // Ladruno WP-282 (G02): McGann's InitialStateAnalysis contract (UWmaterials/DruckerPrager.cpp
  // :322-332, LadrunoSANISAND.cpp:2560-2577). `InitialStateAnalysis off` calls Domain::revertToStart
  // BEFORE it clears the flag (OpenSeesMiscCommands.cpp:1375) to zero the displacements:
  // keep the committed state -- stress, p_p, gamma_p, void ratio, HSsmall history, regime,
  // IMPL-EX correction, the WP-99 latch (cleared only on a real revert, as SANISAND F7).
  // Wrapped (InitialStateAnalysisWrapper) the next update sees a zero strain increment;
  // bare, the zeroed displacements unload the point (WP-152 quirk) and re-settle.
  if (ops_InitialStateAnalysis) return 0;
  this->initStartState();
  return 0;
}

// ===========================================================================
//  Copies (Propagating State & Refusal Latch per Quirk Rule)
// ===========================================================================
// Ladruno WP-285 (G14): both copies are built from params_, so -substep (params_.substep_exp)
// propagates without code; substepInfo_ (trial-only diagnostics) starts at zero in the copy.
NDMaterial* LadrunoHS::getCopy(void) {
  this->syncStageFromRegistry();
  LadrunoHS* copy = new LadrunoHS(
      this->getTag(), params_, rho_, dim_, this->stage_, implex_, has_sig0_, sig0_comp_, this->implexOptsWord());
  copy->st_n_         = this->st_n_;
  copy->st_trial_     = this->st_trial_;
  copy->regime_n_     = this->regime_n_;
  copy->regime_trial_ = this->regime_trial_;
  copy->cEps22_comp_  = this->cEps22_comp_;
  copy->refused_      = this->refused_;
  copy->implexError_  = this->implexError_;     // WP-260c2
  copy->implexClock_    = this->implexClock_;    // Ladruno WP-291 (G16): mode, latch and latched dt
  copy->implexDtCommit_ = this->implexDtCommit_;
  copy->implexFactor_   = this->implexFactor_;
  copy->sig0_written_ = this->sig0_written_;   // Ladruno WP-282 (G04): the projection mark
  copy->sig0_vaxis_   = this->sig0_vaxis_;
  copy->stage1Committed_ = this->stage1Committed_;   // Ladruno WP-282 (G19): with st_n_
  copy->copyStrengthReductionFrom(*this);              // Ladruno WP-282 G06
  for (int i = 0; i < 6; ++i) {
    copy->dsig_p_n_[i]       = this->dsig_p_n_[i];
    copy->dsig_p_trial_[i]   = this->dsig_p_trial_[i];
    copy->sig_impl_trial_[i] = this->sig_impl_trial_[i];
    for (int j = 0; j < 6; ++j) {
      copy->Dtan_[i][j]   = this->Dtan_[i][j];
      copy->Dtan_n_[i][j] = this->Dtan_n_[i][j];
    }
  }
  return copy;
}

// Ladruno WP-282 G06: the strength-reduction state and the refusal counters, per instance. The
// constructor already copied params_ (reduced strengths, frozen cap / K0nc, user_K0nc,
// zero_step_return); both getCopy calls copy the rest here, getCopy(type) before its condensed
// return (getCopy must propagate a latch).
void LadrunoHS::copyStrengthReductionFrom(const LadrunoHS& o) {
  srf_state_        = o.srf_state_;
  srf_factor_       = o.srf_factor_;
  srf_phi_ref_      = o.srf_phi_ref_;
  srf_c_ref_        = o.srf_c_ref_;
  srf_psi_ref_      = o.srf_psi_ref_;
  srf_sigt_ref_     = o.srf_sigt_ref_;
  nUpdateRefusals_  = o.nUpdateRefusals_;
  lastRefusedParam_ = o.lastRefusedParam_;
}

NDMaterial* LadrunoHS::getCopy(const char* type) {
  this->syncStageFromRegistry();
  int d = -1;
  if (std::strcmp(type, "ThreeDimensional") == 0 || std::strcmp(type, "3D") == 0) {
    d = DIM_3D;
  } else if (std::strcmp(type, "PlaneStrain") == 0 || std::strcmp(type, "PlaneStrain2D") == 0) {
    d = DIM_PSTRAIN;
  } else if (std::strcmp(type, "AxiSymmetric") == 0 || std::strcmp(type, "AxiSymmetric2D") == 0) {
    d = DIM_AXISYM;
  } else if (std::strcmp(type, "PlateFiber") == 0) {
    d = DIM_PLATEFIBER;
  } else if (std::strcmp(type, "PlaneStress") == 0 || std::strcmp(type, "PlaneStress2D") == 0) {
    d = DIM_PSTRESS;
  }
  if (d < 0) {
    return NDMaterial::getCopy(type);
  }
  // Ladruno WP-282 review (finding 1): z is not a vertical axis in a 2D view (out of plane in
  // PlaneStrain, hoop in AxiSymmetric, zero in PlaneStress / PlateFiber), as for K0z. Refused
  // rather than read: the element reports the failed copy.
  if (d != DIM_3D && params_.vertical_axis == 2) {
    opserr << "WARNING LadrunoHS (tag " << this->getTag() << "): -vertical 3 (z) has no vertical "
           << "meaning in the " << type << " view (its vertical axis is y: use -vertical 2); "
           << "copy refused (WP-282)\n";
    return nullptr;
  }

  LadrunoHS* copy = new LadrunoHS(
      this->getTag(), params_, rho_, d, this->stage_, implex_, has_sig0_, sig0_comp_, this->implexOptsWord());
  copy->sig0_written_ = this->sig0_written_;   // Ladruno WP-282 (G04): before the condensed return
  copy->sig0_vaxis_   = this->sig0_vaxis_;
  copy->copyStrengthReductionFrom(*this);       // Ladruno WP-282 G06: before the condensed return
  if (copy->condense_ && !this->condense_) {
    // Condensed copy from a 3D prototype: keep the plane-stress / plate-fiber
    // initialization from initStartState() (where sig0_comp_[2] == 0.0 and st_n_.sig[2] == 0.0)
    // and propagate only the refusal latch.
    copy->refused_ = this->refused_;
    return copy;
  }
  copy->st_n_         = this->st_n_;
  copy->st_trial_     = this->st_trial_;
  copy->regime_n_     = this->regime_n_;
  copy->regime_trial_ = this->regime_trial_;
  copy->cEps22_comp_  = this->cEps22_comp_;
  copy->refused_      = this->refused_;
  copy->stage1Committed_ = this->stage1Committed_;   // Ladruno WP-282 (G19): with st_n_
  copy->implexClock_    = this->implexClock_;          // Ladruno WP-291 (G16): with the committed state
  copy->implexDtCommit_ = this->implexDtCommit_;
  copy->implexFactor_   = this->implexFactor_;
  for (int i = 0; i < 6; ++i) {
    copy->dsig_p_n_[i]       = this->dsig_p_n_[i];
    copy->dsig_p_trial_[i]   = this->dsig_p_trial_[i];
    copy->sig_impl_trial_[i] = this->sig_impl_trial_[i];
  }
  copy->buildInitialTangent6x6(copy->Dtan_);
  for (int i = 0; i < 6; ++i) {
    for (int j = 0; j < 6; ++j) {
      copy->Dtan_n_[i][j] = copy->Dtan_[i][j];
    }
  }
  return copy;
}

// ===========================================================================
//  Wire Serialization (sendSelf / recvSelf)
// ===========================================================================
// Ladruno WP-285 (G08): +6, st_n_.e_dev_ref appended after dsig_p_n_ (77 -> 83). A database
// written before WP-285 (77 doubles) fails closed: FileDatastore keys vectors by size, as at
// WP-268's 76 -> 77. Slots 0-76 keep their positions (slots 30 / 31 bit fields untouched).
// Ladruno WP-291 (G16): +1, the dt recorded at the last commit (83 -> 84), so a restore under
// -implexClock pseudo forms the same first ratio (the hinges carry dtime_n_commit too); the mode rides
// slot 30 bit 2. A database written before WP-291 (83 doubles) fails closed, as at 77 -> 83.
static constexpr int kLadrunoHSWireSize = 84;

int LadrunoHS::sendSelf(int commitTag, Channel& theChannel) {
  this->syncStageFromRegistry();
  static Vector data(kLadrunoHSWireSize);
  int c = 0;
  data(c++) = this->getTag();
  data(c++) = params_.E50_ref;
  data(c++) = params_.Eoed_ref;
  data(c++) = params_.Eur_ref;
  data(c++) = params_.m;
  data(c++) = params_.c;
  data(c++) = params_.phi_deg;
  data(c++) = params_.psi_deg;
  data(c++) = params_.nu_ur;
  data(c++) = params_.p_ref;
  data(c++) = params_.Rf;
  // Ladruno WP-282 G06: slot 11 carries the auto / user status of K0nc in its sign. Negative =
  // auto (Jaky, follows a phi update), and |value| is the resolved K0nc; a database written
  // before G06 always holds a positive value and restores as user-set (the old frozen K0nc).
  data(c++) = (params_.user_K0nc > 0.0) ? params_.K0nc : -params_.K0nc;
  data(c++) = params_.sigma_t;
  data(c++) = params_.OCR;
  data(c++) = params_.pop;
  data(c++) = params_.e0;
  data(c++) = params_.emax;
  data(c++) = params_.use_small_strain ? 1.0 : 0.0;
  data(c++) = params_.G0_ref;
  data(c++) = params_.gamma_07;
  data(c++) = static_cast<double>(params_.lode_shape);
  data(c++) = static_cast<double>(params_.stiff_stress);
  data(c++) = params_.alpha_cap;
  data(c++) = params_.beta_cap;
  data(c++) = params_.user_alpha_cap;
  data(c++) = params_.user_beta_cap;
  data(c++) = params_.p_min_ratio;
  data(c++) = rho_;
  data(c++) = static_cast<double>(dim_);
  data(c++) = static_cast<double>(stage_);
  // Ladruno WP-282 G06: slot 30 is a bit field (an exact integer in a double): bit 0 implex,
  // bits 1-2 PR #1233's IMPL-EX options (implexOptsWord() << 1; WP-260c2: bit 1 = -implexGe frozen;
  // WP-291: bit 2 = -implexClock pseudo), bit 3 strength reduction active, bit 4 stage1Committed_ (G19; review finding 2),
  // bits 5-8 the -substep exponent k (WP-285 G14, 32 k, k = 0..12; never with bit 0; later options
  // take bit 9 or higher). A deck without these options, strength reduction or -substep that has
  // not committed a stage-1 step sends 0 / 1 as before.
  data(c++) = (implex_ ? 1.0 : 0.0) + 2.0 * static_cast<double>(this->implexOptsWord()) +
              (srf_state_ != 0 ? 8.0 : 0.0) + (stage1Committed_ ? 16.0 : 0.0) +
              32.0 * params_.substep_exp;
  // Ladruno WP-282 (G03): slot 31 is a small bit field (an exact integer in a double): bit 0
  // has_sig0, bits 1-2 the -ocrPath code + 1 (1 k0nc, 2 radial, 3 auto; 0 = written before
  // WP-282), bit 3 sig0_written (G04, only with bit 0), bits 4-5 its vertical axis (G04: 0 none,
  // 1 y, 2 z), bits 6-7 the -vertical axis (review finding 1: 0 none, 1 y, 2 z). An unwritten
  // point without -vertical sends the G03 value exactly. A pre-WP-282 binary reads any
  // non-zero value as has_sig0 = true: databases written from here on are NOT readable by it.
  data(c++) = (has_sig0_ ? 1.0 : 0.0) + 2.0 * static_cast<double>(params_.ocr_path + 1) +
              (sig0_written_ ? 8.0 : 0.0) + 16.0 * static_cast<double>(sig0_vaxis_) +
              64.0 * static_cast<double>(params_.vertical_axis);
  for (int i = 0; i < 6; ++i) data(c++) = sig0_comp_[i];
  data(c++) = static_cast<double>(params_.corner_sens);  // WP-268

  // Committed state st_n_ + IMPL-EX correction + flags + small-strain origin (44 doubles):
  for (int i = 0; i < 6; ++i) data(c++) = st_n_.sig[i];
  for (int i = 0; i < 6; ++i) data(c++) = st_n_.eps[i];
  data(c++) = st_n_.gamma_p;
  data(c++) = st_n_.p_p;
  data(c++) = st_n_.void_ratio;
  data(c++) = st_n_.e_dev[0][0];
  data(c++) = st_n_.e_dev[1][1];
  data(c++) = st_n_.e_dev[2][2];
  data(c++) = st_n_.e_dev[0][1];
  data(c++) = st_n_.e_dev[1][2];
  data(c++) = st_n_.e_dev[0][2];
  data(c++) = st_n_.H_hist[0][0];
  data(c++) = st_n_.H_hist[1][1];
  data(c++) = st_n_.H_hist[2][2];
  data(c++) = st_n_.H_hist[0][1];
  data(c++) = st_n_.H_hist[1][2];
  data(c++) = st_n_.H_hist[0][2];
  data(c++) = st_n_.is_virgin ? 1.0 : 0.0;
  data(c++) = st_n_.gamma_hist_max;
  data(c++) = static_cast<double>(regime_n_);
  data(c++) = cEps22_comp_;
  data(c++) = refused_ ? 1.0 : 0.0;
  for (int i = 0; i < 6; ++i) data(c++) = dsig_p_n_[i];
  // Ladruno WP-285 (G08): the small-strain origin (symmetric; xx yy zz xy yz xz)
  data(c++) = st_n_.e_dev_ref[0][0];
  data(c++) = st_n_.e_dev_ref[1][1];
  data(c++) = st_n_.e_dev_ref[2][2];
  data(c++) = st_n_.e_dev_ref[0][1];
  data(c++) = st_n_.e_dev_ref[1][2];
  data(c++) = st_n_.e_dev_ref[0][2];
  data(c++) = implexDtCommit_;   // Ladruno WP-291 (G16): double 84

  if (c != kLadrunoHSWireSize) {
    opserr << "LadrunoHS::sendSelf - wire size mismatch (" << c << " vs " << kLadrunoHSWireSize << ")\n";
    return -1;
  }
  if (theChannel.sendVector(this->getDbTag(), commitTag, data) < 0) {
    opserr << "LadrunoHS::sendSelf - failed to send vector\n";
    return -1;
  }
  return 0;
}

int LadrunoHS::recvSelf(int commitTag, Channel& theChannel, FEM_ObjectBroker&) {
  static Vector data(kLadrunoHSWireSize);
  if (theChannel.recvVector(this->getDbTag(), commitTag, data) < 0) {
    opserr << "LadrunoHS::recvSelf - failed to recv vector\n";
    return -1;
  }
  int c = 0;
  if (registered_in_tag_map_) {
    int oldTag = this->getTag();
    std::lock_guard<std::mutex> lock(ladrunoHSTagMutex());
    ladrunoHSTagGen().fetch_add(1, std::memory_order_release);   // Ladruno WP-258
    auto& refs = ladrunoHSTagRefCountMap();
    auto it = refs.find(oldTag);
    if (it != refs.end()) {
      it->second -= 1;
      if (it->second <= 0) {
        refs.erase(it);
        ladrunoHSTagStageMap().erase(oldTag);
        ladrunoHSTagGuardMap().erase(oldTag);   // Ladruno WP-282 (G22)
      }
    }
    registered_in_tag_map_ = false;
  }
  this->setTag(static_cast<int>(data(c++)));
  params_.E50_ref          = data(c++);
  params_.Eoed_ref         = data(c++);
  params_.Eur_ref          = data(c++);
  params_.m                = data(c++);
  params_.c                = data(c++);
  params_.phi_deg          = data(c++);
  params_.psi_deg          = data(c++);
  params_.nu_ur            = data(c++);
  params_.p_ref            = data(c++);
  params_.Rf               = data(c++);
  {
    // Ladruno WP-282 G06: the sign of slot 11 is the auto / user status (see sendSelf); K0nc is
    // the magnitude, > 0, so finalize below keeps the resolved value bit for bit.
    const double k = data(c++);
    params_.K0nc      = std::fabs(k);
    params_.user_K0nc = (k > 0.0) ? k : -1.0;
  }
  params_.sigma_t          = data(c++);
  params_.OCR              = data(c++);
  params_.pop              = data(c++);
  params_.e0               = data(c++);
  params_.emax             = data(c++);
  params_.use_small_strain = (data(c++) != 0.0);
  params_.G0_ref           = data(c++);
  params_.gamma_07         = data(c++);
  params_.lode_shape       = static_cast<int>(data(c++));
  params_.stiff_stress     = static_cast<int>(data(c++));
  params_.alpha_cap        = data(c++);
  params_.beta_cap         = data(c++);
  params_.user_alpha_cap   = data(c++);
  params_.user_beta_cap    = data(c++);
  params_.p_min_ratio      = data(c++);
  rho_                     = data(c++);
  dim_                     = static_cast<int>(data(c++));
  stage_                   = static_cast<int>(data(c++));
  // Ladruno WP-282 (G19): stage1Committed_ rides slot 30 bit 4 (review finding 2: before, it was
  // set to (stage == 1), so a restored or partition-received point that never committed refused
  // stage 0). Decoded below, after slot 31 says whether the wire predates WP-282.
  bool stage1CommittedWire = false;
  {
    // Ladruno WP-282 G06: slot 30 bit field (see sendSelf), decoded by mask. A non-integer value
    // or a bit above 8 is a corrupt (or newer) wire, refused. Bits 1-2 are PR #1233's IMPL-EX
    // options (WP-260c2: bit 1 = -implexGe frozen; WP-291: bit 2 = -implexClock pseudo; both only with
    // implex). Bit 3: the database was written during
    // a strength reduction. Its factor and reference strengths are not on the wire, so the point
    // comes back with the reduced strengths, the frozen cap / K0nc and the zero-step return, in
    // state -1: Msf is refused from here on (strengthReductionUpdate). Bit 4: stage1Committed_.
    // Bits 5-8 (WP-285 G14): the -substep exponent k; k > 12, or k > 0 with implex, is refused.
    // A binary from before WP-285 refuses a database written with -substep on (v > 31): fail
    // closed, as intended.
    const double v = data(c++);
    int f = (std::isfinite(v) && v >= 0.0 && v <= 511.0 && v == std::floor(v))
                ? static_cast<int>(v) : -1;
    const int k_sub = (f >= 0) ? ((f >> 5) & 15) : 0;
    if (f >= 0 && (k_sub > 12 || (k_sub > 0 && (f & 1) != 0))) f = -1;
    if (f < 0) {
      opserr << "LadrunoHS::recvSelf - corrupt wire: implex / strength-reduction / substep code = " << v
             << "\n";
      return -1;
    }
    params_.substep_exp      = k_sub;   // Ladruno WP-285 (G14), before params_.finalize() below
    implex_                  = (f & 1) != 0;
    implexFreezeGe_          = implex_ && ((f >> 1) & IMPLEX_FREEZE_GE) != 0;   // Ladruno WP-260c2
    implexClock_             = LadrunoImplexClock(LadrunoImplexClock::NO_CAP);   // WP-291 (G16): the cap is not on the wire
    if (implex_ && ((f >> 1) & IMPLEX_CLOCK_PSEUDO) != 0) implexClock_.mode = LadrunoImplexClock::PSEUDO;
    implexFactor_            = 1.0;
    srf_state_               = (f & 8) ? -1 : 0;
    params_.zero_step_return = (f & 8) != 0;
    stage1CommittedWire      = (f & 16) != 0;   // Ladruno WP-282 (G19, review finding 2)
    srf_factor_   = 1.0;
    srf_phi_ref_  = srf_c_ref_ = srf_psi_ref_ = srf_sigt_ref_ = 0.0;
    nUpdateRefusals_  = 0;   // the refusal record is not on the wire
    lastRefusedParam_ = 0;
  }
  {
    // Ladruno WP-282 (G03): slot 31 bit field (see sendSelf). Decoded by mask; a non-integer value
    // or an unknown bit is a corrupt (or newer) wire, refused rather than guessed. G04 adds bit 3
    // (sig0_written, only with bit 0) and bits 4-5 (its vertical axis 0/1/2, only with bit 3); the
    // review (finding 1) bits 6-7 (-vertical 0/1/2; z only in the ThreeDimensional view).
    const double v = data(c++);
    const int code = (std::isfinite(v) && v >= 0.0 && v <= 255.0 && v == std::floor(v))
                         ? static_cast<int>(v) : -1;
    const int vaxis = (code >> 4) & 3;
    const int vert  = (code >> 6) & 3;
    if (code < 0 || ((code & 8) != 0 && (code & 1) == 0) || vaxis == 3 ||
        (vaxis != 0 && (code & 8) == 0) || vert == 3 || (vert == 2 && dim_ != DIM_3D)) {
      opserr << "LadrunoHS::recvSelf - corrupt wire: has_sig0/ocrPath/sig0_written/vertical code = " << v << "\n";
      return -1;
    }
    has_sig0_      = (code & 1) != 0;
    sig0_written_  = (code & 8) != 0;   // Ladruno WP-282 (G04)
    sig0_vaxis_    = vaxis;
    params_.vertical_axis = vert;       // Ladruno WP-282 review (finding 1)
    for (int i = 0; i < 6; ++i) sig0_comp_[i] = data(c++);
    const int ocr = (code >> 1) & 3;
    // Ladruno WP-282 (G19, review finding 2): a wire written before WP-282 (ocr code 0) has no
    // stage-1 mark; a point restored at stage 1 is then taken to have committed there (1 -> 0
    // refused until a reset), the conservative reading.
    stage1Committed_ = (ocr == 0) ? (stage_ == 1) : stage1CommittedWire;
    if (ocr == 0) {
      // Written before WP-282: resolve `auto` as the parser does. A condensed material
      // (PlaneStress / PlateFiber) stored sig0_comp_[2] = 0, so its isotropy is judged in-plane
      // (a -sig03 a a b deck reads as isotropic there).
      double s0[6];
      for (int i = 0; i < 6; ++i) s0[i] = sig0_comp_[i];
      if (dim_ == DIM_PSTRESS || dim_ == DIM_PLATEFIBER) s0[2] = s0[0];
      params_.ocr_path = ocr_path_default(has_sig0_, s0);
    } else {
      params_.ocr_path = ocr - 1;
    }
  }
  params_.corner_sens      = static_cast<int>(data(c++));  // WP-268
  if (params_.corner_sens != CORNER_SENS_FD && params_.corner_sens != CORNER_SENS_DUAL) {
    opserr << "LadrunoHS::recvSelf - corrupt wire: corner_sens = " << params_.corner_sens << "\n";
    return -1;
  }

  params_.finalize();
  this->setupDim();

  for (int i = 0; i < 6; ++i) st_n_.sig[i] = data(c++);
  for (int i = 0; i < 6; ++i) st_n_.eps[i] = data(c++);
  st_n_.gamma_p    = data(c++);
  st_n_.p_p        = data(c++);
  st_n_.void_ratio = data(c++);
  st_n_.e_dev[0][0] = data(c++);
  st_n_.e_dev[1][1] = data(c++);
  st_n_.e_dev[2][2] = data(c++);
  st_n_.e_dev[0][1] = st_n_.e_dev[1][0] = data(c++);
  st_n_.e_dev[1][2] = st_n_.e_dev[2][1] = data(c++);
  st_n_.e_dev[0][2] = st_n_.e_dev[2][0] = data(c++);
  st_n_.H_hist[0][0] = data(c++);
  st_n_.H_hist[1][1] = data(c++);
  st_n_.H_hist[2][2] = data(c++);
  st_n_.H_hist[0][1] = st_n_.H_hist[1][0] = data(c++);
  st_n_.H_hist[1][2] = st_n_.H_hist[2][1] = data(c++);
  st_n_.H_hist[0][2] = st_n_.H_hist[2][0] = data(c++);
  st_n_.is_virgin      = (data(c++) != 0.0);
  st_n_.gamma_hist_max = data(c++);
  regime_n_            = static_cast<ActiveRegime>(static_cast<int>(data(c++)));
  cEps22_comp_     = data(c++);
  refused_         = (data(c++) != 0.0);
  for (int i = 0; i < 6; ++i) {
    dsig_p_n_[i]       = data(c++);
    dsig_p_trial_[i]   = dsig_p_n_[i];
    sig_impl_trial_[i] = st_n_.sig[i];
  }
  // Ladruno WP-285 (G08): the small-strain origin, read before the size check and before
  // st_trial_ = st_n_ below, so the trial state carries it too
  st_n_.e_dev_ref[0][0] = data(c++);
  st_n_.e_dev_ref[1][1] = data(c++);
  st_n_.e_dev_ref[2][2] = data(c++);
  st_n_.e_dev_ref[0][1] = st_n_.e_dev_ref[1][0] = data(c++);
  st_n_.e_dev_ref[1][2] = st_n_.e_dev_ref[2][1] = data(c++);
  st_n_.e_dev_ref[0][2] = st_n_.e_dev_ref[2][0] = data(c++);
  implexDtCommit_ = data(c++);   // Ladruno WP-291 (G16): the committed dt of the clock
  if (c != kLadrunoHSWireSize) {
    opserr << "LadrunoHS::recvSelf - wire size mismatch (" << c << " vs " << kLadrunoHSWireSize << ")\n";
    return -1;
  }

  st_trial_     = st_n_;
  regime_trial_ = regime_n_;
  {
    std::lock_guard<std::mutex> lock(ladrunoHSTagMutex());
    ladrunoHSTagGen().fetch_add(1, std::memory_order_release);   // Ladruno WP-258
    ladrunoHSTagRefCountMap()[this->getTag()] += 1;
    ladrunoHSTagStageMap()[this->getTag()] = stage_;
  }
  registered_in_tag_map_ = true;
  this->buildInitialTangent6x6(Dtan_);
  for (int i = 0; i < 6; ++i) {
    for (int j = 0; j < 6; ++j) {
      Dtan_n_[i][j] = Dtan_[i][j];
    }
  }
  return 0;
}

// ===========================================================================
//  Parameters (updateMaterialStage / stage / material properties)
// ===========================================================================
int LadrunoHS::setParameter(const char** argv, int argc, Parameter& param) {
  if (argc < 1) return -1;
  const char* a = argv[0];
  if (argc >= 3 && (std::strcmp(argv[0], "material") == 0 || std::strcmp(argv[0], "-material") == 0)) {
    int matTag = std::atoi(argv[1]);
    if (matTag != this->getTag()) return -1;
    a = argv[2];
  } else if (argc >= 2) {
    char* endptr = nullptr;
    long matTag = std::strtol(argv[1], &endptr, 10);
    if (endptr != argv[1] && endptr != nullptr && *endptr == '\0') {
      if (static_cast<int>(matTag) != this->getTag()) return -1;
    }
  }
  if (std::strcmp(a, "updateMaterialStage") == 0) {
    return param.addObject(1, this);
  }
  if (std::strcmp(a, "materialState") == 0 ||
      std::strcmp(a, "stage") == 0 ||
      std::strcmp(a, "firstStage") == 0) {
    return param.addObject(13, this);
  }
  if (std::strcmp(a, "E50") == 0 || std::strcmp(a, "E50ref") == 0) return param.addObject(2, this);
  if (std::strcmp(a, "Eoed") == 0 || std::strcmp(a, "Eoedref") == 0) return param.addObject(3, this);
  if (std::strcmp(a, "Eur") == 0 || std::strcmp(a, "Eurref") == 0) return param.addObject(4, this);
  if (std::strcmp(a, "c") == 0 || std::strcmp(a, "cohesion") == 0) return param.addObject(5, this);
  if (std::strcmp(a, "phi") == 0) return param.addObject(6, this);
  if (std::strcmp(a, "psi") == 0) return param.addObject(7, this);
  if (std::strcmp(a, "G0") == 0 || std::strcmp(a, "G0ref") == 0) return param.addObject(8, this);
  if (std::strcmp(a, "gamma07") == 0) return param.addObject(9, this);
  if (std::strcmp(a, "OCR") == 0) return param.addObject(10, this);
  if (std::strcmp(a, "pop") == 0) return param.addObject(11, this);
  if (std::strcmp(a, "rho") == 0) return param.addObject(12, this);
  // Ladruno WP-282 (G04): the runtime initial-stress writes, ids 15-22 (initialStressWrite).
  {
    const int id = initialStressTokenId(a);
    if (id > 0) return param.addObject(id, this);
  }
  // Ladruno WP-274: the runtime -cornerSens (1 dual / 0 fd), and the umbrella.
  if (std::strcmp(a, "cornerSens") == 0 || std::strcmp(a, "exactTangent") == 0) {
    param.setValue(params_.corner_sens == CORNER_SENS_DUAL ? 1.0 : 0.0);
    return param.addObject(14, this);
  }
  // Ladruno WP-282 (G19): m, nu (nu_ur, nuur), Rf (rf), K0nc (k0nc), sigmat (sigma_t), pMinRatio
  // and resetSmallStrain, ids 23-29 (kRuntimeParamTokens). WP-282 G06: Msf (SRF,
  // strengthReductionFactor), id 30, seeds the Parameter with the current factor (1 when off).
  {
    const int id = runtimeParamTokenId(a);
    if (id == PID_MSF) param.setValue(srf_state_ == 1 ? srf_factor_ : 1.0);
    if (id > 0) return param.addObject(id, this);
  }
  return -1;
}

// Ladruno WP-282 G06: every recognised-but-refused runtime update returns through here. It counts
// the refusal for the `updateRefusals` response ([count, last refused id]: the commands discard
// the -1, #1204) and returns -1. It prints nothing: each site keeps its own message, which tests
// and decks grep. An id this material does not know (`default` of updateParameter) is not counted.
int LadrunoHS::refuseUpdate(int parameterID) {
  ++nUpdateRefusals_;
  lastRefusedParam_ = parameterID;
  return -1;
}

// Ladruno WP-282 G06: `Msf` (id 30), phi-c strength reduction as PLAXIS SumMsf. The reference
// strengths are captured at the first accepted Msf: tan(phi) = tan(phi_ref) / F, c = c_ref / F,
// sigma_t = sigma_t_ref / F, psi = min(psi_ref, phi) (PLAXIS: psi is kept until phi falls below
// it). The cap (alpha, beta) and K0nc are frozen: they are > 0 after the first finalize, so
// finalize keeps them and runs neither the closed form nor its fail-closed (c and tan(phi) share
// F, so a = c cot(phi), the cap ellipse in p-hat and the stiffness law are unchanged up to
// round-off). CALIB_K0_AT_LIMIT may be set by finalize; it refuses nothing and is not printed.
// Msf 1 gives back the reference strengths exactly. The zero-step return is switched on: the
// next analyze returns a committed stress the reduced strength made inadmissible, also at a zero
// strain increment. Per instance, main thread only (updateParameter).
int LadrunoHS::strengthReductionUpdate(double F) {
  if (!(F > 0.0)) {   // the non-finite case was refused by updateParameter
    opserr << "WARNING LadrunoHS (tag " << this->getTag() << "): Msf wants a finite factor > 0, got "
           << F << "; update refused (WP-282 G06)\n";
    return this->refuseUpdate(PID_MSF);
  }
  if (srf_state_ == -1) {
    opserr << "WARNING LadrunoHS (tag " << this->getTag() << "): Msf " << F
           << ": the strength-reduction reference values are not on the database wire; Msf cannot"
           << " continue after a restore (WP-282 G06); update refused\n";
    return this->refuseUpdate(PID_MSF);
  }
  const bool first = (srf_state_ == 0);
  const double phi_ref = first ? params_.phi_deg : srf_phi_ref_;
  const double c_ref   = first ? params_.c : srf_c_ref_;
  const double psi_ref = first ? params_.psi_deg : srf_psi_ref_;
  const double sigt_ref = first ? params_.sigma_t : srf_sigt_ref_;
  HSParams t = params_;   // the resolved K0nc, alpha_cap and beta_cap are kept: frozen
  if (F == 1.0) {
    t.phi_deg = phi_ref;
    t.c       = c_ref;
    t.sigma_t = sigt_ref;
  } else {
    t.phi_deg = std::atan(std::tan(phi_ref * (kPi / 180.0)) / F) * (180.0 / kPi);
    t.c       = c_ref / F;
    t.sigma_t = sigt_ref / F;
  }
  t.psi_deg = std::min(psi_ref, t.phi_deg);
  t.zero_step_return = true;
  if (!t.finalize()) {   // only phi_red >= 89 deg, i.e. a tiny F
    opserr << "WARNING LadrunoHS (tag " << this->getTag() << "): Msf " << F
           << " gives an invalid parameter set (phi = " << t.phi_deg
           << "); update refused (WP-282 G06)\n";
    return this->refuseUpdate(PID_MSF);
  }
  if (first) {
    srf_phi_ref_  = phi_ref;
    srf_c_ref_    = c_ref;
    srf_psi_ref_  = psi_ref;
    srf_sigt_ref_ = sigt_ref;
  }
  params_     = t;
  srf_state_  = 1;
  srf_factor_ = F;
  return 0;
}

int LadrunoHS::updateParameter(int parameterID, Information& info) {
  // A parameter update that makes the set invalid is refused (returns -1) and the old
  // parameters are kept; before, finalize()'s verdict was ignored and the material ran on
  // a half-finalized parameter set.
  const HSParams saved = params_;
  auto recalibrateCapAndFinalize = [this, &saved, parameterID]() -> int {
    // Ladruno WP-282 G06: during a strength reduction the cap and K0nc stay frozen (finalize keeps
    // alpha, beta and K0nc > 0) and the calib bits are not reported: nothing was calibrated.
    const bool srf = (srf_state_ != 0);
    if (!srf) {
      params_.alpha_cap = params_.user_alpha_cap;
      params_.beta_cap  = params_.user_beta_cap;
      // Ladruno WP-282 G06: K0nc is the user's -K0nc, or (<= 0) Jaky at the CURRENT phi. Before,
      // the K0nc resolved by the first finalize stayed, so a phi update recalibrated the cap with
      // Jaky(phi_parse) (alpha clamped to 5, or the K0nc path at the shear limit: refused).
      params_.K0nc = params_.user_K0nc;
    }
    if (!params_.finalize()) {
      opserr << "WARNING LadrunoHS (tag " << this->getTag()
             << "): updateParameter gives an invalid parameter set; update refused\n";
      // Ladruno WP-282 (G22): the parser's K0nc hint, when the K0nc shear limit is the cause.
      if (!srf && (params_.calib_flags & HSParams::CALIB_K0_AT_LIMIT)) reportK0ncAtLimit(params_);
      params_ = saved;
      return this->refuseUpdate(parameterID);
    }
    // Ladruno WP-282 (G22): report the guards the parser reports for this set (cap
    // calibration, inert small-strain overlay), once per tag and verdict: a mesh-wide update
    // reaches every Gauss point of the tag, and only the first whose verdict differs from the
    // last one reported prints. A verdict that clears to 0 is stored silently. Main thread
    // only; WP-258 rule (lock, generation bump).
    const int tag = this->getTag();
    const int verdict = srf ? inertSmallStrainBit(params_) : paramGuardVerdict(params_);
    bool report = false;
    {
      std::lock_guard<std::mutex> lock(ladrunoHSTagMutex());
      auto& guards = ladrunoHSTagGuardMap();
      auto it = guards.find(tag);
      if (it == guards.end() || it->second != verdict) {
        ladrunoHSTagGen().fetch_add(1, std::memory_order_release);
        guards[tag] = verdict;
        report = (verdict != 0);
      }
    }
    if (report) reportParamGuards(tag, params_, verdict, " after a runtime parameter update");
    return 0;
  };
  // Ladruno WP-282 (G19): a non-finite value is refused for every double-valued id (all but 1,
  // which updateMaterialStage passes as an int). finalize()'s range tests are false for NaN, so
  // before, a NaN E50 / m / ... reached the kernel. Finite input: unchanged. (G06: and Msf, 30.)
  if (parameterID >= 2 && parameterID <= PID_LAST && !std::isfinite(info.theDouble)) {
    opserr << "WARNING LadrunoHS (tag " << this->getTag() << "): " << runtimeParamName(parameterID)
           << " wants a finite value, got " << info.theDouble << "; refused, unchanged (WP-282)\n";
    return this->refuseUpdate(parameterID);
  }
  // Ladruno WP-282 G06: the strength-reduction freeze, default-deny over this material's ids
  // (srfRule): the strengths are reduced only through Msf, Eoed and K0nc only calibrate the
  // frozen cap. An unknown id is not this material's and falls through to `default`.
  if (srf_state_ != 0 && parameterID >= 1 && parameterID <= PID_LAST) {
    const SrfRule rule = srfRule(parameterID);
    if (rule != SRF_ALLOW) {
      opserr << "WARNING LadrunoHS (tag " << this->getTag() << "): " << runtimeParamName(parameterID)
             << (rule == SRF_REFUSE_STRENGTH ? " is reduced through Msf during strength reduction"
                                             : " is frozen during strength reduction")
             << " (WP-282 G06); update refused\n";
      return this->refuseUpdate(parameterID);
    }
  }
  switch (parameterID) {
    case 1:
    case 13: {
      // Ladruno WP-282 (G22): a stage is 0 (elastic) or 1 (plastic). Any other value
      // (`updateMaterialStage -stage 2`, a PressureDependMultiYield habit; id 13 with 0.5) is
      // refused BEFORE the tag registry is written: a stored 2 made every Gauss point of the
      // tag elastoplastic without the 0 -> 1 initialisation, and 0.5 was truncated to 0. No
      // syncStageFromRegistry on this path, so no pending transition is applied early. Id 1
      // arrives as an int (updateMaterialStage), id 13 as a double, compared exactly.
      const bool stageOk = (parameterID == 1) ? (info.theInt == 0 || info.theInt == 1)
                                              : (info.theDouble == 0.0 || info.theDouble == 1.0);
      if (!stageOk) {
        opserr << "WARNING LadrunoHS (tag " << this->getTag()
               << "): stage wants 0 (elastic) or 1 (plastic), got ";
        if (parameterID == 1) opserr << info.theInt;
        else                  opserr << info.theDouble;
        opserr << "; refused, the stage is unchanged (WP-282)\n";
        return this->refuseUpdate(parameterID);
      }
      int newStage = (parameterID == 1) ? info.theInt : static_cast<int>(info.theDouble);
      // Ladruno WP-282 (G19): the stage rule. The tag's stage is the registry entry, read here
      // without applying a pending lazy transition (G22: nothing is applied early on this path);
      // this instance follows it at its next sync either way.
      //   same stage (0 -> 0, 1 -> 1): a no-op, no registry write, no generation bump (the
      //     WP-258 invariant holds: stage_ is still only written with the map);
      //   1 -> 0 after this point committed a stage-1 step: refused, nothing written. Stage 0 is
      //     the gravity law (stress-independent stiffness), and the 0 -> 1 that followed re-ran
      //     the initialisation from the current stress: p_p, gamma_p and the small-strain history
      //     were silently wiped. Accepted before any stage-1 commit (the PDMY habit: stage 0 on a
      //     default stage-1 tag before the analysis) and after a re-initialising revertToStart
      //     (`reset`, `mpm reset`), which clears the flag;
      //   otherwise as before: 0 -> 1 initialises (applyStageTransition), 1 -> 0 sets the stage.
      int regStage = stage_;
      {
        std::lock_guard<std::mutex> lock(ladrunoHSTagMutex());
        auto it = ladrunoHSTagStageMap().find(this->getTag());
        if (it != ladrunoHSTagStageMap().end()) regStage = it->second;
      }
      if (newStage == regStage) return 0;
      if (newStage == 0 && stage1Committed_) {
        opserr << "WARNING LadrunoHS (tag " << this->getTag()
               << "): stage 1 -> 0 refused: this material point has committed stage-1 steps; stage 0"
               << " is the gravity-initialisation law (stress-independent stiffness) and a later"
               << " 0 -> 1 would re-initialise p_p, gamma_p and the small-strain history from the"
               << " current stress. Use another tag for a new elastic phase; resetSmallStrain resets"
               << " the HSsmall history (WP-282 G19)\n";
        return this->refuseUpdate(parameterID);
      }
      {
        std::lock_guard<std::mutex> lock(ladrunoHSTagMutex());
        ladrunoHSTagGen().fetch_add(1, std::memory_order_release);   // Ladruno WP-258
        ladrunoHSTagStageMap()[this->getTag()] = newStage;
      }
      this->applyStageTransition(newStage);
      return 0;
    }
    case 2: params_.E50_ref  = info.theDouble; return recalibrateCapAndFinalize();
    case 3: params_.Eoed_ref = info.theDouble; return recalibrateCapAndFinalize();
    case 4: params_.Eur_ref  = info.theDouble; return recalibrateCapAndFinalize();
    case 5: params_.c        = info.theDouble; return recalibrateCapAndFinalize();
    case 6: params_.phi_deg  = info.theDouble; return recalibrateCapAndFinalize();
    case 7: params_.psi_deg  = info.theDouble; return recalibrateCapAndFinalize();
    case 8: params_.G0_ref   = info.theDouble; return recalibrateCapAndFinalize();
    case 9: params_.gamma_07 = info.theDouble; return recalibrateCapAndFinalize();
    // Ladruno WP-282 (G22): the parser's bounds (-OCR, -pop, -rho). A value outside them is
    // refused and the old value kept; written !(v >= bound) so NaN is refused too.
    // WP-282 (G19): OCR and pop are initial-state parameters. They act at the next stage 0 -> 1
    // flip (applyStageTransition) or the next re-initialising revertToStart (initStartState),
    // never on the current p_p or gamma_p: the current cap is not moved (as PLAXIS, where OCR /
    // POP enter only the K0 procedure).
    case 10:
      if (!(info.theDouble >= 1.0)) {
        opserr << "WARNING LadrunoHS (tag " << this->getTag() << "): OCR wants OCR >= 1.0, got "
               << info.theDouble << "; refused, OCR stays " << params_.OCR << " (WP-282)\n";
        return this->refuseUpdate(parameterID);
      }
      params_.OCR = info.theDouble;
      return 0;
    case 11:
      if (!(info.theDouble >= 0.0)) {
        opserr << "WARNING LadrunoHS (tag " << this->getTag() << "): pop wants pop >= 0.0, got "
               << info.theDouble << "; refused, pop stays " << params_.pop << " (WP-282)\n";
        return this->refuseUpdate(parameterID);
      }
      params_.pop = info.theDouble;
      return 0;
    case 12:
      if (!(info.theDouble >= 0.0)) {
        opserr << "WARNING LadrunoHS (tag " << this->getTag() << "): rho wants rho >= 0, got "
               << info.theDouble << "; refused, rho stays " << rho_ << " (WP-282)\n";
        return this->refuseUpdate(parameterID);
      }
      rho_ = info.theDouble;
      return 0;
    // Ladruno WP-274: -cornerSens at runtime. It changes the corner-regime
    // sensitivity matrix, i.e. the tangent only; the parser accepts it on every
    // configuration, so the one refusal is a value that is not exactly 0 or 1.
    // No stale state: d22Slope_ (the sigma_33 condensation slope) is rewritten by
    // every integrate3D() before the condensation Newton reads it, and Dtan_ is the
    // last update's tangent at the current state until the next update.
    case 14: {
      const double v = info.theDouble;
      if (v != 0.0 && v != 1.0) {
        opserr << "WARNING LadrunoHS (tag " << this->getTag()
               << "): cornerSens / exactTangent wants 1 (dual) or 0 (fd), got " << v
               << "; refused, -cornerSens stays "
               << (params_.corner_sens == CORNER_SENS_DUAL ? "dual" : "fd") << " (WP-274)\n";
        return this->refuseUpdate(parameterID);
      }
      params_.corner_sens = (v == 1.0) ? CORNER_SENS_DUAL : CORNER_SENS_FD;
      return 0;
    }
    // Ladruno WP-282 (G04): K0y, K0z, initStress11/22/33/12/23/13.
    case 15: case 16: case 17: case 18: case 19: case 20: case 21: case 22:
      return this->initialStressWrite(parameterID, info.theDouble);
    // Ladruno WP-282 (G19): material properties. A refusal warns, keeps the old value and
    // returns -1 (plain setParameter / updateParameter discard it, #1204). Like the ids above,
    // an update leaves Dtan_ and the IMPL-EX correction of the last step until the next
    // setTrialStrain, and the elements' tangent caches as they are (G01 / WP-281).
    case PID_M:  params_.m     = info.theDouble; return recalibrateCapAndFinalize();
    case PID_NU: params_.nu_ur = info.theDouble; return recalibrateCapAndFinalize();
    case PID_RF: params_.Rf    = info.theDouble; return recalibrateCapAndFinalize();
    case PID_K0NC:
      // K0nc <= 0 re-runs Jaky at the current phi (finalize); K0nc >= 1, or a K0nc path at the
      // shear limit with auto-calibrated cap, is refused and restored. Acts at once on the cap
      // calibration and on the stage-0 Poisson ratio (integrate3D). WP-282 G06: it sets the
      // user's K0nc, so the choice holds for later updates: a value > 0 stays fixed when phi
      // changes, <= 0 (auto) follows phi (recalibrateCapAndFinalize resets K0nc to it).
      params_.user_K0nc = (info.theDouble > 0.0) ? info.theDouble : -1.0;
      return recalibrateCapAndFinalize();
    case PID_SIGMAT:
      // sigma_t enters only p_cut in the return map: no finalize needed. Lowering it at a
      // committed state inside the old cutoff moves the stress at the next step (as lowering c).
      if (!(info.theDouble >= 0.0)) {
        opserr << "WARNING LadrunoHS (tag " << this->getTag() << "): sigmat wants sigma_t >= 0, got "
               << info.theDouble << "; refused, sigma_t stays " << params_.sigma_t << " (WP-282)\n";
        return this->refuseUpdate(parameterID);
      }
      params_.sigma_t = info.theDouble;
      return 0;
    case PID_PMINRATIO:
      if (!(info.theDouble > 0.0)) {
        opserr << "WARNING LadrunoHS (tag " << this->getTag() << "): pMinRatio wants ratio > 0, got "
               << info.theDouble << "; refused, pMinRatio stays " << params_.p_min_ratio
               << " (WP-282)\n";
        return this->refuseUpdate(parameterID);
      }
      params_.p_min_ratio = info.theDouble;   // finalize rebuilds p_min
      return recalibrateCapAndFinalize();
    case PID_RESET_SS:
      // 1 resets this point's small-strain history now, 0 is a no-op. Accepted silently on plain
      // HS and at stage 0 (H is unused there), so an -eleRange sweep over a mixed mesh stays quiet.
      if (info.theDouble == 0.0) return 0;
      if (info.theDouble == 1.0) {
        this->resetSmallStrainHistory();
        return 0;
      }
      opserr << "WARNING LadrunoHS (tag " << this->getTag()
             << "): resetSmallStrain wants 1 (reset now) or 0 (no-op), got " << info.theDouble
             << "; refused (WP-282)\n";
      return this->refuseUpdate(parameterID);
    // Ladruno WP-282 G06: Msf (SRF, strengthReductionFactor), phi-c strength reduction.
    case PID_MSF: return this->strengthReductionUpdate(info.theDouble);
    default: return -1;
  }
}

// Ladruno WP-282 (G04): a runtime initial-stress write at THIS Gauss point (setParameter /
// updateParameter ids 15-22; main thread only: ElementStateParameter::setDomain, Parameter::
// update). Stage 0 only (the material is linear elastic there, so the stress is all that needs
// re-seeding, and single-component writes are order-independent); the 0 -> 1 flip projects the
// written stress and seeds p_p / gamma_p (applyStageTransition). Acts on the COMMITTED state: an
// uncommitted trial is discarded. Values in the OpenSees sign convention (the `stress`
// response's); K0y / K0z take the point's own committed vertical stress. A refusal warns and
// returns -1 with the state untouched (plain setParameter discards the code, #1204).
int LadrunoHS::initialStressWrite(int parameterID, double value) {
  this->syncStageFromRegistry();   // a pending lazy flip first: stage_ must be current
  const char* tok = initialStressTokenName(parameterID);
  auto refuse = [this, tok, value, parameterID](const char* why) -> int {
    opserr << "WARNING LadrunoHS (tag " << this->getTag() << "): " << tok << " " << value << ": "
           << why << "; refused, the stress is unchanged (WP-282)\n";
    return this->refuseUpdate(parameterID);   // Ladruno WP-282 G06: counted
  };
  if (condense_)
    return refuse("initial-stress writes need ThreeDimensional, PlaneStrain or AxiSymmetric");
  if (stage_ != 0)
    return refuse("initial-stress writes are a stage-0 operation: write in stage 0, then "
                  "updateMaterialStage 1");
  if (!std::isfinite(value)) return refuse("an initial-stress write wants a finite value");
  const bool is3D = (dim_ == DIM_3D);
  double s[6];
  for (int i = 0; i < 6; ++i) s[i] = st_n_.sig[i];   // kernel sign: compression positive
  int vaxis = sig0_vaxis_;
  if (parameterID == 15 || parameterID == 16) {
    if (parameterID == 16 && !is3D)
      return refuse("K0z needs ThreeDimensional (the vertical axis of PlaneStrain and "
                    "AxiSymmetric is y: use K0y)");
    const int iv = (parameterID == 15) ? 1 : 2;     // the vertical axis
    const int ih = (parameterID == 15) ? 2 : 1;     // the second horizontal (the first is 0)
    // Ladruno WP-282 review (finding 1): the write names its axis; a different -vertical on the
    // material is a contradiction, refused rather than one of the two silently winning.
    if (params_.vertical_axis != 0 && params_.vertical_axis != iv)
      return refuse(iv == 1 ? "K0y names y as the vertical axis, but the material has -vertical 3 (z)"
                            : "K0z names z as the vertical axis, but the material has -vertical 2 (y)");
    const double sv = s[iv];
    if (sv < 0.0)
      return refuse("the vertical stress is tensile: write a compressive vertical stress first");
    if (value < 0.0)
      return refuse("K0y / K0z wants K0 > 0, or 0 for the PLAXIS overconsolidated K0");
    double sh = value * sv;
    if (value == 0.0) {
      // PLAXIS 2015 MMM section 2.9 (Eqs 2.48-2.50): sigma_p from OCR / POP, unloading along
      // nu_ur from the K0nc state at sigma_p.
      const double sp = std::max(params_.OCR * sv, sv + params_.pop);
      sh = params_.K0nc * sp - params_.nu_ur / (1.0 - params_.nu_ur) * (sp - sv);
      if (sh < 0.0) return refuse("auto K0 is negative for this nu_ur/OCR, give K0 explicitly");
    }
    s[0]  = sh;
    s[ih] = sh;
    s[3] = s[4] = s[5] = 0.0;
    vaxis = iv;
  } else {
    const int k = parameterID - 17;                 // 0..5: 11 22 33 12 23 13
    if (!is3D && k > 3)
      return refuse("needs ThreeDimensional (PlaneStrain and AxiSymmetric have no 23 / 13 shear)");
    if (k < 3 && value > 0.0)
      return refuse("a normal component wants a compressive normal stress <= 0 (OpenSees sign), "
                    "as -sig03");
    s[k] = -value;
  }
  // Commit the write: committed and trial stress, a fresh trial, the start state for
  // revertToStart (sig0_comp_ keeps all six components), and the projection mark. p_p and
  // gamma_p are not re-seeded (stage 0 does not read them; the flip seeds them), nor is the
  // stage-0 tangent (it does not depend on the stress).
  for (int i = 0; i < 6; ++i) {
    st_n_.sig[i]       = s[i];
    sig0_comp_[i]      = s[i];
    sig_impl_trial_[i] = s[i];
    dsig_p_n_[i]       = 0.0;
    dsig_p_trial_[i]   = 0.0;
    for (int j = 0; j < 6; ++j) Dtan_[i][j] = Dtan_n_[i][j];
  }
  st_trial_     = st_n_;
  regime_trial_ = regime_n_;
  refused_      = false;
  has_sig0_     = true;
  sig0_written_ = true;
  sig0_vaxis_   = vaxis;
  return 0;
}

bool LadrunoHS::isInitialStressToken(const char* s) {   // Ladruno WP-282 (G04)
  return initialStressTokenId(s) > 0;
}

void LadrunoHS::Print(OPS_Stream& s, int) {
  this->syncStageFromRegistry();
  s << "LadrunoHS Material (tag: " << this->getTag() << ", type: " << this->getType() << ")" << endln;
  s << "  E50_ref=" << params_.E50_ref << " Eoed_ref=" << params_.Eoed_ref
    << " Eur_ref=" << params_.Eur_ref << " m=" << params_.m << endln;
  s << "  c=" << params_.c << " phi=" << params_.phi_deg << " psi=" << params_.psi_deg
    << " Rf=" << params_.Rf << " K0nc=" << params_.K0nc
    << (params_.user_K0nc > 0.0 ? " (user)" : " (auto)") << endln;   // Ladruno WP-282 G06
  if (srf_state_ == 1)   // Ladruno WP-282 G06
    s << "  strength reduction: Msf=" << srf_factor_ << " (refs phi=" << srf_phi_ref_
      << " c=" << srf_c_ref_ << " psi=" << srf_psi_ref_ << " sigma_t=" << srf_sigt_ref_
      << "; cap and K0nc frozen)" << endln;
  else if (srf_state_ == -1)
    s << "  strength reduction: restored from a database mid-reduction (Msf refused)" << endln;
  // Ladruno WP-282 (G19): the other runtime-settable values, so an update shows in printModel
  s << "  nu_ur=" << params_.nu_ur << " p_ref=" << params_.p_ref << " sigma_t=" << params_.sigma_t
    << " pMinRatio=" << params_.p_min_ratio << " stage=" << stage_ << endln;
  s << "  lodeShape=" << (params_.lode_shape == LODE_MN ? "mn" : "mc")
    << " stiffStress=" << (params_.stiff_stress == STIFF_MEAN_P ? "p" : "sigma3")
    << " alpha_cap=" << params_.alpha_cap << " beta_cap=" << params_.beta_cap << endln;
  // Ladruno WP-282 (G03)
  s << "  OCR=" << params_.OCR << " POP=" << params_.pop << " ocrPath="
    << (params_.ocr_path == OCR_PATH_RADIAL ? "radial (FLAC3D-like: p_p = max(OCR, 1 + POP/sigma_1) p_eq, no shear memory)"
        : params_.ocr_path == OCR_PATH_AUTO_ISO
            ? "auto (at this isotropic -sig0/-sig03 start p_p = max(OCR p_eq, p_eq + POP), as before "
              "WP-282; k0nc at the stage 0->1 flip)"
            : "k0nc (PLAXIS: sigma_p = max(OCR sigma_v, sigma_v + POP) on the K0nc line)")
    // Ladruno WP-282 review (finding 1): the axis of sigma_v on the K0nc line
    << " vertical=" << (params_.vertical_axis == 1 ? "y" : params_.vertical_axis == 2 ? "z"
                        : "none (sigma_v = sigma_1 unless a K0y / K0z write names it)")
    << endln;
  if (params_.use_small_strain) {
    s << "  HSsmall: G0_ref=" << params_.G0_ref << " gamma_07=" << params_.gamma_07 << endln;
  }
  if (params_.substep_exp > 0)   // Ladruno WP-285 (G14)
    s << "  substep tol 1e-" << params_.substep_exp << " (modified Euler on the stiffness scale)" << endln;
  if (implexClock_.mode == LadrunoImplexClock::PSEUDO)   // Ladruno WP-291 (G16)
    s << "  implex clock pseudo (correction scaled by f = dt/dt_n, no cap)" << endln;
}

// ===========================================================================
//  Recordable Responses
// ===========================================================================
Response* LadrunoHS::setResponse(const char** argv, int argc, OPS_Stream& s) {
  if (argc < 1) return NDMaterial::setResponse(argv, argc, s);
  const char* a = argv[0];

  if (std::strcmp(a, "stress") == 0 || std::strcmp(a, "stresses") == 0)
    return new MaterialResponse(this, 1, this->getStress());
  if (std::strcmp(a, "strain") == 0 || std::strcmp(a, "strains") == 0)
    return new MaterialResponse(this, 2, this->getStrain());
  if (std::strcmp(a, "tangent") == 0 || std::strcmp(a, "Tangent") == 0)
    return new MaterialResponse(this, 3, this->getTangent());
  if (std::strcmp(a, "state") == 0 || std::strcmp(a, "internal") == 0)
    return new MaterialResponse(this, 4, Vector(7));
  if (std::strcmp(a, "plasticShearStrain") == 0 ||
      std::strcmp(a, "plasticStrain") == 0 ||
      std::strcmp(a, "gamma_p") == 0 ||
      std::strcmp(a, "gammap") == 0)
    return new MaterialResponse(this, 5, Vector(1));
  if (std::strcmp(a, "preconsolidationPressure") == 0 ||
      std::strcmp(a, "p_p") == 0 ||
      std::strcmp(a, "pp") == 0)
    return new MaterialResponse(this, 6, Vector(1));
  if (std::strcmp(a, "voidRatio") == 0 ||
      std::strcmp(a, "void_ratio") == 0 ||
      std::strcmp(a, "e") == 0)
    return new MaterialResponse(this, 7, Vector(1));
  if (std::strcmp(a, "regime") == 0 || std::strcmp(a, "activeSurface") == 0)
    return new MaterialResponse(this, 8, Vector(1));
  if (std::strcmp(a, "capParams") == 0 || std::strcmp(a, "alphaCap") == 0)
    return new MaterialResponse(this, 9, Vector(2));
  if (std::strcmp(a, "G_sec") == 0 || std::strcmp(a, "Gsec") == 0)
    return new MaterialResponse(this, 10, Vector(1));
  if (std::strcmp(a, "G_tan") == 0 || std::strcmp(a, "Gtan") == 0)
    return new MaterialResponse(this, 11, Vector(1));
  if (std::strcmp(a, "smallStrainModulus") == 0)
    return new MaterialResponse(this, 12, Vector(2));
  if (std::strcmp(a, "tangentMode") == 0)   // Ladruno WP-274: 1 = -cornerSens dual
    return new MaterialResponse(this, 13, Vector(1));
  if (std::strcmp(a, "implexError") == 0)   // Ladruno WP-260c2: getImplexError() of the last commit
    return new MaterialResponse(this, 14, Vector(1));
  // Ladruno WP-282 G06 (response 14 is PR #1233's implexError):
  //   K0nc               the resolved K0nc (the cap calibration's and the stage-0 Poisson ratio's);
  //   updateRefusals     [count, last refused setParameter id] of this point's refused updates;
  //   strengthReduction  [state (0 off, 1 Msf active, -1 restored mid-reduction), F (1 unless
  //                      active), phi, c, psi, sigma_t, K0nc]; alias srf.
  if (std::strcmp(a, "K0nc") == 0)
    return new MaterialResponse(this, 15, Vector(1));
  if (std::strcmp(a, "updateRefusals") == 0)
    return new MaterialResponse(this, 16, Vector(2));
  if (std::strcmp(a, "strengthReduction") == 0 || std::strcmp(a, "srf") == 0)
    return new MaterialResponse(this, 17, Vector(7));
  // Ladruno WP-285 (G14): substepStats = [accepted, rejected, refused at dT_min (0/1; review round 1:
  // the error test failed at the minimum substep refuses the call, never force-accepted), projected,
  // tangent_fallback]
  // of this point's last trial call (all 0 without -substep, and at stage 0).
  if (std::strcmp(a, "substepStats") == 0)
    return new MaterialResponse(this, 18, Vector(5));
  // Ladruno WP-291 (G16): implexClock = [mode (0 step, 1 pseudo), f of the last stage-1 IMPL-EX trial
  // (1 in step mode, at stage 0, without -implex), dt recorded at the last commit].
  if (std::strcmp(a, "implexClock") == 0)
    return new MaterialResponse(this, 19, Vector(3));

  return NDMaterial::setResponse(argv, argc, s);
}

int LadrunoHS::getResponse(int responseID, Information& matInfo) {
  this->syncStageFromRegistry();
  auto evalSmallStrainModuli = [this](double& G_sec_out, double& G_tan_out) {
    const double* sig_ref = st_n_.sig;
    double norm_sig = 0.0;
    for (int i = 0; i < 6; ++i) norm_sig += sig_ref[i] * sig_ref[i];
    if (norm_sig <= 1.0e-24) {
      sig_ref = st_trial_.sig;
      norm_sig = 0.0;
      for (int i = 0; i < 6; ++i) norm_sig += sig_ref[i] * sig_ref[i];
    }
    double s_ref = 1.0;
    if (norm_sig > 1.0e-24) {
      double p_n = 0.0, q_n = 0.0, x_n = 1.0, Th_n = 1.0, dTh_dx_n = 0.0;
      double k3_n = 1.0 / 3.0, dk3_dx_n = 0.0, Th_sig_n = 1.0, dTh_sig_dx_n = 0.0;
      double dq[6], dTh[6];
      invariants_and_lode_grad(params_, sig_ref, p_n, q_n, x_n, Th_n, dq, dTh);
      lode_factors_and_derivs(params_, x_n, Th_n, dTh_dx_n, k3_n, dk3_dx_n, Th_sig_n, dTh_sig_dx_n);
      double ds1 = 0.0, ds2 = 0.0;
      stiffness_scale_and_derivs(params_, p_n, q_n, s_ref, ds1, ds2, k3_n);
    }
    double Gur = params_.Gur_ref * s_ref;
    if (!params_.use_small_strain || params_.G0_ref <= params_.Gur_ref) {
      G_sec_out = Gur;
      G_tan_out = Gur;
      return;
    }
    double G0 = params_.G0_ref * s_ref;
    double sum_H_sq = 0.0;
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        sum_H_sq += st_trial_.H_hist[i][j] * st_trial_.H_hist[i][j];
    double gam_cur = std::sqrt(std::max(0.0, 2.0 * sum_H_sq));
    double m_fac   = st_trial_.is_virgin ? 1.0 : 2.0;
    double c_h     = 0.385 / (m_fac * std::max(1.0e-12, params_.gamma_07));
    double phi_val = 0.0;
    phi_hssmall_integral(G0, Gur, c_h, gam_cur, phi_val, G_tan_out);

    double deps_sq = 0.0;
    for (int i = 0; i < 6; ++i) {
      double d = st_trial_.eps[i] - st_n_.eps[i];
      deps_sq += d * d;
    }
    if (deps_sq > 1.0e-30) {
      double e_dev_tmp[3][3], H_tmp[3][3], C_e_tmp[6][6], dGe_tmp[6];
      bool virgin_tmp = st_n_.is_virgin;
      hssmall_predictor(
          params_, st_n_, st_trial_.eps, s_ref, G_sec_out,
          e_dev_tmp, H_tmp, virgin_tmp, C_e_tmp, dGe_tmp);
    } else {
      G_sec_out = (gam_cur > 1.0e-15) ? std::max(Gur, std::min(G0, phi_val / gam_cur)) : G0;
    }
  };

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
    case 4:
      if (matInfo.theVector) {
        Vector& v = *(matInfo.theVector);
        double p_mean = 0.0, q = 0.0, x_sin3 = 1.0, Theta = 1.0;
        double dq[6], dTh[6];
        invariants_and_lode_grad(params_, st_trial_.sig, p_mean, q, x_sin3, Theta, dq, dTh);
        v(0) = p_mean;
        v(1) = q;
        v(2) = Theta * q;
        v(3) = st_trial_.gamma_p;
        v(4) = st_trial_.p_p;
        v(5) = st_trial_.void_ratio;
        v(6) = static_cast<double>(regime_trial_);
      }
      return 0;
    case 5:
      if (matInfo.theVector) (*(matInfo.theVector))(0) = st_trial_.gamma_p;
      return 0;
    case 6:
      if (matInfo.theVector) (*(matInfo.theVector))(0) = st_trial_.p_p;
      return 0;
    case 7:
      if (matInfo.theVector) (*(matInfo.theVector))(0) = st_trial_.void_ratio;
      return 0;
    case 8:
      if (matInfo.theVector) (*(matInfo.theVector))(0) = static_cast<double>(regime_trial_);
      return 0;
    case 9:
      if (matInfo.theVector) {
        (*(matInfo.theVector))(0) = params_.alpha_cap;
        (*(matInfo.theVector))(1) = params_.beta_cap;
      }
      return 0;
    case 10:
      if (matInfo.theVector) {
        double G_sec = 0.0, G_tan = 0.0;
        evalSmallStrainModuli(G_sec, G_tan);
        (*(matInfo.theVector))(0) = G_sec;
      }
      return 0;
    case 11:
      if (matInfo.theVector) {
        double G_sec = 0.0, G_tan = 0.0;
        evalSmallStrainModuli(G_sec, G_tan);
        (*(matInfo.theVector))(0) = G_tan;
      }
      return 0;
    case 12:
      if (matInfo.theVector) {
        double G_sec = 0.0, G_tan = 0.0;
        evalSmallStrainModuli(G_sec, G_tan);
        (*(matInfo.theVector))(0) = G_sec;
        (*(matInfo.theVector))(1) = G_tan;
      }
      return 0;
    case 13:   // Ladruno WP-274
      if (matInfo.theVector)
        (*(matInfo.theVector))(0) = (params_.corner_sens == CORNER_SENS_DUAL) ? 1.0 : 0.0;
      return 0;
    case 14:   // Ladruno WP-260c2
      if (matInfo.theVector) (*(matInfo.theVector))(0) = implexError_;
      return 0;
    case 15:   // Ladruno WP-282 G06
      if (matInfo.theVector) (*(matInfo.theVector))(0) = params_.K0nc;
      return 0;
    case 16:   // Ladruno WP-282 G06
      if (matInfo.theVector) {
        (*(matInfo.theVector))(0) = static_cast<double>(nUpdateRefusals_);
        (*(matInfo.theVector))(1) = static_cast<double>(lastRefusedParam_);
      }
      return 0;
    case 17:   // Ladruno WP-282 G06
      if (matInfo.theVector) {
        Vector& v = *(matInfo.theVector);
        v(0) = static_cast<double>(srf_state_);
        v(1) = (srf_state_ == 1) ? srf_factor_ : 1.0;
        v(2) = params_.phi_deg;
        v(3) = params_.c;
        v(4) = params_.psi_deg;
        v(5) = params_.sigma_t;
        v(6) = params_.K0nc;
      }
      return 0;
    case 18:   // Ladruno WP-285 (G14)
      if (matInfo.theVector) {
        Vector& v = *(matInfo.theVector);
        v(0) = static_cast<double>(substepInfo_.accepted);
        v(1) = static_cast<double>(substepInfo_.rejected);
        v(2) = static_cast<double>(substepInfo_.min_refused);
        v(3) = static_cast<double>(substepInfo_.projected);
        v(4) = static_cast<double>(substepInfo_.tangent_fallback);
      }
      return 0;
    case 19:   // Ladruno WP-291 (G16)
      if (matInfo.theVector) {
        Vector& v = *(matInfo.theVector);
        v(0) = (implexClock_.mode == LadrunoImplexClock::PSEUDO) ? 1.0 : 0.0;
        v(1) = implexFactor_;
        v(2) = implexDtCommit_;
      }
      return 0;
    default:
      return -1;
  }
}
