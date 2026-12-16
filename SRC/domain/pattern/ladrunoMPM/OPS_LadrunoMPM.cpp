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

// Authors: Nicolas Mora Bowen, Guppi (Ladruno)
// Created: 11/2026
//
// OPS_LadrunoMPM — the `mpm` command (WP-232 slice 1, mode F). One row of
// SRC/interpreter/LadrunoCommandTable.h; the shared entry reads its arguments
// through the elementAPI cursor, so the same code serves Python (opensees.pyd)
// and both Tcl engines (classic Tcl bridges here through
// OPS_ResetInputNoBuilder, the pattern of the WP-127 replay command). It needs
// no engine state: mode F has no Analysis object.
//
//   mpm grid <tag> -origin <x0..> -h <h> -cells <n..> [-basis gimp|linear|bspline2|bspline3]
//   mpm body <bodyId> box <lo..> <hi..> -ppc <n> -mat <matTag> -rho <rho>
//   mpm body <bodyId> disc <cx> <cy> <R> -ppc ... (2D) | ball <cx> <cy> <cz> <R> ... (3D)
//   mpm particles -file <path>           load a Contract-1 particle set (232a), path as given
//   mpm units <L> <F> <T> [-system <id>]  units Contract 2 carries when no set declared them
//   mpm output <path> [-every N | -dt dt] [-fields F..] [-compress k] [-flush s] | -close
//                                         the .ladruno particle group (232a contract 2)
//   mpm shift <body> <dx..>              translate a seeded body (before the first step)
//   mpm particle <id> <body> <matTag> <rho> <V0> -x <..> -lp <..> [-v <..>] [-s <nv>]
//   mpm velocity <body> uniform <v..> | sine <comp> <axis> <v0> <beta> <xref>
//   mpm stress <body> uniform <nv values> | geostatic <yTop> <rho> <g> <K0>   (2D)
//   mpm fix <face> <components>          face xmin..zmax, components a string over xyz
//   mpm wall <face> <mu>                  stationary Coulomb wall
//   mpm contact <bodyA> <bodyB> -mu <mu> | -clear   WP-232m: a frictional contact row between
//                                         two bodies (mode F; tests/mpm_contact_interface.md)
//   mpm gravity <g..>
//   mpm timeSeries <tsTag>                load factor of the body force (default 1)
//   mpm damping local <alpha>
//   mpm flip <alphaF> | mpm massCutoff <c> | mpm safety <s>
//   mpm criticalTimeStep                  -> dt_c
//   mpm analyze <nSteps> <dt>             -> 0
//   mpm reset
//   mpm info <numParticles|epoch|time|summary>  summary: [mass, momentum.., max |v|, KE]
//   mpm particleData <field>              -> flat list over particles in storage order;
//        field: id body mat m V0 V x v a lp F R sig sigHat epsHat sig0
//   mpm debug shape <x..> -lp <lp..>      -> [node S dS..]* (interface Q4)
//   mpm debug shape <x..> [-lp <..>] -folded  -> [node (S'_a dS'_a..)_a]* (WP-232i B5, B8)
//   mpm debug shape1d <h> <lp> <r> [-basis b]  -> S dS (default gimp)
//   mpm debug activeNodes                 -> sorted active node ids at the committed state
//   mpm debug injectRefusal | staleRefusal | aborted   W17 test hooks (a refusal at the next
//                                         particle commit; a stale WP-99 count; the abort latch)
//   mpm debug threads                     -> [transfer-loop threads, material-loop threads] of the
//                                         last mode-F step (WP-253; 1 1 when serial)
//   mpm debug failTrial|failCommit <id ..> | off   WP-253: those particles' trial fails / commit
//                                         refuses at every step, until off
//   mpm debug quietSpan                   -> 1 when the OpenMP quiet span can act (libiomp)
//   mpm debug contact [rows | nodes | grid | record on|off]   WP-232m: the 16 contact tallies,
//                                         the rows, the last attempt's C0 dumps (§7)
//
// Mode A (WP-232f, tests/mpm_implicit_interface.md §5):
//   mpm mode explicit|implicit|quasiStatic
//   mpm gridvel <name> box <lo..> <hi..> v <value|free ..> [start <t0>] [track <axis>]
//   mpm condForce <name>                  -> ndm doubles at the last accepted step
//   mpm pforce <body> box <lo..> <hi..> <f..>   -> count
//   mpm emptyNodes exclude | renormalize | ghost <gamma>
//   mpm cut <factor> <maxCuts>  |  mpm tagBase <nodeBase> <eleBase>  |  mpm rayleigh <alphaM> <betaK>
//   mpm info g2p|acceptedSteps|retries|domainChanges|connectivityChanges|gridNodes|mode
//   mpm info dtHistory | gridNodeTags     -> lists
//   mpm debug failAttempt <k> [<attempts>] | reseed default|always|skip
// WP-232k (tests/mpm_soil_interface.md):
//   mpm stage <matTag> <s>                the one stage walk over every particle material of
//                                         the tag (SANISAND 0/1, HS 0/1, DruckerPrager 0/1/2);
//                                         s goes through unchanged (D7-D9)
//   mpm gridvel ... [translate <axis>] [profile <t0> <Tr> <t1>]   (D17; mode F too, D18)
//   mpm particleData sigZZ                sigma_zz per particle (D16)
//   mpm particleResponse [-size] <args..> a material response per particle, flat (D16)
//   mpm info materials                    [tag classTag scheme implex stage count] per tag
// WP-232i (tests/mpm_bspline_interface.md):
//   mpm info basis                        -> 0 gimp, 1 linear, 2 bspline2, 3 bspline3
//   mpm particleBodyForce <ndm*N doubles> | -clear   body force per unit mass, storage order,
//                                         not scaled by the load factor (B11)
//   mpm particleVelocity <ndm*N doubles>  initial velocity, storage order (B12)
// `mpm analyze` in mode A needs the user's analysis: the engine bridges hand it
// in through OPS_LadrunoMPMWithAnalysis (classic Tcl: commands.cpp; Python /
// DL Tcl: OPS_LadrunoMPMDL in OpenSeesCommands.cpp).
//
// Refused in OpenSeesSP / OpenSeesMP (ADR 232 §5.1, v1).

#include "LadrunoMPMPattern.h"

#include <Domain.h>
#include <LoadPattern.h>
#include <TimeSeries.h>
#include <elementAPI.h>
#include <LadrunoThreads.h>
#include <OPS_Globals.h>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <string.h>
#include <string>
#include <vector>

extern TimeSeries *OPS_getTimeSeries(int tag);

namespace {

// The analysis of the engine whose bridge is running this command (WP-232f).
const LadrunoMPMAnalysisRefs *g_refs = 0;

int fail(const std::string &msg)
{
  opserr << "WARNING mpm " << msg.c_str() << "\n";
  return -1;
}

bool readDoubles(int n, double *out)
{
  if (OPS_GetNumRemainingInputArgs() < n) return false;
  int num = n;
  return OPS_GetDoubleInput(&num, out) == 0;
}

bool readInt(int &out)
{
  if (OPS_GetNumRemainingInputArgs() < 1) return false;
  int num = 1;
  return OPS_GetIntInput(&num, &out) == 0;
}

int outDoubles(std::vector<double> &v)
{
  int n = (int)v.size();
  if (n == 0) {
    double z = 0.0;
    int zero = 0;
    return OPS_SetDoubleOutput(&zero, &z, false);
  }
  return OPS_SetDoubleOutput(&n, v.data(), false);
}

int outDouble(double x)
{
  int one = 1;
  return OPS_SetDoubleOutput(&one, &x, true);
}

int outInt(int x)
{
  int one = 1;
  return OPS_SetIntOutput(&one, &x, true);
}

LadrunoMPMPattern *host(Domain *dom, const char *sub)
{
  LadrunoMPMPattern *h = ladrunoMPMFindHost(dom);
  if (h == 0)
    opserr << "WARNING mpm " << sub << " -- no MPM grid: run `mpm grid <tag> ...` first\n";
  return h;
}

// mpm grid <tag> -origin .. -h .. -cells .. [-basis gimp|linear|bspline2|bspline3]
int cmdGrid(Domain *dom)
{
  int tag;
  if (!readInt(tag))
    return fail("grid <tag> -origin <x0..> -h <h> -cells <n..> [-basis gimp|linear|bspline2|bspline3]");
  if (ladrunoMPMFindHost(dom) != 0) return fail("grid -- this Domain already has an MPM grid (v1: one per Domain)");
  if (dom->getLoadPattern(tag) != 0) return fail("grid -- a load pattern with tag " + std::to_string(tag) + " exists");
  const int ndm = OPS_GetNDM();
  if (ndm != 2 && ndm != 3) return fail("grid -- the model must be ndm 2 (plane strain) or 3");
  double x0[3] = {0, 0, 0}, h = 0.0;
  int n[3] = {0, 0, 0};
  bool haveO = false, haveH = false, haveN = false;
  ladruno_mpm::Basis basis = ladruno_mpm::BASIS_GIMP;
  while (OPS_GetNumRemainingInputArgs() > 0) {
    const char *opt = OPS_GetString();
    if (strcmp(opt, "-origin") == 0) {
      if (!readDoubles(ndm, x0)) return fail("grid -origin needs " + std::to_string(ndm) + " values");
      haveO = true;
    } else if (strcmp(opt, "-h") == 0) {
      if (!readDoubles(1, &h)) return fail("grid -h needs a value");
      haveH = true;
    } else if (strcmp(opt, "-cells") == 0) {
      int num = ndm;
      if (OPS_GetNumRemainingInputArgs() < ndm || OPS_GetIntInput(&num, n) != 0)
        return fail("grid -cells needs " + std::to_string(ndm) + " integers");
      haveN = true;
    } else if (strcmp(opt, "-basis") == 0) {
      const char *b = OPS_GetNumRemainingInputArgs() > 0 ? OPS_GetString() : "";
      if (!ladruno_mpm::basisFromName(b, basis))
        return fail("grid -basis must be gimp, linear, bspline2 or bspline3");
    } else {
      return fail(std::string("grid -- unknown option '") + opt + "'");
    }
  }
  if (!haveO || !haveH || !haveN) return fail("grid needs -origin, -h and -cells");
  // WP-232i B3: a ghost's image must be a node off its own face
  if (ladruno_mpm::isBSpline(basis))
    for (int d = 0; d < ndm; d++)
      if (n[d] < 2) return fail("grid -- a B-spline grid needs at least 2 cells on every axis");
  LadrunoMPMPattern *p = new LadrunoMPMPattern(tag);
  std::string err;
  if (!p->engine().setGrid(ndm, x0, h, n, err)) {
    delete p;
    return fail("grid -- " + err);
  }
  p->engine().par.basis = basis;
  if (!dom->addLoadPattern(p)) {
    delete p;
    return fail("grid -- could not add the MPM host to the Domain");
  }
  return 0;
}

// -ppc n -mat tag -rho rho
bool readBodyOptions(int &ppc, int &mat, double &rho)
{
  ppc = 0; mat = 0; rho = 0.0;
  bool a = false, b = false, c = false;
  while (OPS_GetNumRemainingInputArgs() > 0) {
    const char *opt = OPS_GetString();
    if (strcmp(opt, "-ppc") == 0) a = readInt(ppc);
    else if (strcmp(opt, "-mat") == 0) b = readInt(mat);
    else if (strcmp(opt, "-rho") == 0) c = readDoubles(1, &rho);
    else { opserr << "WARNING mpm body -- unknown option '" << opt << "'\n"; return false; }
  }
  return a && b && c;
}

int cmdBody(LadrunoMPMPattern *h)
{
  const int nd = h->engine().ndm();
  int body;
  if (!readInt(body) || OPS_GetNumRemainingInputArgs() < 1)
    return fail("body <bodyId> box|disc|ball <geometry> -ppc <n> -mat <matTag> -rho <rho>");
  const char *shp = OPS_GetString();
  int shape, ng;
  if (strcmp(shp, "box") == 0) { shape = 0; ng = 2 * nd; }
  else if (strcmp(shp, "disc") == 0) { shape = 1; ng = 3; }
  else if (strcmp(shp, "ball") == 0) { shape = 2; ng = 4; }
  else return fail(std::string("body -- unknown shape '") + shp + "' (box, disc, ball)");
  double geom[6];
  if (!readDoubles(ng, geom)) return fail("body -- " + std::to_string(ng) + " geometry values expected");
  int ppc, mat;
  double rho;
  if (!readBodyOptions(ppc, mat, rho)) return fail("body needs -ppc <n> -mat <matTag> -rho <rho>");
  std::string err;
  const int n = h->seedBody(shape, geom, ppc, body, mat, rho, err);
  if (n < 0) return fail("body -- " + err);
  return outInt(n);
}

// particle <id> <body> <mat> <rho> <V0> -x .. -lp .. [-v ..] [-s ..]
int cmdParticle(LadrunoMPMPattern *h)
{
  const int nd = h->engine().ndm(), nv = h->engine().nv();
  double idd;
  int body, mat;
  double rv[2];
  if (!readDoubles(1, &idd) || !readInt(body) || !readInt(mat) || !readDoubles(2, rv))
    return fail("particle <id> <body> <matTag> <rho> <V0> -x <..> -lp <..> [-v <..>] [-s <..>]");
  if (idd != std::floor(idd)) return fail("particle -- the id must be an integer");
  double x[3], lp[3], v[3] = {0, 0, 0}, s[6] = {0, 0, 0, 0, 0, 0};
  bool hx = false, hl = false;
  while (OPS_GetNumRemainingInputArgs() > 0) {
    const char *opt = OPS_GetString();
    if (strcmp(opt, "-x") == 0) hx = readDoubles(nd, x);
    else if (strcmp(opt, "-lp") == 0) hl = readDoubles(nd, lp);
    else if (strcmp(opt, "-v") == 0) { if (!readDoubles(nd, v)) return fail("particle -v needs ndm values"); }
    else if (strcmp(opt, "-s") == 0) { if (!readDoubles(nv, s)) return fail("particle -s needs " + std::to_string(nv) + " values"); }
    else return fail(std::string("particle -- unknown option '") + opt + "'");
  }
  if (!hx || !hl) return fail("particle needs -x and -lp");
  std::string err;
  if (h->addParticle((int64_t)idd, body, mat, rv[0], rv[1], x, lp, v, s, err) < 0)
    return fail("particle -- " + err);
  return 0;
}

int cmdVelocity(LadrunoMPMPattern *h)
{
  const int nd = h->engine().ndm();
  int body;
  if (!readInt(body) || OPS_GetNumRemainingInputArgs() < 1)
    return fail("velocity <body> uniform <v..> | sine <comp> <axis> <v0> <beta> <xref>");
  const char *kind = OPS_GetString();
  std::string err;
  int n;
  if (strcmp(kind, "uniform") == 0) {
    double v[3];
    if (!readDoubles(nd, v)) return fail("velocity uniform needs ndm values");
    n = h->setBodyVelocity(body, v, err);
  } else if (strcmp(kind, "sine") == 0) {
    if (OPS_GetNumRemainingInputArgs() < 5) return fail("velocity sine <comp> <axis> <v0> <beta> <xref>");
    std::string comp = OPS_GetString(), axis = OPS_GetString();
    double a[3];
    if (!readDoubles(3, a)) return fail("velocity sine <comp> <axis> <v0> <beta> <xref>");
    const int c = comp.empty() ? -1 : comp[0] - 'x', ax = axis.empty() ? -1 : axis[0] - 'x';
    n = h->setBodyVelocitySine(body, c, ax, a[0], a[1], a[2], err);
  } else {
    return fail(std::string("velocity -- unknown kind '") + kind + "'");
  }
  if (n < 0) return fail("velocity -- " + err);
  return outInt(n);
}

int cmdStress(LadrunoMPMPattern *h)
{
  const int nv = h->engine().nv();
  int body;
  if (!readInt(body) || OPS_GetNumRemainingInputArgs() < 1)
    return fail("stress <body> uniform <nv values> | geostatic <yTop> <rho> <g> <K0>");
  const char *kind = OPS_GetString();
  std::string err;
  int n;
  if (strcmp(kind, "uniform") == 0) {
    std::vector<double> s(nv);
    if (!readDoubles(nv, s.data())) return fail("stress uniform needs " + std::to_string(nv) + " values");
    n = h->setBodyStress(body, s, err);
  } else if (strcmp(kind, "geostatic") == 0) {
    double a[4];
    if (!readDoubles(4, a)) return fail("stress geostatic <yTop> <rho> <g> <K0>");
    n = h->setBodyStressGeostatic(body, a[0], a[1], a[2], a[3], err);
  } else {
    return fail(std::string("stress -- unknown kind '") + kind + "'");
  }
  if (n < 0) return fail("stress -- " + err);
  return outInt(n);
}

int cmdFix(LadrunoMPMPattern *h, bool wall)
{
  const int nd = h->engine().ndm();
  if (OPS_GetNumRemainingInputArgs() < 2)
    return fail(wall ? "wall <face> <mu>" : "fix <face> <components>");
  const int f = ladruno_mpm::faceIndex(OPS_GetString());
  if (f < 0 || f >= 2 * nd) return fail("-- the face must be xmin, xmax, ymin, ymax[, zmin, zmax]");
  if (wall) {
    double mu;
    if (!readDoubles(1, &mu) || mu < 0.0) return fail("wall -- mu must be >= 0");
    h->engine().fc.wallMu[f] = mu;
    return 0;
  }
  const std::string comps = OPS_GetString();
  unsigned mask = 0;
  for (char c : comps) {
    const int a = c - 'x';
    if (a < 0 || a >= nd) return fail("fix -- components are a string over x, y[, z]");
    mask |= 1u << a;
  }
  h->engine().fc.fixMask[f] |= mask;
  return 0;
}

// WP-232m (tests/mpm_contact_interface.md §2): mpm contact <bodyA> <bodyB> -mu <mu> | -clear.
// One row per unordered pair, stored (min, max); a repeated pair replaces mu. Nothing is stored
// on a refusal.
// The next argument as text; "" when it is not a string (the Python interpreter's
// OPS_GetString returns null for a number) or when none is left.
std::string nextText()
{
  if (OPS_GetNumRemainingInputArgs() < 1) return std::string();
  const char *s = OPS_GetString();
  return s != 0 ? std::string(s) : std::string();
}

int cmdContact(LadrunoMPMPattern *h)
{
  const char *usage = "contact <bodyA> <bodyB> -mu <mu> | -clear";
  ladruno_mpm::Engine &E = h->engine();
  if (OPS_GetNumRemainingInputArgs() < 1) return fail(usage);
  const std::string first = nextText();
  if (first == "-clear") {
    if (OPS_GetNumRemainingInputArgs() > 0)
      return fail("contact -- unknown option '" + nextText() + "'");
    E.contact.clear();
    E.ctRefused = false;                 // the K6 / K6a step suffix belongs to a row
    return 0;
  }
  if (!first.empty() && first[0] == '-' &&
      !(first.size() > 1 && std::isdigit((unsigned char)first[1])))
    return fail("contact -- unknown option '" + first + "'");
  OPS_ResetCurrentInputArg(-1);
  int A, B;
  if (!readInt(A) || !readInt(B)) return fail(usage);
  bool haveMu = false;
  double mu = 0.0;
  while (OPS_GetNumRemainingInputArgs() > 0) {
    const std::string opt = nextText();
    if (opt == "-mu") {
      if (!readDoubles(1, &mu)) return fail(usage);
      haveMu = true;
    } else if (opt.empty()) {              // Python hands a number as no string: a stray value
      return fail(usage);
    } else {
      return fail("contact -- unknown option '" + opt + "'");
    }
  }
  if (!haveMu) return fail(usage);
  // the refusal order of §2.2: an unknown body, then A = B, then mu
  for (int bb : {A, B}) {
    bool known = false;
    for (int pb : E.P.body)
      if (pb == bb) { known = true; break; }
    if (!known)
      return fail("contact -- body " + std::to_string(bb) +
                  " is unknown: no particle carries it (seed, add or load the body first)");
  }
  if (A == B)
    return fail("contact -- body " + std::to_string(A) +
                " is paired with itself: a contact row joins two different bodies");
  if (!std::isfinite(mu) || mu < 0.0) return fail("contact -- -mu must be a finite number >= 0");
  E.contact[std::make_pair(std::min(A, B), std::max(A, B))] = mu;
  return 0;
}

// WP-232m (§7): the double-valued `mpm debug contact [rows | nodes | grid]`. which = "" for the
// 16 tallies (index 15 nGapOpen, Amendment 1). Returns false for an unknown sub-query.
bool contactDebugQuery(const ladruno_mpm::Engine &E, const std::string &which, std::vector<double> &out)
{
  out.clear();
  if (which.empty()) { E.contactQuery(out); return true; }
  if (which == "rows") {
    for (const auto &r : E.contact) {
      out.push_back(r.first.first);
      out.push_back(r.first.second);
      out.push_back(r.second);
    }
    return true;
  }
  if (which == "nodes") { out = E.contactNodesDump; return true; }
  if (which == "grid") { out = E.contactGridDump; return true; }
  return false;
}

// WP-232l (tests/mpm_twophase_interface.md P1): LadrunoUP's flags and defaults, unknown flags
// fatal. mpm twoPhase <body> -Kf <Kf> -poro <n> -rhoF <rf> (-perm <k..> | -permH <k..> -gammaW <gw>)
//   [-alpha <a>] [-Ks <Ks>] [-stab auto [<a0>] | off | <alpha>] [-fluidBody <b..>] [-dynSeepage off]
int cmdTwoPhase(LadrunoMPMPattern *h)
{
  const int nd = h->engine().ndm();
  const char *usage = "twoPhase <body> -Kf <Kf> -poro <n> -rhoF <rhoF> (-perm <k..> | -permH <k..>"
                      " -gammaW <gw>) [-alpha <a>] [-Ks <Ks>] [-stab auto [<a0>] | off | <alpha>]"
                      " [-fluidBody <b..>] [-dynSeepage off]";
  int body;
  if (!readInt(body)) return fail(usage);
  ladruno_mpm::TwoPhaseProps tp;
  bool kf = false, po = false, rf = false, pe = false, ph = false, gw = false;
  double permH[3] = {0, 0, 0}, gammaW = 0.0;
  while (OPS_GetNumRemainingInputArgs() > 0) {
    const std::string opt = OPS_GetString();
    if (opt == "-Kf") { if (!readDoubles(1, &tp.Kf)) return fail(usage); kf = true; }
    else if (opt == "-poro") { if (!readDoubles(1, &tp.n)) return fail(usage); po = true; }
    else if (opt == "-rhoF") { if (!readDoubles(1, &tp.rhoF)) return fail(usage); rf = true; }
    else if (opt == "-perm") { if (ph || !readDoubles(nd, tp.kbar)) return fail("twoPhase -- -perm wants ndm values, not with -permH"); pe = true; }
    else if (opt == "-permH") { if (pe || !readDoubles(nd, permH)) return fail("twoPhase -- -permH wants ndm values, not with -perm"); ph = true; }
    else if (opt == "-gammaW") { if (!readDoubles(1, &gammaW) || !(gammaW > 0.0)) return fail("twoPhase -- -gammaW > 0"); gw = true; }
    else if (opt == "-alpha") { if (!readDoubles(1, &tp.alpha)) return fail(usage); }
    else if (opt == "-Ks") { if (!readDoubles(1, &tp.Ks)) return fail(usage); }
    else if (opt == "-fluidBody") {
      if (!readDoubles(nd, tp.fluidBody)) return fail("twoPhase -- -fluidBody wants ndm values");
      tp.fluidBodyGiven = true;
    } else if (opt == "-dynSeepage") {
      const std::string v = OPS_GetNumRemainingInputArgs() > 0 ? OPS_GetString() : "";
      if (v == "on")
        return fail("twoPhase -- -dynSeepage on is refused at particles (U3; LadrunoUP's own default is"
                    " off: trial-acceleration noise feeds f_seep, ADR-71 §12)");
      if (v != "off") return fail("twoPhase -- -dynSeepage off");
    } else if (opt == "-stab") {
      const std::string v = OPS_GetNumRemainingInputArgs() > 0 ? OPS_GetString() : "";
      if (v == "off") { tp.stabMode = 0; tp.stabValue = 0.0; }
      else if (v == "auto") {
        tp.stabMode = 1;
        tp.stabValue = 0.25;
        // an optional alpha0: peek as a string (in Python a float reads as "Invalid String
        // Input!", element guide "Parser"); a flag starts with '-' and a letter
        if (OPS_GetNumRemainingInputArgs() > 0) {
          const std::string a = OPS_GetString();
          OPS_ResetCurrentInputArg(-1);
          const bool flag = a.size() > 1 && a[0] == '-' && std::isalpha((unsigned char)a[1]);
          if (!flag) {
            double a0;
            if (!readDoubles(1, &a0) || !(a0 > 0.0))
              return fail("twoPhase -- -stab auto alpha0 must be a number > 0");
            tp.stabValue = a0;
          }
        }
      } else {
        OPS_ResetCurrentInputArg(-1);
        double a;
        if (!readDoubles(1, &a) || a < 0.0)
          return fail("twoPhase -- -stab auto [<alpha0>] | off | <alpha >= 0>");
        tp.stabMode = 2;
        tp.stabValue = a;
      }
    } else {
      return fail("twoPhase -- unknown option '" + opt + "' (unknown flags are fatal, as LadrunoUP's)");
    }
  }
  if (!kf || !po || !rf || !(pe || ph))
    return fail("twoPhase -- missing required argument(s): -Kf, -poro, -rhoF and -perm (or -permH/-gammaW)");
  if (ph != gw) return fail("twoPhase -- -permH and -gammaW come together");
  if (ph) for (int d = 0; d < nd; d++) tp.kbar[d] = permH[d] / gammaW;
  std::string err;
  if (h->setTwoPhaseBody(body, tp, err) < 0) return fail("twoPhase -- " + err);
  return 0;
}

int particleField(const ladruno_mpm::Particles &P, const std::string &f, std::vector<double> &out)
{
  out.clear();
  if (f == "id") for (int64_t i : P.id) out.push_back((double)i);
  else if (f == "body") for (int b : P.body) out.push_back(b);
  else if (f == "mat") for (int m : P.mat) out.push_back(m);
  else if (f == "m") out = P.m;
  else if (f == "V0") out = P.V0;
  else if (f == "V") out = P.V;
  else if (f == "x") out = P.x;
  else if (f == "v") out = P.v;
  else if (f == "a") out = P.a;
  else if (f == "lp") out = P.lp;
  else if (f == "F") out = P.F;
  else if (f == "R") out = P.R;
  else if (f == "sig") out = P.sig;
  else if (f == "sigHat") out = P.sigHat;
  else if (f == "epsHat") out = P.eps;
  else if (f == "sig0") out = P.sig0;
  else if (f == "p") out = P.pw;          // WP-232l (P12): pore pressure, compression positive
  else if (f == "pd") out = P.pwd;
  else if (f == "pdd") out = P.pwdd;
  else return fail("particleData -- unknown field '" + f + "'");
  return 0;
}

// [total mass, momentum (ndm), max |v|, kinetic energy] of the committed state
void summary(const ladruno_mpm::Particles &P, int nd, std::vector<double> &out)
{
  double mt = 0.0, mom[3] = {0, 0, 0}, vmax = 0.0, ke = 0.0;
  for (int p = 0; p < P.size(); p++) {
    double v2 = 0.0;
    for (int d = 0; d < nd; d++) {
      mom[d] += P.m[p] * P.v[nd * p + d];
      v2 += P.v[nd * p + d] * P.v[nd * p + d];
    }
    mt += P.m[p];
    ke += 0.5 * P.m[p] * v2;
    vmax = std::max(vmax, std::sqrt(v2));
  }
  out.assign(1, mt);
  for (int d = 0; d < nd; d++) out.push_back(mom[d]);
  out.push_back(vmax);
  out.push_back(ke);
}

// gridvel <name> box <lo..> <hi..> v <value|free ..> [start <t0>] [track <axis>]
int cmdGridVel(LadrunoMPMPattern *h)
{
  const int nd = h->engine().ndm();
  const char *usage = "gridvel <name> box <lo..> <hi..> v <value|free ..> [start <t0>] [track x|y|z]"
                      " [translate x|y|z] [profile <t0> <Tr> <t1>]";
  if (OPS_GetNumRemainingInputArgs() < 2) return fail(usage);
  const std::string name = OPS_GetString();
  const std::string kw = OPS_GetString();
  if (kw == "setAffine") {                                             // WP-232k (S1)
    double L[9];
    if (!readDoubles(nd * nd, L)) return fail("gridvel <name> setAffine <L: ndm*ndm, row-major>");
    std::string err;
    if (h->setGridVelAffine(name, L, err) < 0) return fail("gridvel -- " + err);
    return 0;
  }
  if (kw != "box") return fail(usage);
  double lo[3] = {0, 0, 0}, hi[3] = {0, 0, 0}, v[3] = {0, 0, 0};
  if (!readDoubles(nd, lo) || !readDoubles(nd, hi)) return fail(usage);
  if (OPS_GetNumRemainingInputArgs() > 0) {                            // WP-232k (S1): affine
    const std::string k2 = OPS_GetString();
    if (k2 == "affine") {
      double L[9], ref[3] = {0, 0, 0};
      if (!readDoubles(nd * nd, L))
        return fail("gridvel <name> box <lo> <hi> affine <L: ndm*ndm, row-major> [ref <x: ndm>]");
      if (OPS_GetNumRemainingInputArgs() > 0) {
        if (std::string(OPS_GetString()) != "ref" || !readDoubles(nd, ref))
          return fail("gridvel ... affine <L> [ref <x: ndm>]");
      }
      std::string err;
      if (h->addGridVelAffine(name, lo, hi, L, ref, err) < 0) return fail("gridvel -- " + err);
      return 0;
    }
    OPS_ResetCurrentInputArg(-1);
  }
  if (OPS_GetNumRemainingInputArgs() < nd + 1 || std::string(OPS_GetString()) != "v") return fail(usage);
  unsigned freeMask = 0;
  for (int d = 0; d < nd; d++) {
    // A value is 'free' or a number. Peek as a string, then step back and read a
    // double: in Python a float token reads as the literal "Invalid String Input!"
    // (element guide, Parser), so parsing the peeked text would refuse it.
    const std::string tok = OPS_GetString();
    if (tok == "free") { freeMask |= 1u << d; continue; }
    OPS_ResetCurrentInputArg(-1);
    if (!readDoubles(1, &v[d]))
      return fail("gridvel -- component " + std::to_string(d) + " is not a number or 'free'");
  }
  double start = -1e300;
  int track = -1, translate = -1;
  double prof[3];
  bool hasProfile = false;
  while (OPS_GetNumRemainingInputArgs() > 0) {
    const std::string opt = OPS_GetString();
    if (opt == "start") {
      if (!readDoubles(1, &start)) return fail(usage);
      // WP-306 (#1128): an explicit start must be a time, not the absent-start sentinel
      // (mutant GVSTARTLESS silences it, as it does GridVel::startless())
      if (LADRUNO_MUTATE_MPM != ladruno_mpm::MUT_GV_STARTLESS &&
          (!std::isfinite(start) || start <= -1e299))
        return fail("gridvel start must be a finite time (> -1e299; -1e300 is the absent-start"
                    " sentinel)");
    } else if (opt == "track") {
      const std::string ax = OPS_GetNumRemainingInputArgs() > 0 ? OPS_GetString() : "";
      track = ax.empty() ? -1 : ax[0] - 'x';
      if (ax.size() != 1 || track < 0 || track >= nd) return fail("gridvel track x|y[|z]");
    } else if (opt == "translate") {                                   // WP-232k (D17)
      const std::string ax = OPS_GetNumRemainingInputArgs() > 0 ? OPS_GetString() : "";
      translate = ax.empty() ? -1 : ax[0] - 'x';
      if (ax.size() != 1 || translate < 0 || translate >= nd) return fail("gridvel translate x|y[|z]");
    } else if (opt == "profile") {                                     // WP-232k (D17)
      if (!readDoubles(3, prof)) return fail("gridvel profile <t0> <Tr> <t1>");
      hasProfile = true;
    } else {
      return fail("gridvel -- unknown option '" + opt + "'");
    }
  }
  std::string err;
  if (h->addGridVel(name, lo, hi, v, freeMask, start, track, err, translate,
                    hasProfile ? prof : 0) < 0)
    return fail("gridvel -- " + err);
  return 0;
}

int cmdDebug(LadrunoMPMPattern *h)
{
  if (OPS_GetNumRemainingInputArgs() < 1) return fail("debug shape|shape1d|activeNodes");
  const std::string what = OPS_GetString();
  ladruno_mpm::Engine &E = h->engine();
  const int nd = E.ndm();
  if (what == "shape1d") {
    double a[3];
    if (!readDoubles(3, a)) return fail("debug shape1d <h> <lp> <r> [-basis gimp|bspline2|bspline3]");
    ladruno_mpm::Basis b = ladruno_mpm::BASIS_GIMP;
    if (OPS_GetNumRemainingInputArgs() > 0) {
      const std::string opt = OPS_GetString();
      const std::string bn = OPS_GetNumRemainingInputArgs() > 0 ? OPS_GetString() : "";
      if (opt != "-basis" || !ladruno_mpm::basisFromName(bn, b) || b == ladruno_mpm::BASIS_LINEAR)
        return fail("debug shape1d <h> <lp> <r> [-basis gimp|bspline2|bspline3]");
    }
    double S, dS;
    if (ladruno_mpm::isBSpline(b))
      ladruno_mpm::bsplineFactor(b == ladruno_mpm::BASIS_BSPLINE2 ? 2 : 3, a[2], a[0], S, dS);
    else
      ladruno_mpm::gimpFactor(a[2], a[0], a[1], S, dS);
    std::vector<double> out = {S, dS};
    return outDoubles(out);
  }
  if (what == "shape") {
    double x[3], lp[3] = {0, 0, 0};
    if (!readDoubles(nd, x)) return fail("debug shape <x..> -lp <lp..> [-folded]");
    bool folded = false;
    while (OPS_GetNumRemainingInputArgs() > 0) {
      const char *opt = OPS_GetString();
      if (strcmp(opt, "-folded") == 0) {
        folded = true;
      } else if (strcmp(opt, "-lp") == 0) {
        if (!readDoubles(nd, lp)) return fail("debug shape <x..> -lp <lp..> [-folded]");
      } else {
        return fail(std::string("debug shape -- unknown option '") + opt + "'");
      }
    }
    std::vector<long> node;
    std::vector<double> S, dS, out;
    if (folded) {          // WP-232i B5/B8: per own node, id then per component S'_a, grad S'_a
      std::vector<double> W, dW, Sc, dSc;
      ladruno_mpm::foldedSupport(E.grid, E.par.basis, E.fc, x, lp, node, W, dW, Sc, dSc);
      for (size_t k = 0; k < node.size(); k++) {
        out.push_back((double)E.grid.publicId(node[k]));
        for (int a = 0; a < nd; a++) {
          out.push_back(Sc[nd * k + a]);
          for (int d = 0; d < nd; d++) out.push_back(dSc[(nd * k + a) * nd + d]);
        }
      }
      return outDoubles(out);
    }
    ladruno_mpm::particleSupport(E.grid, E.par.basis, x, lp, node, S, dS);
    for (size_t k = 0; k < node.size(); k++) {
      out.push_back((double)E.grid.publicId(node[k]));
      out.push_back(S[k]);
      for (int d = 0; d < nd; d++) out.push_back(dS[nd * k + d]);
    }
    return outDoubles(out);
  }
  if (what == "threads") {                                            // WP-253 loop-structure guard
    // the last mode-F advance: the transfer loops' and the material loop's thread counts
    int v[2] = {h->engine().lastXferThreads, h->engine().lastMatThreads};
    int two = 2;
    return OPS_SetIntOutput(&two, v, false);
  }
  if (what == "failTrial" || what == "failCommit") {                   // WP-253 test hooks
    const char *usage = "debug failTrial|failCommit <particle id ..> | off";
    std::vector<long long> ids;
    if (OPS_GetNumRemainingInputArgs() < 1) return fail(usage);
    const std::string first = OPS_GetString();
    if (first != "off") {
      OPS_ResetCurrentInputArg(-1);
      while (OPS_GetNumRemainingInputArgs() > 0) {
        double v;
        if (!readDoubles(1, &v) || !(v >= 0.0) || v != std::floor(v)) return fail(usage);
        ids.push_back((long long)v);
      }
      if (ids.empty()) return fail(usage);
    }
    std::string err;
    if (h->setDebugFailIds(what == "failCommit", ids, err) < 0) return fail("debug " + what + " -- " + err);
    return 0;
  }
  if (what == "quietSpan") return outInt(h->quietSpanAvailable());     // WP-253: libiomp resolved?
  if (what == "injectRefusal") { h->injectCommitRefusal(); return 0; }   // W17 test hook
  if (what == "staleRefusal") { h->injectStaleRefusal(); return 0; }     // W17 test hook
  if (what == "aborted") return outInt(h->isAborted() ? 1 : 0);
  if (what == "matrixFreeConfig") {                                    // WP-303 (#1299): G-MF reads it
    // [useMatrixFree, quasiStatic, newmarkGamma, newmarkBeta, newmarkExplicit, rayAlphaM,
    //  ghostGamma, massCutoff, tol, absTol, maxNewton, gmresRestart, maxRestarts, linTol,
    //  useExactTangent, useBlockJacobi, useOpenMP, runTaylorTest] -- the packed order (v7)
    const ladruno_mpm::MFConfig &c = h->matrixFreeConfig();
    std::vector<double> out = {
        h->matrixFreeSolver() ? 1.0 : 0.0, c.quasiStatic ? 1.0 : 0.0, c.newmarkGamma, c.newmarkBeta,
        c.newmarkExplicit ? 1.0 : 0.0, c.rayAlphaM, c.ghostGamma, c.massCutoff, c.tol, c.absTol,
        (double)c.maxNewton, (double)c.gmresRestart, (double)c.maxRestarts, c.linTol,
        c.useExactTangent ? 1.0 : 0.0, c.useBlockJacobi ? 1.0 : 0.0, c.useOpenMP ? 1.0 : 0.0,
        c.runTaylorTest ? 1.0 : 0.0};
    return outDoubles(out);
  }
  if (what == "restoreProbe") {                                        // WP-301 (round 4) test hook
    int v[2] = {h->restoreCalls(), h->restoreReleasedLast()};
    int two = 2;
    return OPS_SetIntOutput(&two, v, false);
  }
  if (what == "failAttempt") {                                         // WP-232f retry test hook
    int k, m = 1;
    bool after = false;
    if (!readInt(k)) return fail("debug failAttempt <step> [<attempts>] [afterTrial]");
    if (OPS_GetNumRemainingInputArgs() > 0) {
      const std::string t = OPS_GetString();
      if (t == "afterTrial") after = true;
      else { OPS_ResetCurrentInputArg(-1); if (!readInt(m)) return fail("debug failAttempt <step> [<attempts>] [afterTrial]"); }
    }
    if (OPS_GetNumRemainingInputArgs() > 0) {
      if (std::string(OPS_GetString()) != "afterTrial") return fail("debug failAttempt <step> [<attempts>] [afterTrial]");
      after = true;
    }
    h->setDebugFail(k, m, after);
    return 0;
  }
  if (what == "tangentCheck") {                                        // WP-232f footing diagnosis
    const char *usage = "debug tangentCheck <scale> <eps> [-antiLocking off|fbar]";
    double a[2];
    if (!readDoubles(2, a)) return fail(usage);
    int al = -1;                                                       // WP-232j (L2)
    if (OPS_GetNumRemainingInputArgs() > 0) {
      const std::string opt = OPS_GetString();
      const std::string v = OPS_GetNumRemainingInputArgs() > 0 ? OPS_GetString() : "";
      if (opt != "-antiLocking" || (v != "off" && v != "fbar")) return fail(usage);
      al = (v == "fbar") ? 1 : 0;
    }
    std::vector<double> out;
    std::string err;
    if (h->debugTangentCheck(a[0], a[1], out, err, al) < 0) return fail("debug tangentCheck -- " + err);
    return outDoubles(out);
  }
  if (what == "failDump") {                                            // WP-232j (L4 diagnosis)
    const std::string path = OPS_GetNumRemainingInputArgs() > 0 ? OPS_GetString() : "";
    int k = 20;
    if (path != "off" && OPS_GetNumRemainingInputArgs() > 0 && !readInt(k))
      return fail("debug failDump <path> [<k>] | off");
    if (h->setFailDump(path, k) < 0) return fail("debug failDump <path> [<k>] | off");
    return 0;
  }
  if (what == "packVersion") {                                         // WP-232j (L8)
    int v;
    if (!readInt(v) || h->setPackVersion(v) < 0) return fail("debug packVersion 1|2|3|4|5|6|7");   // WP-301: + 6; WP-303: + 7
    return 0;
  }
  if (what == "affineCheck") {                                         // WP-232j (L1)
    double A[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0}, b[3] = {0, 0, 0};
    if (!readDoubles(nd * nd, A) || !readDoubles(nd, b))
      return fail("debug affineCheck <A: ndm*ndm, row-major> <b: ndm>");
    std::vector<double> out;
    std::string err;
    if (h->debugAffineCheck(A, b, out, err) < 0) return fail("debug affineCheck -- " + err);
    return outDoubles(out);
  }
  if (what == "reseed") {                                              // WP-232f re-seed test hook
    const std::string m = OPS_GetNumRemainingInputArgs() > 0 ? OPS_GetString() : "";
    if (m == "default") h->setDebugReseed(0);
    else if (m == "always") h->setDebugReseed(1);
    else if (m == "skip") h->setDebugReseed(2);
    else return fail("debug reseed default|always|skip");
    return 0;
  }
  if (what == "routeSLimit") {                                         // WP-232l (T7's scan; debug only)
    const std::string m = OPS_GetNumRemainingInputArgs() > 0 ? OPS_GetString() : "";
    if (m == "on") h->setRouteSLimit(true);
    else if (m == "off") h->setRouteSLimit(false);
    else return fail("debug routeSLimit on|off");
    return 0;
  }
  if (what == "particleBlocks") {                                      // WP-232l (§7a Q1, Q2)
    const char *usage = "debug particleBlocks <p> <path> <s_u> <s_p> <s_v> <s_pd> <s_a> <s_pdd>";
    int p;
    if (!readInt(p) || OPS_GetNumRemainingInputArgs() < 7) return fail(usage);
    const std::string path = OPS_GetString();
    double s[6];
    if (!readDoubles(6, s)) return fail(usage);
    std::string err;
    if (h->debugParticleBlocks(p, path, s, err) < 0) return fail("debug particleBlocks -- " + err);
    return 0;
  }
  if (what == "assemble") {                                            // WP-232l (§7a, T1)
    if (OPS_GetNumRemainingInputArgs() < 2) return fail("debug assemble <path> <dt>");
    const std::string path = OPS_GetString();
    double dt;
    if (!readDoubles(1, &dt)) return fail("debug assemble <path> <dt>");
    LadrunoMPMAnalysisRefs none;
    std::string err;
    if (h->debugAssemble(path, dt, g_refs != 0 ? *g_refs : none, err) < 0)
      return fail("debug assemble -- " + err);
    return 0;
  }
  if (what == "activeNodes") {
    std::vector<long> act;
    E.activeNodes(act);
    std::vector<double> out(act.begin(), act.end());
    return outDoubles(out);
  }
  if (what == "contact") {                                             // WP-232m (§7)
    const std::string which = nextText();
    if (which == "record") {
      const std::string onoff = nextText();
      if (onoff != "on" && onoff != "off") return fail("debug contact record on|off");
      E.contactRecord = onoff == "on";
      return 0;
    }
    std::vector<double> out;
    if (!contactDebugQuery(E, which, out))
      return fail("debug contact [rows | nodes | grid | record on|off]");
    return outDoubles(out);
  }
  if (what == "trialStateless") {
    int p = 0;
    double scale = 1e-3;
    if (!readInt(p) || !readDoubles(1, &scale))
      return fail("debug trialStateless <particleIdx> <strainScale>");
    std::vector<double> out;
    std::string err;
    if (h->debugTrialStateless(p, scale, out, err) < 0)
      return fail("debug trialStateless -- " + err);
    return outDoubles(out);
  }
  return fail("debug -- unknown query '" + what + "'");
}

}  // namespace

// The double-valued queries (`mpm criticalTimeStep`, `mpm particleData <f>`,
// `mpm info time|summary`), shared by the shared entry and the classic-Tcl
// bridge. The bridge publishes them as Tcl double objects (full precision),
// because classic Tcl's OPS_SetDoubleOutput prints %35.20f, which does not
// round-trip below about 1e-3 (review Q8). Returns 1 (handled, `out` filled),
// 0 (not one of these queries), or -1 (an error, printed).
int ladrunoMPMDoubleQuery(Domain *dom, const std::vector<std::string> &a, std::vector<double> &out)
{
  out.clear();
  if (a.empty()) return 0;
  const std::string &sub = a[0];
  const bool q = sub == "criticalTimeStep" || sub == "particleData" || sub == "condForce" ||
                 sub == "particleResponse" ||                          // WP-232k (D16)
                 (sub == "info" && a.size() > 1 && (a[1] == "time" || a[1] == "summary" ||
                                                     a[1] == "dtHistory" || a[1] == "gridNodeTags" ||
                                                     a[1] == "materials" ||
                                                     a[1] == "gridPressure")) ||  // WP-232l route S
                 (sub == "debug" && a.size() > 1 && a[1] == "contact" &&       // WP-232m (§7)
                  (a.size() == 2 || (a.size() == 3 && (a[2] == "rows" || a[2] == "nodes" ||
                                                       a[2] == "grid"))));
  if (!q) return 0;
  if (ladruno_parallelBuild())
    return fail("-- refused in OpenSeesSP / OpenSeesMP: v1 MPM is serial (ADR 232 §5.1)");
  LadrunoMPMPattern *h = host(dom, sub.c_str());
  if (h == 0) return -1;
  ladruno_mpm::Engine &E = h->engine();
  if (sub == "debug") {                  // WP-232m: `mpm debug contact [rows | nodes | grid]`
    contactDebugQuery(E, a.size() > 2 ? a[2] : std::string(), out);
    return 1;
  }
  if (sub == "criticalTimeStep") {
    if (h->restoreRefused())                   // WP-301 round 5
      return fail("criticalTimeStep -- a restore of this host failed after it began to overwrite"
                  " it; refused until a restore succeeds");
    // WP-301 (round 4): a failed mode-F restore leaves no particle materials to read
    if (!h->materialsComplete())
      return fail("criticalTimeStep -- the particle materials are incomplete (a failed restore?);"
                  " refused");
    // WP-232l (interface §5, A6): the discrete drained / undrained pencil, 2 / omega_max
    if (a.size() > 1 && (a[1] == "drainedPencil" || a[1] == "undrainedPencil")) {
      std::string err;
      const double v = h->pencilTimeStep(a[1] == "undrainedPencil", err);
      if (!err.empty()) return fail("criticalTimeStep " + a[1] + " -- " + err);
      out.assign(1, v);
      return 1;
    }
    if (a.size() > 1) return fail("criticalTimeStep [drainedPencil | undrainedPencil]");
    out.assign(1, h->criticalTimeStep());
    return 1;
  }
  if (sub == "info" && a.size() > 1 && a[1] == "gridPressure") {   // WP-232l: [id, p, p^] per node
    out = h->gridPressure();
    return 1;
  }
  if (sub == "particleData") {
    if (a.size() < 2) return fail("particleData <field>");
    if (a[1] == "sigZZ") {                // WP-232k (D16)
      std::string err;
      if (h->particleSigZZ(out, err) < 0) return fail("particleData sigZZ -- " + err);
      return 1;
    }
    if (a[1] == "antiLocking") {         // WP-232j (F1): last accepted step, 0 / 1 averaged / 2 fallback
      out.assign(E.P.size(), 0.0);
      if ((int)E.alFlag.size() == E.P.size())
        for (int p = 0; p < E.P.size(); p++) out[p] = E.alFlag[p];
      return 1;
    }
    return particleField(E.P, a[1], out) < 0 ? -1 : 1;
  }
  if (sub == "particleResponse") {       // WP-232k (D16)
    std::vector<std::string> args(a.begin() + 1, a.end());
    bool sizeOnly = false;
    if (!args.empty() && args[0] == "-size") { sizeOnly = true; args.erase(args.begin()); }
    std::string err;
    if (h->particleResponse(args, sizeOnly, out, err) < 0) return fail("particleResponse -- " + err);
    return 1;
  }
  if (sub == "condForce") {
    if (a.size() < 2) return fail("condForce <name>");
    std::string err;
    if (h->condForce(a[1], out, err) < 0) return fail("condForce -- " + err);
    return 1;
  }
  if (a[1] == "time") { out.assign(1, dom->getCurrentTime()); return 1; }
  if (a[1] == "dtHistory") { out = h->dtHistory(); return 1; }
  if (a[1] == "gridNodeTags") { h->gridNodeTags(out); return 1; }
  if (a[1] == "materials") { h->materialsInfo(out); return 1; }       // WP-232k (D16)
  summary(E.P, E.ndm(), out);
  return 1;
}

int OPS_LadrunoMPM(void);

// The engine bridges (WP-232f, interface §4): classic Tcl (commands.cpp) and
// Python / DL Tcl (OPS_LadrunoMPMDL, OpenSeesCommands.cpp) hand in the user's
// analysis; `mpm analyze` in mode A uses it.
int OPS_LadrunoMPMWithAnalysis(StaticAnalysis *sa, DirectIntegrationAnalysis *ta,
                               StaticIntegrator *si, TransientIntegrator *ti,
                               ConstraintHandler *handler, LinearSOE *soe, int pardisoMatType)
{
  LadrunoMPMAnalysisRefs r;
  r.sa = sa;
  r.ta = ta;
  r.si = si;
  r.ti = ti;
  r.handler = handler;
  r.soe = soe;                       // WP-232j (K3): the symmetric-storage refusal
  r.pardisoMatType = pardisoMatType;
  r.bridged = true;
  const LadrunoMPMAnalysisRefs *saved = g_refs;
  g_refs = &r;
  const int rc = OPS_LadrunoMPM();
  g_refs = saved;
  return rc;
}

int OPS_LadrunoMPM(void)
{
  if (ladruno_parallelBuild())
    return fail("-- refused in OpenSeesSP / OpenSeesMP: v1 MPM is serial (ADR 232 §5.1)");
  Domain *dom = OPS_GetDomain();
  if (dom == 0) return fail("-- no Domain");
  if (OPS_GetNumRemainingInputArgs() < 1)
    return fail("<grid|body|particles|units|output|shift|particle|velocity|particleVelocity|particleBodyForce|"
                "stress|fix|wall|contact|gravity|timeSeries|damping|flip|"
                "massCutoff|safety|criticalTimeStep|analyze|reset|info|particleData|debug|mode|gridvel|"
                "condForce|pforce|emptyNodes|cut|tagBase|rayleigh|antiLocking|stage|particleResponse|"
                "particleAcceleration|kinematics|plate|traction|twoPhase|particlePressure|porePressure|"
                "pfix|pressureBlend|pressureCutoff> ...");
  const std::string sub = OPS_GetString();
  if (sub == "grid") return cmdGrid(dom);

  LadrunoMPMPattern *h = host(dom, sub.c_str());
  if (h == 0) return -1;
  ladruno_mpm::Engine &E = h->engine();
  const int nd = E.ndm();

  if (sub == "body") return cmdBody(h);
  if (sub == "particle") return cmdParticle(h);
  if (sub == "particles") {
    // mpm particles -file <path>: a Contract-1 set (232a §1), opened as given
    if (OPS_GetNumRemainingInputArgs() < 2 || std::string(OPS_GetString()) != "-file")
      return fail("particles -file <path>");
    const std::string path = OPS_GetString();
    const int n = h->loadParticleSet(path);
    if (n < 0) return -1;
    return outInt(n);
  }
  if (sub == "units") {
    // mpm units <L> <F> <T> [-system <id>]
    if (OPS_GetNumRemainingInputArgs() < 3) return fail("units <L> <F> <T> [-system <id>]");
    const std::string L = OPS_GetString(), F = OPS_GetString(), T = OPS_GetString();
    std::string system;
    if (OPS_GetNumRemainingInputArgs() >= 2 && std::string(OPS_GetString()) == "-system")
      system = OPS_GetString();
    std::string err;
    if (h->setUnits(L, F, T, system, err) < 0) return fail("units -- " + err);
    return 0;
  }
  if (sub == "output") {
    // mpm output <path> [-every <N> | -dt <dt>] [-fields <F>...] [-compress <k>]
    // mpm output -close
    if (OPS_GetNumRemainingInputArgs() < 1) return fail("output <path> [-every N | -dt dt] [-fields ...] [-compress k] | -close");
    const std::string first = OPS_GetString();
    if (first == "-close") { h->closeOutput(); return 0; }
    ladruno_mpm_io::WriterConfig cfg;
    cfg.path = first;
    std::vector<std::string> fields;
    bool explicitFields = false;
    while (OPS_GetNumRemainingInputArgs() > 0) {
      const std::string opt = OPS_GetString();
      if (opt == "-every") {
        if (!readInt(cfg.every) || cfg.every < 1) return fail("output -every needs N >= 1");
        cfg.dtOut = -1.0;
      } else if (opt == "-dt") {
        if (!readDoubles(1, &cfg.dtOut) || !(cfg.dtOut > 0.0)) return fail("output -dt needs dt > 0");
      } else if (opt == "-flush") {
        if (!readDoubles(1, &cfg.flushSeconds)) return fail("output -flush needs seconds (<= 0, the default: after every output)");
      } else if (opt == "-compress") {
        if (!readInt(cfg.compress) || cfg.compress < 0 || cfg.compress > 9) return fail("output -compress needs 0..9");
      } else if (opt == "-fields") {
        explicitFields = true;
        while (OPS_GetNumRemainingInputArgs() > 0) {
          const std::string f = OPS_GetString();
          if (!f.empty() && f[0] == '-') { OPS_ResetCurrentInputArg(-1); break; }
          if (f.compare(0, 6, "STATE_") == 0)
            return fail("output -fields " + f + " -- v1 admits no STATE_ token (the guide lists the admitted ones)");
          if (ladruno_mpm_io::ParticleWriter::components(f, nd).empty())
            return fail("output -fields " + f + " -- not a v1 particle field (POSITION VELOCITY STRESS "
                        "STRAIN VOLUME GIMP_HALF_LENGTH DEFORMATION_GRADIENT PORE_PRESSURE)");
          fields.push_back(f);
        }
      } else {
        return fail("output -- unknown option '" + opt + "'");
      }
    }
    if (!explicitFields) fields = {"VELOCITY", "STRESS", "VOLUME"};
    cfg.fields.push_back("POSITION");          // always written, always first
    for (const std::string &f : fields)
      if (std::find(cfg.fields.begin(), cfg.fields.end(), f) == cfg.fields.end())
        cfg.fields.push_back(f);
    std::string err;
    if (h->setOutput(cfg, err) < 0) return fail("output -- " + err);
    return 0;
  }
  if (sub == "shift") {
    // mpm shift <body> <dx..>: translate a seeded body before the first step (A5)
    int body;
    double dx[3] = {0, 0, 0};
    if (!readInt(body) || !readDoubles(nd, dx)) return fail("shift <body> <dx..>");
    if (h->hasStepped()) return fail("shift -- particles cannot move by hand after the first step");
    return outInt(E.shiftBody(body, dx));
  }
  if (sub == "velocity") return cmdVelocity(h);
  if (sub == "particleBodyForce" || sub == "particleVelocity") {
    // WP-232i B11 / B12: one flat list, ndm per particle, in storage order
    std::vector<double> v;
    std::string err;
    if (sub == "particleBodyForce" && OPS_GetNumRemainingInputArgs() == 1) {
      const char *t = OPS_GetString();
      if (strcmp(t, "-clear") == 0) { E.bodyForce.clear(); return 0; }
      OPS_ResetCurrentInputArg(-1);
    }
    const int n = OPS_GetNumRemainingInputArgs();
    v.resize(n > 0 ? n : 0);
    if (n > 0 && !readDoubles(n, v.data())) return fail(sub + " -- every value must be a number");
    const int rc = (sub == "particleBodyForce") ? h->setParticleBodyForce(v, err)
                                                : h->setParticleVelocity(v, err);
    if (rc < 0) return fail(sub + " -- " + err);
    return 0;
  }
  if (sub == "stress") return cmdStress(h);
  if (sub == "fix") return cmdFix(h, false);
  if (sub == "wall") return cmdFix(h, true);
  if (sub == "contact") return cmdContact(h);         // WP-232m
  if (sub == "gravity") {
    double g[3] = {0, 0, 0};
    if (!readDoubles(nd, g)) return fail("gravity needs ndm values");
    for (int d = 0; d < 3; d++) E.par.gravity[d] = g[d];
    return 0;
  }
  if (sub == "timeSeries") {
    int ts;
    if (!readInt(ts)) return fail("timeSeries <tsTag>");
    TimeSeries *s = OPS_getTimeSeries(ts);       // a copy
    if (s == 0) return fail("timeSeries -- no time series " + std::to_string(ts));
    h->setTimeSeries(s);
    return 0;
  }
  if (sub == "damping") {
    if (OPS_GetNumRemainingInputArgs() < 2 || strcmp(OPS_GetString(), "local") != 0)
      return fail("damping local <alpha>");
    double a;
    if (!readDoubles(1, &a) || a < 0.0 || a >= 1.0) return fail("damping local -- alpha in [0, 1)");
    E.par.damping = a;
    return 0;
  }
  if (sub == "flip") {
    double a;
    if (!readDoubles(1, &a) || a < 0.0 || a > 1.0) return fail("flip -- the FLIP fraction is in [0, 1]");
    E.par.flip = a;
    return 0;
  }
  if (sub == "massCutoff") {
    double a;
    if (!readDoubles(1, &a) || a < 0.0) return fail("massCutoff -- c_m >= 0");
    h->setMassCutoffUser(a);      // wins in both modes (mode-A default 5e-2 with renormalize, mode F 1e-10)
    return 0;
  }
  if (sub == "mode") {
    const std::string m = OPS_GetNumRemainingInputArgs() > 0 ? OPS_GetString() : "";
    LadrunoMPMPattern::Mode md;
    if (m == "explicit") md = LadrunoMPMPattern::MODE_EXPLICIT;
    else if (m == "implicit") md = LadrunoMPMPattern::MODE_IMPLICIT;
    else if (m == "quasiStatic") md = LadrunoMPMPattern::MODE_QUASISTATIC;
    else return fail("mode explicit|implicit|quasiStatic [-matrixFree]");
    bool reqMF = false;
    if (OPS_GetNumRemainingInputArgs() > 0) {
      const std::string opt = OPS_GetString();
      if (opt == "-matrixFree") {
        if (md == LadrunoMPMPattern::MODE_EXPLICIT)
          return fail("mode explicit cannot take -matrixFree");
        reqMF = true;
      } else {
        return fail("mode -- unknown option '" + opt + "' (expected -matrixFree)");
      }
    }
    std::string err;
    if (h->setMode(md, err) < 0) return fail("mode -- " + err);
    if (reqMF) {
      ladruno_mpm::MFConfig cfg = h->matrixFreeConfig();
      if (h->setMatrixFreeSolver(true, cfg, err) < 0) return fail("mode -matrixFree -- " + err);
    }
    return 0;
  }
  if (sub == "solver") {
    const std::string s = OPS_GetNumRemainingInputArgs() > 0 ? OPS_GetString() : "";
    if (s != "direct" && s != "matrixFree")
      return fail("solver direct|matrixFree [-tol t] [-maxIter n] [-krylov m] [-restarts r] [-newmark g b] [-jvp tangent|fd] [-precond block|diag] [-openmp 0|1]");
    ladruno_mpm::MFConfig cfg = h->matrixFreeConfig();
    while (OPS_GetNumRemainingInputArgs() > 0) {
      const std::string opt = OPS_GetString();
      if (opt == "-tol") {
        if (!readDoubles(1, &cfg.tol) || !(cfg.tol > 0.0)) return fail("solver -tol needs > 0");
      } else if (opt == "-maxIter") {
        if (!readInt(cfg.maxNewton) || cfg.maxNewton < 1) return fail("solver -maxIter needs >= 1");
      } else if (opt == "-krylov") {
        if (!readInt(cfg.gmresRestart) || cfg.gmresRestart < 1) return fail("solver -krylov needs >= 1");
      } else if (opt == "-restarts") {
        if (!readInt(cfg.maxRestarts) || cfg.maxRestarts < 1) return fail("solver -restarts needs >= 1");
      } else if (opt == "-newmark") {
        double gb[2];
        if (!readDoubles(2, gb) || !(gb[1] > 0.0)) return fail("solver -newmark <gamma> <beta > 0>");
        cfg.newmarkGamma = gb[0];
        cfg.newmarkBeta  = gb[1];
        cfg.newmarkExplicit = true;
      } else if (opt == "-jvp") {
        if (OPS_GetNumRemainingInputArgs() < 1) return fail("solver -jvp tangent|fd");
        const std::string m = OPS_GetString();
        if (m == "tangent") cfg.useExactTangent = true;
        else if (m == "fd") cfg.useExactTangent = false;
        else return fail("solver -jvp expects tangent or fd");
      } else if (opt == "-precond") {
        if (OPS_GetNumRemainingInputArgs() < 1) return fail("solver -precond block|diag");
        const std::string m = OPS_GetString();
        if (m == "block") cfg.useBlockJacobi = true;
        else if (m == "diag") cfg.useBlockJacobi = false;
        else return fail("solver -precond expects block or diag");
      } else if (opt == "-openmp") {
        int flag = 0;
        if (!readInt(flag)) return fail("solver -openmp 0|1");
        cfg.useOpenMP = (flag != 0);
      } else {
        return fail("solver -- unknown option '" + opt + "'");
      }
    }
    std::string err;
    if (h->setMatrixFreeSolver(s == "matrixFree", cfg, err) < 0) return fail("solver -- " + err);
    return 0;
  }
  if (sub == "gridvel") return cmdGridVel(h);
  if (sub == "stage") {                                                // WP-232k (D7-D9)
    int tag, st;
    if (!readInt(tag) || !readInt(st))
      return fail("stage <matTag> <s> (s as the material reads it: LadrunoSANISAND 0/1, LadrunoHS"
                  " 0/1, DruckerPrager 0/1/2)");
    std::string err;
    const int n = h->stageWalk(tag, st, err);
    if (n < 0) return fail("stage -- " + err);
    return outInt(n);
  }
  if (sub == "pforce") {
    int body;
    double lo[3], hi[3], f[3];
    if (!readInt(body) || OPS_GetNumRemainingInputArgs() < 1 || strcmp(OPS_GetString(), "box") != 0 ||
        !readDoubles(nd, lo) || !readDoubles(nd, hi) || !readDoubles(nd, f))
      return fail("pforce <body> box <lo..> <hi..> <f..>");
    std::string err;
    const int n = h->addPointForce(body, lo, hi, f, err);
    if (n < 0) return fail("pforce -- " + err);
    return outInt(n);
  }
  if (sub == "antiLocking") {                                          // WP-232j (K3)
    const std::string m = OPS_GetNumRemainingInputArgs() > 0 ? OPS_GetString() : "";
    if (m != "off" && m != "fbar") return fail("antiLocking off|fbar");
    std::string err;
    if (h->setAntiLocking(m == "fbar" ? 1 : 0, err) < 0) return fail("antiLocking -- " + err);
    return 0;
  }
  if (sub == "emptyNodes") {
    const std::string m = OPS_GetNumRemainingInputArgs() > 0 ? OPS_GetString() : "";
    if (m == "exclude") { h->setEmptyNodes(LadrunoMPMPattern::EMPTY_EXCLUDE); return 0; }
    if (m == "renormalize") { h->setEmptyNodes(LadrunoMPMPattern::EMPTY_RENORMALIZE); return 0; }
    double g;
    if (m == "ghost" && readDoubles(1, &g) && g >= 0.0) { h->setEmptyNodes(g); return 0; }
    return fail("emptyNodes exclude | renormalize | ghost <gamma >= 0>");
  }
  if (sub == "cut") {
    double fct;
    int k;
    if (!readDoubles(1, &fct) || !readInt(k) || !(fct > 1.0) || k < 0)
      return fail("cut <factor > 1> <maxCuts >= 0>");
    h->setCut(fct, k);
    return 0;
  }
  if (sub == "tagBase") {
    int nb, eb;
    if (!readInt(nb) || !readInt(eb)) return fail("tagBase <nodeBase> <eleBase>");
    std::string err;
    if (h->setTagBases(nb, eb, err) < 0) return fail("tagBase -- " + err);
    return 0;
  }
  if (sub == "rayleigh") {
    double r[2];
    if (!readDoubles(2, r)) return fail("rayleigh <alphaM> <betaK> (betaK0 / betaKc are refused at particles)");
    h->setRayleighMPM(r[0], r[1]);
    return 0;
  }
  if (sub == "safety") {
    double a;
    if (!readDoubles(1, &a) || !(a > 0.0) || a > 1.0) return fail("safety -- s in (0, 1]");
    E.par.safety = a;
    return 0;
  }
  // ---- WP-232l: two-phase particles (tests/mpm_twophase_interface.md) -----------------
  if (sub == "twoPhase") return cmdTwoPhase(h);
  if (sub == "pfix") {
    double p0;
    const int f = OPS_GetNumRemainingInputArgs() > 0 ? ladruno_mpm::faceIndex(OPS_GetString()) : -1;
    if (f < 0 || !readDoubles(1, &p0)) return fail("pfix <face> <p0> (p0 = 0: drained)");
    std::string err;
    if (h->setPfix(f, p0, err) < 0) return fail("pfix -- " + err);
    return 0;
  }
  if (sub == "plate") {
    double F;
    const int f = OPS_GetNumRemainingInputArgs() > 0 ? ladruno_mpm::faceIndex(OPS_GetString()) : -1;
    if (f < 0 || !readDoubles(1, &F)) return fail("plate <face> <F> (total normal force into the body, x lambda)");
    std::string err;
    if (h->setPlate(f, F, err) < 0) return fail("plate -- " + err);
    return 0;
  }
  if (sub == "traction") {
    const char *usage = "traction <name> <face> <lo..> <hi..> <t..>";
    if (OPS_GetNumRemainingInputArgs() < 2) return fail(usage);
    const std::string name = OPS_GetString();
    const int f = ladruno_mpm::faceIndex(OPS_GetString());
    double lo[3], hi[3], t[3];
    if (f < 0 || !readDoubles(nd, lo) || !readDoubles(nd, hi) || !readDoubles(nd, t)) return fail(usage);
    std::string err;
    if (h->addTraction(name, f, lo, hi, t, err) < 0) return fail("traction -- " + err);
    return 0;
  }
  if (sub == "kinematics") {
    const std::string m = OPS_GetNumRemainingInputArgs() > 0 ? OPS_GetString() : "";
    if (m != "small" && m != "hypo") return fail("kinematics small|hypo");
    std::string err;
    if (h->setKinematics(m == "small" ? 1 : 0, err) < 0) return fail("kinematics -- " + err);
    return 0;
  }
  if (sub == "pressureCutoff") {                                       // ruling c84f71fb3
    double c;
    if (!readDoubles(1, &c) || !(c >= 0.0)) return fail("pressureCutoff <c >= 0> (route S's p cutoff)");
    E.par.pCut = c;
    return 0;
  }
  if (sub == "pressureBlend") {
    double a;
    std::string err;
    if (!readDoubles(1, &a)) return fail("pressureBlend <alpha_p in [0, 1]>");
    if (h->setPressureBlend(a, err) < 0) return fail("pressureBlend -- " + err);
    return 0;
  }
  if (sub == "particlePressure" || sub == "particleAcceleration") {
    const int n = OPS_GetNumRemainingInputArgs();
    std::vector<double> v(n > 0 ? n : 0);
    if (n > 0 && !readDoubles(n, v.data())) return fail(sub + " -- every value must be a number");
    std::string err;
    const int rc = (sub == "particlePressure") ? h->setParticlePressure(v, err)
                                               : h->setParticleAcceleration(v, err);
    if (rc < 0) return fail(sub + " -- " + err);
    return 0;
  }
  if (sub == "porePressure") {
    int body;
    double pv;
    if (!readInt(body) || OPS_GetNumRemainingInputArgs() < 2 || std::string(OPS_GetString()) != "uniform" ||
        !readDoubles(1, &pv))
      return fail("porePressure <body> uniform <p>");
    std::string err;
    const int n = h->setBodyPorePressure(body, pv, err);
    if (n < 0) return fail("porePressure -- " + err);
    return outInt(n);
  }
  if (sub == "criticalTimeStep" || sub == "particleData" || sub == "condForce" ||
      sub == "particleResponse" || (sub == "info" && OPS_GetNumRemainingInputArgs() > 0)) {
    std::vector<std::string> a(1, sub);
    if (sub == "particleResponse") {                                   // WP-232k: every token
      while (OPS_GetNumRemainingInputArgs() > 0) a.push_back(OPS_GetString());
    } else if (OPS_GetNumRemainingInputArgs() > 0) {
      // WP-232l: criticalTimeStep takes an optional drainedPencil | undrainedPencil (interface §5)
      a.push_back(OPS_GetString());
    }
    std::vector<double> out;
    const int q = ladrunoMPMDoubleQuery(dom, a, out);
    if (q < 0) return -1;
    // a scalar query answers a scalar (criticalTimeStep, info time); the rest are lists
    const bool scalar = sub == "criticalTimeStep" || (sub == "info" && a.size() > 1 && a[1] == "time");
    if (q > 0) return scalar ? outDouble(out[0]) : outDoubles(out);
    if (sub == "info") OPS_ResetCurrentInputArg(-1);   // not a double query: the int forms below
    if (sub == "particleData") return fail("particleData <field>");
    if (sub == "condForce") return fail("condForce <name>");
    if (sub == "particleResponse") return fail("particleResponse [-size] <args..>");
  }
  if (sub == "analyze") {
    int n;
    double dt;
    if (!readInt(n) || !readDoubles(1, &dt)) return fail("analyze <nSteps> <dt>");
    if (h->restoreRefused())                   // WP-301 round 5
      return fail("analyze -- a restore of this host failed after it began to overwrite it; the"
                  " state is not consistent: refused until a restore succeeds");
    {                                          // WP-306 (#1128): one refusal for all three paths
      const std::string gv = h->startlessGridVel();
      if (!gv.empty()) {
        opserr << "ERROR mpm analyze -- " << gv.c_str() << "\n";
        return -1;
      }
    }
    if (h->mode() != LadrunoMPMPattern::MODE_EXPLICIT) {
      LadrunoMPMAnalysisRefs none;
      if (h->matrixFreeSolver()) {
        if (h->analyzeMatrixFree(n, dt, g_refs != 0 ? *g_refs : none) < 0) return -1;
        return outInt(0);
      }
      if (h->analyzeImplicit(n, dt, g_refs != 0 ? *g_refs : none) < 0) return -1;
      return outInt(0);
    }
    if (h->analyze(n, dt) < 0) return -1;
    return outInt(0);
  }
  if (sub == "reset") {
    if (h->restoreRefused())                   // WP-301 round 5
      return fail("reset -- a restore of this host failed after it began to overwrite it;"
                  " refused until a restore succeeds");
    return h->reset();
  }
  if (sub == "info") {
    const std::string what = OPS_GetNumRemainingInputArgs() > 0 ? OPS_GetString() : "numParticles";
    if (what == "numParticles") return outInt(E.P.size());
    if (what == "epoch") return outInt(h->particleEpoch());
    if (what == "basis") return outInt((int)E.par.basis);            // WP-232i (G7)
    if (what == "antiLocking") return outInt(E.par.antiLocking);     // WP-232j (L8)
    if (what == "antiLockingCounts") {                               // WP-232j (F1)
      std::vector<double> c = {(double)E.alAveraged, (double)E.alFallback};
      return outDoubles(c);
    }
    if (what == "twoPhase") {                                        // WP-232l (P12)
      int body;
      if (!readInt(body)) return fail("info twoPhase <body>");
      std::vector<double> out;
      std::string err;
      if (h->twoPhaseInfo(body, out, err) < 0) return fail("info twoPhase -- " + err);
      return outDoubles(out);
    }
    bool ok = false;
    const long c = h->infoCounter(what, ok);
    if (ok) return outInt((int)c);
    return fail("info -- numParticles, epoch, basis, antiLocking, antiLockingCounts, time, summary, materials,"
                " g2p, acceptedSteps, retries, dtHistory, domainChanges, connectivityChanges,"
                " gridNodes, gridNodeTags, mode or failDump");
  }
  if (sub == "debug") return cmdDebug(h);
  return fail("-- unknown sub-command '" + sub + "'");
}
