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

// Ladruno WP-296 (ADR-296): element activation that keeps the sparsity.
// See LadrunoActivation.h for the design; ADR-296 for the decisions.

#include <LadrunoActivation.h>

#include <Domain.h>
#include <Element.h>
#include <ElementIter.h>
#include <Node.h>
#include <Matrix.h>
#include <ID.h>
#include <OPS_Globals.h>
#include <elementAPI.h>

#include <string.h>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace {

struct StampEntry {
  int localDof;   // row/column in the element's own matrix
  double k;       // stiffness put on the diagonal
};

// Keyed by the element's address, which is all FE_Element has in hand. The
// keys are compared, never dereferenced, so entries left behind by a `wipe`
// are harmless; every `ladrunoActivate on|off|stamp` call rebuilds the map
// from the live domain before anything can be inactive again.
std::unordered_map<const Element *, std::vector<StampEntry> > theStamps;
bool stampEnabled = true;
int numOrphanNodes = 0;

int
setActive(Domain *theDomain, int tag, bool on)
{
  Element *e = theDomain->getElement(tag);
  if (e == 0)
    return 0;
  if (e->isActive() == on)
    return 0;
  if (on)
    e->activate();
  else
    e->deactivate();
  return 1;
}

// Read one integer if the next argument is one. On failure rewind the cursor
// only if the failed read consumed the token (openseespy advances on a failed
// parse, the classic Tcl elementAPI does not) -- the LadrunoBrick -hourglass
// idiom.
bool
peekInt(int &v)
{
  if (OPS_GetNumRemainingInputArgs() < 1)
    return false;
  const int before = OPS_GetNumRemainingInputArgs();
  int one = 1;
  if (OPS_GetIntInput(&one, &v) == 0)
    return true;
  if (OPS_GetNumRemainingInputArgs() < before)
    OPS_ResetCurrentInputArg(-1);
  return false;
}

void
usage()
{
  opserr << "WARNING ladrunoActivate - usage:\n"
         << "  ladrunoActivate on|off <eleTag> ...\n"
         << "  ladrunoActivate on|off -range <first> <last>\n"
         << "  ladrunoActivate status <eleTag>      (1 active, 0 inactive, -1 missing)\n"
         << "  ladrunoActivate inactive             (number of inactive elements)\n"
         << "  ladrunoActivate orphans              (number of orphan nodes stamped)\n"
         << "  ladrunoActivate stamp on|off         (orphan-DOF stamp, default on)\n";
}

}  // namespace

namespace Ladruno {

int
activationRebuild(Domain *theDomain)
{
  theStamps.clear();
  numOrphanNodes = 0;
  if (theDomain == 0 || !stampEnabled)
    return 0;

  // Nodes touched by at least one active element are live.
  std::unordered_set<int> live;
  bool anyInactive = false;
  {
    ElementIter &it = theDomain->getElements();
    Element *e;
    while ((e = it()) != 0) {
      if (!e->isActive()) {
        anyInactive = true;
        continue;
      }
      const ID &nd = e->getExternalNodes();
      for (int i = 0; i < nd.Size(); i++)
        live.insert(nd(i));
    }
  }
  if (!anyInactive)
    return 0;

  // The first inactive element met (domain order) owns each orphan node.
  std::unordered_set<int> owned;
  ElementIter &it = theDomain->getElements();
  Element *e;
  while ((e = it()) != 0) {
    if (e->isActive())
      continue;
    const ID &nd = e->getExternalNodes();
    std::vector<int> mine;   // positions in nd of the nodes this element owns
    for (int i = 0; i < nd.Size(); i++)
      if (live.count(nd(i)) == 0 && owned.count(nd(i)) == 0)
        mine.push_back(i);
    if (mine.empty())
      continue;

    // element-local DOF offset of each node: nodes in getExternalNodes()
    // order, each contributing its own number of DOFs (the element-matrix
    // convention FE_Element relies on).
    std::vector<int> offset(nd.Size() + 1, 0);
    bool ok = true;
    for (int i = 0; i < nd.Size(); i++) {
      Node *n = theDomain->getNode(nd(i));
      if (n == 0) { ok = false; break; }
      offset[i + 1] = offset[i] + n->getNumberDOF();
    }
    const Matrix &Ki = e->getInitialStiff();
    if (!ok || Ki.noRows() != offset[nd.Size()]) {
      opserr << "WARNING ladrunoActivate - element " << e->getTag()
             << ": its matrix size does not match its nodes' DOFs; its orphan"
             << " nodes are NOT stamped (the system may be singular)\n";
      continue;
    }
    double kmax = 0.0;
    for (int r = 0; r < Ki.noRows(); r++)
      if (Ki(r, r) > kmax) kmax = Ki(r, r);
    if (kmax <= 0.0) kmax = 1.0;

    std::vector<StampEntry> &v = theStamps[e];
    for (int i : mine) {
      owned.insert(nd(i));
      numOrphanNodes++;
      for (int d = offset[i]; d < offset[i + 1]; d++) {
        const double kd = Ki(d, d);
        v.push_back(StampEntry{d, kd > 0.0 ? kd : kmax});
      }
    }
  }
  return numOrphanNodes;
}

void
activationStamp(const Element *theEle, Matrix &tangent, double fact)
{
  if (theStamps.empty() || fact == 0.0)
    return;
  auto f = theStamps.find(theEle);
  if (f == theStamps.end())
    return;
  for (const StampEntry &s : f->second)
    tangent(s.localDof, s.localDof) += fact * s.k;
}

int
activateCommand(Domain *theDomain, int &result)
{
  result = 0;
  if (theDomain == 0)
    return -1;
  if (OPS_GetNumRemainingInputArgs() < 1) {
    usage();
    return -1;
  }
  // copied: the DL engines return OPS_GetString's text in a buffer the next
  // OPS_GetString call reuses
  const std::string subS = OPS_GetString();
  const char *sub = subS.c_str();

  if (strcmp(sub, "on") == 0 || strcmp(sub, "off") == 0) {
    const bool on = (strcmp(sub, "on") == 0);
    int changed = 0;
    int tag = 0;
    bool any = false;
    while (OPS_GetNumRemainingInputArgs() > 0) {
      if (peekInt(tag)) {
        changed += setActive(theDomain, tag, on);
        any = true;
        continue;
      }
      const char *opt = OPS_GetString();
      if (strcmp(opt, "-range") == 0) {
        int r[2];
        int two = 2;
        if (OPS_GetNumRemainingInputArgs() < 2 || OPS_GetIntInput(&two, r) < 0) {
          opserr << "WARNING ladrunoActivate " << sub << " -range needs <first> <last>\n";
          return -1;
        }
        for (int t = r[0]; t <= r[1]; t++)
          changed += setActive(theDomain, t, on);
        any = true;
      } else {
        opserr << "WARNING ladrunoActivate " << sub << ": unknown argument '"
               << opt << "'\n";
        usage();
        return -1;
      }
    }
    if (!any) {
      usage();
      return -1;
    }
    activationRebuild(theDomain);
    { result = changed; return 0; }
  }

  if (strcmp(sub, "status") == 0) {
    int tag = 0;
    if (!peekInt(tag)) {
      usage();
      return -1;
    }
    Element *e = theDomain->getElement(tag);
    { result = e == 0 ? -1 : (e->isActive() ? 1 : 0); return 0; }
  }

  if (strcmp(sub, "inactive") == 0) {
    int n = 0;
    ElementIter &it = theDomain->getElements();
    Element *e;
    while ((e = it()) != 0)
      if (!e->isActive()) n++;
    { result = n; return 0; }
  }

  if (strcmp(sub, "orphans") == 0)
    { result = stampEnabled ? numOrphanNodes : 0; return 0; }

  if (strcmp(sub, "stamp") == 0) {
    if (OPS_GetNumRemainingInputArgs() < 1) {
      usage();
      return -1;
    }
    const char *v = OPS_GetString();
    if (strcmp(v, "on") == 0)
      stampEnabled = true;
    else if (strcmp(v, "off") == 0)
      stampEnabled = false;
    else {
      usage();
      return -1;
    }
    { result = activationRebuild(theDomain); return 0; }
  }

  opserr << "WARNING ladrunoActivate: unknown subcommand '" << sub << "'\n";
  usage();
  return -1;
}

}  // namespace Ladruno
