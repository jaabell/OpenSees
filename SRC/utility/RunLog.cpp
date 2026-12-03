/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
**                                                                    **
** (C) Copyright 1999, The Regents of the University of California    **
** All Rights Reserved.                                               **
** ****************************************************************** */

// RunLog: optional per-run record (schema esmeralda-run/1). See RunLog.h.

#include "RunLog.h"

#include <OPS_Globals.h>

#include <Domain.h>
#include <Node.h>
#include <NodeIter.h>
#include <Element.h>
#include <ElementIter.h>
#include <Vector.h>

#include <map>
#include <set>
#include <string>
#include <vector>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <ctime>
#include <cmath>

#ifndef _WIN32
#include <unistd.h>
#include <fcntl.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <sys/time.h>
#include <sys/resource.h>
#include <limits.h>
#endif

// material registries (NDMaterial.cpp, UniaxialMaterial.cpp, SectionForceDeformation.cpp)
extern void OPS_countNDMaterialTypes(std::map<std::string, int> &counts);
extern void OPS_countUniaxialMaterialTypes(std::map<std::string, int> &counts);
extern void OPS_countSectionForceDeformationTypes(std::map<std::string, int> &counts);

RunLog *ops_TheRunLog = 0;

namespace {

const int MAX_SEGMENTS = 500;
const double CHECKPOINT_INTERVAL_S = 600.0;
const long MAX_SCRIPT_BYTES = 64L * 1024L * 1024L;

// ------------------------------------------------------------------ helpers

std::string jsonEscape(const std::string &s)
{
  std::string out;
  out.reserve(s.size() + 2);
  for (size_t i = 0; i < s.size(); i++) {
    unsigned char c = (unsigned char)s[i];
    switch (c) {
    case '"': out += "\\\""; break;
    case '\\': out += "\\\\"; break;
    case '\n': out += "\\n"; break;
    case '\r': out += "\\r"; break;
    case '\t': out += "\\t"; break;
    default:
      if (c < 0x20) {
        char buf[8];
        snprintf(buf, sizeof(buf), "\\u%04x", c);
        out += buf;
      } else
        out += (char)c;
    }
  }
  return out;
}

std::string q(const std::string &s) { return "\"" + jsonEscape(s) + "\""; }

std::string num(double v)
{
  if (!std::isfinite(v)) return "null";
  char buf[40];
  snprintf(buf, sizeof(buf), "%.9g", v);
  return buf;
}

std::string inum(long long v)
{
  char buf[32];
  snprintf(buf, sizeof(buf), "%lld", v);
  return buf;
}

std::string utcNow(void)
{
  time_t t = time(0);
  struct tm g;
#ifdef _WIN32
  gmtime_s(&g, &t);
#else
  gmtime_r(&t, &g);
#endif
  char buf[32];
  strftime(buf, sizeof(buf), "%Y-%m-%dT%H:%M:%SZ", &g);
  return buf;
}

const char *envOrNull(const char *name)
{
  const char *v = getenv(name);
  return (v != 0 && v[0] != 0) ? v : 0;
}

long long envInt(const char *name, long long dflt)
{
  const char *v = envOrNull(name);
  if (v == 0) return dflt;
  char *end = 0;
  long long r = strtoll(v, &end, 10);
  return (end != v) ? r : dflt;
}

// --------------------------------------------------------------- sha256

struct Sha256 {
  uint32_t h[8];
  uint64_t len;
  unsigned char buf[64];
  size_t nbuf;

  Sha256() : len(0), nbuf(0) {
    static const uint32_t init[8] = {0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a,
                                     0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19};
    memcpy(h, init, sizeof(h));
  }
  static uint32_t ror(uint32_t x, int n) { return (x >> n) | (x << (32 - n)); }
  void block(const unsigned char *p) {
    static const uint32_t k[64] = {
      0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5,
      0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174,
      0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da,
      0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967,
      0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85,
      0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
      0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
      0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2};
    uint32_t w[64];
    for (int i = 0; i < 16; i++)
      w[i] = ((uint32_t)p[4 * i] << 24) | ((uint32_t)p[4 * i + 1] << 16) |
             ((uint32_t)p[4 * i + 2] << 8) | (uint32_t)p[4 * i + 3];
    for (int i = 16; i < 64; i++) {
      uint32_t s0 = ror(w[i - 15], 7) ^ ror(w[i - 15], 18) ^ (w[i - 15] >> 3);
      uint32_t s1 = ror(w[i - 2], 17) ^ ror(w[i - 2], 19) ^ (w[i - 2] >> 10);
      w[i] = w[i - 16] + s0 + w[i - 7] + s1;
    }
    uint32_t a = h[0], b = h[1], c = h[2], d = h[3], e = h[4], f = h[5], g = h[6], hh = h[7];
    for (int i = 0; i < 64; i++) {
      uint32_t S1 = ror(e, 6) ^ ror(e, 11) ^ ror(e, 25);
      uint32_t ch = (e & f) ^ (~e & g);
      uint32_t t1 = hh + S1 + ch + k[i] + w[i];
      uint32_t S0 = ror(a, 2) ^ ror(a, 13) ^ ror(a, 22);
      uint32_t mj = (a & b) ^ (a & c) ^ (b & c);
      uint32_t t2 = S0 + mj;
      hh = g; g = f; f = e; e = d + t1; d = c; c = b; b = a; a = t1 + t2;
    }
    h[0] += a; h[1] += b; h[2] += c; h[3] += d; h[4] += e; h[5] += f; h[6] += g; h[7] += hh;
  }
  void update(const unsigned char *p, size_t n) {
    len += n;
    while (n > 0) {
      size_t take = 64 - nbuf;
      if (take > n) take = n;
      memcpy(buf + nbuf, p, take);
      nbuf += take; p += take; n -= take;
      if (nbuf == 64) { block(buf); nbuf = 0; }
    }
  }
  std::string hex(void) {
    uint64_t bits = len * 8;
    unsigned char pad = 0x80;
    update(&pad, 1);
    unsigned char zero = 0;
    while (nbuf != 56) update(&zero, 1);
    unsigned char lenb[8];
    for (int i = 0; i < 8; i++) lenb[i] = (unsigned char)(bits >> (56 - 8 * i));
    update(lenb, 8);
    char out[65];
    for (int i = 0; i < 8; i++) snprintf(out + 8 * i, 9, "%08x", h[i]);
    return std::string(out, 64);
  }
};

// ---------------------------------------------------- slurm node list

// expand "node[01-03,07],gpu1" into node01 node02 node03 node07 gpu1
std::vector<std::string> expandNodeList(const std::string &s)
{
  std::vector<std::string> out;
  std::vector<std::string> items;
  int depth = 0;
  std::string cur;
  for (size_t i = 0; i < s.size(); i++) {
    char c = s[i];
    if (c == '[') depth++;
    if (c == ']') depth--;
    if (c == ',' && depth == 0) { items.push_back(cur); cur.clear(); }
    else cur += c;
  }
  if (!cur.empty()) items.push_back(cur);

  for (size_t i = 0; i < items.size() && out.size() < 4096; i++) {
    const std::string &it = items[i];
    size_t lb = it.find('['), rb = it.find(']');
    if (lb == std::string::npos || rb == std::string::npos || rb < lb) {
      out.push_back(it);
      continue;
    }
    std::string pre = it.substr(0, lb), post = it.substr(rb + 1), body = it.substr(lb + 1, rb - lb - 1);
    size_t p = 0;
    while (p <= body.size() && out.size() < 4096) {
      size_t c = body.find(',', p);
      std::string r = body.substr(p, c == std::string::npos ? std::string::npos : c - p);
      size_t dash = r.find('-');
      if (dash == std::string::npos) {
        out.push_back(pre + r + post);
      } else {
        std::string a = r.substr(0, dash), b = r.substr(dash + 1);
        long lo = atol(a.c_str()), hi = atol(b.c_str());
        int width = (int)a.size();
        for (long v = lo; v <= hi && out.size() < 4096; v++) {
          char buf[32];
          snprintf(buf, sizeof(buf), "%0*ld", width, v);
          out.push_back(pre + buf + post);
        }
      }
      if (c == std::string::npos) break;
      p = c + 1;
    }
  }
  return out;
}

} // namespace

// ======================================================================

struct RunLogOptions {
  std::string system, numberer, constraints, test, algorithm, integrator, analysis;
  double tol;
  bool hasTol;
  RunLogOptions() : tol(0.0), hasTol(false) {}
  bool operator==(const RunLogOptions &o) const {
    return system == o.system && numberer == o.numberer && constraints == o.constraints &&
           test == o.test && algorithm == o.algorithm && integrator == o.integrator &&
           analysis == o.analysis && hasTol == o.hasTol && (!hasTol || tol == o.tol);
  }
};

struct RunLogSegment {
  std::string kind;
  RunLogOptions opts;
  long long calls, steps, iterTotal, iterMax, convFailures, failedCalls;
  double dtMin, dtMax, wall, solve, io;
  int numEqn;
  RunLogSegment() : calls(0), steps(0), iterTotal(0), iterMax(0), convFailures(0), failedCalls(0),
                    dtMin(0), dtMax(0), wall(0), solve(0), io(0), numEqn(0) {}
};

struct RunLogModel {
  bool valid;
  int ndm, ndf, numNodes, numElements, numEqn;
  std::map<std::string, int> elementTypes, materialTypes;
  RunLogModel() : valid(false), ndm(0), ndf(0), numNodes(0), numElements(0), numEqn(0) {}
};

class RunLogImpl
{
public:
  std::string dir;
  long long jobId, stepId;
  int rank, np;
  bool scriptError;
  std::string interpreter, executable, mpi;
  std::string startUtc;
  double t0;
  bool done;
  bool warned;
  double lastCheckpoint;

  std::string scriptPath, scriptSha;

  RunLogOptions opts;
  std::vector<RunLogSegment> segs;
  long long segmentsMerged;
  int cur;                    // current segment index, -1 outside analyze
  double callT0, stepT0Time;
  long long callSteps;
  int callRequested;

  double solveOutside, ioOutside;

  RunLogModel model, best;
  const Domain *modelDomain;

  std::set<std::string> outputFiles;
  long long recorders;

  RunLogImpl() : jobId(0), stepId(0), rank(0), np(1), scriptError(false), t0(0), done(false), warned(false),
                 lastCheckpoint(0), segmentsMerged(0), cur(-1), callT0(0), stepT0Time(0),
                 callSteps(0), callRequested(0), solveOutside(0), ioOutside(0),
                 modelDomain(0), recorders(0) {}

  void findScript(void);
  void snapshotModel(Domain *theDomain);
  std::string render(bool final, const char *exitStatus, double wall, const std::vector<double> *segMax,
                     double bytes, double files, double recs, double rssMax, double rssSum,
                     double nodesSum, double elesSum, bool reduced);
  void write(const std::string &text);
};

// ---------------------------------------------------------- script

void RunLogImpl::findScript(void)
{
#ifndef _WIN32
  FILE *f = fopen("/proc/self/cmdline", "rb");
  if (f == 0) return;
  std::string all;
  char buf[4096];
  size_t n;
  while ((n = fread(buf, 1, sizeof(buf), f)) > 0 && all.size() < 1000000) all.append(buf, n);
  fclose(f);

  std::vector<std::string> args;
  size_t p = 0;
  while (p < all.size()) {
    size_t z = all.find('\0', p);
    if (z == std::string::npos) z = all.size();
    args.push_back(all.substr(p, z - p));
    p = z + 1;
  }
  for (size_t i = 1; i < args.size(); i++) {
    const std::string &a = args[i];
    if (a.empty() || a[0] == '-') continue;
    struct stat st;
    if (stat(a.c_str(), &st) != 0 || !S_ISREG(st.st_mode)) continue;

    // path: relative to the working directory, or the base name only
    char real[PATH_MAX], cwd[PATH_MAX];
    std::string shown;
    if (realpath(a.c_str(), real) != 0 && getcwd(cwd, sizeof(cwd)) != 0) {
      std::string r(real), c(cwd);
      if (c.size() > 1 && r.compare(0, c.size(), c) == 0 && r.size() > c.size() && r[c.size()] == '/')
        shown = r.substr(c.size() + 1);
    }
    if (shown.empty()) {
      size_t sl = a.find_last_of('/');
      shown = (sl == std::string::npos) ? a : a.substr(sl + 1);
    }
    scriptPath = shown;

    if (st.st_size <= MAX_SCRIPT_BYTES) {
      FILE *s = fopen(a.c_str(), "rb");
      if (s != 0) {
        Sha256 h;
        unsigned char b[65536];
        size_t m;
        while ((m = fread(b, 1, sizeof(b), s)) > 0) h.update(b, m);
        fclose(s);
        scriptSha = h.hex();
      }
    }
    return;
  }
#endif
}

// ----------------------------------------------------------- model

void RunLogImpl::snapshotModel(Domain *theDomain)
{
  if (theDomain == 0) return;
  int nn = theDomain->getNumNodes(), ne = theDomain->getNumElements();
  if (model.valid && modelDomain == theDomain && model.numNodes == nn && model.numElements == ne)
    return;

  // keep the largest model seen so far
  if (model.valid && (!best.valid || model.numEqn > best.numEqn ||
                      (model.numEqn == best.numEqn && model.numElements > best.numElements)))
    best = model;

  RunLogModel m;
  m.valid = true;
  m.numNodes = nn;
  m.numElements = ne;

  NodeIter &theNodes = theDomain->getNodes();
  Node *theNode = theNodes();
  if (theNode != 0) {
    m.ndm = theNode->getCrds().Size();
    m.ndf = theNode->getNumberDOF();
  }

  ElementIter &theElements = theDomain->getElements();
  Element *theEle;
  while ((theEle = theElements()) != 0) {
    const char *t = theEle->getClassType();
    if (t == 0 || strcmp(t, "UnknownMovableObject") == 0) {
      char buf[32];
      snprintf(buf, sizeof(buf), "classTag:%d", theEle->getClassTag());
      m.elementTypes[buf]++;
    } else
      m.elementTypes[t]++;
  }
  OPS_countNDMaterialTypes(m.materialTypes);
  OPS_countUniaxialMaterialTypes(m.materialTypes);
  OPS_countSectionForceDeformationTypes(m.materialTypes);

  model = m;
  modelDomain = theDomain;
}

// ----------------------------------------------------------- render

static std::string optionsJson(const RunLogOptions &o)
{
  std::string s = "{";
  bool first = true;
  struct KV { const char *k; const std::string *v; } kv[] = {
    {"system", &o.system}, {"numberer", &o.numberer}, {"constraints", &o.constraints},
    {"test", &o.test}, {"algorithm", &o.algorithm}, {"integrator", &o.integrator},
    {"analysis", &o.analysis}};
  for (size_t i = 0; i < sizeof(kv) / sizeof(kv[0]); i++) {
    if (kv[i].v->empty()) continue;
    if (!first) s += ", ";
    s += q(kv[i].k) + ": " + q(*kv[i].v);
    first = false;
  }
  if (o.hasTol) {
    if (!first) s += ", ";
    s += "\"test_tol\": " + num(o.tol);
  }
  return s + "}";
}

static std::string countsJson(const std::map<std::string, int> &m)
{
  std::string s = "{";
  bool first = true;
  for (std::map<std::string, int>::const_iterator it = m.begin(); it != m.end(); ++it) {
    if (!first) s += ", ";
    s += q(it->first) + ": " + inum(it->second);
    first = false;
  }
  return s + "}";
}

std::string RunLogImpl::render(bool final, const char *exitStatus, double wall,
                               const std::vector<double> *segMax, double bytes, double files,
                               double recs, double rssMax, double rssSum, double nodesSum,
                               double elesSum, bool reduced)
{
  std::string s = "{\n";
  s += "  \"schema\": \"esmeralda-run/1\",\n";
  s += "  \"app\": \"opensees\",\n";
#ifdef OPENSEES_VERSION
  std::string commit = OPENSEES_VERSION;
#else
  std::string commit = "unknown";
#endif
  s += "  \"app_version\": " + q(std::string(OPS_VERSION) + " " + commit.substr(0, 9)) + ",\n";
  s += "  \"git_commit\": " + q(commit) + ",\n";
  std::string build;
#if defined(__clang__)
  build = std::string("clang ") + __clang_version__;
#elif defined(__GNUC__)
  build = std::string("gcc ") + __VERSION__;
#elif defined(_MSC_VER)
  build = "msvc " + inum(_MSC_VER);
#endif
  if (!executable.empty()) build += "; " + executable;
  if (!mpi.empty()) build += "; " + mpi;
  s += "  \"build\": " + q(build) + ",\n";
  if (!interpreter.empty()) s += "  \"interpreter\": " + q(interpreter) + ",\n";

  // slurm
  s += "  \"slurm\": {\"job_id\": " + inum(jobId) + ", \"step_id\": " + inum(stepId);
  const char *nl = envOrNull("SLURM_STEP_NODELIST");
  if (nl == 0) nl = envOrNull("SLURM_JOB_NODELIST");
  if (nl != 0) {
    std::vector<std::string> nodes = expandNodeList(nl);
    s += ", \"nodes\": [";
    for (size_t i = 0; i < nodes.size(); i++) s += (i ? ", " : "") + q(nodes[i]);
    s += "]";
  }
  long long nt = envInt("SLURM_STEP_NUM_TASKS", envInt("SLURM_NTASKS", -1));
  if (nt >= 0) s += ", \"ntasks\": " + inum(nt);
  long long cpt = envInt("SLURM_CPUS_PER_TASK", -1);
  if (cpt >= 0) s += ", \"cpus_per_task\": " + inum(cpt);
  s += ", \"mpi_ranks\": " + inum(np);
  s += "},\n";

  s += "  \"start_utc\": " + q(startUtc) + ",\n";
  s += "  \"end_utc\": " + q(utcNow()) + ",\n";
  s += "  \"wall_s\": " + num(wall) + ",\n";
  if (exitStatus != 0) s += "  \"exit\": " + q(exitStatus) + ",\n";
  s += std::string("  \"final\": ") + (final ? "true" : "false") + ",\n";

  if (!scriptPath.empty()) {
    s += "  \"input\": {\"script\": " + q(scriptPath);
    if (!scriptSha.empty()) s += ", \"script_sha256\": " + q(scriptSha);
    s += "},\n";
  }

  // model: the largest one analyzed
  RunLogModel m = best;
  if (model.valid && (!m.valid || model.numEqn > m.numEqn ||
                      (model.numEqn == m.numEqn && model.numElements > m.numElements)))
    m = model;
  if (m.valid) {
    s += "  \"model\": {\"ndm\": " + inum(m.ndm) + ", \"ndf\": " + inum(m.ndf) +
         ", \"n_nodes\": " + inum(m.numNodes) + ", \"n_elements\": " + inum(m.numElements) +
         ", \"n_equations\": " + inum(m.numEqn) +
         ",\n            \"element_types\": " + countsJson(m.elementTypes) +
         ",\n            \"material_types\": " + countsJson(m.materialTypes);
    if (np > 1 && reduced)
      s += ",\n            \"n_nodes_all_ranks\": " + num(nodesSum) +
           ", \"n_elements_all_ranks\": " + num(elesSum);
    s += "},\n";
  }

  // options: those of the last analysis segment, else the current ones
  s += "  \"options\": " + optionsJson(segs.empty() ? opts : segs.back().opts) + ",\n";

  s += "  \"analysis\": [";
  for (size_t i = 0; i < segs.size(); i++) {
    const RunLogSegment &g = segs[i];
    double w = g.wall, so = g.solve, io = g.io;
    if (segMax != 0 && segMax->size() == 3 * segs.size()) {
      w = (*segMax)[3 * i]; so = (*segMax)[3 * i + 1]; io = (*segMax)[3 * i + 2];
    }
    double as = w - so - io;
    if (as < 0) as = 0;
    s += (i ? ",\n" : "\n");
    s += "    {\"name\": " + q(g.kind + " #" + inum((long long)i + 1)) + ", \"kind\": " + q(g.kind) +
         ", \"analyze_calls\": " + inum(g.calls) + ", \"steps\": " + inum(g.steps) +
         ", \"iterations_total\": " + inum(g.iterTotal) + ", \"iterations_max\": " + inum(g.iterMax) +
         ", \"convergence_failures\": " + inum(g.convFailures) +
         ", \"failed_calls\": " + inum(g.failedCalls);
    if (g.steps > 0 || g.convFailures > 0)
      s += ", \"dt_min\": " + num(g.dtMin) + ", \"dt_max\": " + num(g.dtMax);
    s += ", \"n_equations\": " + inum(g.numEqn) + ", \"wall_s\": " + num(w) +
         ", \"phases_s\": {\"assemble\": " + num(as) + ", \"solve\": " + num(so) + ", \"io\": " + num(io) + "}" +
         ",\n     \"options\": " + optionsJson(g.opts) + "}";
  }
  s += segs.empty() ? "],\n" : "\n  ],\n";
  if (segmentsMerged > 0) s += "  \"analysis_merged_into_last\": " + inum(segmentsMerged) + ",\n";

  s += "  \"io\": {\"bytes_written\": " + num(bytes) + ", \"files_written\": " + num(files) +
       ", \"recorders\": " + num(recs) + ", \"io_s_outside_analysis\": " + num(ioOutside) + "},\n";
  s += "  \"peak_rss_kb\": " + num(rssMax);
  if (np > 1 && reduced) s += ",\n  \"peak_rss_kb_sum_ranks\": " + num(rssSum);
  s += ",\n  \"mpi_reduced\": " + std::string(reduced ? "true" : "false");
  s += "\n}\n";
  return s;
}

void RunLogImpl::write(const std::string &text)
{
#ifndef _WIN32
  char name[512];
  snprintf(name, sizeof(name), "%s/%lld.%lld.opensees.%ld.json", dir.c_str(), jobId, stepId, (long)getpid());
  std::string fin(name), tmp = fin + ".tmp";
  bool ok = false;
  int fd = open(tmp.c_str(), O_WRONLY | O_CREAT | O_TRUNC | O_NOFOLLOW, 0600);
  if (fd >= 0) {
    fchmod(fd, 0600);
    size_t off = 0;
    ok = true;
    while (off < text.size()) {
      ssize_t w = ::write(fd, text.data() + off, text.size() - off);
      if (w <= 0) { ok = false; break; }
      off += (size_t)w;
    }
    if (close(fd) != 0) ok = false;
    if (ok) ok = (rename(tmp.c_str(), fin.c_str()) == 0);
    if (!ok) unlink(tmp.c_str());
  }
  if (!ok && !warned) {
    warned = true;
    fprintf(stderr, "OpenSees run record: could not write to %s (ignored)\n", dir.c_str());
  }
#endif
}

// ======================================================================

RunLog::RunLog() : impl(new RunLogImpl) {}
RunLog::~RunLog() { delete impl; }

double RunLog::now(void)
{
#ifndef _WIN32
  struct timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return ts.tv_sec + 1e-9 * ts.tv_nsec;
#else
  return (double)clock() / CLOCKS_PER_SEC;
#endif
}

void RunLog::noteOption(const char *key, const char *value)
{
  if (key == 0 || value == 0) return;
  RunLogOptions &o = impl->opts;
  std::string v(value);
  if (strcmp(key, "system") == 0) o.system = v;
  else if (strcmp(key, "numberer") == 0) o.numberer = v;
  else if (strcmp(key, "constraints") == 0) o.constraints = v;
  else if (strcmp(key, "algorithm") == 0) o.algorithm = v;
  else if (strcmp(key, "integrator") == 0) o.integrator = v;
  else if (strcmp(key, "analysis") == 0) o.analysis = v;
}

void RunLog::noteTest(const char *type, double tol, bool hasTol)
{
  if (type == 0) return;
  impl->opts.test = type;
  impl->opts.hasTol = hasTol;
  impl->opts.tol = hasTol ? tol : 0.0;
}

void RunLog::setFlavor(const char *interpreter, const char *executable, const char *mpi)
{
  if (interpreter) impl->interpreter = interpreter;
  if (executable) impl->executable = executable;
  if (mpi) impl->mpi = mpi;
}

void RunLog::setRank(int rank, int np)
{
  impl->rank = rank;
  impl->np = np > 0 ? np : 1;
}

void RunLog::analyzeBegin(const char *kind, Domain *theDomain, int numSteps)
{
  RunLogImpl &d = *impl;
  if (d.cur >= 0) return;   // nested analyze (e.g. a sub-analysis): counted in the outer one
  d.snapshotModel(theDomain);

  std::string k = kind ? kind : "";
  if (d.segs.empty() || d.segs.back().kind != k || !(d.segs.back().opts == d.opts)) {
    if ((int)d.segs.size() < MAX_SEGMENTS) {
      RunLogSegment g;
      g.kind = k;
      g.opts = d.opts;
      d.segs.push_back(g);
    } else
      d.segmentsMerged++;
  }
  d.cur = (int)d.segs.size() - 1;
  d.segs[d.cur].calls++;
  d.callT0 = now();
  d.callSteps = 0;
  d.callRequested = numSteps;
}

void RunLog::analyzeEnd(int result, bool resultKnown)
{
  RunLogImpl &d = *impl;
  if (d.cur < 0) return;
  RunLogSegment &g = d.segs[d.cur];
  g.wall += now() - d.callT0;
  if (resultKnown ? (result < 0) : (d.callSteps < d.callRequested)) g.failedCalls++;
  d.cur = -1;
}

void RunLog::stepBegin(double domainTime)
{
  impl->stepT0Time = domainTime;
}

void RunLog::stepEnd(int result, int iterations, double domainTime, int numEqn)
{
  RunLogImpl &d = *impl;
  if (d.cur < 0) return;
  RunLogSegment &g = d.segs[d.cur];
  if (numEqn > g.numEqn) g.numEqn = numEqn;
  if (d.model.valid && numEqn > d.model.numEqn) d.model.numEqn = numEqn;
  if (iterations < 0) iterations = 0;
  g.iterTotal += iterations;
  if (iterations > g.iterMax) g.iterMax = iterations;

  double dt = fabs(domainTime - d.stepT0Time);
  if (g.steps == 0 && g.convFailures == 0) { g.dtMin = dt; g.dtMax = dt; }
  else {
    if (dt < g.dtMin) g.dtMin = dt;
    if (dt > g.dtMax) g.dtMax = dt;
  }
  if (result < 0) {
    g.convFailures++;
  } else {
    g.steps++;
    d.callSteps++;
  }

  // periodic partial record (rank 0, no MPI), so that killed jobs leave one
  if (d.rank == 0) {
    double t = now();
    if (t - d.lastCheckpoint > CHECKPOINT_INTERVAL_S) {
      d.lastCheckpoint = t;
      try {
        struct rusage ru;
        double rss = (getrusage(RUSAGE_SELF, &ru) == 0) ? (double)ru.ru_maxrss : 0.0;
        double bytes = 0;
        for (std::set<std::string>::const_iterator it = d.outputFiles.begin(); it != d.outputFiles.end(); ++it) {
          struct stat st;
          if (stat(it->c_str(), &st) == 0) bytes += (double)st.st_size;
        }
        d.write(d.render(false, 0, t - d.t0, 0, bytes, (double)d.outputFiles.size(), (double)d.recorders,
                         rss, rss, 0, 0, false));
      } catch (...) {}
    }
  }
}

void RunLog::addSolveTime(double seconds)
{
  if (impl->cur >= 0) impl->segs[impl->cur].solve += seconds;
  else impl->solveOutside += seconds;
}

void RunLog::addIOTime(double seconds)
{
  if (impl->cur >= 0) impl->segs[impl->cur].io += seconds;
  else impl->ioOutside += seconds;
}

void RunLog::noteOutputFile(const char *path)
{
  if (path != 0 && impl->outputFiles.size() < 100000) impl->outputFiles.insert(path);
}

void RunLog::noteRecorder(void)
{
  impl->recorders++;
}

bool RunLog::finished(void) const
{
  return impl->done;
}

void RunLog::noteScriptError(void)
{
  impl->scriptError = true;
}

void RunLog::finish(const char *exitStatus, ReduceFn reduce)
{
  RunLogImpl &d = *impl;
  if (d.done) return;
  d.done = true;
  if (d.scriptError && exitStatus != 0 && strcmp(exitStatus, "ok") == 0) exitStatus = "error";
  if (d.cur >= 0) analyzeEnd(-1, true);
  try {
    double wall = now() - d.t0;

    double bytes = 0;
    for (std::set<std::string>::const_iterator it = d.outputFiles.begin(); it != d.outputFiles.end(); ++it) {
      struct stat st;
      if (stat(it->c_str(), &st) == 0) bytes += (double)st.st_size;
    }
    double files = (double)d.outputFiles.size(), recs = (double)d.recorders;
    double rss = 0;
    struct rusage ru;
    if (getrusage(RUSAGE_SELF, &ru) == 0) rss = (double)ru.ru_maxrss;
    RunLogModel m = d.model.valid ? d.model : d.best;
    double nodes = m.numNodes, eles = m.numElements;

    std::vector<double> segMax;
    double rssMax = rss, rssSum = rss;
    bool reduced = false;
    if (reduce != 0 && d.np > 1) {
      // every rank calls the same sequence of reductions
      double n[2] = {(double)d.segs.size(), (double)d.segs.size()};
      reduce(&n[0], 1, 1);
      reduce(&n[1], 1, 2);
      double sums[5] = {bytes, files, recs, nodes, eles};
      reduce(sums, 5, 0);
      bytes = sums[0]; files = sums[1]; recs = sums[2]; nodes = sums[3]; eles = sums[4];
      double r[2] = {rss, rss};
      reduce(&r[0], 1, 1);
      reduce(&r[1], 1, 0);
      rssMax = r[0]; rssSum = r[1];
      double w = wall;
      reduce(&w, 1, 1);
      wall = w;
      if (n[0] == n[1] && !d.segs.empty()) {
        segMax.resize(3 * d.segs.size());
        for (size_t i = 0; i < d.segs.size(); i++) {
          segMax[3 * i] = d.segs[i].wall;
          segMax[3 * i + 1] = d.segs[i].solve;
          segMax[3 * i + 2] = d.segs[i].io;
        }
        reduce(&segMax[0], (int)segMax.size(), 1);
      }
      reduced = true;
    }
    if (d.rank != 0) return;
    d.write(d.render(true, exitStatus, wall, segMax.empty() ? 0 : &segMax, bytes, files, recs,
                     rssMax, rssSum, nodes, eles, reduced));
  } catch (...) {
  }
}

void RunLog::start(const char *dir)
{
  RunLogImpl &d = *impl;
  d.dir = dir;
  d.jobId = envInt("SLURM_JOB_ID", 0);
  d.stepId = envInt("SLURM_STEP_ID", 0);
  if (d.stepId < 0) d.stepId = 0;
  d.startUtc = utcNow();
  d.t0 = now();
  d.lastCheckpoint = d.t0;
  d.findScript();
}

void RunLog::finishAtExit(void)
{
  if (impl->done) return;
  // reached without the interpreter's normal exit: a Tcl run that called
  // exit() from inside OpenSees is an error; for Python the status is unknown
  finish(impl->interpreter == "tcl" ? "error" : 0);
}

// ---------------------------------------------------------- start-up

namespace {

void runLogAtExit(void)
{
  if (ops_TheRunLog != 0) ops_TheRunLog->finishAtExit();
}

struct RunLogStarter {
  RunLogStarter() {
    const char *dir = envOrNull("ESMERALDA_RUNLOG_DIR");
    const char *job = envOrNull("SLURM_JOB_ID");
    if (dir == 0 || job == 0) return;
    try {
      RunLog *r = new RunLog();
      r->start(dir);
      ops_TheRunLog = r;
      atexit(runLogAtExit);
    } catch (...) {
      ops_TheRunLog = 0;
    }
  }
};

RunLogStarter theRunLogStarter;

} // namespace
