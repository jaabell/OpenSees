/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
**                                                                    **
** (C) Copyright 1999, The Regents of the University of California    **
** All Rights Reserved.                                               **
** ****************************************************************** */

// RunLog: optional per-run record for cluster run databases.
//
// Enabled only when ESMERALDA_RUNLOG_DIR is non-empty and SLURM_JOB_ID is set
// at program start. Then rank 0 writes one JSON file (schema esmeralda-run/1)
// into that directory at exit. When disabled, ops_TheRunLog is null and every
// hook is a single pointer test.
//
// Hooks never throw, never stop the analysis and never write to stdout.

#ifndef RunLog_h
#define RunLog_h

class Domain;

class RunLogImpl;

class RunLog
{
public:
  // reduction callback supplied by MPI executables: op 0 = sum, 1 = max, 2 = min
  typedef void (*ReduceFn)(double *data, int n, int op);

  // options set by the analysis commands (system, numberer, constraints,
  // test, algorithm, integrator, analysis)
  void noteOption(const char *key, const char *value);
  void noteTest(const char *type, double tol, bool hasTol);

  // executable flavour and MPI rank, from the main programs
  void setFlavor(const char *interpreter, const char *executable, const char *mpi);
  void setRank(int rank, int np);
  // the main script stopped with an error (the Tcl interpreter exits 0 anyway)
  void noteScriptError(void);

  // analyze() of StaticAnalysis / DirectIntegrationAnalysis /
  // VariableTimeStepDirectIntegrationAnalysis
  void analyzeBegin(const char *kind, Domain *theDomain, int numSteps);
  // resultKnown false: the call failed if fewer steps converged than requested
  void analyzeEnd(int result, bool resultKnown);
  void stepBegin(double domainTime);
  void stepEnd(int result, int iterations, double domainTime, int numEqn);

  // timings and output
  void addSolveTime(double seconds);
  void addIOTime(double seconds);
  void noteOutputFile(const char *path);
  void noteRecorder(void);

  // write the final record; reduce may be null (serial or rank-0 only)
  void finish(const char *exitStatus, ReduceFn reduce = 0);
  bool finished(void) const;
  void finishAtExit(void);

  // start-up (called once when the environment enables the record)
  void start(const char *dir);

  static double now(void);   // monotonic seconds

  RunLog();
  ~RunLog();

private:
  RunLogImpl *impl;
};

// null unless enabled at start-up
extern RunLog *ops_TheRunLog;

// scope helpers: zero cost when ops_TheRunLog is null
class RunLogTimer
{
public:
  explicit RunLogTimer(int what) : kind(what), t0(ops_TheRunLog != 0 ? RunLog::now() : 0.0) {}
  ~RunLogTimer() {
    if (ops_TheRunLog != 0) {
      double dt = RunLog::now() - t0;
      if (kind == 0) ops_TheRunLog->addSolveTime(dt);
      else ops_TheRunLog->addIOTime(dt);
    }
  }
private:
  int kind;      // 0 solve, 1 io
  double t0;
};

class RunLogAnalyzeScope
{
public:
  RunLogAnalyzeScope(const char *kind, Domain *theDomain, int numSteps)
    : active(ops_TheRunLog != 0), result(0), known(false) {
    if (active) ops_TheRunLog->analyzeBegin(kind, theDomain, numSteps);
  }
  ~RunLogAnalyzeScope() {
    if (active && ops_TheRunLog != 0) ops_TheRunLog->analyzeEnd(result, known);
  }
  int done(int r) { result = r; known = true; return r; }
private:
  bool active;
  int result;
  bool known;
};

#endif
