/* ****************************************************************** **
**    OpenSees System for Earthquake Engineering Simulation           **
**          Pacific Earthquake Engineering Research Center            **
**                                                                    **
**                                                                    **
** (C) Copyright 1999, The Regents of the University of California    **
** All Rights Reserved.                                               **
**                                                                    **
** Commercial use of this program without express permission of the   **
** University of California, Berkeley, is strictly prohibited.  See   **
** file 'COPYRIGHT'  in main directory for information on usage and   **
** redistribution,  and for a DISCLAIMER OF ALL WARRANTIES.           **
**                                                                    **
** Developed by:                                                      **
**   Frank McKenna (fmckenna@ce.berkeley.edu)                         **
**   Gregory L. Fenves (fenves@ce.berkeley.edu)                       **
**   Filip C. Filippou (filippou@ce.berkeley.edu)                     **
**                                                                    **
** ****************************************************************** */
                                                                        
// $Revision$
// $Date$
// $URL$
                                                                        
                                                                        
// Written: fmk 
// Created: 04/98
//
// Description: This file contains the functions that will be called by
// the interpreter when the appropriate command name is specified,
// see tkAppInit.C for command names.

#include <classTags.h>
#include <Ladruno_mutation.h>   // Ladruno: ADR-87 D2 mutation gates
#include <LadrunoThreads.h>     // Ladruno WP-107: element-loop thread count

#include <DOF_Group.h>

#ifdef _PARALLEL_PROCESSING
#include <mpi.h>
#elif _PARALLEL_INTERPRETERS
#include <mpi.h>
#endif

extern "C" {
#include <tcl.h>
}

#include <OPS_Globals.h>
#include <TclModelBuilder.h>
#include <Matrix.h>
#include <iostream>
#include <set>
#include <algorithm>

extern void OPS_clearAllUniaxialMaterial(void);
extern void OPS_clearAllNDMaterial(void);
extern void OPS_clearAllSectionForceDeformation(void);
extern void OPS_clearAllSectionRepres(void);

extern void OPS_clearAllHystereticBackbone(void);
extern void OPS_clearAllStiffnessDegradation(void);
extern void OPS_clearAllStrengthDegradation(void);
extern void OPS_clearAllUnloadingRule(void);

int OPS_sectionLocation();
int OPS_sectionWeight();
int OPS_sectionTag();
int OPS_sectionDisplacement();

// the following is a little kludgy but it works!
#ifdef _USING_STL_STREAMS

#include <iomanip>
using std::ios;
#include <iostream>
using std::ofstream;
 
#else

#include <StandardStream.h>
#include <FileStream.h>
#include <DummyStream.h>

bool OPS_suppressOpenSeesOutput = false;
bool OPS_showHeader = true;
StandardStream sserr;
OPS_Stream *opserrPtr = &sserr;

#endif


#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <vector>

#include <elementAPI.h>
extern "C" int         OPS_ResetInputNoBuilder(ClientData clientData, Tcl_Interp * interp, int cArg, int mArg, TCL_Char * *argv, Domain * domain);

#include <packages.h>

#include <FEM_ObjectBrokerAllClasses.h>

#include <Timer.h>
#include <Profiler.h>   // Ladruno stack profiler (HDF5 writer comes via Profiler.h)
#include <ProfilerRunMeta.h>   // Ladruno ADR-75 P1i: nElem/nNode/threads (Tcl twin)
#include <LadrunoStaggeredDriver.h>   // Ladruno (ADR-73 P2): iterated fixed-stress overlay driver
#include <ModelBuilder.h>
#include "commands.h"

// domain
 #ifdef _PARALLEL_PROCESSING
#include <PartitionedDomain.h>
#else
#include <Domain.h>
#endif
#include <RelativeMassDamping.h>  // Ladruno (relativeMassDamping); WP-183: outside the
                                  // _PARALLEL_PROCESSING #else, OpenSeesSP uses it too

#include <Information.h>
#include <Element.h>
#include <Node.h>
#include <ElementIter.h>
#include <NodeIter.h>
#include <LoadPattern.h>
#include <LoadPatternIter.h>
#include <NodalLoad.h>
#include <NodalLoadIter.h>
#include <ElementalLoad.h>
#include <ElementalLoadIter.h>
#include <ParameterIter.h>
#include <SP_Constraint.h> //Joey UC Davis
#include <SP_ConstraintIter.h> //Joey UC Davis
#include <MP_Constraint.h>
#include <MP_ConstraintIter.h>
#include <Parameter.h>
#include <ParameterIter.h>
#include <InitialStateParameter.h>
#include <ElementStateParameter.h>
#include <Pressure_Constraint.h>

// analysis model
#include <AnalysisModel.h>

// convergence tests
#include <CTestNormUnbalance.h>
#include <LadrunoStabilizedUnbalance.h>   // Ladruno
#include <CTestNormDispIncr.h>
#include <CTestEnergyIncr.h>
#include <CTestRelativeNormUnbalance.h>
#include <CTestRelativeNormDispIncr.h>
#include <CTestRelativeEnergyIncr.h>
#include <CTestRelativeTotalNormDispIncr.h>
#include <CTestFixedNumIter.h>
#include <NormDispAndUnbalance.h>
#include <NormDispOrUnbalance.h>

#include <CTestPFEM.h>

// soln algorithms
#include <Linear.h>
#include <NewtonRaphson.h>
#include <NewtonLineSearch.h>
#include <ModifiedNewton.h>
#include <Broyden.h>
#include <BFGS.h>
#include <KrylovNewton.h>
#include <PeriodicNewton.h>
#include <AcceleratedNewton.h>
#include <LadrunoFactorReuse.h>   // Ladruno WP-188
#include <ExpressNewton.h>

// accelerators
#include <RaphsonAccelerator.h>
#include <PeriodicAccelerator.h>
#include <KrylovAccelerator.h>
#include <SecantAccelerator1.h>
#include <SecantAccelerator2.h>
#include <SecantAccelerator3.h>
//#include <MillerAccelerator.h>

// line searches
#include <BisectionLineSearch.h>
#include <InitialInterpolatedLineSearch.h>
#include <RegulaFalsiLineSearch.h>
#include <SecantLineSearch.h>

// constraint handlers
#include <PlainHandler.h>
#include <PenaltyConstraintHandler.h>
//#include <PenaltyHandlerNoHomoSPMultipliers.h>
#include <LagrangeConstraintHandler.h>
#include <TransformationConstraintHandler.h>

extern void* OPS_AutoConstraintHandler(void);

// numberers
#include <PlainNumberer.h>
#include <DOF_Numberer.h>

// integrators
// #include <HarmonicSteadyState.h>
#include <LoadControl.h>
#include <StagedLoadControl.h>
#include <ArcLength.h>
#include <ArcLength1.h>
#include <HSConstraint.h>
#include <MinUnbalDispNorm.h>
#include <DisplacementControl.h>
#include <EQPath.h>

#include <PFEMIntegrator.h>

#include <Integrator.h>//Abbas

//  recorders
#include <Recorder.h> //SAJalali

// transformations
#include <CrdTransf.h>

extern void *OPS_NewtonRaphsonAlgorithm(void);
extern void *OPS_ExpressNewton(void);
extern void *OPS_ModifiedNewton(void);
extern void *OPS_NewtonHallM(void);

extern void *OPS_Newmark(void);
extern void *OPS_StagedNewmark(void);
extern void *OPS_GimmeMCK(void);
//extern void *OPS_HarmonicSteadyState(void);
extern void *OPS_AlphaOS(void);
extern void *OPS_AlphaOS_TP(void);
extern void *OPS_AlphaOSGeneralized(void);
extern void *OPS_AlphaOSGeneralized_TP(void);
extern void *OPS_ExplicitDifference(void);
extern void *OPS_CentralDifference(void);
extern void *OPS_ExplicitBathe(void);
extern void *OPS_ExplicitBatheLNVD(void);
extern void *OPS_CentralDifferenceLadruno(void);
extern void *OPS_CentralDifferenceSMS(void);   // Ladruno (selective mass scaling)
extern void *OPS_CentralDifferenceSMSConsistent(void);   // Ladruno
extern void *OPS_ExplicitBatheSMS(void);   // Ladruno
extern void *OPS_ExplicitBatheSMSConsistent(void);   // Ladruno
extern void *OPS_ExplicitBatheLNVDSMS(void);   // Ladruno
extern void *OPS_ExplicitBatheLNVDSMSConsistent(void);   // Ladruno
extern void *OPS_LadrunoArcLength(void);   // Ladruno
extern void *OPS_LadrunoLoadControl(void);   // Ladruno (ADR-80 S1)
extern void *OPS_LadrunoIndirectControl(void);   // Ladruno
extern void *OPS_LadrunoDynamicRelaxation(void);   // Ladruno
extern void *OPS_ExplicitDifferenceStatic(void);
extern void *OPS_CentralDifferenceAlternative(void);
extern void *OPS_CentralDifferenceNoDamping(void);
extern void *OPS_Collocation(void);
extern void *OPS_CollocationHSFixedNumIter(void);
extern void *OPS_CollocationHSIncrLimit(void);
extern void *OPS_CollocationHSIncrReduct(void);
extern void *OPS_GeneralizedAlpha(void);
extern void *OPS_HHT(void);
extern void *OPS_LadrunoHHT(void);   // Ladruno (ADR-52 W3-I2): sensitivity/DDM HHT
extern void *OPS_LadrunoGeneralizedAlpha(void);   // Ladruno (ADR-52 W3-I2): sensitivity/DDM generalized-alpha
extern void *OPS_HHT_TP(void);
extern void *OPS_HHTExplicit(void);
extern void *OPS_HHTExplicit_TP(void);
extern void *OPS_HHTGeneralized(void);
extern void *OPS_HHTGeneralized_TP(void);
extern void *OPS_HHTGeneralizedExplicit(void);
extern void *OPS_HHTGeneralizedExplicit_TP(void);
extern void *OPS_HHTHSFixedNumIter(void);
extern void *OPS_HHTHSFixedNumIter_TP(void);
extern void *OPS_HHTHSIncrLimit(void);
extern void *OPS_HHTHSIncrLimit_TP(void);
extern void *OPS_HHTHSIncrReduct(void);
extern void *OPS_HHTHSIncrReduct_TP(void);
extern void *OPS_KRAlphaExplicit(void);
extern void *OPS_KRAlphaExplicit_TP(void);
extern void *OPS_NewmarkExplicit(void);
extern void *OPS_NewmarkHSFixedNumIter(void);
extern void *OPS_NewmarkHSIncrLimit(void);
extern void *OPS_NewmarkHSIncrReduct(void);
extern void *OPS_WilsonTheta(void);

// for response spectrum analysis
extern int OPS_DomainModalProperties(void);
extern int OPS_ResponseSpectrumAnalysis(void);
extern int OPS_sdfResponse(void);

// Ladruno (ADR 44): modal-superposition transient + frequency-domain commands.
// The classic exes (built from SRC/tcl/) advertise these in the splash banner but
// commands.cpp never registered them — they were only wired in the unbuilt
// TclInterpreter (TclWrapper.cpp), so classic .tcl users hit "invalid command
// name". Register them here, mirroring the responseSpectrumAnalysis bridge.
extern int OPS_LadrunoModalResponseHistory(void);   // P1a: modalResponseHistory
extern int OPS_LadrunoFrequencyResponse(void);      // P2:  frequencyResponse
extern int OPS_LadrunoSteadyStateDynamics(void);    // P2:  steadyStateDynamics
extern int OPS_LadrunoRandomResponse(void);         // P3:  randomResponse
extern int OPS_LadrunoResidualModes(void);          // Ladruno WP-213: residualModes
extern int OPS_LadrunoResponseSpectrumPerMode(void); // Ladruno WP-216: responseSpectrumPerMode
extern int OPS_LadrunoRitzVectors(void);            // Ladruno WP-215: ritzVectors

// Ladruno (ADR-78 P0.5): the contact verbs had the SAME gap, with a sharper
// consequence. They are implemented once in OpenSeesOutputCommands.cpp and are
// already LINKED into every target (that TU lives in the OPS_INTERPRETER object
// lib, folded into OpenSeesLIB) — but they were registered only in
// TclWrapper.cpp / PythonWrapper.cpp. So classic .tcl users, and in particular
// OpenSeesMP (which drives parallelism through THIS file, never the Python
// command engine), got "invalid command name contactSurface". Measured
// 2026-08-11 on OpenSees.exe, OpenSeesMP.exe and the installed 4a6aeec5 build;
// it is why apeGmsh's per-rank Tcl decks could not carry contact at all.
// Registration only — no parser is duplicated here.
extern int OPS_LadrunoContactSurface(void);         // ADR-39:     contactSurface
extern int OPS_LadrunoContact(void);                // ADR-39:     contact
extern int OPS_LadrunoContactPlane(void);           // ADR-39 P2a: contactPlane
extern int OPS_LadrunoContactInfo(void);            // ADR-39:     ladrunoContactInfo
extern int OPS_LadrunoContactForce(void);           // ADR-39 B3:  ladrunoContactForce
extern int OPS_LadrunoNtsOwner(void);               // Ladruno #1227: ladrunoNtsOwner
extern int OPS_LadrunoContactTangent(void);         // Ladruno WP-274: contactTangent
extern int OPS_LadrunoMortarPenetration(void);      // ADR-41 C2.2
extern int OPS_LadrunoMortarTieResidual(void);      // ADR-41 C4
extern int OPS_LadrunoEdgePenetration(void);        // ADR-57 E6
extern int OPS_LadrunoBeginAugment(void);           // ADR-41 D1
extern int OPS_LadrunoEndAugment(void);             // ADR-41 D1

// Ladruno (#729): the two SOLVER-STATE query commands had the same registration
// gap — `ladrunoArcLength` (ADR-20 Layer-B / ADR-31 rung-4) and `ladrunoDR`
// (ADR-31 rung-5) answered only under TclWrapper/PythonWrapper, so classic .tcl,
// and OpenSeesMP which drives parallelism through THIS file, got "invalid command
// name ladrunoDR" even though `integrator LadrunoDynamicRelaxation` itself parsed
// fine. Measured 2026-08-11 on OpenSees.exe.
//
// TWO traps here, both measured the hard way; see LadrunoSolverQuery.h.
//
// 1. The dispatch could NOT be externed out of OpenSeesCommands.cpp the way the
//    contact family externs OpenSeesOutputCommands.cpp. `OPS_InterpPyCmds` is on
//    this exe's link line, but nothing here referenced a symbol in that TU, so the
//    linker never pulled the object. Externing one function pulls the WHOLE file
//    and it collides: ~40 LNK2005 against elementAPI_TCL.cpp (both define the
//    elementAPI ops_get*_/ops_set*_ backend) plus unresolved OPS_SparsePython*.
//    So the shared dispatch is header-only inline — no object, no link surface,
//    and each engine binds elementAPI to its own backend.
// 2. It takes the integrator as an ARGUMENT. The no-arg OPS_Ladruno*Cmd() forms
//    read the `cmds` singleton, which only the DL engine constructs; calling those
//    from here would compile, link and be silently useless — `cmds == 0` returns 0
//    (SUCCESS) writing no output, i.e. a command that exists and answers nothing,
//    which is worse than the missing-command error it replaced. Classic Tcl owns
//    its integrators in theStaticIntegrator / theTransientIntegrator below.
#include <LadrunoSolverQuery.h>
#include <LadrunoSymmetryGuardQuery.h>   // Ladruno WP-221: same shape, takes theSOE
#include <LadrunoActivation.h>          // Ladruno WP-296: shared ladrunoActivate

extern void OPS_SetReliabilityDomain(ReliabilityDomain *);

#include <Newmark.h>
#include <StagedNewmark.h>
#include <TRBDF2.h>
#include <TRBDF3.h>
#include <Newmark1.h>
#include <Houbolt.h>
#include <ParkLMS3.h>
#include <BackwardEuler.h>
#include <ExplicitDifference.h>

// analysis
#include <StaticAnalysis.h>
#include <DirectIntegrationAnalysis.h>
#include <VariableTimeStepDirectIntegrationAnalysis.h>

#include <PFEMAnalysis.h>

// system of eqn and solvers
#include <BandSPDLinSOE.h>
#include <BandSPDLinLapackSolver.h>

#include <BandGenLinSOE.h>
#include <BandGenLinLapackSolver.h>

#include <ConjugateGradientSolver.h>

#ifdef _ITPACK
#include <ItpackLinSOE.h>
#include <ItpackLinSolver.h>
#endif

#include <FullGenLinSOE.h>
#include <FullGenLinLapackSolver.h>

#include <ProfileSPDLinSOE.h>
#include <ProfileSPDLinDirectSolver.h>
#include <DiagonalSOE.h>
#include <DiagonalDirectSolver.h>

#include <SProfileSPDLinSolver.h>
#include <SProfileSPDLinSOE.h>

// #include <ProfileSPDLinDirectBlockSolver.h>
// #include <ProfileSPDLinDirectThreadSolver.h>
// #include <ProfileSPDLinDirectSkypackSolver.h>
// #include <BandSPDLinThreadSolver.h>

#include <SparseGenColLinSOE.h>
#include <PFEMSolver.h>
#include <PFEMSolver_Umfpack.h>
#include <PFEMLinSOE.h>
#include <PFEMCompressibleSolver.h>
#include <PFEMCompressibleLinSOE.h>
#ifdef _MUMPS
#include <PFEMSolver_Mumps.h>
#include <PFEMCompressibleSolver_Mumps.h>
#endif

#ifdef _THREADS
#include <ThreadedSuperLU.h>
#else
#include <SuperLU.h>
#endif

#ifdef _CUSP
#include <CuSPSolver.h>
#endif

#ifdef _CULAS4
#include <CulaSparseSolverS4.h>
#endif

#ifdef _CULAS5
#include <CulaSparseSolverS5.h>
#endif

#ifdef _MUMPS
#ifdef _PARALLEL_PROCESSING
#include <MumpsParallelSOE.h>
#include <MumpsParallelSolver.h>
#elif _PARALLEL_INTERPRETERS
#include <MumpsParallelSOE.h>
#include <MumpsParallelSolver.h>
#else
#include <MumpsSOE.h>
#include <MumpsSolver.h>
#endif
#endif

// Ladruno ADR-75 P1d: MKL PARDISO — the desktop (shared-memory) sparse-direct
// back-end, reachable from Tcl as `system Pardiso`.
#ifdef _PARDISO
#include <PARDISOGenLinSOE.h>
#include <PARDISOGenLinSolver.h>
#endif

#ifdef _PETSC
#include <PetscSOE.h>
#include <PetscSolver.h>
#include <SparseGenRowLinSOE.h>
#include <PetscSparseSeqSolver.h>
#endif

#include <SparseGenRowLinSOE.h>
#include <SymSparseLinSOE.h>
#include <SymSparseLinSolver.h>
#include <UmfpackGenLinSOE.h>
#include <UmfpackGenLinSolver.h>
#include <EigenSOE.h>
#include <EigenSolver.h>
#include <ArpackSOE.h>
#include <ArpackSolver.h>
#include <SymArpackSOE.h>
#include <SymArpackSolver.h>
#include <BandArpackSOE.h>
#include <BandArpackSolver.h>
#include <SymBandEigenSOE.h>
#include <SymBandEigenSolver.h>
#include <FullGenEigenSOE.h>
#include <FullGenEigenSolver.h>
#if defined(_PARALLEL_INTERPRETERS) && defined(_LADRUNO_CMS)
#include <LadrunoCMSOptions.h>
#include <LadrunoCMSEigenSOE.h>
#include <LadrunoCMSEigenSolver.h>
#endif
// Ladruno ADR-43 (apeGmsh ADR 0077): classic-Tcl parity for band-targeted
// FEAST — reachable from OpenSees.exe / OpenSeesMP.exe (the interpreter
// parser OPS_eigenFeast was openseespy/PyMP-only). Under _PARALLEL_INTERPRETERS
// (OpenSeesMP) the inner contour solve routes through the distributed
// LadrunoDistBlockZKernel (dmumps L3), exactly as the interpreter path.
#include <FeastEigenSOE.h>
#include <FeastEigenSolver.h>

#ifdef _CUDA
#include <BandGenLinSOE_Single.h>
#include <BandGenLinLapackSolver_Single.h>
#endif


// graph
#include <RCM.h>
#include <AMDNumberer.h>

#include <ErrorHandler.h>
#include <ConsoleErrorHandler.h>

#ifdef _NOGRAPHICS

#else
#include <TclVideoPlayer.h>
#endif

#include <FE_Datastore.h>

#ifdef _RELIABILITY
// AddingSensitivity:BEGIN /////////////////////////////////////////////////
#include <ReliabilityDomain.h>
#include <SensitivityAlgorithm.h>
// #include <SensitivityIntegrator.h>
// #include <StaticSensitivityIntegrator.h>
//#include <DynamicSensitivityIntegrator.h>
// #include <NewmarkSensitivityIntegrator.h>
// #include <NewNewmarkSensitivityIntegrator.h>
// #include <NewStaticSensitivityIntegrator.h>
// #include <PFEMSensitivityIntegrator.h>
//#include <OrigSensitivityAlgorithm.h>
//#include <NewSensitivityAlgorithm.h>
//#include <ReliabilityStaticAnalysis.h>
//#include <ReliabilityDirectIntegrationAnalysis.h>
// AddingSensitivity:END /////////////////////////////////////////////////
#include <TclReliabilityBuilder.h>

int reliability(ClientData, Tcl_Interp *, int, TCL_Char **);
int wipeReliability(ClientData, Tcl_Interp *, int, TCL_Char **);
int optimization(ClientData, Tcl_Interp *, int, TCL_Char **);  //Quan  (2)

#endif

const char * getInterpPWD(Tcl_Interp *interp);

#include <XmlFileStream.h>


#include <Response.h>

ModelBuilder *theBuilder =0;

// some global variables 
#ifdef _PARALLEL_PROCESSING

#include <DistributedDisplacementControl.h>
#include <ShadowSubdomain.h>
#include <MetisWrapper.h>
#include <ShedHeaviest.h>
#include <DomainPartitioner.h>
#include <GraphPartitioner.h>
#include <FEM_ObjectBrokerAllClasses.h>
#include <Subdomain.h>
#include <SubdomainIter.h>
#include <MachineBroker.h>
#include <MPIDiagonalSOE.h>
#include <MPIDiagonalSolver.h>

// parallel analysis
#include <StaticDomainDecompositionAnalysis.h>
#include <TransientDomainDecompositionAnalysis.h>
#include <ParallelNumberer.h>
#include <LadrunoParallelNumberer.h>   // Ladruno (ADR-74)

//  parallel soe & solvers
#include <DistributedBandSPDLinSOE.h>
#include <DistributedSparseGenColLinSOE.h>
#include <DistributedSparseGenRowLinSOE.h>
#include <DistributedBandGenLinSOE.h>
#include <DistributedDiagonalSOE.h>
#include <DistributedDiagonalSolver.h>

#define MPIPP_H
#include <DistributedSuperLU.h>
#include <DistributedProfileSPDLinSOE.h>

//MachineBroker *theMachineBroker = 0;
PartitionedDomain theDomain;
int OPS_PARALLEL_PROCESSING =0;
int OPS_NUM_SUBDOMAINS      =0;
bool OPS_PARTITIONED        =false;
bool OPS_USING_MAIN_DOMAIN  = false;
int OPS_MAIN_DOMAIN_PARTITION_ID =0;

DomainPartitioner *OPS_DOMAIN_PARTITIONER =0;
GraphPartitioner  *OPS_GRAPH_PARTITIONER =0;
LoadBalancer      *OPS_BALANCER = 0;
FEM_ObjectBroker  *OPS_OBJECT_BROKER =0;
MachineBroker     *OPS_MACHINE =0;
Channel          **OPS_theChannels = 0;

bool setMPIDSOEFlag = false;

#elif _PARALLEL_INTERPRETERS

bool setMPIDSOEFlag = false;

// parallel analysis
#include <ParallelNumberer.h>
#include <LadrunoParallelNumberer.h>   // Ladruno (ADR-74)
#include <DistributedDisplacementControl.h>

//  parallel soe & solvers
#include <DistributedBandSPDLinSOE.h>
#include <DistributedSparseGenColLinSOE.h>
#include <DistributedSparseGenRowLinSOE.h>


#include <DistributedBandGenLinSOE.h>
#include <DistributedDiagonalSOE.h>
#include <DistributedDiagonalSolver.h>
#include <MPIDiagonalSOE.h>
#include <MPIDiagonalSolver.h>
#define MPIPP_H
#include <DistributedSuperLU.h>
#include <DistributedProfileSPDLinSOE.h>

Domain theDomain;

#else

Domain theDomain;

#endif

#include <MachineBroker.h>

MachineBroker *theMachineBroker =0;
Channel **theChannels =0;
int numChannels =0;
int OPS_rank =0;
int OPS_np =0;


typedef struct parameterValues {
  char *value;
  struct parameterValues *next;
} OpenSeesTcl_ParameterValues;


typedef struct parameter {
  char *name;
  OpenSeesTcl_ParameterValues *values;
  struct parameter *next;
} OpenSeesTcl_Parameter;


static OpenSeesTcl_Parameter *theParameters = NULL;
static OpenSeesTcl_Parameter *endParameters = NULL;

static int numParam = 0;
static char **paramNames =0;
static char **paramValues =0;

AnalysisModel *theAnalysisModel =0;
EquiSolnAlgo *theAlgorithm =0;
ConstraintHandler *theHandler =0;
DOF_Numberer *theNumberer =0;
LinearSOE *theSOE =0;
EigenSOE *theEigenSOE =0;
StaticAnalysis *theStaticAnalysis = 0;
DirectIntegrationAnalysis *theTransientAnalysis = 0;
VariableTimeStepDirectIntegrationAnalysis *theVariableTimeStepTransientAnalysis = 0;
int numEigen = 0;

static PFEMAnalysis* thePFEMAnalysis = 0;

// AddingSensitivity:BEGIN /////////////////////////////////////////////
#ifdef _RELIABILITY
static TclReliabilityBuilder *theReliabilityBuilder = 0;

Integrator *theSensitivityAlgorithm = 0;
Integrator *theSensitivityIntegrator = 0;

//FMK RELIABILITY ReliabilityStaticAnalysis *theReliabilityStaticAnalysis = 0;
//FMK RELIABILITY ReliabilityDirectIntegrationAnalysis *theReliabilityTransientAnalysis = 0;

// static NewmarkSensitivityIntegrator *theNSI = 0;
// static NewNewmarkSensitivityIntegrator *theNNSI = 0;
// static PFEMSensitivityIntegrator* thePFEMSI = 0;

//static SensitivityIntegrator *theSensitivityIntegrator = 0;
//static NewmarkSensitivityIntegrator *theNSI = 0;

#endif

#ifdef _OPTIMIZATION
#include <TclOptimizationBuilder.h>
static TclOptimizationBuilder *theOptimizationBuilder = 0;   // Quan March 2010 (3)
#endif


StaticIntegrator *theStaticIntegrator =0;
TransientIntegrator *theTransientIntegrator =0;
ConvergenceTest *theTest =0;
bool builtModel = false;

static char *resDataPtr = 0;
static int resDataSize = 0;
static Timer *theTimer = 0;

#include <FileStream.h>
#include <SimulationInformation.h>
#include "../interpreter/LadrunoSchema.h"   // Ladruno WP-185 ladrunoSchema
#include "../interpreter/LadrunoTangentSwitch.h"   // Ladruno WP-274: setParameter surfaces refusals
SimulationInformation simulationInfo;
SimulationInformation *theSimulationInfoPtr = 0;

char *simulationInfoOutputFilename = 0;


FE_Datastore *theDatabase  =0;
FEM_ObjectBrokerAllClasses theBroker;

// init the global variabled defined in OPS_Globals.h
// double        ops_Dt = 1.0;
// Element    *ops_TheActiveElement = 0;
// bool          ops_InitialStateAnalysis = false; // McGann, U.Washington

#ifdef _NOGRAPHICS

#else
TclVideoPlayer *theTclVideoPlayer =0;
#endif

// g3AppInit() is the method called by tkAppInit() when the
// interpreter is being set up .. this is where all the
// commands defined in this file are registered with the interpreter.


int 
printModelGID(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv);

int 
printA(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv);

int 
printB(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv);

int 
setPrecision(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv);

int 
logFile(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv);

int
version(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv);

int
ladrunoBuild(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv);   // Ladruno build-stamp query

int
ladrunoSchema(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv);   // Ladruno WP-185 capability schema

int
ladrunoThreads(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv);   // Ladruno WP-107 element-loop thread count

int
ladrunoMutation(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv);   // Ladruno ADR-87 D2 mutation-gate query

int OPS_LadrunoSANISANDReplay(void);   // Ladruno WP-127 (defined in LadrunoSANISAND.cpp)
static int
ladrunoSANISANDReplay(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)   // Ladruno WP-127
{
  OPS_ResetInputNoBuilder(clientData, interp, 1, argc, argv, &theDomain);   // Ladruno WP-127
  return (OPS_LadrunoSANISANDReplay() < 0) ? TCL_ERROR : TCL_OK;          // Ladruno WP-127
}

int OPS_LadrunoMPM(void);   // Ladruno WP-232 (defined in ladrunoMPM/OPS_LadrunoMPM.cpp)
int OPS_LadrunoMPMWithAnalysis(StaticAnalysis *, DirectIntegrationAnalysis *, StaticIntegrator *,
                               TransientIntegrator *, ConstraintHandler *,
                               LinearSOE *, int);   // Ladruno WP-232f; WP-232j: + the SOE
int ladrunoMPMDoubleQuery(Domain *, const std::vector<std::string> &, std::vector<double> &);   // Ladruno WP-232
static int
ladrunoMPM(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)   // Ladruno WP-232
{
  // Ladruno WP-232: the shared entry reads OPS_GetNDM(), which in this engine
  // dereferences the model builder -- refuse before it can be null.
  if (theBuilder == 0) {
    opserr << "WARNING mpm -- define the model first (model basic -ndm 2|3 ...)" << endln;
    return TCL_ERROR;
  }
  // Ladruno WP-232 (review Q8): the double-valued queries are published as Tcl
  // doubles, full precision; OPS_SetDoubleOutput's %35.20f does not round-trip.
  {
    std::vector<std::string> args;
    for (int i = 1; i < argc; i++) args.push_back(argv[i]);
    std::vector<double> out;
    const int q = ladrunoMPMDoubleQuery(&theDomain, args, out);
    if (q < 0) return TCL_ERROR;
    if (q > 0) {
      if (args[0] == "criticalTimeStep" || (args[0] == "info" && args.size() > 1 && args[1] == "time")) {
        Tcl_SetObjResult(interp, Tcl_NewDoubleObj(out[0]));
      } else {
        Tcl_Obj *list = Tcl_NewListObj(0, NULL);
        for (double v : out) Tcl_ListObjAppendElement(interp, list, Tcl_NewDoubleObj(v));
        Tcl_SetObjResult(interp, list);
      }
      return TCL_OK;
    }
  }
  OPS_ResetInputNoBuilder(clientData, interp, 1, argc, argv, &theDomain);   // Ladruno WP-232
  // Ladruno WP-232f: mode A composes the user's analysis, which classic Tcl keeps in
  // these globals (not in the DL `cmds` singleton): the classic bridge hands them in.
  // Ladruno WP-232j: the system too (mode A refuses a symmetric-storage SOE with
  // `mpm antiLocking fbar`); PARDISO's symmetric modes are known only under _PARDISO.
  int pardisoMatType = -1;   // Ladruno WP-232j: the solver's matrix type (PARDISO, MUMPS)
#ifdef _PARDISO
  if (PARDISOGenLinSOE *ps = dynamic_cast<PARDISOGenLinSOE *>(theSOE)) pardisoMatType = ps->getMatType();   // Ladruno WP-232j
#endif
#ifdef _MUMPS
  if (MumpsSOE *ms = dynamic_cast<MumpsSOE *>(theSOE)) pardisoMatType = ms->ladrunoGetMatType();   // Ladruno WP-232j
#endif
  return (OPS_LadrunoMPMWithAnalysis(theStaticAnalysis, theTransientAnalysis, theStaticIntegrator,
                                     theTransientIntegrator, theHandler, theSOE,
                                     pardisoMatType) < 0) ? TCL_ERROR : TCL_OK;   // Ladruno WP-232f / 232j
}

int OPS_LadrunoAEM(void);   // Ladruno AEM Mode-F (defined in ladrunoAEM/OPS_LadrunoAEM.cpp)
static int
ladrunoAEM(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)   // Ladruno AEM Mode-F
{
  OPS_ResetInputNoBuilder(clientData, interp, 1, argc, argv, &theDomain);   // Ladruno AEM Mode-F
  return (OPS_LadrunoAEM() < 0) ? TCL_ERROR : TCL_OK;   // Ladruno AEM Mode-F
}

int
getPID(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv);

int 
getNP(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv);

int 
opsBarrier(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv);

int 
domainChange(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv);

// apeGmsh #2034: Ladruno recorder stage hooks (defined in
// recorder/LadrunoRecorder.cpp, which is built only with HDF5). A user
// `domainChange` is a stage barrier; the transient analysis `eigen` builds on
// its own is not a running analysis until `analysis`/`analyze` (see
// ladrunoNoteEigenOnlyAnalysis). No-ops without HDF5.
#ifdef _HDF5
extern void ladrunoNoteUserStageBarrier(void);
extern void ladrunoNoteEigenOnlyAnalysis(const void* analysis);
#define LADRUNO_STAGE_BARRIER() ladrunoNoteUserStageBarrier()
#define LADRUNO_EIGEN_ONLY_ANALYSIS(p) ladrunoNoteEigenOnlyAnalysis(p)
#else
#define LADRUNO_STAGE_BARRIER() ((void)0)
#define LADRUNO_EIGEN_ONLY_ANALYSIS(p) ((void)0)
#endif

int 
record(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv);

int 
opsSend(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv);

int 
opsRecv(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv);

int 
opsPartition(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv);


int
peerNGA(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv);

int
defaultUnits(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv);

int
stripOpenSeesXML(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv);

int
setParameter(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv);

//extern 
int OpenSeesExit(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv);

extern int myCommands(Tcl_Interp *interp);

//extern "C" int Tcl_InterpObjCmd(ClientData clientData,  
//			Tcl_Interp *interp, 
//		int objc, 
//	Tcl_Obj *const objv[]);

int
convertBinaryToText(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv);

int
convertTextToBinary(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv);

int
maxOpenFiles(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv);



// pointer for old putsCommand

static Tcl_ObjCmdProc *Tcl_putsCommand = 0;

//
// revised puts command to send to cerr!
//

int OpenSees_putsCommand(ClientData dummy,  Tcl_Interp *interp, int objc, Tcl_Obj *const objv[])
{
    //Tcl_Channel chan;         /* The channel to puts on. */
    Tcl_Obj *string;            /* String to write. */
    Tcl_Obj *chanObjPtr = NULL; /* channel object. */
    int newline;                /* Add a newline at end? */

    switch (objc) {
    case 2: /* [puts $x] */
        string = objv[1];
        newline = 1;
        break;

    case 3: /* [puts -nonewline $x] or [puts $chan $x] */
        if (strcmp(Tcl_GetString(objv[1]), "-nonewline") == 0) {
            newline = 0;
        } else {
            newline = 1;
            chanObjPtr = objv[1];
        }
        string = objv[2];
        break;

    case 4: /* [puts -nonewline $chan $x] or [puts $chan $x nonewline] */
        newline = 0;
        if (strcmp(Tcl_GetString(objv[1]), "-nonewline") == 0) {
            chanObjPtr = objv[2];
            string = objv[3];
            break;
        } else if (strcmp(Tcl_GetString(objv[3]), "nonewline") == 0) {
	  /*
             * The code below provides backwards compatibility with an old
             * form of the command that is no longer recommended or
             * documented. See also [Bug #3151675]. Will be removed in Tcl 9,
             * maybe even earlier.
             */

            chanObjPtr = objv[1];
            string = objv[2];
            break;
        }
        /* Fall through */
    default:
        /* [puts] or [puts some bad number of arguments...] */
        Tcl_WrongNumArgs(interp, 1, objv, "?-nonewline? ?channelId? string");
        return TCL_ERROR;
    }

    if (chanObjPtr == NULL) {
        if (newline == 0)
            opserr << Tcl_GetString(string);
        else
            opserr << Tcl_GetString(string) << endln;
        return TCL_OK;
    } else {
       if (Tcl_putsCommand != 0) {
           return Tcl_putsCommand(dummy, interp, objc, objv);
       } else {
           std::cerr << "MEARD!  commands.cpp .. old puts command not found or set!\n";
           return TCL_ERROR;
    }
    return TCL_OK;
  }
}


int Tcl_InterpOpenSeesObjCmd(ClientData clientData,  Tcl_Interp *interp, int objc, Tcl_Obj *CONST objv[])
{
  int index;
  static TCL_Char *options[] = {
    "alias",	"aliases",	"create",	"delete", 
    "eval",		"exists",	"expose",	"hide", 
    "hidden",	"issafe",	"invokehidden",	"marktrusted", 
    "recursionlimit",		"slaves",	"share",
    "target",	"transfer",
    NULL
  };
  enum option {
    OPT_ALIAS,	OPT_ALIASES,	OPT_CREATE,	OPT_DELETE,
    OPT_EVAL,	OPT_EXISTS,	OPT_EXPOSE,	OPT_HIDE,
    OPT_HIDDEN,	OPT_ISSAFE,	OPT_INVOKEHID,	OPT_MARKTRUSTED,
    OPT_RECLIMIT,			OPT_SLAVES,	OPT_SHARE,
    OPT_TARGET,	OPT_TRANSFER
  };

  int ok = TCL_OK;
  //int ok = Tcl_InterpObjCmd(clientData, interp, objc, objv);
  //if (ok != TCL_OK) 
  //return ok;
  
  if (Tcl_GetIndexFromObj(interp, objv[1], options, "option", 0, &index) != TCL_OK) {
    return TCL_ERROR;
  }
  
  switch ((enum option) index) {
  case OPT_CREATE: {
    TCL_Char *theInterpreterName = Tcl_GetStringResult(interp);
    Tcl_Interp *secondaryInterp = Tcl_GetSlave(interp, theInterpreterName);
    ok = OpenSeesAppInit(secondaryInterp);
    return ok;
    break;
  }
  default:
    return ok;
  }
  
  return ok;
}


// Ladruno stack profiler — classic-Tcl twin of the new-interpreter
// OPS_profiler() (SRC/interpreter/OpenSeesCommands.cpp). The profiler core +
// HDF5 writer live in OPS_Utilities (interpreter-neutral, always linked); only
// the command surface was new-interpreter-only, which left the deployed Tcl
// executables without `profiler`. Subcommands and flags mirror the Python
// side: start [-deep] [-memory] [-perStep] | stop | reset |
// report <file> [-run <id>] | memory.
// Run-header identity: like the new interpreter (cmds->get*Name()), the
// user-typed analysis type strings are stashed at command time by
// specifyAlgorithm / specifyIntegrator / specifySOE — getClassType() returns
// "UnknownMovableObject" for these classes, so the typed string is the only
// interpretable name. nDOF and dt_cr come from the live analysis globals
// exactly as on the Python side.
static std::string ops_profilerAlgorithmName;
static std::string ops_profilerIntegratorName;
static std::string ops_profilerSolverName;

int
TclCommand_profiler(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  if (argc < 2) {
    opserr << "WARNING profiler - expected subcommand: start|stop|reset|report|checkpoint|memory\n";
    return TCL_ERROR;
  }
  ops_profiler::Profiler& P = ops_profiler::theProfiler();
  const char* sub = argv[1];

  if (strcmp(sub, "start") == 0) {
    bool deep = false, mem = false;
    for (int i = 2; i < argc; i++) {
      if (strcmp(argv[i], "-deep") == 0)         deep = true;
      else if (strcmp(argv[i], "-memory") == 0)  mem = true;
      else if (strcmp(argv[i], "-perStep") == 0) P.config().perStep = true;
    }
    P.setDeep(deep);
    P.setMem(mem);
    P.start();
    return TCL_OK;
  }
  if (strcmp(sub, "stop") == 0)  { P.stop();  return TCL_OK; }
  if (strcmp(sub, "reset") == 0) { P.reset(); return TCL_OK; }

  if (strcmp(sub, "report") == 0) {
    if (argc < 3) {
      opserr << "WARNING profiler report <filename> [-run <id>]\n";
      return TCL_ERROR;
    }
    const char* fname = argv[2];
    const char* runid = "run0";
    for (int i = 3; i < argc; i++) {
      if (strcmp(argv[i], "-run") == 0 && i + 1 < argc)
        runid = argv[++i];
    }
    const ops_profiler::ProfileNode& rollup = P.mergedRollup();
    ops_profiler::RunMeta meta = P.buildMeta();
    meta.algorithm  = ops_profilerAlgorithmName;
    meta.integrator = ops_profilerIntegratorName;
    meta.solver     = ops_profilerSolverName;
    if (theSOE != 0)
      meta.nDOF = theSOE->getNumEqn();
    ops_profiler_fillModelMeta(meta, &theDomain);   // Ladruno ADR-75 P1i
    if (theTransientIntegrator != 0) {
      const double dtcr = theTransientIntegrator->getCriticalTimeStep();
      if (dtcr > 0.0) {
        meta.dt_cr = dtcr;
        if (meta.dt_max > 0.0)
          meta.oversample_ratio = dtcr / meta.dt_max;
      }
    }
    ops_profiler::MemorySnapshot snap = P.buildMemorySnapshot();
    const ops_profiler::Series& ser = P.series();
    ops_profiler::ProfilerHDF5Writer w;
    if (!w.open(fname)) {
      opserr << "WARNING profiler report - could not open '" << fname << "'\n";
      return TCL_ERROR;
    }
    bool ok = w.writeRun(runid, rollup, meta,
                         (ser.nSteps() > 0 ? &ser : (const ops_profiler::Series*)0),
                         snap);
    w.close();
    if (!ok) {
      opserr << "WARNING profiler report - writeRun failed (run id '" << runid
             << "' may already exist in '" << fname << "')\n";
      return TCL_ERROR;
    }
    return TCL_OK;
  }

  // Ladruno (ADR-74 pre-G3 hardening): `profiler checkpoint <file> [-run <id>]`
  // — a mid-run snapshot so a walltime-killed/crashed run yields data instead of
  // nothing (the profiler otherwise writes only at `profiler report`, run end).
  // Call it from the deck's analyze loop every N steps: between analyze calls
  // every profiled scope is closed. The mergedRollup H1 precondition (no worker
  // thread inside a profiled scope) is thus satisfied BY CONVENTION for the
  // current decks — each MPI rank runs a single Tcl thread, so threads_.size()
  // ==1 and the lockless tree read cannot race. It is NOT enforced by a barrier;
  // re-audit this call site before the OpenMP element-loop lane (ADR-68) lands,
  // where a live worker could race mergedRollup. quietLive only mutes the
  // still-enabled warning. Unlike report, checkpoint OVERWRITES: it writes
  // <file>.tmp fresh and renames it over <file> (atomic replace on POSIX; on
  // Windows a failed rename falls back to remove+rename — if killed inside that
  // window the freshest data is at <file>.tmp while <file> holds a staler
  // snapshot, so RECOVERY MUST READ BOTH and take the newer). The final
  // `profiler report` is unchanged and remains the canonical artifact.
  if (strcmp(sub, "checkpoint") == 0) {
    if (argc < 3) {
      opserr << "WARNING profiler checkpoint <filename> [-run <id>]\n";
      return TCL_ERROR;
    }
    const char* fname = argv[2];
    const char* runid = "run0";
    for (int i = 3; i < argc; i++) {
      if (strcmp(argv[i], "-run") == 0 && i + 1 < argc)
        runid = argv[++i];
    }
    const ops_profiler::ProfileNode& rollup = P.mergedRollup(true);
    ops_profiler::RunMeta meta = P.buildMeta();
    meta.algorithm  = ops_profilerAlgorithmName;
    meta.integrator = ops_profilerIntegratorName;
    meta.solver     = ops_profilerSolverName;
    if (theSOE != 0)
      meta.nDOF = theSOE->getNumEqn();
    ops_profiler_fillModelMeta(meta, &theDomain);   // Ladruno ADR-75 P1i
    if (theTransientIntegrator != 0) {
      const double dtcr = theTransientIntegrator->getCriticalTimeStep();
      if (dtcr > 0.0) {
        meta.dt_cr = dtcr;
        if (meta.dt_max > 0.0)
          meta.oversample_ratio = dtcr / meta.dt_max;
      }
    }
    ops_profiler::MemorySnapshot snap = P.buildMemorySnapshot();
    const ops_profiler::Series& ser = P.series();

    std::string tmpname = std::string(fname) + ".tmp";
    // Ladruno (ADR-74 review A2): the HDF5 writer APPENDS to an existing file, so
    // a stale .tmp we fail to clear would make writeRun hit its immutability guard
    // and every future checkpoint fail with a MISLEADING "writeRun failed". Detect
    // a failed clear (locked / permission-denied tmp) and report the real cause.
    remove(tmpname.c_str());               // stale tmp from a prior kill
    { FILE* stale = fopen(tmpname.c_str(), "rb");
      if (stale != 0) {
        fclose(stale);
        opserr << "WARNING profiler checkpoint - could not clear stale '"
               << tmpname.c_str() << "' (locked or permission-denied); skipping "
               << "this checkpoint so the last good '" << fname << "' is preserved\n";
        return TCL_ERROR;
      }
    }
    ops_profiler::ProfilerHDF5Writer w;
    if (!w.open(tmpname.c_str())) {
      opserr << "WARNING profiler checkpoint - could not open '" << tmpname.c_str() << "'\n";
      return TCL_ERROR;
    }
    bool ok = w.writeRun(runid, rollup, meta,
                         (ser.nSteps() > 0 ? &ser : (const ops_profiler::Series*)0),
                         snap);
    w.close();
    if (!ok) {
      opserr << "WARNING profiler checkpoint - writeRun failed for '" << tmpname.c_str() << "'\n";
      return TCL_ERROR;
    }
    if (rename(tmpname.c_str(), fname) != 0) {        // Windows: no replace-existing
      remove(fname);
      if (rename(tmpname.c_str(), fname) != 0) {
        opserr << "WARNING profiler checkpoint - could not move '" << tmpname.c_str()
               << "' over '" << fname << "' (snapshot left at the .tmp name)\n";
        return TCL_ERROR;
      }
    }
    return TCL_OK;
  }

  if (strcmp(sub, "memory") == 0) {
    ops_profiler::MemorySnapshot snap = P.buildMemorySnapshot();
    char buffer[32];
    sprintf(buffer, "%lld", (long long)snap.peak_bytes);
    Tcl_SetResult(interp, buffer, TCL_VOLATILE);
    return TCL_OK;
  }

  opserr << "WARNING profiler - unknown subcommand '" << sub << "'\n";
  return TCL_ERROR;
}

// Ladruno (ADR-74 N0): dump the assigned equation numbering of this process.
//   ladrunoNumbering <filename>
// One line per domain node, sorted by node tag:
//   <nodeTag> <ndf> <id0> <id1> ...
// The ids are the DOF_Group equation numbers as assigned by the numberer —
// call AFTER analysis setup (>=1 analyze so domainChanged has run); an
// unnumbered model dumps the -2/-3/-4 placeholders, which the harness rejects
// via its bijection assertion. MP-SPMD-safe: each rank writes only its own
// view (pass a rank-suffixed name, e.g. numbering_[getPID].txt); shared
// boundary nodes appear in every owning rank's file and must carry IDENTICAL
// ids — asserted by the harness. This verb is the G1 byte-identity oracle for
// LadrunoParallelNumberer (ADR-74): dumps are bit-compared across numberers.
int
TclCommand_ladrunoNumbering(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  if (argc < 2) {
    opserr << "WARNING ladrunoNumbering <filename>\n";
    return TCL_ERROR;
  }

  // collect (tag, dof ids) then sort explicitly — NodeIter order is storage
  // order, which is NOT guaranteed to be tag order.
  std::vector<std::pair<int, std::vector<int> > > rows;
  NodeIter &theNodes = theDomain.getNodes();
  Node *nodePtr;
  while ((nodePtr = theNodes()) != 0) {
    DOF_Group *dofPtr = nodePtr->getDOF_GroupPtr();
    if (dofPtr == 0)
      continue;                       // no DOF group yet (pre-analysis node)
    const ID &ids = dofPtr->getID();
    std::vector<int> row(ids.Size());
    for (int i = 0; i < ids.Size(); i++)
      row[i] = ids(i);
    rows.push_back(std::make_pair(nodePtr->getTag(), row));
  }
  std::sort(rows.begin(), rows.end());

  FILE *fp = fopen(argv[1], "w");
  if (fp == 0) {
    opserr << "WARNING ladrunoNumbering - could not open '" << argv[1] << "'\n";
    return TCL_ERROR;
  }
  for (std::size_t r = 0; r < rows.size(); r++) {
    fprintf(fp, "%d %d", rows[r].first, (int)rows[r].second.size());
    for (std::size_t i = 0; i < rows[r].second.size(); i++)
      fprintf(fp, " %d", rows[r].second[i]);
    fprintf(fp, "\n");
  }
  fclose(fp);
  return TCL_OK;
}

// Ladruno (ADR-73 P2): classic-Tcl bridge for the iterated fixed-stress overlay
// driver. Forms:
//   LadrunoStaggeredAnalyze $n $dt <-tol $t> <-maxIter $k> <-pScale $s> <-verbose>
//     -> integer result (0 / negative, the `analyze` convention)
//   LadrunoStaggeredAnalyze -stats
//     -> {nSteps totalFluidSolves meanIters maxIters lastResidual maxResidual}
// TRANSIENT-only; uses the classic analysis globals theTransientAnalysis /
// theStaticAnalysis and the global theDomain.
int
TclCommand_ladrunoStaggeredAnalyze(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  if (argc >= 2 && strcmp(argv[1], "-stats") == 0) {
    const ladruno_overlay::LadrunoStaggeredStats& st =
        ladruno_overlay::LadrunoStaggeredLastStats();
    char buffer[512];
    sprintf(buffer, "%ld %ld %.17g %ld %.17g %.17g",
            st.nSteps, st.totalFluidSolves, st.meanIters,
            st.maxIters, st.lastResidual, st.maxResidual);
    Tcl_SetResult(interp, buffer, TCL_VOLATILE);
    return TCL_OK;
  }

  if (argc < 3) {
    opserr << "WARNING LadrunoStaggeredAnalyze $n $dt <-tol $t> <-maxIter $k> "
              "<-pScale $s> <-verbose> | -stats\n";
    return TCL_ERROR;
  }
  int nSteps;
  if (Tcl_GetInt(interp, argv[1], &nSteps) != TCL_OK)
    return TCL_ERROR;
  double dt;
  if (Tcl_GetDouble(interp, argv[2], &dt) != TCL_OK)
    return TCL_ERROR;

  double tol = 1e-6, pScale = 1.0;
  int    maxIter = 500;
  bool   verbose = false;
  for (int i = 3; i < argc; i++) {
    if (strcmp(argv[i], "-tol") == 0 && i + 1 < argc) {
      if (Tcl_GetDouble(interp, argv[++i], &tol) != TCL_OK) return TCL_ERROR;
    } else if (strcmp(argv[i], "-maxIter") == 0 && i + 1 < argc) {
      if (Tcl_GetInt(interp, argv[++i], &maxIter) != TCL_OK) return TCL_ERROR;
    } else if (strcmp(argv[i], "-pScale") == 0 && i + 1 < argc) {
      if (Tcl_GetDouble(interp, argv[++i], &pScale) != TCL_OK) return TCL_ERROR;
    } else if (strcmp(argv[i], "-verbose") == 0) {
      verbose = true;
    } else {
      opserr << "WARNING LadrunoStaggeredAnalyze -- unknown option '"
             << argv[i] << "'\n";
      return TCL_ERROR;
    }
  }

  if (theStaticAnalysis != 0) {
    opserr << "ERROR LadrunoStaggeredAnalyze -- a static analysis is active. The "
              "driver is TRANSIENT-only: under a static analysis the domain "
              "\"time\" is the load factor and an iterated dLambda fluid march is "
              "silently wrong physics (ADR-73 A-3). Build a transient analysis, "
              "or use -staticMode hold|steady on the overlay.\n";
    return TCL_ERROR;
  }
  if (theTransientAnalysis == 0) {
    opserr << "ERROR LadrunoStaggeredAnalyze -- no transient analysis has been "
              "constructed (need an `analysis Transient` first)\n";
    return TCL_ERROR;
  }

  int result = ladruno_overlay::LadrunoStaggeredRun(
      theTransientAnalysis, &theDomain, nSteps, dt, tol, maxIter, pScale, verbose);

  if (result < 0)
    opserr << "OpenSees > LadrunoStaggeredAnalyze failed, returned: " << result
           << " error flag\n";

  char buffer[16];
  sprintf(buffer, "%d", result);
  Tcl_SetResult(interp, buffer, TCL_VOLATILE);
  return TCL_OK;
}


// Ladruno WP-168: the classic-Tcl Ladruno_registerCommands hook. Included here,
// after every bridge the command table names is declared or defined.
#include "LadrunoCommandsClassicTcl.h"   // Ladruno WP-168

int OpenSeesAppInit(Tcl_Interp *interp) {

  ops_TheActiveDomain = &theDomain;

  //
  // redo puts command so we can capture puts into std:cerr
  //

  if (OPS_suppressOpenSeesOutput == false) {
    // get a handle on puts procedure
    Tcl_CmdInfo putsCommandInfo;
    Tcl_GetCommandInfo(interp, "puts", &putsCommandInfo);
    Tcl_putsCommand = putsCommandInfo.objProc;
    // if handle, use our procedure as opposed to theirs
    if (Tcl_putsCommand != 0) {
      Tcl_CreateObjCommand(interp, "oldputs", Tcl_putsCommand, NULL, NULL);
      Tcl_CreateObjCommand(interp, "puts", OpenSees_putsCommand, NULL, NULL);
    }
  }

  theSimulationInfoPtr = &simulationInfo;
    
#ifndef _LINUX  
    opserr.setFloatField(SCIENTIFIC);
    opserr.setFloatField(FIXEDD);
#endif
	
    //Tcl_CreateObjCommand(interp, "interp", Tcl_InterpOpenSeesObjCmd, NULL, NULL);
	
	Tcl_CreateCommand(interp, "recorderValue", &OPS_recorderValue,
		(ClientData)NULL, (Tcl_CmdDeleteProc *)NULL); //by SAJalali

	Tcl_CreateObjCommand(interp, "pset", &OPS_SetObjCmd,
			 (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL); 
	
    Tcl_CreateObjCommand(interp, "source", &OPS_SourceCmd,
			 (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL); 

    Tcl_CreateCommand(interp, "getNDM", &getNDM,
        (ClientData)NULL, (Tcl_CmdDeleteProc*)NULL);
    Tcl_CreateCommand(interp, "getNDF", &getNDF,
        (ClientData)NULL, (Tcl_CmdDeleteProc*)NULL);

    // Ladruno WP-168: every fork-only command, from the one table in
    // SRC/interpreter/LadrunoCommandTable.h (see LadrunoCommandsClassicTcl.h).
    Ladruno_registerCommands(interp);   // Ladruno WP-168

    Tcl_CreateCommand(interp, "wipe", &wipeModel,
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);

    Tcl_CreateCommand(interp, "wipeAnalysis", &wipeAnalysis,
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);    
    Tcl_CreateCommand(interp, "reset", &resetModel,
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);  
	
    Tcl_CreateCommand(interp, "initialize", &initializeAnalysis,
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);        
    Tcl_CreateCommand(interp, "loadConst", &setLoadConst,
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL); 

    Tcl_CreateCommand(interp, "setCreep", &setCreep,
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);
    Tcl_CreateCommand(interp, "setTime", &setTime,
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);     
    Tcl_CreateCommand(interp, "getTime", &getTime,
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);
    Tcl_CreateCommand(interp, "getLoadFactor", &getLoadFactor,
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);
		
    Tcl_CreateCommand(interp, "build", &buildModel,
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);
    Tcl_CreateCommand(interp, "analyze", &analyzeModel, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);
    Tcl_CreateCommand(interp, "print", &printModel, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);
    Tcl_CreateCommand(interp, "printModel", &printModel, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);
    Tcl_CreateCommand(interp, "printA", &printA, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);
    Tcl_CreateCommand(interp, "printB", &printB, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);
    // Talledo Start 
    Tcl_CreateCommand(interp, "printGID", &printModelGID,
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);
    // Talledo End
    Tcl_CreateCommand(interp, "analysis", &specifyAnalysis, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);
    Tcl_CreateCommand(interp, "system", &specifySOE, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);
    Tcl_CreateCommand(interp, "numberer", &specifyNumberer, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);
    Tcl_CreateCommand(interp, "constraints", &specifyConstraintHandler, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);
    Tcl_CreateCommand(interp, "algorithm", &specifyAlgorithm, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);
    Tcl_CreateCommand(interp, "test", &specifyCTest, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);    
    Tcl_CreateCommand(interp, "testNorm", &getCTestNorms, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);
    Tcl_CreateCommand(interp, "testNorms", &getCTestNorms, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);	
    Tcl_CreateCommand(interp, "testIter", &getCTestIter, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);    

    Tcl_CreateCommand(interp, "integrator", &specifyIntegrator, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);
    Tcl_CreateCommand(interp, "recorder", &addRecorder, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);
    Tcl_CreateCommand(interp, "algorithmRecorder", &addAlgoRecorder, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);
    Tcl_CreateCommand(interp, "database", &addDatabase, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);
    Tcl_CreateCommand(interp, "eigen", &eigenAnalysis, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);       
    Tcl_CreateCommand(interp, "modalProperties", &modalProperties,
        (ClientData)NULL, (Tcl_CmdDeleteProc*)NULL);
    Tcl_CreateCommand(interp, "responseSpectrumAnalysis", &responseSpectrumAnalysis,
        (ClientData)NULL, (Tcl_CmdDeleteProc*)NULL);
    Tcl_CreateCommand(interp, "video", &videoPlayer,
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);       
    Tcl_CreateCommand(interp, "remove", &removeObject, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);       

    Tcl_CreateCommand(interp, "eleForce", &eleForce, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);    
    Tcl_CreateCommand(interp, "localForce", &localForce, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);          
    Tcl_CreateCommand(interp, "eleDynamicalForce", &eleDynamicalForce, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);       
    Tcl_CreateCommand(interp, "eleResponse", &eleResponse, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);       
    Tcl_CreateCommand(interp, "nodeDisp", &nodeDisp, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);  
    Tcl_CreateCommand(interp, "setNodeDisp", &setNodeDisp, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);            
    Tcl_CreateCommand(interp, "nodeReaction", &nodeReaction, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);       
    Tcl_CreateCommand(interp, "nodeUnbalance", &nodeUnbalance, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);       
    Tcl_CreateCommand(interp, "nodeEigenvector", &nodeEigenvector, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);       
    Tcl_CreateCommand(interp, "nodeVel", &nodeVel, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);       
    Tcl_CreateCommand(interp, "setNodeVel", &setNodeVel, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);       
    Tcl_CreateCommand(interp, "nodeAccel", &nodeAccel, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL); 
    Tcl_CreateCommand(interp, "setNodeAccel", &setNodeAccel, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);             
    Tcl_CreateCommand(interp, "nodeResponse", &nodeResponse, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);       
    Tcl_CreateCommand(interp, "reactions", &calculateNodalReactions, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);       
    Tcl_CreateCommand(interp, "nodeDOFs", &nodeDOFs, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);
    Tcl_CreateCommand(interp, "nodeCoord", &nodeCoord, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);      
    Tcl_CreateCommand(interp, "setNodeCoord", &setNodeCoord, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);  
    Tcl_CreateCommand(interp, "updateElementDomain", &updateElementDomain, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);  
    Tcl_CreateCommand(interp, "eleType", &eleType,
        (ClientData)NULL, (Tcl_CmdDeleteProc*)NULL);
    Tcl_CreateCommand(interp, "eleNodes", &eleNodes, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);            
    Tcl_CreateCommand(interp, "nodeMass", &nodeMass, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);            
    Tcl_CreateCommand(interp, "nodePressure", &nodePressure, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);   
    Tcl_CreateCommand(interp, "nodeBounds", &nodeBounds, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);       
    Tcl_CreateCommand(interp, "start", &startTimer, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);       
    Tcl_CreateCommand(interp, "stop", &stopTimer, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);       
    Tcl_CreateCommand(interp, "rayleigh", &rayleighDamping, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);       
    Tcl_CreateCommand(interp, OPS_RelativeMassDampingCmdName, &relativeMassDampingCmd,   // Ladruno (relativeMassDamping)
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);
    Tcl_CreateCommand(interp, "modalDamping", &modalDamping, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);       
    Tcl_CreateCommand(interp, "modalDampingQ", &modalDampingQ, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);       
    Tcl_CreateCommand(interp, "setElementRayleighDampingFactors", 
		      &setElementRayleighDampingFactors, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);       
    Tcl_CreateCommand(interp, "region", &addRegion, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);
    Tcl_CreateCommand(interp, "logFile", &logFile, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL); 
    Tcl_CreateCommand(interp, "setPrecision", &setPrecision, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL); 
    Tcl_CreateCommand(interp, "exit", &OpenSeesExit, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);
    Tcl_CreateCommand(interp, "quit", &OpenSeesExit, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);
    Tcl_CreateCommand(interp, "findNodeWithID", &findID, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);       

    Tcl_CreateCommand(interp, "getNP", &getNP, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);
    Tcl_CreateCommand(interp, "getPID", &getPID, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);
    Tcl_CreateCommand(interp, "barrier", &opsBarrier, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);
    Tcl_CreateCommand(interp, "send", &opsSend, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);
    Tcl_CreateCommand(interp, "recv", &opsRecv, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);
    Tcl_CreateCommand(interp, "partition", &opsPartition, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);
    Tcl_CreateCommand(interp, "searchPeerNGA", &peerNGA, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);

    Tcl_CreateCommand(interp, "domainChange",  &domainChange,(ClientData)NULL, NULL);

    Tcl_CreateCommand(interp, "record",  &record,(ClientData)NULL, NULL);

    Tcl_CreateCommand(interp, "defaultUnits", &defaultUnits,(ClientData)NULL, NULL);
    Tcl_CreateCommand(interp, "stripXML", &stripOpenSeesXML,(ClientData)NULL, NULL);
    Tcl_CreateCommand(interp, "convertBinaryToText", &convertBinaryToText,(ClientData)NULL, NULL);
    Tcl_CreateCommand(interp, "convertTextToBinary", &convertTextToBinary,(ClientData)NULL, NULL);

    Tcl_CreateCommand(interp, "getEleTags", &getEleTags, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);  
    Tcl_CreateCommand(interp, "getNodeTags", &getNodeTags, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);  
    Tcl_CreateCommand(interp, "getCrdTransfTags", &getCrdTransfTags, 
          (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL); 
    Tcl_CreateCommand(interp, "getParamTags", &getParamTags, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);  
    Tcl_CreateCommand(interp, "getParamValue", &getParamValue, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);  
              
    Tcl_CreateCommand(interp, "getFixedNodes", &fixedNodes,
        (ClientData)NULL, (Tcl_CmdDeleteProc*)NULL);
    Tcl_CreateCommand(interp, "getFixedDOFs", &fixedDOFs,
        (ClientData)NULL, (Tcl_CmdDeleteProc*)NULL);
    Tcl_CreateCommand(interp, "getConstrainedNodes", &constrainedNodes,
        (ClientData)NULL, (Tcl_CmdDeleteProc*)NULL);
    Tcl_CreateCommand(interp, "getConstrainedDOFs", &constrainedDOFs,
        (ClientData)NULL, (Tcl_CmdDeleteProc*)NULL);
    Tcl_CreateCommand(interp, "getRetainedNodes", &retainedNodes,
        (ClientData)NULL, (Tcl_CmdDeleteProc*)NULL);
    Tcl_CreateCommand(interp, "getRetainedDOFs", &retainedDOFs,
        (ClientData)NULL, (Tcl_CmdDeleteProc*)NULL);

    Tcl_CreateCommand(interp, "getNumElements", &getNumElements,
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);
    Tcl_CreateCommand(interp, "getEleClassTags", &getEleClassTags,
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);
    Tcl_CreateCommand(interp, "getEleLoadClassTags", &getEleLoadClassTags,
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);
    Tcl_CreateCommand(interp, "getEleLoadTags", &getEleLoadTags,
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);
    Tcl_CreateCommand(interp, "getEleLoadData", &getEleLoadData,
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);
    Tcl_CreateCommand(interp, "getNodeLoadTags", &getNodeLoadTags,
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);
    Tcl_CreateCommand(interp, "getNodeLoadData", &getNodeLoadData,
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);

    Tcl_CreateCommand(interp, "sdfResponse", &sdfResponse, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);  

    Tcl_CreateCommand(interp, "sectionForce", &sectionForce, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);  
    Tcl_CreateCommand(interp, "sectionDeformation", &sectionDeformation, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);  
    Tcl_CreateCommand(interp, "sectionStiffness", &sectionStiffness, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);  
    Tcl_CreateCommand(interp, "sectionFlexibility", &sectionFlexibility, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);  
    Tcl_CreateCommand(interp, "sectionLocation", &sectionLocation, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);  
    Tcl_CreateCommand(interp, "sectionWeight", &sectionWeight, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);
    Tcl_CreateCommand(interp, "sectionTag", &sectionTag, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);
    Tcl_CreateCommand(interp, "sectionDisplacement", &sectionDisplacement, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);  
    Tcl_CreateCommand(interp, "basicDeformation", &basicDeformation, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);  
    Tcl_CreateCommand(interp, "basicForce", &basicForce, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);  
    Tcl_CreateCommand(interp, "basicStiffness", &basicStiffness, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);  

    // command added for initial state analysis for nDMaterials
    // Chris McGann, U.Washington
    Tcl_CreateCommand(interp, "InitialStateAnalysis", &InitialStateAnalysis,
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);

    Tcl_CreateCommand(interp, "totalCPU", &totalCPU, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);  
    Tcl_CreateCommand(interp, "solveCPU", &solveCPU, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);  
    Tcl_CreateCommand(interp, "accelCPU", &accelCPU, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);  
    Tcl_CreateCommand(interp, "numFact", &numFact, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);  
    Tcl_CreateCommand(interp, "numIter", &numIter, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);  
    Tcl_CreateCommand(interp, "systemSize", &systemSize, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);  
    Tcl_CreateCommand(interp, "version", &version,
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);

    Tcl_CreateCommand(interp, "setParameter", &setParameter, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);  

    Tcl_CreateCommand(interp, "setMaxOpenFiles", &maxOpenFiles, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);  

#ifdef _RELIABILITY
    Tcl_CreateCommand(interp, "wipeReliability", wipeReliability, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL); 
    Tcl_CreateCommand(interp, "reliability", reliability, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL); 
    theReliabilityBuilder = 0;
// AddingSensitivity:BEGIN //////////////////////////////////
    Tcl_CreateCommand(interp, "computeGradients", &computeGradients, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);       
    Tcl_CreateCommand(interp, "sensitivityAlgorithm", &sensitivityAlgorithm, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);       
    Tcl_CreateCommand(interp, "sensitivityIntegrator", &sensitivityIntegrator, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);       
    Tcl_CreateCommand(interp, "sensNodeDisp", &sensNodeDisp, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);       
     Tcl_CreateCommand(interp, "sensLambda", &sensLambda, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL); //Abbas
     Tcl_CreateCommand(interp, "sensNodeVel", &sensNodeVel, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);       
    Tcl_CreateCommand(interp, "sensNodeAccel", &sensNodeAccel, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);       
    Tcl_CreateCommand(interp, "sensSectionForce", &sensSectionForce, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);       
    Tcl_CreateCommand(interp, "sensNodePressure", &sensNodePressure, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL);


    theSensitivityAlgorithm =0;
    theSensitivityIntegrator =0;
	//FMK RELIABILITY theReliabilityStaticAnalysis =0;
    //FMK RELIABILITY theReliabilityTransientAnalysis =0;    
    // AddingSensitivity:END //////////////////////////////////

#endif

#ifdef _OPTIMIZATION    
    theOptimizationBuilder = 0;
    
    // --- Quan March 2010  (4)
    Tcl_CreateCommand(interp, "optimization", &optimization, 
		      (ClientData)NULL, (Tcl_CmdDeleteProc *)NULL); 

#endif
    
    theAlgorithm =0;
    theHandler =0;
    theNumberer =0;
    theAnalysisModel =0;  
    theSOE =0;
    theStaticIntegrator =0;
    theTransientIntegrator =0;
    theStaticAnalysis =0;
    theTransientAnalysis =0;    
    theVariableTimeStepTransientAnalysis =0;    
    theTest = 0;

    // create an error handler

#if defined(_NOGRAPHICS)

#else
    theTclVideoPlayer = 0;
#endif
   
    return myCommands(interp);
}



int 
OPS_SetObjCmd(ClientData clientData, Tcl_Interp *interp, int objc, Tcl_Obj * const objv[])
{

    if (objc > 2)
    simulationInfo.addParameter(Tcl_GetString(objv[1]), Tcl_GetString(objv[2]));

    Tcl_Obj *varValueObj;
    
    if (objc == 2) {
      varValueObj = Tcl_ObjGetVar2(interp, objv[1], NULL,TCL_LEAVE_ERR_MSG);
      if (varValueObj == NULL) {
	return TCL_ERROR;
      }
      Tcl_SetObjResult(interp, varValueObj);
      return TCL_OK;
    } else if (objc == 3) {
      varValueObj = Tcl_ObjSetVar2(interp, objv[1], NULL, objv[2],
				   TCL_LEAVE_ERR_MSG);
      if (varValueObj == NULL) {
	return TCL_ERROR;
      }
      Tcl_SetObjResult(interp, varValueObj);
      return TCL_OK;
    } else {
      Tcl_WrongNumArgs(interp, 1, objv, "varName ?newValue?");
      return TCL_ERROR;
    }

    //    Tcl_SetObjCmd(clientData, interp, objc, objv);
    return 0;
}

int
OPS_SourceCmd(
    ClientData dummy,		/* Not used. */
    Tcl_Interp *interp,		/* Current interpreter. */
    int objc,			/* Number of arguments. */
    Tcl_Obj *CONST objv[])	/* Argument objects. */
{
    CONST char *encodingName = NULL;
    Tcl_Obj *fileName;
    
    if (objc != 2 && objc !=4) {
	Tcl_WrongNumArgs(interp, 1, objv, "?-encoding name? fileName");
	return TCL_ERROR;
    }

    fileName = objv[objc-1];

    if (objc == 4) {
	static CONST char *options[] = {
	    "-encoding", NULL
	};
	int index;

	if (TCL_ERROR == Tcl_GetIndexFromObj(interp, objv[1], options,
		"option", TCL_EXACT, &index)) {
	    return TCL_ERROR;
	}
	encodingName = Tcl_GetString(objv[2]);
    }

    const char *pwd = getInterpPWD(interp);
    const char *fileN = Tcl_GetString(fileName);

    simulationInfo.addInputFile(fileN, pwd);

#ifndef _TCL85
    return Tcl_EvalFile(interp, fileN);
#else
    return Tcl_FSEvalFileEx(interp, fileName, encodingName);
#endif
}

#ifdef _OPTIMIZATION

// -- optimization Quan March 2010  (5)
int 
optimization(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  
  if (theOptimizationBuilder == 0) {

  theOptimizationBuilder = new TclOptimizationBuilder(theDomain , interp);
      

    return TCL_OK;
  }
  else  
    return TCL_ERROR;
}

#endif

#ifdef _RELIABILITY

int 
reliability(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  if (theReliabilityBuilder == 0) {

    theReliabilityBuilder = new TclReliabilityBuilder(theDomain,interp);
    if (theReliabilityBuilder == 0) {
      opserr << "Failed to create reliability domain" << endln;
      return TCL_ERROR;
    }
    OPS_SetReliabilityDomain(theReliabilityBuilder->getReliabilityDomain());
    return TCL_OK;
  }
  else
    return TCL_ERROR;
}


int 
wipeReliability(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  if (theReliabilityBuilder != 0) {
    delete theReliabilityBuilder;
    OPS_SetReliabilityDomain(0);
    theReliabilityBuilder = 0;
  }
  return TCL_OK;

}

int 
sensitivityIntegrator(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  // Does nothing, but keeping command for backward compatibility
  return TCL_OK;
}

int 
sensitivityAlgorithm(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
	bool withRespectToRVs = true;
	bool newalgorithm = false;
	int analysisTypeTag = 1;
	if(theStaticIntegrator != 0) {
	    theSensitivityIntegrator = theStaticIntegrator;
	} else if(theTransientIntegrator != 0) {
	    theSensitivityIntegrator = theTransientIntegrator;
	}
	// 1: compute at each step (default); 2: compute by command

	if (argc < 2) {
		opserr << "ERROR: Wrong number of parameters to sensitivity algorithm." << endln;
		return TCL_ERROR;
	}
	if (theReliabilityBuilder == 0) {
		opserr << "The command 'reliability' needs to be issued before " << endln
		<< " the sensitivity algorithm can be created." << endln;
		return TCL_ERROR;
	}
	else if (theSensitivityIntegrator == 0) {
		opserr << "The sensitivity integrator needs to be instantiated before " << endln
		<< " the sensitivity algorithm can be created." << endln;
		return TCL_ERROR;
	}

	if (strcmp(argv[1],"-computeAtEachStep") == 0)
	  analysisTypeTag = 1;
	else if (strcmp(argv[1],"-computeByCommand") == 0)
	  analysisTypeTag = 2;
	else {
	  opserr << "Unknown sensitivity algorithm option: " << argv[1] << endln;
	  return TCL_ERROR;
	}
	
	ReliabilityDomain *theReliabilityDomain;
	theReliabilityDomain = theReliabilityBuilder->getReliabilityDomain();
	if(newalgorithm){
	  // theSensitivityAlgorithm = new 
	  //   NewSensitivityAlgorithm(theReliabilityDomain, 
	  // 			    &theDomain,
	  // 			    theAlgorithm,
	  // 			    theSensitivityIntegrator,
	  // 			    analysisTypeTag);
	} else {
	//  theSensitivityAlgorithm = new 
	 //   SensitivityAlgorithm(&theDomain,
	//			 theAlgorithm,
	//			 theSensitivityIntegrator,
	//			 analysisTypeTag);
	
	
    IncrementalIntegrator *theIntegrator = 0;
      
	   if (theStaticAnalysis != 0 && theStaticIntegrator != 0) {
               theIntegrator = theStaticIntegrator;
             
        theIntegrator->setComputeType(analysisTypeTag);
       	theIntegrator->activateSensitivityKey();
    
	   } else if (theTransientAnalysis != 0 && theTransientIntegrator != 0) {
  
    theIntegrator = theTransientIntegrator;
	theIntegrator->setComputeType(analysisTypeTag);
    theIntegrator->activateSensitivityKey();

	}
		    
	if (theIntegrator == 0) {
	  opserr << "ERROR: Could not create theSensitivityAlgorithm. " << endln;
	  return TCL_ERROR;
	}	
	// ---- by Quan 2009 for recover the previous framework ---

	if (theIntegrator->shouldComputeAtEachStep()) {
	
	    //if (theStaticAnalysis !=0)
		    //theStaticAnalysis->setSensitivityAlgorithm(theIntegrator);
	    //else if (theTransientAnalysis !=0)
		    //theTransientAnalysis->setSensitivityAlgorithm(theIntegrator);
	    //else if (theVariableTimeStepTransientAnalysis !=0)
		    //theVariableTimeStepTransientAnalysis->setSensitivityAlgorithm(theIntegrator);
		// else {
		// 	// do nothing		
		// }
	
	
	}
        }

	return TCL_OK;
}

// AddingSensitivity:END /////////////////////////////////////////////////

#endif


int 
wipeModel(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  wipeAnalysis(clientData, interp, argc, argv);

  /*
  // to build the model make sure the ModelBuilder has been constructed
  // and that the model has not already been constructed
  if (theBuilder != 0) {
    delete theBuilder;
    builtModel = false;
    theBuilder = 0;
  }

  if (theStaticAnalysis != 0) {
      theStaticAnalysis->clearAll();
      delete theStaticAnalysis;
  }
  
  if (theTransientAnalysis != 0) {
      theTransientAnalysis->clearAll();
      delete theTransientAnalysis;  
  }
  */

  // NOTE : DON'T do the above on theVariableTimeStepAnalysis
  // as it and theTransientAnalysis are one in the same
  if (theDatabase != 0)
    delete theDatabase;

  theDomain.clearAll();
  OPS_clearAllUniaxialMaterial();
  OPS_clearAllNDMaterial();
  OPS_clearAllSectionForceDeformation();
  OPS_clearAllSectionRepres();

  OPS_clearAllHystereticBackbone();
  OPS_clearAllStiffnessDegradation();
  OPS_clearAllStrengthDegradation();
  OPS_clearAllUnloadingRule();

  ops_Dt = 0.0;


#ifdef _PARALLEL_PROCESSING
  OPS_PARTITIONED = false;
#endif

#ifdef _NOGRAPHICS

#else
  if (theTclVideoPlayer != 0) {
    delete theTclVideoPlayer;
    theTclVideoPlayer = 0;
  }
#endif

  theAlgorithm =0;
  theHandler =0;
  theNumberer =0;
  theAnalysisModel =0;  
  theSOE =0;
  theStaticIntegrator =0;
  theTransientIntegrator =0;
  theStaticAnalysis =0;
  theTransientAnalysis =0;    
  theVariableTimeStepTransientAnalysis =0;    

  theTest = 0;
  theDatabase = 0;

// AddingSensitivity:BEGIN /////////////////////////////////////////////////
#ifdef _RELIABILITY
  //theSensitivityAlgorithm =0;
  theSensitivityIntegrator =0;
#endif
// AddingSensitivity:END /////////////////////////////////////////////////

  // the domain deletes the record objects, 
  // just have to delete the private array
  return TCL_OK;  
}

int 
wipeAnalysis(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  LADRUNO_EIGEN_ONLY_ANALYSIS(0);   // apeGmsh #2034

#ifdef _PARALLEL_PROCESSING
  if (OPS_PARTITIONED == true && OPS_NUM_SUBDOMAINS > 1) {
    SubdomainIter &theSubdomains = theDomain.getSubdomains();
    Subdomain *theSub =0;
    
    // create the appropriate domain decomposition analysis
    while ((theSub = theSubdomains()) != 0) 
      theSub->wipeAnalysis();
  }
#endif

  if (theStaticAnalysis != 0) {
      theStaticAnalysis->clearAll();
      delete theStaticAnalysis;
  }

  if (theTransientAnalysis != 0) {
      theTransientAnalysis->clearAll();
      delete theTransientAnalysis;  
  }

  // NOTE : DON'T do the above on theVariableTimeStepAnalysis
  // as it and theTransientAnalysis are one in the same

  theAlgorithm =0;
  theHandler =0;
  theNumberer =0;
  theAnalysisModel =0;  
  theSOE =0;
  theEigenSOE =0;
  theStaticIntegrator =0;
  theTransientIntegrator =0;
  theStaticAnalysis =0;
  theTransientAnalysis =0;    
  theVariableTimeStepTransientAnalysis =0;   
  //  theSensitivityAlgorithm=0; 
  thePFEMAnalysis = 0;
  theTest = 0;

// AddingSensitivity:BEGIN /////////////////////////////////////////////////
#ifdef _RELIABILITY
  theSensitivityAlgorithm =0;
  theSensitivityIntegrator =0;
#endif
// AddingSensitivity:END /////////////////////////////////////////////////
  // the domain deletes the record objects, 
  // just have to delete the private array

  return TCL_OK;  
}

// by SAJalali
int OPS_recorderValue(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
	// make sure at least one other argument to contain type of system

	// clmnID starts from 1
	if (argc < 3) {
		opserr << "WARNING want - recorderValue recorderTag clmnID <rowOffset> <-reset>\n";
		return TCL_ERROR;
	}

	int tag, rowOffset;
	int dof = -1;

	if (Tcl_GetInt(interp, argv[1], &tag) != TCL_OK) {
		opserr << "WARNING recorderValue recorderTag? clmnID <rowOffset> <-reset> could not read recorderTag \n";
		return TCL_ERROR;
	}

	if (Tcl_GetInt(interp, argv[2], &dof) != TCL_OK) {
		opserr << "WARNING recorderValue recorderTag? clmnID - could not read clmnID \n";
		return TCL_ERROR;
	}
	dof--;
	rowOffset = 0;
	int curArg = 3;
	if (argc > curArg)
	{
		if (Tcl_GetInt(interp, argv[curArg], &rowOffset) != TCL_OK) {
			opserr << "WARNING recorderValue recorderTag? clmnID <rowOffset> <-reset> could not read rowOffset \n";
			return TCL_ERROR;
		}
		curArg++;
	}
	bool reset = false;
	if (argc > curArg)
	{
		if (strcmp(argv[curArg], "-reset") == 0)
			reset = true;
		curArg++;
	}
	Recorder* theRecorder = theDomain.getRecorder(tag);
	double res = theRecorder->getRecordedValue(dof, rowOffset, reset);
	// now we copy the value to the tcl string that is returned
	//sprintf(interp->result, "%35.8f ", res);
	char buffer [40];
	sprintf(buffer,"%35.8f", res);	
	Tcl_SetResult(interp, buffer, TCL_VOLATILE);
	
	return TCL_OK;
}

int 
resetModel(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
	theDomain.revertToStart();

	if (theTransientIntegrator != 0) {
		theTransientIntegrator->revertToStart();
	}
	
	return TCL_OK;
}

int
initializeAnalysis(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  if (theTransientAnalysis != 0)
    theTransientAnalysis->initialize();
  else if (theStaticAnalysis != 0)
    theStaticAnalysis->initialize();
  
  theDomain.initialize();

  return TCL_OK;
}


int 
setLoadConst(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  theDomain.setLoadConstant();
  if (argc == 3) {
      if( strcmp(argv[1],"-time") == 0) {
	  double newTime;
	  if (Tcl_GetDouble(interp, argv[2], &newTime) != TCL_OK) {
	      opserr << "WARNING readingvalue - loadConst -time value \n";
	      return TCL_ERROR;
	  } else {
	      theDomain.setCurrentTime(newTime);
	      theDomain.setCommittedTime(newTime);
	  }
      }    	  
  }
	  
  return TCL_OK;
}

int 
setCreep(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  if (argc < 2) {
      opserr << "WARNING illegal command - setCreep value? \n";
      return TCL_ERROR;
  }
  int newFlag;
  if (Tcl_GetInt(interp, argv[1], &newFlag) != TCL_OK) {
      opserr << "WARNING reading creep value - setCreep newFlag? \n";
      return TCL_ERROR;
  } else {
      theDomain.setCreep(newFlag);
  }
  return TCL_OK;
}

int 
setTime(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  if (argc < 2) {
      opserr << "WARNING illegal command - time pseudoTime? \n";
      return TCL_ERROR;
  }
  double newTime;
  if (Tcl_GetDouble(interp, argv[1], &newTime) != TCL_OK) {
      opserr << "WARNING reading time value - time pseudoTime? \n";
      return TCL_ERROR;
  } else {
      theDomain.setCurrentTime(newTime);
      theDomain.setCommittedTime(newTime);
  }
  return TCL_OK;
}

int 
getTime(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  double time = theDomain.getCurrentTime();
  
  // get the display format
  char format[80];
  if (argc == 1) {
    //      strcpy(format,"%f");
    sprintf(format,"%f",time);
  } else if (argc == 2) {
    //      strcpy(format,argv[1]);
    sprintf(format,argv[1],time);    
  }
  
  // now we copy the value to the tcl string that is returned
  //  sprintf(interp->result,format,time);
  Tcl_SetResult(interp, format, TCL_VOLATILE);
  return TCL_OK;
}

int 
getLoadFactor(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  if (argc < 2) {
    opserr << "WARNING no load pattern supplied -- getLoadFactor\n";
    return TCL_ERROR;
  }

  int pattern;
  if (Tcl_GetInt(interp, argv[1], &pattern) != TCL_OK) {
    opserr << "ERROR reading load pattern tag -- getLoadFactor\n";
    return TCL_ERROR;
  }

  LoadPattern *thePattern = theDomain.getLoadPattern(pattern);
  if (thePattern == 0) {
    opserr << "ERROR load pattern with tag " << pattern << " not found in domain -- getLoadFactor\n";
    return TCL_ERROR;
  }

  double factor = thePattern->getLoadFactor();

  //  sprintf(interp->result,"%f",factor);

  char buffer [40];
  sprintf(buffer,"%35.20f", factor);
  Tcl_SetResult(interp, buffer, TCL_VOLATILE);

  return TCL_OK;
}

////////////////////////////////////////////////Abbas//////////////////////////////

int 
sensLambda(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv )
{
  if (argc < 3) {
    opserr << "WARNING no load pattern supplied -- getLoadFactor\n";
    return TCL_ERROR;
  }
  
  int pattern, paramTag;
  if (Tcl_GetInt(interp, argv[1], &pattern) != TCL_OK) {
    opserr << "ERROR reading load pattern tag -- getLoadFactor\n";
    return TCL_ERROR;
  }
  
  LoadPattern *thePattern = theDomain.getLoadPattern(pattern);
  if (thePattern == 0) {
    opserr << "ERROR load pattern with tag " << pattern << " not found in domain -- getLoadFactor\n";
    return TCL_ERROR;
  }
  if (Tcl_GetInt(interp, argv[2], &paramTag) != TCL_OK) {
    opserr << "WARNING sensLambda patternTag?  paramTag?- could not read paramTag? ";
    return TCL_ERROR;	        
  }        
  Parameter *theParam = theDomain.getParameter(paramTag);
  if (theParam == 0) {
    opserr << "sensLambda: parameter " << paramTag << " not found" << endln;
    return TCL_ERROR;
  }
  
  IncrementalIntegrator *theIntegrator = 0;
  
  if (theStaticAnalysis != 0 && theStaticIntegrator != 0) {
    theIntegrator = theStaticIntegrator;
    //   opserr<<" commands.cpp: calling static integrator"<<endln;
    
  } else if (theTransientAnalysis != 0 && theTransientIntegrator != 0) {
    
    theIntegrator = theTransientIntegrator;
    //   opserr<<"commands.cpp:calling transientIntegrator"<<endln;
  } 
  
  int gradIndex = theParam->getGradIndex();
  // double   factor = thePattern->getSensLambda(theIntegrator);
  //double factor = theIntegrator->dLambdadh(gradIndex);
  double factor = thePattern->getLoadFactorSensitivity(gradIndex);

  char buffer[40];
  sprintf(buffer,"%35.20f",factor);
  
  Tcl_SetResult(interp, buffer, TCL_VOLATILE);

  return TCL_OK;
}



//////////////////////////////////////////////Abbas///////////////////////////////////////


// command invoked to build the model, i.e. to invoke buildFE_Model() 
// on the ModelBuilder

int 
buildModel(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
    // to build the model make sure the ModelBuilder has been constructed
  // and that the model has not already been constructed
  if (theBuilder != 0 && builtModel == false) {
    builtModel = true;
    return theBuilder->buildFE_Model();
  }  else if (theBuilder != 0 && builtModel == true) {
      opserr << "WARNING Model has already been built - not built again \n";
      return TCL_ERROR;
  }
  else {
      opserr << "WARNING No ModelBuilder type has been specified \n";
      return TCL_ERROR;
  }    
}




#ifdef _PARALLEL_PROCESSING

int 
partitionModel(int eleTag)
{
  if (OPS_PARTITIONED == true)
    return 0;

  int result = 0;
  
  if (OPS_theChannels != 0)
    delete [] OPS_theChannels;

  OPS_theChannels = new Channel *[OPS_NUM_SUBDOMAINS];

  // create some subdomains
  for (int i=1; i<=OPS_NUM_SUBDOMAINS; i++) {
    if (i != OPS_MAIN_DOMAIN_PARTITION_ID) {
      ShadowSubdomain *theSubdomain = new ShadowSubdomain(i, *OPS_MACHINE, *OPS_OBJECT_BROKER);
      theDomain.addSubdomain(theSubdomain);
      OPS_theChannels[i-1] = theSubdomain->getChannelPtr();
    }
  }

  // create a partitioner & partition the domain
  if (OPS_DOMAIN_PARTITIONER == 0) {
    //      OPS_BALANCER = new ShedHeaviest();
    OPS_GRAPH_PARTITIONER  = new Metis;
    //OPS_DOMAIN_PARTITIONER = new DomainPartitioner(*OPS_GRAPH_PARTITIONER, *OPS_BALANCER);
    OPS_DOMAIN_PARTITIONER = new DomainPartitioner(*OPS_GRAPH_PARTITIONER);
    theDomain.setPartitioner(OPS_DOMAIN_PARTITIONER);
  }

 // opserr << "commands.cpp - partition numPartitions: " << OPS_NUM_SUBDOMAINS << endln;

  result = theDomain.partition(OPS_NUM_SUBDOMAINS, OPS_USING_MAIN_DOMAIN, OPS_MAIN_DOMAIN_PARTITION_ID, eleTag);

  if (result < 0) 
    return result;

  OPS_PARTITIONED = true;
  
  DomainDecompositionAnalysis *theSubAnalysis;
  SubdomainIter &theSubdomains = theDomain.getSubdomains();
  Subdomain *theSub =0;
  
  // create the appropriate domain decomposition analysis
  while ((theSub = theSubdomains()) != 0) {
    if (theStaticAnalysis != 0) {      
      theSubAnalysis = new StaticDomainDecompositionAnalysis(*theSub,
							     *theHandler,
							     *theNumberer,
							     *theAnalysisModel,
							     *theAlgorithm,
							     *theSOE,
							     *theStaticIntegrator,
							     theTest,
							     false);
      
    } else {
      theSubAnalysis = new TransientDomainDecompositionAnalysis(*theSub,
								*theHandler,
								*theNumberer,
								*theAnalysisModel,
								*theAlgorithm,
								*theSOE,
								*theTransientIntegrator,
								theTest,
								false);
    }       
    theSub->setDomainDecompAnalysis(*theSubAnalysis);
    //  delete theSubAnalysis;
  }
  
  return result;
}

#endif


int 
opsPartition(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
#ifdef _PARALLEL_PROCESSING
  int eleTag;
  if (argc == 2) {
    if (Tcl_GetInt(interp, argv[1], &eleTag) != TCL_OK) {
      ;
    }
  }
  partitionModel(eleTag);
#endif
  return TCL_OK;
}

//
// command invoked to build the model, i.e. to invoke analyze() 
// on the Analysis object
//
int 
analyzeModel(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  int result = 0;
  LADRUNO_EIGEN_ONLY_ANALYSIS(0);   // apeGmsh #2034: an analyze step makes it real

#ifdef _PARALLEL_PROCESSING
  if (OPS_PARTITIONED == false && OPS_NUM_SUBDOMAINS > 1) {
    if (partitionModel(0) < 0) {
      opserr << "WARNING before analysis; partition failed - too few elements\n";
      OpenSeesExit(clientData, interp, argc, argv);
      return TCL_ERROR;
    }
  }
#endif

  if (theStaticAnalysis != 0) {
    if (argc < 2) {
      opserr << "WARNING static analysis: analysis numIncr? <-noFlush>\n";
      return TCL_ERROR;
    }
    int numIncr;

    if (Tcl_GetInt(interp, argv[1], &numIncr) != TCL_OK)	
      return TCL_ERROR;	      

    bool flush = true;
    if (argc > 2) {
      if (strcmp(argv[2], "-noFlush") == 0) {
        flush = false;
      }
    }

    result = theStaticAnalysis->analyze(numIncr, flush);
  } else if(thePFEMAnalysis != 0) {
    bool flush = true;
    if (argc > 1) {
      if (strcmp(argv[1], "-noFlush") == 0) {
        flush = false;
      }
    }
    result = thePFEMAnalysis->analyze(flush);
  } else if (theTransientAnalysis != 0) {
    if (argc < 3) {
      opserr << "WARNING transient analysis: analysis numIncr? deltaT? <-noFlush>\n";
      return TCL_ERROR;
    }
    int numIncr;
    if (Tcl_GetInt(interp, argv[1], &numIncr) != TCL_OK)	
      return TCL_ERROR;
    double dT;
    if (Tcl_GetDouble(interp, argv[2], &dT) != TCL_OK)	
      return TCL_ERROR;

    // Set global timestep variable
    ops_Dt = dT;

    bool flush = true;
    if (argc == 4) {
      if (strcmp(argv[3], "-noFlush") == 0) {
        flush = false;
      }
    }

    if (argc >= 6) {
      int Jd;
      double dtMin, dtMax;
      if (Tcl_GetDouble(interp, argv[3], &dtMin) != TCL_OK)	
	return TCL_ERROR;
      if (Tcl_GetDouble(interp, argv[4], &dtMax) != TCL_OK)	
	return TCL_ERROR;
      if (Tcl_GetInt(interp, argv[5], &Jd) != TCL_OK)	
	return TCL_ERROR;
      if (argc > 6) {
        if (strcmp(argv[6], "-noFlush") == 0) {
        flush = false;
      }
      }

      if (theVariableTimeStepTransientAnalysis != 0)
	result =  theVariableTimeStepTransientAnalysis->analyze(numIncr, dT, dtMin, dtMax, Jd, flush);
      else {
	opserr << "WARNING analyze - no variable time step transient analysis object constructed\n";
	return TCL_ERROR;
      }

    } else {
      result = theTransientAnalysis->analyze(numIncr, dT, flush);
    }

  } else {
    opserr << "WARNING No Analysis type has been specified \n";
    return TCL_ERROR;
  }    

  if (result < 0) {
    opserr << "OpenSees > analyze failed, returned: " << result << " error flag\n";
  }

  char buffer [10];
  sprintf(buffer,"%d", result);
  Tcl_SetResult(interp, buffer, TCL_VOLATILE);
  
  //  sprintf(interp->result,"%d",result);    

  return TCL_OK;

}

int 
printElement(ClientData clientData, Tcl_Interp *interp, int argc, 
	     TCL_Char **argv, OPS_Stream &output);


int 
printNode(ClientData clientData, Tcl_Interp *interp, int argc,  
	  TCL_Char **argv, OPS_Stream &output);
	  
int 
printIntegrator(ClientData clientData, Tcl_Interp *interp, int argc, 
		TCL_Char **argv, OPS_Stream &output);	  
		
int 
printAlgorithm(ClientData clientData, Tcl_Interp *interp, int argc, 
	       TCL_Char **argv, OPS_Stream &output);	  		


int 
printModel(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  int currentArg = 1;
  int res = 0;

  int flag = OPS_PRINT_CURRENTSTATE;
  
  FileStream outputFile;
  OPS_Stream *output = &opserr;
  bool done = false;

  // if just 'print' then print out the entire domain
  if (argc == currentArg) {
    opserr << theDomain;
    return TCL_OK;
  }    

  while(done == false) {
    // if 'print ele i j k..' print out some elements
    if ((strcmp(argv[currentArg],"-ele") == 0) || (strcmp(argv[currentArg],"ele") == 0)) {
      currentArg++;
      res = printElement(clientData, interp, argc-currentArg, argv+currentArg, *output);    
      done = true;
    }
    // if 'print node i j k ..' print out some nodes
    else if ((strcmp(argv[currentArg],"-node") == 0) || (strcmp(argv[currentArg],"node") == 0)) {
      currentArg++;      
      res = printNode(clientData, interp, argc-currentArg, argv+currentArg, *output);
      done = true;
    }
  
    // if 'print integrator flag' print out the integrator
    else if ((strcmp(argv[currentArg],"integrator") == 0) || 
	     (strcmp(argv[currentArg],"-integrator") == 0)) {
      currentArg++;
      res = printIntegrator(clientData, interp, argc-currentArg, argv+currentArg, *output);  
      done = true;
    }

    // if 'print algorithm flag' print out the algorithm
    else if ((strcmp(argv[currentArg],"algorithm") == 0) || 
	     (strcmp(argv[currentArg],"-algorithm") == 0)) {
      currentArg++;
      res = printAlgorithm(clientData, interp, argc-currentArg, argv+currentArg, *output);    
      done = true;
    }

    else if ((strcmp(argv[currentArg],"-JSON") == 0)) {
      currentArg++;
      flag = OPS_PRINT_PRINTMODEL_JSON;
    }

    else {

      if ((strcmp(argv[currentArg],"file") == 0) || 
	  (strcmp(argv[currentArg],"-file") == 0)) 
	currentArg++;
	
      openMode mode = APPEND;
      if (flag == OPS_PRINT_PRINTMODEL_JSON)
          mode = OVERWRITE;
      if (outputFile.setFile(argv[currentArg], mode) != 0) {
          opserr << "print <filename> .. - failed to open file: " << argv[currentArg] << endln;
          return TCL_ERROR;
      }
      currentArg++;

      // if just 'print <filename>' then print out the entire domain to eof
      if (argc == currentArg) {
          if (flag == OPS_PRINT_PRINTMODEL_JSON)
              simulationInfo.Print(outputFile, flag);
          
          theDomain.Print(outputFile, flag);
          return TCL_OK;
      }

      output = &outputFile;

    }
  }

  // close the output file
  outputFile.close();
  return res;
}

								   

// printNode():
// function to print out the nodal information contained in line
//     print <filename> node <flag int> <int int int>
// input: nodeArg: integer equal to arg count to node plus 1
//        output: output stream to which the results are sent
// 
int 
printNode(ClientData clientData, Tcl_Interp *interp, int argc, 
	  TCL_Char **argv, OPS_Stream &output)
{
  int flag = 0; // default flag sent to a nodes Print() method
  int nodeArg = 0;

  // if just 'print <filename> node' print all the nodes - no flag
  if (argc == 0) { 
    NodeIter &theNodes = theDomain.getNodes();
    Node *theNode;
    while ((theNode = theNodes()) != 0)
      theNode->Print(output);
    return TCL_OK;
  }    

  // if 'print <filename> node flag int <int int ..>' get the flag
  if ((strcmp(argv[0],"flag") == 0) ||
      (strcmp(argv[0],"-flag") == 0)) { 
      // get the specified flag
    if (argc <= nodeArg) {
      opserr << "WARNING print <filename> node <flag int> no int specified \n";
      return TCL_ERROR;
    }    
    if (Tcl_GetInt(interp, argv[1], &flag) != TCL_OK) {
      opserr << "WARNING print node failed to get integer flag: \n";
      opserr << argv[nodeArg] << endln; 
      return TCL_ERROR;
    }    
    nodeArg += 2;
  }

  // now print the nodes with the specified flag, 0 by default

  // if 'print <filename> node flag' 
  //     print out all the nodes in the domain with flag
  if (nodeArg == argc) { 
    NodeIter &theNodes = theDomain.getNodes();
    Node *theNode;
    while ((theNode = theNodes()) != 0)
      theNode->Print(output, flag);
    return TCL_OK;
  } else { 
    // otherwise print out the specified nodes i j k .. with flag
    int numNodes = argc-nodeArg;
    ID *theNodes = new ID(numNodes);
    for (int i= 0; i<numNodes; i++) {
      int nodeTag;
      if (Tcl_GetInt(interp, argv[nodeArg], &nodeTag) != TCL_OK) {
	opserr << "WARNING print node failed to get integer: " << argv[nodeArg] << endln;
	return TCL_ERROR;
      }
      (*theNodes)(i) = nodeTag;
      nodeArg++;
    }

    theDomain.Print(output, theNodes, 0, flag);
    delete theNodes;
  }    

  return TCL_OK;

}


int 
printElement(ClientData clientData, Tcl_Interp *interp, int argc, 
	  TCL_Char **argv, OPS_Stream &output)
{
  int flag = 0; // default flag sent to a nodes Print() method
  int eleArg = 0;

  // if just 'print <filename> node' print all the nodes - no flag
  if (argc == 0) { 
    ElementIter &theElements = theDomain.getElements();
    Element *theElement;
    while ((theElement = theElements()) != 0)
      theElement->Print(output);
    return TCL_OK;
  }    

  // if 'print <filename> Element flag int <int int ..>' get the flag
  if ((strcmp(argv[0],"flag") == 0) ||
      (strcmp(argv[0],"-flag")) == 0) { // get the specified flag
    if (argc < 2) {
      opserr << "WARNING print <filename> ele <flag int> no int specified \n";
      return TCL_ERROR;
    }    
    if (Tcl_GetInt(interp, argv[1], &flag) != TCL_OK) {
      opserr << "WARNING print ele failed to get integer flag: \n";
      opserr << argv[eleArg] << endln; 
      return TCL_ERROR;
    }    
    eleArg += 2;
  }

  // now print the Elements with the specified flag, 0 by default
  if (argc == eleArg) { 
    ElementIter &theElements = theDomain.getElements();
    Element *theElement;
    while ((theElement = theElements()) != 0)      
      theElement->Print(output, flag);
    return TCL_OK;
  } else { 

    // otherwise print out the specified nodes i j k .. with flag
    int numEle = argc-eleArg;
    ID *theEle = new ID(numEle);
    for (int i= 0; i<numEle; i++) {
      int eleTag;
      if (Tcl_GetInt(interp, argv[i+eleArg], &eleTag) != TCL_OK) {
	opserr << "WARNING print ele failed to get integer: " << argv[i] << endln;
	return TCL_ERROR;
      }
      (*theEle)(i) = eleTag;
    }

    theDomain.Print(output, 0, theEle, flag);
    delete theEle;
  }

  return TCL_OK;
}


int 
printAlgorithm(ClientData clientData, Tcl_Interp *interp, int argc, 
	       TCL_Char **argv, OPS_Stream &output)
{
  int eleArg = 0;
  if (theAlgorithm == 0)
      return TCL_OK;

  // if just 'print <filename> algorithm'- no flag
  if (argc == 0) { 
      theAlgorithm->Print(output);
      return TCL_OK;
  }    

  // if 'print <filename> Algorithm flag' get the flag
  int flag;  
  if (Tcl_GetInt(interp, argv[eleArg], &flag) != TCL_OK) {  
      opserr << "WARNING print algorithm failed to get integer flag: \n";
      opserr << argv[eleArg] << endln; 
      return TCL_ERROR;
  }    
  theAlgorithm->Print(output,flag);
  return TCL_OK;  
}


int 
printIntegrator(ClientData clientData, Tcl_Interp *interp, int argc, 
		TCL_Char **argv, OPS_Stream &output)
{
  int eleArg = 0;
  if (theStaticIntegrator == 0 && theTransientIntegrator == 0)
      return TCL_OK;
  
  IncrementalIntegrator *theIntegrator;
  if (theStaticIntegrator != 0)
      theIntegrator = theStaticIntegrator;
  else
      theIntegrator = theTransientIntegrator;

  // if just 'print <filename> algorithm'- no flag
  if (argc == 0) { 
      theIntegrator->Print(output);
      return TCL_OK;
  }    

  // if 'print <filename> Algorithm flag' get the flag
  int flag;  
  if (Tcl_GetInt(interp, argv[eleArg], &flag) != TCL_OK) {  
      opserr << "WARNING print algorithm failed to get integer flag: \n";
      opserr << argv[eleArg] << endln; 
      return TCL_ERROR;
  }    
  theIntegrator->Print(output,flag);
  return TCL_OK;  
}


int 
printA(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  int res = 0;

  FileStream outputFile;
  OPS_Stream *output = &opserr;

  bool ret = false;
  bool fileSparse = false;
  int baseIndex = 0;
  int precision = 6;

  int currentArg = 1;
  while (currentArg < argc) {
      if ((strcmp(argv[currentArg], "file") == 0) ||
          (strcmp(argv[currentArg], "-file") == 0)) {
          currentArg++;

          if (outputFile.setFile(argv[currentArg]) != 0) {
              opserr << "print <filename> .. - failed to open file: " << argv[currentArg] << endln;
              return TCL_ERROR;
          }
          output = &outputFile;
      }
      else if ((strcmp(argv[currentArg], "ret") == 0) ||
          (strcmp(argv[currentArg], "-ret") == 0)) {
          ret = true;
      }
      else if ((strcmp(argv[currentArg], "sparse") == 0) ||
          (strcmp(argv[currentArg], "-sparse") == 0)) {
          fileSparse = true;
          // Ladruno: the twin of the openseespy fix in
          // OpenSeesCommands.cpp::OPS_printA -- see that site for the full note.
          // `<baseIndex>` is OPTIONAL, but the read was unconditional, so
          // `printA -sparse -ret` consumed `-ret` as the index and failed with
          // "failed to read -sparse <baseIndex>". Here the damage was slightly
          // worse than on the Python path: `currentArg++` happens BEFORE the
          // bounds test, so on `printA -sparse` (index omitted, nothing after
          // it) the cursor lands on argc and the loop just ends -- fine by luck,
          // but with a flag after it the flag was eaten.
          //
          // Tcl hands EVERY token over as a string, so a number arrives as "0"
          // and a negative one as "-1": classify as a FLAG only when '-' is
          // followed by a LETTER, so a negative base index is still a number.
          // Consume the token only when it is not a flag.
          if (currentArg + 1 < argc) {
              const char *nxt = argv[currentArg + 1];
              bool nextIsFlag = (nxt != 0 && nxt[0] == '-' &&
                                 ((nxt[1] >= 'a' && nxt[1] <= 'z') ||
                                  (nxt[1] >= 'A' && nxt[1] <= 'Z')));
              if (!nextIsFlag) {
                  currentArg++;
                  if (Tcl_GetInt(interp, argv[currentArg], &baseIndex) != TCL_OK) {
                      opserr << "WARNING: printA - failed to read -sparse <baseIndex>\n";
                      return TCL_ERROR;
                  }
              }
          }
      }
      else if ((strcmp(argv[currentArg], "precision") == 0) ||
          (strcmp(argv[currentArg], "-precision") == 0)) {
          currentArg++;
          if (currentArg < argc) {
              if (Tcl_GetInt(interp, argv[currentArg], &precision) != TCL_OK) {
                  opserr << "WARNING: printA - failed to read precision\n";
                  return TCL_ERROR;
              }
              if (precision < 0 || precision > 16) {
                  opserr << "WARNING: printA - precision must be between 0 and 16\n";
                  return TCL_ERROR;
              }
          }
      }
      currentArg++;
  }
  if (theSOE != 0) {
    if (theStaticIntegrator != 0)
      theStaticIntegrator->formTangent();
    else if (theTransientIntegrator != 0)
      theTransientIntegrator->formTangent(0);
    
    output->setPrecision(precision);
    if (fileSparse) {
        if (!ret) {
          if (baseIndex == 1) {
              *output << "%%MatrixMarket matrix coordinate real general\n";
          } else {
              *output << "%%Sparse matrix in COO format\n";
          }
          *output << "% First non-commented line contains the number of rows, columns, and non-zero elements\n";
          *output << "% The remaining lines contain the indices and values of the non-zero elements\n";
          *output << "% Indices are " << baseIndex << "-based\n";
          *output << "% (i.e. A(" << baseIndex << "," << baseIndex << ") is the first element)\n";
          res = theSOE->saveSparseA(*output, baseIndex);
          outputFile.close();
          if (res != 0) {
            opserr << "WARNING: printA -sparse failed to save sparse matrix" << endln;
            opserr << "The selected system type may not support sparse matrix output" << endln;
            return TCL_ERROR;
          }
          // Return 0 to indicate success
          char buffer[10];
          sprintf(buffer, "%d", res);
          Tcl_SetResult(interp, buffer, TCL_VOLATILE);
          return TCL_OK;
        } else {
          // Support sparse matrix with -ret flag using GenericDict
          std::vector<int> rowIndices, colIndices;
          std::vector<double> values;
          int result = theSOE->getSparseA(rowIndices, colIndices, values, baseIndex);
          if (result != 0) {
            opserr << "WARNING: printA -sparse -ret failed to get sparse matrix data" << endln;
            opserr << "The selected system type may not support sparse matrix output" << endln;
            return TCL_ERROR;
          }
          
          // Build generic dictionary and return
          GenericDict dict;
          dict["rowIndices"] = rowIndices;
          dict["colIndices"] = colIndices;
          dict["values"] = values;
          
          if (OPS_SetGenericDict(dict) < 0) {
            opserr << "WARNING: printA -sparse -ret failed to set output" << endln;
            return TCL_ERROR;
          }
          return TCL_OK;
        }
    }
    const Matrix *A = theSOE->getA();
    if (A != 0) {
        if (ret) {
            int n = A->noRows();
            int m = A->noCols();
            if (n * m > 0) {
                for (int i = 0; i < n; i++) {
                    for (int j = 0; j < m; j++) {
                        char buffer[40];
                        sprintf(buffer, "%.10e ", (*A)(i, j));
                        Tcl_AppendResult(interp, buffer, NULL);
                    }
                }
            }
        }
        else {
            *output << *A;
            // close the output file
            outputFile.close();
        }
    }
  }
  
  // Return 0 to indicate success when not using -ret flag
  if (!ret) {
      char buffer[10];
      sprintf(buffer, "%d", res);
      Tcl_SetResult(interp, buffer, TCL_VOLATILE);
  }
  
  return res;
}

int 
printB(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  int res = 0;

  FileStream outputFile;
  OPS_Stream *output = &opserr;
  //  bool done = false;

  bool ret = false;
  int currentArg = 1;
  while (currentArg < argc) {
      if ((strcmp(argv[currentArg], "file") == 0) ||
          (strcmp(argv[currentArg], "-file") == 0)) {
          currentArg++;

          if (outputFile.setFile(argv[currentArg]) != 0) {
              opserr << "print <filename> .. - failed to open file: " << argv[currentArg] << endln;
              return TCL_ERROR;
          }
          output = &outputFile;
      }
      else if ((strcmp(argv[currentArg], "ret") == 0) ||
          (strcmp(argv[currentArg], "-ret") == 0)) {
          ret = true;
      }
      currentArg++;
  }
  if (theSOE != 0) {
    if (theStaticIntegrator != 0)
      theStaticIntegrator->formUnbalance();
    else if (theTransientIntegrator != 0)
      theTransientIntegrator->formUnbalance();
      
    const Vector &b = theSOE->getB();
    if (ret) {
        int n = b.Size();
        if (n > 0) {
            for (int i = 0; i < n; i++) {
                char buffer[40];
                sprintf(buffer, "%.10e ", b(i));
                Tcl_AppendResult(interp, buffer, NULL);
            }
        }
    }
    else {
        *output << b;
        // close the output file
        outputFile.close();
    }
  }
  
  return res;
}

//
// command invoked to allow the Analysis object to be built
//
int 
specifyAnalysis(ClientData clientData, Tcl_Interp *interp, int argc, 
		TCL_Char **argv)
{
    LADRUNO_EIGEN_ONLY_ANALYSIS(0);   // apeGmsh #2034
    // make sure at least one other argument to contain type of system
    if (argc < 2) {
	opserr << "WARNING need to specify an analysis type (Static, Transient)\n";
	return TCL_ERROR;
    }    

    //
    // do nothing if request is for the same analysis type!
    //

    if ((strcmp(argv[1],"Static") == 0) && (theStaticAnalysis != 0))
      return TCL_OK;

    if (((strcmp(argv[1],"VariableTimeStepTransient") == 0) ||
	(strcmp(argv[1],"TransientWithVariableTimeStep") == 0) ||
	 (strcmp(argv[1],"VariableTransient") == 0)) && 
	(theVariableTimeStepTransientAnalysis != 0))
      return TCL_OK;

    if ((strcmp(argv[1],"Transient") == 0) && (theTransientAnalysis != 0))
      return TCL_OK;

    //
    // analysis changing .. delete the old analysis
    //

    if (theStaticAnalysis != 0) {
	delete theStaticAnalysis;
	theStaticAnalysis = 0;
	opserr << "WARNING: analysis .. StaticAnalysis already exists => wipeAnalysis not invoked, problems may arise\n";
    }

    if (theTransientAnalysis != 0) {
	delete theTransientAnalysis;
	theTransientAnalysis = 0;
	theVariableTimeStepTransientAnalysis = 0;
	opserr << "WARNING: analysis .. TransientAnalysis already exists => wipeAnalysis not invoked, problems may arise\n";
    }
    
    // check argv[1] for type of SOE and create it
    if (strcmp(argv[1],"Static") == 0) {
	// make sure all the components have been built,
	// otherwise print a warning and use some defaults
	if (theAnalysisModel == 0) 
	    theAnalysisModel = new AnalysisModel();

	if (theTest == 0) 
	  theTest = new CTestNormUnbalance(1.0e-6,25,0);       
	
	if (theAlgorithm == 0) {
	    opserr << "WARNING analysis Static - no Algorithm yet specified, \n";
	    opserr << " NewtonRaphson default will be used\n";	    

	    theAlgorithm = new NewtonRaphson(*theTest); 
	}
	if (theHandler == 0) {
	    opserr << "WARNING analysis Static - no ConstraintHandler yet specified, \n";
	    opserr << " PlainHandler default will be used\n";
	    theHandler = new PlainHandler();       
	}
	if (theNumberer == 0) {
	    opserr << "WARNING analysis Static - no Numberer specified, \n";
	    opserr << " RCM default will be used\n";
	    RCM *theRCM = new RCM(false);	
	    theNumberer = new DOF_Numberer(*theRCM);    	
	}
	if (theStaticIntegrator == 0) {
	    opserr << "WARNING analysis Static - no Integrator specified, \n";
	    opserr << " StaticIntegrator default will be used\n";
	    theStaticIntegrator = new LoadControl(1, 1, 1, 1);       
	}
	if (theSOE == 0) {
	    opserr << "WARNING analysis Static - no LinearSOE specified, \n";
	    opserr << " ProfileSPDLinSOE default will be used\n";
	    ProfileSPDLinSolver *theSolver;
	    theSolver = new ProfileSPDLinDirectSolver(); 	
#ifdef _PARALLEL_PROCESSING
	    theSOE = new DistributedProfileSPDLinSOE(*theSolver);
#else
	    theSOE = new ProfileSPDLinSOE(*theSolver);      
#endif
	}
    
	theStaticAnalysis = new StaticAnalysis(theDomain,
					       *theHandler,
					       *theNumberer,
					       *theAnalysisModel,
					       *theAlgorithm,
					       *theSOE,
					       *theStaticIntegrator,
					       theTest);

	#ifdef _PARALLEL_INTERPRETERS
	if (setMPIDSOEFlag) {
	  ((MPIDiagonalSOE*) theSOE)->setAnalysisModel(*theAnalysisModel);
	}
#endif

// AddingSensitivity:BEGIN ///////////////////////////////
#ifdef _RELIABILITY
	if (theSensitivityAlgorithm != 0 && theSensitivityAlgorithm->shouldComputeAtEachStep()) {
	    //theStaticAnalysis->setSensitivityAlgorithm(theSensitivityAlgorithm);
	}
#endif
// AddingSensitivity:END /////////////////////////////////
    } else if(strcmp(argv[1], "PFEM") == 0) {

        if(argc < 5) {
            opserr<<"WARNING: wrong no of args -- analysis PFEM dtmax dtmin gravity <ratio>\n";
            return TCL_ERROR;
        }
        double dtmax, dtmin, gravity, ratio=0.5;
        if(Tcl_GetDouble(interp, argv[2], &dtmax) != TCL_OK) {  
            opserr<<"WARNING: invalid dtmax "<<argv[2]<<"\n";
            return TCL_ERROR;
        }
        if(Tcl_GetDouble(interp, argv[3], &dtmin) != TCL_OK) {  
            opserr<<"WARNING: invalid dtmin "<<argv[3]<<"\n";
            return TCL_ERROR;
        }
	if(Tcl_GetDouble(interp, argv[4], &gravity) != TCL_OK) {  
            opserr<<"WARNING: invalid gravity "<<argv[4]<<"\n";
            return TCL_ERROR;
        }
        if(argc > 5) {
            if(Tcl_GetDouble(interp, argv[5], &ratio) != TCL_OK) {  
                opserr<<"WARNING: invalid ratio "<<argv[5]<<"\n";
                return TCL_ERROR;
            }
        }

        if(theAnalysisModel == 0) {
            theAnalysisModel = new AnalysisModel();
        }
        if(theTest == 0) {
            //theTest = new CTestNormUnbalance(1e-2,10000,1,2,3);
            theTest = new CTestPFEM(1e-2,1e-2,1e-2,1e-2,1e-4,1e-3,10000,100,1,2);
        }
        if(theAlgorithm == 0) {
            theAlgorithm = new NewtonRaphson(*theTest);
        }
        if(theHandler == 0) {
            theHandler = new TransformationConstraintHandler();
        }
        if(theNumberer == 0) {
            RCM* theRCM = new RCM(false);
            theNumberer = new DOF_Numberer(*theRCM);
        }
        if(theTransientIntegrator == 0) {
            theTransientIntegrator = new PFEMIntegrator();
        }
        if(theSOE == 0) {
            PFEMSolver* theSolver = new PFEMSolver();
            theSOE = new PFEMLinSOE(*theSolver);
        }
        thePFEMAnalysis = new PFEMAnalysis(theDomain,
                                           *theHandler,
                                           *theNumberer,
                                           *theAnalysisModel,
                                           *theAlgorithm,
                                           *theSOE,
                                           *theTransientIntegrator,
                                           theTest,dtmax,dtmin,gravity,ratio);

        theTransientAnalysis = thePFEMAnalysis;

    } else if (strcmp(argv[1],"Transient") == 0) {
	// make sure all the components have been built,
	// otherwise print a warning and use some defaults
	if (theAnalysisModel == 0) 
	    theAnalysisModel = new AnalysisModel();

	if (theTest == 0) 
	  theTest = new CTestNormUnbalance(1.0e-6,25,0);       
	
	if (theAlgorithm == 0) {
	    opserr << "WARNING analysis Transient - no Algorithm yet specified, \n";
	    opserr << " NewtonRaphson default will be used\n";	    

	    theAlgorithm = new NewtonRaphson(*theTest); 
	}
	if (theHandler == 0) {
	    opserr << "WARNING analysis Transient dt tFinal - no ConstraintHandler\n";
	    opserr << " yet specified, PlainHandler default will be used\n";
	    theHandler = new PlainHandler();       
	}
	if (theNumberer == 0) {
	    opserr << "WARNING analysis Transient dt tFinal - no Numberer specified, \n";
	    opserr << " RCM default will be used\n";
	    RCM *theRCM = new RCM(false);	
	    theNumberer = new DOF_Numberer(*theRCM);    	
	}
	if (theTransientIntegrator == 0) {
	    opserr << "WARNING analysis Transient dt tFinal - no Integrator specified, \n";
	    opserr << " Newmark(.5,.25) default will be used\n";
	    theTransientIntegrator = new Newmark(0.5,0.25);       
	}
	if (theSOE == 0) {
	    opserr << "WARNING analysis Transient dt tFinal - no LinearSOE specified, \n";
	    opserr << " ProfileSPDLinSOE default will be used\n";
	    ProfileSPDLinSolver *theSolver;
	    theSolver = new ProfileSPDLinDirectSolver(); 	
#ifdef _PARALLEL_PROCESSING
	    theSOE = new DistributedProfileSPDLinSOE(*theSolver);
#else
	    theSOE = new ProfileSPDLinSOE(*theSolver);      
#endif
	}
	
	int count = 2;
	int numSubLevels = 0;
	int numSubSteps = 10;
	while (count < argc) {
	  if (strcmp(argv[count],"-numSubLevels") == 0) {
	    count++;
	    if (count < argc)
	      if (Tcl_GetInt(interp, argv[count], &numSubLevels) != TCL_OK)
		return TCL_ERROR;		     
	  }
	  else if ((strcmp(argv[count],"-numSubSteps") == 0) ) {
	    count++;
	    if (count < argc)
	      if (Tcl_GetInt(interp, argv[count], &numSubSteps) != TCL_OK)
		return TCL_ERROR;		     
	  }
	  count++;
	}

	theTransientAnalysis = new DirectIntegrationAnalysis(theDomain,
							     *theHandler,
							     *theNumberer,
							     *theAnalysisModel,
							     *theAlgorithm,
							     *theSOE,
							     *theTransientIntegrator,
							     theTest,
							     numSubLevels,
							     numSubSteps);
	  ;
#ifdef _PARALLEL_INTERPRETERS
	if (setMPIDSOEFlag) {
	  ((MPIDiagonalSOE*) theSOE)->setAnalysisModel(*theAnalysisModel);
	}
#endif

// AddingSensitivity:BEGIN ///////////////////////////////
#ifdef _RELIABILITY
	if (theSensitivityAlgorithm != 0 && theSensitivityAlgorithm->shouldComputeAtEachStep()) {

	  /* This if-statement cannot possibly stay in the code -- MHS
	  if(theSensitivityAlgorithm->newAlgorithm()){
	    opserr << "WARNING original sensitivity algorithm needs to be specified \n";
	    opserr << "for static analysis \n";
	    return TCL_ERROR;
	  }
	  */
		
	  //theTransientAnalysis->setSensitivityAlgorithm(theSensitivityAlgorithm);
	}
#endif
// AddingSensitivity:END /////////////////////////////////

    } else if ((strcmp(argv[1],"VariableTimeStepTransient") == 0) ||
	       (strcmp(argv[1],"TransientWithVariableTimeStep") == 0) ||
	       (strcmp(argv[1],"VariableTransient") == 0)) {
	// make sure all the components have been built,
	// otherwise print a warning and use some defaults
	if (theAnalysisModel == 0) 
	    theAnalysisModel = new AnalysisModel();

	if (theTest == 0) 
	  theTest = new CTestNormUnbalance(1.0e-6,25,0);       
	
	if (theAlgorithm == 0) {
	    opserr << "WARNING analysis Transient - no Algorithm yet specified, \n";
	    opserr << " NewtonRaphson default will be used\n";	    
	    theAlgorithm = new NewtonRaphson(*theTest); 
	}

	if (theHandler == 0) {
	    opserr << "WARNING analysis Transient dt tFinal - no ConstraintHandler\n";
	    opserr << " yet specified, PlainHandler default will be used\n";
	    theHandler = new PlainHandler();       
	}

	if (theNumberer == 0) {
	    opserr << "WARNING analysis Transient dt tFinal - no Numberer specified, \n";
	    opserr << " RCM default will be used\n";
	    RCM *theRCM = new RCM(false);	
	    theNumberer = new DOF_Numberer(*theRCM);    	
	}

	if (theTransientIntegrator == 0) {
	    opserr << "WARNING analysis Transient dt tFinal - no Integrator specified, \n";
	    opserr << " Newmark(.5,.25) default will be used\n";
	    theTransientIntegrator = new Newmark(0.5,0.25);       
	}

	if (theSOE == 0) {
	    opserr << "WARNING analysis Transient dt tFinal - no LinearSOE specified, \n";
	    opserr << " ProfileSPDLinSOE default will be used\n";
	    ProfileSPDLinSolver *theSolver;
	    theSolver = new ProfileSPDLinDirectSolver(); 	
#ifdef _PARALLEL_PROCESSING
	    theSOE = new DistributedProfileSPDLinSOE(*theSolver);
#else
	    theSOE = new ProfileSPDLinSOE(*theSolver);      
#endif
	}
    
	theVariableTimeStepTransientAnalysis = new VariableTimeStepDirectIntegrationAnalysis
	  (theDomain,
	   *theHandler,
	   *theNumberer,
	   *theAnalysisModel,
	   *theAlgorithm,
	   *theSOE,
	   *theTransientIntegrator,
	   theTest);

	// set the pointer for variable time step analysis
	theTransientAnalysis = theVariableTimeStepTransientAnalysis;

	#ifdef _RELIABILITY

	//////////////////////////////////
    ////// added by K Fujimura ///////
	
	//FMK RELIABILITY
	/*
    } else if (strcmp(argv[1],"ReliabilityStatic") == 0) {
		// make sure all the components have been built,
		// otherwise print a warning and use some defaults
		if (theAnalysisModel == 0) 
			theAnalysisModel = new AnalysisModel();
		if (theTest == 0) 
		  theTest = new CTestNormUnbalance(1.0e-6,25,0);       
		if (theAlgorithm == 0) {
		    opserr << "WARNING analysis Static - no Algorithm yet specified, \n";
			opserr << " NewtonRaphson default will be used\n";	    
		    theAlgorithm = new NewtonRaphson(*theTest); 	}
		if (theHandler == 0) {
			opserr << "WARNING analysis Static - no ConstraintHandler yet specified, \n";
			opserr << " PlainHandler default will be used\n";
			theHandler = new PlainHandler();       	}
		if (theNumberer == 0) {
		    opserr << "WARNING analysis Static - no Numberer specified, \n";
			opserr << " RCM default will be used\n";
			RCM *theRCM = new RCM(false);	
			theNumberer = new DOF_Numberer(*theRCM);    		}
		if (theStaticIntegrator == 0) {
			opserr << "Fatal ! theStaticIntegrator must be defined before defining\n";
			opserr << "ReliabilityStaticAnalysis by NewStaticSensitivity\n";
			return TCL_ERROR;
		}
		if (theSOE == 0) {
			opserr << "WARNING analysis Static - no LinearSOE specified, \n";
			opserr << " ProfileSPDLinSOE default will be used\n";
			ProfileSPDLinSolver *theSolver;
			theSolver = new ProfileSPDLinDirectSolver(); 	
			theSOE = new ProfileSPDLinSOE(*theSolver);      	}
    
		theReliabilityStaticAnalysis = new ReliabilityStaticAnalysis(theDomain,
					       *theHandler,
					       *theNumberer,
					       *theAnalysisModel,
					       *theAlgorithm,
					       *theSOE,
					       *theStaticIntegrator,
					       theTest);

		if (theSensitivityAlgorithm != 0 && theSensitivityAlgorithm->shouldComputeAtEachStep()) {

		  //This if-statement cannot stay -- MHS
		  //if(!theSensitivityAlgorithm->newAlgorithm()){
		  //  opserr << "WARNING new sensitivity algorithm needs to be specified \n";
		   // opserr << "for reliability static analysis \n";
		   // return TCL_ERROR;
		  //}
		  

		  //theStaticAnalysis->setSensitivityAlgorithm(theSensitivityAlgorithm);
		} else {
			opserr << "Faltal SensitivityAlgorithm must be definde before defining \n";
			opserr << "ReliabilityStaticAnalysis with computeateachstep\n";
			return TCL_ERROR;
		}

    } else if (strcmp(argv[1],"ReliabilityTransient") == 0) {
		// make sure all the components have been built,
		// otherwise print a warning and use some defaults
		if (theAnalysisModel == 0) 
			theAnalysisModel = new AnalysisModel();
		if (theTest == 0) 
		  theTest = new CTestNormUnbalance(1.0e-6,25,0);       		
		if (theAlgorithm == 0) {
		    opserr << "WARNING analysis Transient - no Algorithm yet specified, \n";
			opserr << " NewtonRaphson default will be used\n";	    
			theAlgorithm = new NewtonRaphson(*theTest); 
		}
		if (theHandler == 0) {
			opserr << "WARNING analysis Transient dt tFinal - no ConstraintHandler\n";
			opserr << " yet specified, PlainHandler default will be used\n";
			theHandler = new PlainHandler();       
		}
		if (theNumberer == 0) {
			opserr << "WARNING analysis Transient dt tFinal - no Numberer specified, \n";
			opserr << " RCM default will be used\n";
			RCM *theRCM = new RCM(false);	
			theNumberer = new DOF_Numberer(*theRCM);    	
		}
		if (theTransientIntegrator == 0) {
			opserr << "Fatal ! theTransientIntegrator must be defined before defining\n";
			opserr << "ReliabilityTransientAnalysis by NewNewmarkWithSensitivity\n";
			return TCL_ERROR;
		}
		if (theSOE == 0) {
			opserr << "WARNING analysis Transient dt tFinal - no LinearSOE specified, \n";
			opserr << " ProfileSPDLinSOE default will be used\n";
			ProfileSPDLinSolver *theSolver;
			theSolver = new ProfileSPDLinDirectSolver(); 	
			theSOE = new ProfileSPDLinSOE(*theSolver);      
		}
    
		theReliabilityTransientAnalysis = new ReliabilityDirectIntegrationAnalysis(theDomain,
							     *theHandler,
							     *theNumberer,
							     *theAnalysisModel,
							     *theAlgorithm,
							     *theSOE,
							     *theTransientIntegrator,
							     theTest);

		if (theSensitivityAlgorithm != 0 && theSensitivityAlgorithm->shouldComputeAtEachStep()) {

		  //This if-statement must go -- MHS
		  //if(!theSensitivityAlgorithm->newAlgorithm()){
		   // opserr << "WARNING new sensitivity algorithm needs to be specified \n";
		   // opserr << "for reliability static analysis \n";
		   // return TCL_ERROR;
		  //}
		  

			theReliabilityTransientAnalysis->setSensitivityAlgorithm(theSensitivityAlgorithm);
		}else{
			opserr << "Faltal SensitivityAlgorithm must be definde before defining \n";
			opserr << "ReliabilityStaticAnalysis with computeateachstep\n";
			return TCL_ERROR;
		}
		FMK RELIABILITY
	    *************************/
// AddingSensitivity:END /////////////////////////////////
#endif

    } else {
	opserr << "WARNING No Analysis type exists (Static Transient only) \n";
	return TCL_ERROR;
    }


#ifdef _PARALLEL_PROCESSING
    if (OPS_PARTITIONED == true && OPS_NUM_SUBDOMAINS > 1) {
      DomainDecompositionAnalysis *theSubAnalysis;
      SubdomainIter &theSubdomains = theDomain.getSubdomains();
      Subdomain *theSub =0;
      // create the appropriate domain decomposition analysis
      while ((theSub = theSubdomains()) != 0) {
	if (theStaticAnalysis != 0) {      
	  theSubAnalysis = new StaticDomainDecompositionAnalysis(*theSub,
								 *theHandler,
								 *theNumberer,
								 *theAnalysisModel,
								 *theAlgorithm,
								 *theSOE,
								 *theStaticIntegrator,
								 theTest,
								 false);
	  
	} else {
	  theSubAnalysis = new TransientDomainDecompositionAnalysis(*theSub,
								    *theHandler,
								    *theNumberer,
								    *theAnalysisModel,
								    *theAlgorithm,
								    *theSOE,
								    *theTransientIntegrator,
								    theTest,
								  false);
	}       
	
	theSub->setDomainDecompAnalysis(*theSubAnalysis);
	//	delete theSubAnalysis;
      }
    }
#endif

    if (theEigenSOE != 0) {
      if (theStaticAnalysis != 0) {
	theStaticAnalysis->setEigenSOE(*theEigenSOE);
      } else if (theTransientAnalysis != 0) {
	theTransientAnalysis->setEigenSOE(*theEigenSOE);
      }
    }
	

    return TCL_OK;
}


typedef struct externalClassFunction {
  char *funcName;
  void *(*funcPtr)();
  struct externalClassFunction *next;
} ExternalClassFunction;

static ExternalClassFunction *theExternalSolverCommands = NULL;
static ExternalClassFunction *theExternalStaticIntegratorCommands = NULL;
static ExternalClassFunction *theExternalTransientIntegratorCommands = NULL;
static ExternalClassFunction *theExternalAlgorithmCommands = NULL;

// Ladruno WP-172: the body below is the stock specifySOE, renamed; the `system`
// command is the wrapper after it. Its final `if (theSOE != 0)` read the
// GLOBAL, so once any system had been set, a call that created nothing (an
// unknown type, `PFEM -<unknown>`) returned TCL_OK -- and with an analysis
// present it re-installed the SAME pointer via setLinearSOE(), which deletes
// the old SOE first: a use-after-free that killed the next `analyze`.
static int
ladrunoSpecifySOEImpl(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  // make sure at least one other argument to contain type of system
  if (argc < 2) {
      opserr << "WARNING need to specify a model type \n";
      return TCL_ERROR;
  }

  ops_profilerSolverName = argv[1];   // Ladruno: profiler run-header identity

  // check argv[1] for type of SOE and create it
  // BAND GENERAL SOE & SOLVER
  if ((strcmp(argv[1],"BandGeneral") == 0) || (strcmp(argv[1],"BandGEN") == 0)
      || (strcmp(argv[1],"BandGen") == 0)){
    BandGenLinSolver    *theSolver = new BandGenLinLapackSolver();
#ifdef _PARALLEL_PROCESSING
    theSOE = new DistributedBandGenLinSOE(*theSolver);      
#else
    theSOE = new BandGenLinSOE(*theSolver);      
#endif
  } 

#ifdef _CUDA
  else if ((strcmp(argv[1],"BandGeneral_Single") == 0) || (strcmp(argv[1],"BandGEN_Single") == 0)
      || (strcmp(argv[1],"BandGen_Single") == 0)){
    BandGenLinLapackSolver_Single    *theSolver = new BandGenLinLapackSolver_Single();
    theSOE = new BandGenLinSOE_Single(*theSolver);      
  }
#endif

  // BAND SPD SOE & SOLVER
  else if (strcmp(argv[1],"BandSPD") == 0) {
      BandSPDLinSolver    *theSolver = new BandSPDLinLapackSolver();   
#ifdef _PARALLEL_PROCESSING
      theSOE = new DistributedBandSPDLinSOE(*theSolver);        
#else
      theSOE = new BandSPDLinSOE(*theSolver);        
#endif

  } 

  // Diagonal SOE & SOLVER
  else if (strcmp(argv[1],"Diagonal") == 0) {
#ifdef _PARALLEL_PROCESSING
      DistributedDiagonalSolver    *theSolver = new DistributedDiagonalSolver();   
      theSOE = new DistributedDiagonalSOE(*theSolver);
#else
      DiagonalSolver    *theSolver = new DiagonalDirectSolver();   
      theSOE = new DiagonalSOE(*theSolver);
#endif


  } 
  // Diagonal SOE & SOLVER
  else if (strcmp(argv[1],"MPIDiagonal") == 0) {
#ifdef _PARALLEL_INTERPRETERS
      MPIDiagonalSolver    *theSolver = new MPIDiagonalSolver();   
      theSOE = new MPIDiagonalSOE(*theSolver);
      setMPIDSOEFlag = true;
#else
      DiagonalSolver    *theSolver = new DiagonalDirectSolver();   
      theSOE = new DiagonalSOE(*theSolver);
#endif
  } 


  // PROFILE SPD SOE * SOLVER
  else if (strcmp(argv[1],"SProfileSPD") == 0) {
    // now must determine the type of solver to create from rest of args
    SProfileSPDLinSolver *theSolver = new SProfileSPDLinSolver(); 	
    theSOE = new SProfileSPDLinSOE(*theSolver);      
  }

  else if (strcmp(argv[1],"ProfileSPD") == 0) {
    // now must determine the type of solver to create from rest of args
    ProfileSPDLinSolver *theSolver = new ProfileSPDLinDirectSolver(); 	

    /* *********** Some misc solvers i play with ******************
    else if (strcmp(argv[2],"Normal") == 0) {
      theSolver = new ProfileSPDLinDirectSolver(); 	
    } 

    else if (strcmp(argv[2],"Block") == 0) {  
      int blockSize = 4;
      if (argc == 4) {
	if (Tcl_GetInt(interp, argv[3], &blockSize) != TCL_OK)
	  return TCL_ERROR;
      }
      theSolver = theSolver = new ProfileSPDLinDirectBlockSolver(1.0e-12,blockSize); 
    }

    
      int blockSize = 4;
      int numThreads = 1;
      if (argc == 5) {
	if (Tcl_GetInt(interp, argv[3], &blockSize) != TCL_OK)
	  return TCL_ERROR;
	if (Tcl_GetInt(interp, argv[4], &numThreads) != TCL_OK)
	  return TCL_ERROR;
      }
      theSolver = new ProfileSPDLinDirectThreadSolver(numThreads,blockSize,1.0e-12); 
      } else if (strcmp(argv[2],"Thread") == 0) {  
      int blockSize = 4;
      int numThreads = 1;
      if (argc == 5) {
	if (Tcl_GetInt(interp, argv[3], &blockSize) != TCL_OK)
	  return TCL_ERROR;
	if (Tcl_GetInt(interp, argv[4], &numThreads) != TCL_OK)
	  return TCL_ERROR;
      }
      theSolver = new ProfileSPDLinDirectThreadSolver(numThreads,blockSize,1.0e-12); 
    } 
    else if (strcmp(argv[2],"Skypack") == 0) {  
      if (argc == 5) {
	int mCols, mRows;
	if (Tcl_GetInt(interp, argv[3], &mCols) != TCL_OK)
	  return TCL_ERROR;
	if (Tcl_GetInt(interp, argv[4], &mRows) != TCL_OK)
	  return TCL_ERROR;
	theSolver = new ProfileSPDLinDirectSkypackSolver(mCols, mRows); 
      } else 
	theSolver = new ProfileSPDLinDirectSkypackSolver(); 	
    }
    else 
      theSolver = new ProfileSPDLinDirectSolver(); 	
    ***************************************************************  */

    // Ladruno WP-221: `system ProfileSPD -strictSymmetry` (the only option
    // this branch reads; anything else is still ignored, as upstream).
    int strictSym = 0;
    for (int i = 2; i < argc; i++)
      if (strcmp(argv[i], "-strictSymmetry") == 0)
	strictSym = 1;
#ifdef _PARALLEL_PROCESSING
    theSOE = new DistributedProfileSPDLinSOE(*theSolver);
    if (strictSym)
      opserr << "WARNING system ProfileSPD -strictSymmetry is serial-only "
                "(DistributedProfileSPDLinSOE solves on its own); ignored\n";
#else
    ProfileSPDLinSOE *theProfileSOE = new ProfileSPDLinSOE(*theSolver);
    theProfileSOE->setStrictSymmetry(strictSym);
    theSOE = theProfileSOE;
#endif
  }

#ifdef _PARALLEL_INTERPRETERS
  else if (strcmp(argv[1],"ParallelProfileSPD") == 0) {
    ProfileSPDLinSolver *theSolver = new ProfileSPDLinDirectSolver(); 	
    DistributedProfileSPDLinSOE *theParallelSOE = new DistributedProfileSPDLinSOE(*theSolver);
    theSOE = theParallelSOE;
    theParallelSOE->setProcessID(OPS_rank);
    theParallelSOE->setChannels(numChannels, theChannels);
  }
#endif

  else if(strcmp(argv[1], "PFEM") == 0) {
    
      if(argc <= 2) {
          PFEMSolver* theSolver = new PFEMSolver();
          theSOE = new PFEMLinSOE(*theSolver);
      } else if(strcmp(argv[2], "-quasi") == 0) {
          PFEMCompressibleSolver* theSolver = new PFEMCompressibleSolver();
          theSOE = new PFEMCompressibleLinSOE(*theSolver);

      } else if (strcmp(argv[2],"-mumps") ==0) {

#ifdef _MUMPS
	
	  int relax = 20;
	  if (argc > 3) {
	      if (Tcl_GetInt(interp, argv[3], &relax) != TCL_OK) {
		  opserr<<"WARNING: failed to read relax\n";
		  return TCL_ERROR;
	      }
	  }
	  PFEMSolver_Mumps* theSolver = new PFEMSolver_Mumps(relax,0,0,0);
          theSOE = new PFEMLinSOE(*theSolver);
#endif // _MUMPS

      } else if (strcmp(argv[2],"-quasi-mumps")==0) {

#ifdef _MUMPS
	  int relax = 20;
	  if (argc > 3) {
	      if (Tcl_GetInt(interp, argv[3], &relax) != TCL_OK) {
		  opserr<<"WARNING: failed to read relax\n";
		  return TCL_ERROR;
	      }
	  }
	  PFEMCompressibleSolver_Mumps* theSolver = new PFEMCompressibleSolver_Mumps(relax,0,0);
          theSOE = new PFEMCompressibleLinSOE(*theSolver);
#endif // _MUMPS
      }
  }

#ifdef _CUSP
  else if ((_stricmp(argv[1],"CuSP")==0)) {

    
    double relTol=1e-6;
    int maxInteration=100000;
    int preCond=1;			//diagonal
    int solver=0;				//Bicg
    int count = 2;
    
    
    while (count < argc) {
      
      if (_stricmp(argv[count],"-rTol") == 0) {
	count++;
	if (count < argc)
	  if (Tcl_GetDouble(interp, argv[count], &relTol) != TCL_OK)
	    return TCL_ERROR;		     
      }
      else if ((_stricmp(argv[count],"-mInt") == 0) ) {
	count++;
	if (count < argc)
	  if (Tcl_GetInt(interp, argv[count], &maxInteration) != TCL_OK)
	    return TCL_ERROR;		     
      }
      else if ((_stricmp(argv[count],"-pre") == 0) ) {
	count++;
	if (count < argc)
	  if ((_stricmp(argv[count],"none") == 0))
	    preCond=0;
	  else if ((_stricmp(argv[count],"diagonal") == 0))
	    preCond=1;
	  else if ((_stricmp(argv[count],"ainv") == 0))
	    preCond=2;
	  else
	    return TCL_ERROR;
      } else if ((_stricmp(argv[count],"-solver") == 0)) {
	count++;
	if (count < argc)
	  if ((_stricmp(argv[count],"bicg") == 0))
	    solver=0;
	  else if ((_stricmp(argv[count],"bicgstab") == 0))
	    solver=1;
	  else if ((_stricmp(argv[count],"cg") == 0))
	    solver=2;
	  else if ((_stricmp(argv[count],"gmres") == 0))
	    solver=3;
	  else
	    return TCL_ERROR;
      }
      count++;
    }
    
    CuSPSolver* theSolver = new CuSPSolver(maxInteration,relTol,preCond,solver);
    theSOE = new SparseGenRowLinSOE(* theSolver);
    
  }
#endif // _CUSP

#if defined(_CULAS4) || defined(_CULAS5)
  // CULA SPARSE
  else if ((strcmp(argv[1],"CulaSparse")==0))
  {
    double absTol = 1.0e-6;
    double relTol=1e-6;

    int maxInteration=100000;
    
    int preCond=5;		//fainv
#ifdef _CULAS4
    preCond = 1;
#endif
    int solver=0;		//cg
    int count = 2;
    int single=0; 
    int host=0;
    
    while (count < argc) {
      
      if (strcmp(argv[count],"-rTol") == 0) {
	count++;
	if (count < argc)
	  if (Tcl_GetDouble(interp, argv[count], &relTol) != TCL_OK)
	    return TCL_ERROR;		     
      }
      else if ((strcmp(argv[count],"-mInt") == 0) ) {
	count++;
	if (count < argc)
	  if (Tcl_GetInt(interp, argv[count], &maxInteration) != TCL_OK)
	    return TCL_ERROR;		     
      }
      else if ((strcmp(argv[count],"-pre") == 0) ) {
	count++;
	if (count < argc)
	  if ((strcmp(argv[count],"none") == 0))
	    preCond=0;
	  else if ((strcmp(argv[count],"jacobi") == 0))
	    preCond=1;
	  else if ((strcmp(argv[count],"blockjacobi") == 0))
	    preCond=2;
	  else if ((strcmp(argv[count],"ilu0") == 0))
	    preCond=3;
	  else if ((strcmp(argv[count],"ainv") == 0))
	    preCond=4;
	  else if ((strcmp(argv[count],"fainv") == 0))
	    preCond=5;
	  else
	    return TCL_ERROR;
      } else if ((strcmp(argv[count],"-solver") == 0)) {
	count++;
	if (count < argc)
	  if ((strcmp(argv[count],"cg") == 0))
	    solver=0;
	  else if ((strcmp(argv[count],"bicg") == 0))
	    solver=1;
	  else if ((strcmp(argv[count],"blockstab") == 0))
	    solver=2;
	  else if ((strcmp(argv[count],"blockstabl") == 0))
	    solver=3;
	  else if ((strcmp(argv[count],"gmres") == 0))
	    solver=4;
	  else if ((strcmp(argv[count],"minres") == 0))
	    solver=5;	
	  else
	    return TCL_ERROR;
      }
      else if ((strcmp(argv[count],"-single") == 0)) {
	single=1;
      }
      else if ((strcmp(argv[count],"-host") == 0)) {
	host=1;
      }
      count++;
    }
    
#ifdef _CULAS5
    CulaSparseSolverS5* theSolver = new CulaSparseSolverS5(relTol,
							   maxInteration,
							   preCond,
							   solver,
							   single,
							   host);
#else
    CulaSparseSolverS4* theSolver = new CulaSparseSolverS4(relTol,
							   maxInteration,
							   preCond,
							   solver);
#endif

    theSOE = new SparseGenRowLinSOE(*theSolver);

  }
#endif

  // SPARSE GENERAL SOE * SOLVER
  else if ((strcmp(argv[1],"SparseGeneral") == 0) || (strcmp(argv[1],"SuperLU") == 0) ||
	   (strcmp(argv[1],"SparseGEN") == 0)) {
    
    SparseGenColLinSolver *theSolver =0;    
    int count = 2;
    double thresh = 0.0;
    int npRow = 1;
    int npCol = 1;
    int np = 1;

    // defaults for threaded SuperLU

    while (count < argc) {

      if ((strcmp(argv[count],"p") == 0) || (strcmp(argv[count],"piv") == 0)||
	  (strcmp(argv[count],"-piv") == 0)) {
	thresh = 1.0;
      }
      else if ((strcmp(argv[count],"-np") == 0) || (strcmp(argv[count],"np") == 0)) {
	count++;
	if (count < argc)
	  if (Tcl_GetInt(interp, argv[count], &np) != TCL_OK)
	    return TCL_ERROR;		     
      }
      else if ((strcmp(argv[count],"npRow") == 0) || (strcmp(argv[count],"-npRow") ==0)) {
	count++;
	if (count < argc)
	  if (Tcl_GetInt(interp, argv[count], &npRow) != TCL_OK)
	    return TCL_ERROR;		     
      } else if ((strcmp(argv[count],"npCol") == 0) || (strcmp(argv[count],"-npCol") ==0)) {
	count++;
	if (count < argc)
	  if (Tcl_GetInt(interp, argv[count], &npCol) != TCL_OK)
	    return TCL_ERROR;		     
      } 
      count++;
    }

    int permSpec = 0;
    int panelSize = 6;
    int relax = 6;


#ifdef _THREADS
    if (np != 0)
      theSolver = new ThreadedSuperLU(np, permSpec, panelSize, relax, thresh); 	
#endif

#ifdef _PARALLEL_PROCESSING
    if (theSolver != 0)
      delete theSolver;
    theSolver = 0;

    if (npRow != 0 && npCol != 0) {
      theSolver = new DistributedSuperLU(npRow, npCol);
      opserr << "commands.cpp: DistributedSuperLU\n";
    }
#else

    char symmetric = 'N';
    double drop_tol = 0.0;

    while (count < argc) {
      if (strcmp(argv[count],"s") == 0 || strcmp(argv[count],"symmetric") ||
	  strcmp(argv[count],"-symm")) {
	symmetric = 'Y';
      }
      count++;
    }
    
    theSolver = new SuperLU(permSpec, drop_tol, panelSize, relax, symmetric); 	

#endif

#ifdef _PARALLEL_PROCESSING
    opserr << "commands.cpp: DistributedSparseGenColLinSOE\n";

    theSOE = new DistributedSparseGenColLinSOE(*theSolver);      
#else
    theSOE = new SparseGenColLinSOE(*theSolver);
#endif
  }

  
  else if ((strcmp(argv[1],"SparseSPD") == 0) || (strcmp(argv[1],"SparseSYM") == 0)) {
    // now must determine the type of solver to create from rest of args

    // now determine ordering scheme
    //   1 -- MMD
    //   2 -- ND
    //   3 -- RCM
    int lSparse = 1;
    if (argc == 3) {
      if (Tcl_GetInt(interp, argv[2], &lSparse) != TCL_OK)
	return TCL_ERROR;
    }

    SymSparseLinSolver *theSolver = new SymSparseLinSolver();
    theSOE = new SymSparseLinSOE(*theSolver, lSparse);      
  }    
  else if ((strcmp(argv[1],"UmfPack") == 0) || (strcmp(argv[1],"Umfpack") == 0)) {
    
    // now must determine the type of solver to create from rest of args
    int factLVALUE = 10;
    int factorOnce=0;
    int printTime = 0;
    int count = 2;

    while (count < argc) {
      if ((strcmp(argv[count],"-lValueFact") == 0) || (strcmp(argv[count],"-lvalueFact") == 0) || (strcmp(argv[count],"-LVALUE") == 0)) {
	if (Tcl_GetInt(interp, argv[count+1], &factLVALUE) != TCL_OK)
	  return TCL_ERROR;
	count++;
      } else if ((strcmp(argv[count],"-factorOnce") == 0) || (strcmp(argv[count],"-FactorOnce") ==0 )) {
	factorOnce = 1;
      } else if ((strcmp(argv[count],"-printTime") == 0) || (strcmp(argv[count],"-time") ==0 )) {
	printTime = 1;
      }
      count++;
    }
    
    UmfpackGenLinSolver *theSolver = new UmfpackGenLinSolver();
    // theSOE = new UmfpackGenLinSOE(*theSolver, factLVALUE, factorOnce, printTime);
    theSOE = new UmfpackGenLinSOE(*theSolver);
  }

#ifdef _PARDISO
  // Ladruno ADR-75 P1d: `system Pardiso` in the TCL interpreter.
  //
  // P1b wired the verb into SRC/interpreter/OpenSeesCommands.cpp only, so the
  // threaded desktop solver was reachable from OpenSeesPy but NOT from
  // OpenSees.exe — this Tcl `system` chain is a separate if-ladder. Options and
  // defaults are identical to OPS_PARDISOGenLinSolver(); see the long note
  // there for why the default stays unsymmetric.
  else if ((strcmp(argv[1],"Pardiso") == 0) || (strcmp(argv[1],"PARDISO") == 0)) {

    int matType = 0;   // 0 unsym (default) / 1 SPD / 2 symmetric general
    int statsFlag = 0; // Ladruno ADR-75 P1k: -stats/-pardisoStats dumps
                       // PARDISO's fill/memory/flop counters after every
                       // numeric factorization
    int krylovDigits = 0; // Ladruno ADR-75 P1e: -krylov <L>, 0 = direct only
    int refineSteps = 2;  // Ladruno WP-260a: -refine <k> (iparm[7], default 2)
    int cnrBranch = -1;   // Ladruno WP-132: -deterministic / -cbwr <BRANCH>
    int cnrKeepEnv = 0;   // Ladruno WP-132: bare -deterministic keeps MKL_CBWR
    int strictSym = 0;    // Ladruno WP-221: -strictSymmetry
    int count = 2;

    // Ladruno ADR-75 P1d (adversarial review): this loop originally diverged
    // from the openseespy one in two ways that BOTH recreate the exact failure
    // this feature was written to kill — an option that looks applied but is
    // not. `-symetric` (typo) fell through silently, and a trailing
    // `-matrixType` with no value failed `count+1 < argc` and vanished. Both
    // now warn. Parse failure still returns TCL_ERROR here rather than
    // degrading like the Python path: in Tcl a bad `system` argument is a
    // script bug and stopping is the honest response, whereas the Python path
    // degrades because returning 0 there silently selects ProfileSPDLinSOE.
    while (count < argc) {
      if (strcmp(argv[count],"-matrixType") == 0) {
	if (count+1 >= argc) {
	  opserr << "Pardiso Warning: -matrixType given with no value. "
		 << "Unsymmetric matrix assumed\n";
	  count++;
	  continue;
	}
	if (Tcl_GetInt(interp, argv[count+1], &matType) != TCL_OK)
	  return TCL_ERROR;
	if (matType < 0 || matType > 2) {
	  opserr << "Pardiso Warning: wrong -matrixType value (" << matType
		 << "). Unsymmetric matrix assumed\n";
	  matType = 0;
	}
	count++;
      } else if (strcmp(argv[count],"-symmetric") == 0) {
	matType = 2;
      } else if (strcmp(argv[count],"-spd") == 0) {
	matType = 1;
      } else if (strcmp(argv[count],"-strictSymmetry") == 0) {
	// Ladruno WP-221: bare flag; see OPS_PARDISOGenLinSolver.
	strictSym = 1;
      } else if (strcmp(argv[count],"-stats") == 0 ||
                 strcmp(argv[count],"-pardisoStats") == 0) {
	// Ladruno ADR-75 P1k: `-pardisoStats` is a spelled-out alias for
	// `-stats`, matching the `-stats`/`-mumpsStats` pair `system Mumps`
	// already offers below — a bare flag, consuming no value.
	statsFlag = 1;
      } else if (strcmp(argv[count],"-krylov") == 0) {
	// Ladruno ADR-75 P1e: factorization-preconditioned CGS. Takes Intel's L
	// (eps_CGS = 10^-L). Same missing-value handling as -matrixType above.
	if (count+1 >= argc) {
	  opserr << "Pardiso Warning: -krylov given with no value. "
		 << "CGS preconditioning disabled\n";
	  count++;
	  continue;
	}
	if (Tcl_GetInt(interp, argv[count+1], &krylovDigits) != TCL_OK)
	  return TCL_ERROR;
	count++;
      } else if (strcmp(argv[count],"-refine") == 0) {
	// Ladruno WP-260a: max iterative-refinement steps (iparm[7], default 2).
	// Fail closed on missing, non-integer, or negative values. Note: -refine 0
	// keeps a 2-step guard on perturbed pivots (iparm[13] > 0) but does NOT
	// cover ill-conditioned matrices without perturbed pivots (trades solve
	// accuracy for triangular-solve time).
	if (count+1 >= argc) {
	  opserr << "Pardiso Error: -refine requires an integer >= 0\n";
	  return TCL_ERROR;
	}
	if (Tcl_GetInt(interp, argv[count+1], &refineSteps) != TCL_OK ||
	    refineSteps < 0) {
	  opserr << "Pardiso Error: -refine requires an integer >= 0\n";
	  return TCL_ERROR;
	}
	count++;
      } else if (strcmp(argv[count],"-deterministic") == 0) {
	// Ladruno WP-132 (TIMs F22): MKL CNR on the default AUTO branch; a
	// branch the MKL_CBWR environment variable already fixed is kept. A
	// bare flag, consuming no value. Does not override an explicit -cbwr.
	if (cnrBranch < 0) {
	  cnrBranch = PARDISOGenLinSolver::cbwrBranchFromName("AUTO");
	  cnrKeepEnv = 1;
	}
      } else if (strcmp(argv[count],"-cbwr") == 0) {
	// Ladruno WP-132: an explicit MKL CBWR branch (AUTO, COMPATIBLE, AVX2,
	// AVX512, ... optionally ",STRICT") — the cross-node recipe when the
	// nodes' CPUs differ. Implies -deterministic. An unknown name is a
	// script bug: stop, like a bad -matrixType value would in Tcl.
	if (count+1 >= argc) {
	  opserr << "Pardiso Error: -cbwr given with no branch name "
		 << "(e.g. -cbwr AVX2)\n";
	  return TCL_ERROR;
	}
	cnrBranch = PARDISOGenLinSolver::cbwrBranchFromName(argv[count+1]);
	cnrKeepEnv = 0;
	if (cnrBranch < 0) {
	  opserr << "Pardiso Error: unknown -cbwr branch " << argv[count+1]
		 << " (use the MKL_CBWR spellings: AUTO, COMPATIBLE, SSE4_2, AVX, "
		 << "AVX2, AVX512, AVX512_E1, AVX10[,STRICT])\n";
	  return TCL_ERROR;
	}
	count++;
      } else {
	opserr << "Pardiso Warning: unknown option " << argv[count]
	       << ", ignored\n";
      }
      count++;
    }

    PARDISOGenLinSolver *theSolver = new PARDISOGenLinSolver();
    theSolver->setStats(statsFlag);
    theSolver->setKrylov(krylovDigits);   // Ladruno ADR-75 P1e
    theSolver->setRefine(refineSteps);    // Ladruno WP-260a
    // Ladruno WP-132: the user asked for reproducibility; if MKL refuses the
    // mode (already in use in this process) running on would silently hand
    // back non-reproducible results, so stop — the warning names the fix.
    if (cnrBranch >= 0 &&
        theSolver->setDeterministic(cnrBranch, cnrKeepEnv) < 0) {
      delete theSolver;
      return TCL_ERROR;
    }
    PARDISOGenLinSOE *thePardisoSOE = new PARDISOGenLinSOE(*theSolver, matType);
    thePardisoSOE->setStrictSymmetry(strictSym);   // Ladruno WP-221
    theSOE = thePardisoSOE;
  }
#else
  // Ladruno ADR-75 P1d (adversarial review): REFUSE explicitly in builds without
  // PARDISO, rather than letting `Pardiso` fall off the end of this if-ladder.
  //
  // `theSOE` is a file-scope global here. With the branch above compiled out
  // nothing assigns it, so a script that already ran e.g. `system UmfPack` keeps
  // a NON-NULL theSOE, the tail's `if (theSOE != 0)` is satisfied, and
  // specifySOE returns TCL_OK — silently continuing with the PREVIOUS solver.
  // The `is unknown or not installed` warning only fires when no system was ever
  // set. So `system UmfPack; ...; system Pardiso; analyze` under OpenSeesMP.exe
  // would run entirely on UmfPack without a word. (Structural to this ladder —
  // Mumps/Petsc/Itpack share it — but P1d is what makes it reachable in a
  // realistic way: the SAME script under OpenSees.exe vs OpenSeesSP/MP.exe.)
  else if ((strcmp(argv[1],"Pardiso") == 0) || (strcmp(argv[1],"PARDISO") == 0)) {
    opserr << "WARNING system Pardiso is not available in this build.\n"
              "  PARDISO is wired into the SERIAL OpenSees/OpenSeesPy targets "
              "only; the parallel\n"
              "  targets link the SEQUENTIAL MKL layer, so there is no "
              "shared-memory win to be had.\n"
              "  Use `system Mumps` for OpenSeesSP/OpenSeesMP.\n";
    return TCL_ERROR;
  }
#endif

#ifdef _ITPACK
  else if (strcmp(argv[1],"Itpack") == 0) {
    
    // now must determine the type of solver to create from rest of args
    int method = 1;
    if (argc == 3) {
      if (Tcl_GetInt(interp, argv[2], &method) != TCL_OK)
	return TCL_ERROR;
    }
    ItpackLinSolver *theSolver = new ItpackLinSolver(method);
    theSOE = new ItpackLinSOE(*theSolver);      
  }
#endif
  
  else if (strcmp(argv[1],"FullGeneral") == 0) {
    // now must determine the type of solver to create from rest of args
    FullGenLinLapackSolver *theSolver = new FullGenLinLapackSolver();
    theSOE = new FullGenLinSOE(*theSolver);
  }

#ifdef _PETSC

  else if (strcmp(argv[1],"Petsc") == 0) {
    // now must determine the type of solver to create from rest of args
    KSPType method = KSPCG;            // KSPCG KSPGMRES
    PCType preconditioner = PCJACOBI; // PCJACOBI PCILU PCBJACOBI
    int matType = 0;
    
    double rTol = 1.0e-5;
    double aTol = 1.0e-50;
    double dTol = 1.0e5;
    int maxIts = 100000;
    int count = 2;
    while (count < argc-1) {
      if (strcmp(argv[count],"-matrixType") == 0 || strcmp(argv[count],"-matrix")){	
	if (strcmp(argv[count+1],"sparse") == 0)
	  matType = 1;
      }
      else if (strcmp(argv[count],"-rTol") == 0 || strcmp(argv[count],"-relTol") ||
	       strcmp(argv[count],"-relativeTolerance")) {
	if (Tcl_GetDouble(interp, argv[count+1], &rTol) != TCL_OK)
	  return TCL_ERROR;		     
      } else if (strcmp(argv[count],"-aTol") == 0 || strcmp(argv[count],"-absTol") ||
		 strcmp(argv[count],"-absoluteTolerance")) {
	if (Tcl_GetDouble(interp, argv[count+1], &aTol) != TCL_OK)
	  return TCL_ERROR;		     
      } else if (strcmp(argv[count],"-dTol") == 0 || strcmp(argv[count],"-divTol") ||
		 strcmp(argv[count],"-divergenceTolerance")) {
	if (Tcl_GetDouble(interp, argv[count+1], &dTol) != TCL_OK)
	  return TCL_ERROR;		     
      } else if (strcmp(argv[count],"-mIts") == 0 || strcmp(argv[count],"-maxIts") ||
		 strcmp(argv[count],"-maxIterations")) {
	if (Tcl_GetInt(interp, argv[count+1], &maxIts) != TCL_OK)
	  return TCL_ERROR;		     
      } else if (strcmp(argv[count],"-KSP") == 0 || strcmp(argv[count],"-KSPType")){	
	if (strcmp(argv[count+1],"KSPCG") == 0)
	  method = KSPCG;
	else if (strcmp(argv[count+1],"KSPBICG") == 0)
	  method = KSPBICG;
	else if (strcmp(argv[count+1],"KSPRICHARDSON") == 0)
	  method = KSPRICHARDSON;
	else if (strcmp(argv[count+1],"KSPCHEBYSHEV") == 0)
	  method = KSPCHEBYSHEV;
	else if (strcmp(argv[count+1],"KSPGMRES") == 0)
	  method = KSPGMRES;
      } else if (strcmp(argv[count],"-PC") == 0 || strcmp(argv[count],"-PCType")){	
	if ((strcmp(argv[count+1],"PCJACOBI") == 0) || (strcmp(argv[count+1],"JACOBI") == 0))
	  preconditioner = PCJACOBI;
	else if ((strcmp(argv[count+1],"PCILU") == 0) || (strcmp(argv[count+1],"ILU") == 0))
	  preconditioner = PCILU;
	else if ((strcmp(argv[count+1],"PCICC") == 0) || (strcmp(argv[count+1],"ICC") == 0)) 
	  preconditioner = PCICC;
	else if ((strcmp(argv[count+1],"PCBJACOBI") == 0) || (strcmp(argv[count+1],"BIJACOBI") == 0))
	  preconditioner = PCBJACOBI;
	else if ((strcmp(argv[count+1],"PCNONE") == 0) || (strcmp(argv[count+1],"NONE") == 0))
	  preconditioner = PCNONE;
      }
      count+=2;
    }


    if (matType == 0) {
      // PetscSolver *theSolver = new PetscSolver(method, preconditioner, rTol, aTol, dTol, maxIts);
      PetscSolver *theSolver = new PetscSolver(method, preconditioner, rTol, aTol, dTol, maxIts);
      theSOE = new PetscSOE(*theSolver);
    } else {
      // PetscSparseSeqSolver *theSolver = new PetscSparseSeqSolver(method, preconditioner, rTol, aTol, dTol, maxIts);
      PetscSparseSeqSolver *theSolver = 0;
      theSOE = new SparseGenRowLinSOE(*theSolver);
    }
  }


#endif


#ifdef _MUMPS

  else if (strcmp(argv[1],"Mumps") == 0) {

    int icntl14 = 20;
    int icntl7 = 7;
    int matType = 0; // 0: unsymmetric, 1: symmetric positive definite, 2: symmetric general
    // Ladruno ADR-75 P2h: the BLR + stats controls shipped by P2/P2b existed
    // ONLY in the OpenSeesCommands.cpp (Python) `system' ladder. OpenSeesMP is
    // Tcl-driven, so on the cluster -- the one place MUMPS actually runs -- they
    // were unreachable, AND the `else currentArg++' arm below dropped them
    // SILENTLY: `system Mumps -BLR 1e-8 -stats' produced a plain full-rank solve
    // with no stats, which reads as "BLR does not move INFOG(21)" -- a false
    // negative that would have been recorded as a measurement. Names, defaults
    // and semantics below mirror OpenSeesCommands.cpp exactly so the two
    // ladders cannot drift.
    int icntl35 = 0;      // BLR off by default => byte-identical to the pre-BLR solver
    double cntl7 = 0.0;   // BLR dropping tolerance
    int mumpsStats = 0;   // -stats dumps INFOG/RINFOG after the factorization
    // Ladruno WP-194: -precision single|double (-mixed = single), -refine k.
    // Fail closed: a bad value, -refine without single, or single on a build
    // without SMUMPS refuses the command instead of silently factoring double.
    int mumpsPrecision = 0;
    int mumpsRefine = 0;
    bool mumpsSawRefine = false;
    bool mumpsRefuse = false;

    int currentArg = 2;
    while (currentArg < argc) {
      const char *opt = argv[currentArg];

      // Ladruno ADR-75 P2h: every value-taking option reads argv[currentArg+1],
      // so its existence must be proven FIRST. The old ladder never checked, so
      // a trailing `-ICNTL14' read one past the end of argv.
      bool needsValue = (strcmp(opt, "-ICNTL14") == 0 ||
			 strcmp(opt, "-ICNTL7") == 0 ||
			 strcmp(opt, "-matrixType") == 0 ||
			 strcmp(opt, "-ICNTL35") == 0 ||
			 strcmp(opt, "-CNTL7") == 0 ||
			 strcmp(opt, "-BLR") == 0 ||
			 strcmp(opt, "-precision") == 0 ||   // Ladruno WP-194
			 strcmp(opt, "-refine") == 0);
      if (needsValue && currentArg + 1 >= argc) {
	opserr << "Mumps Warning: " << opt << " needs a value -- ignored\n";
	if (strcmp(opt, "-precision") == 0 || strcmp(opt, "-refine") == 0)
	  mumpsRefuse = true;   // Ladruno WP-194: fail closed
	currentArg++;
	continue;
      }

      if (strcmp(opt, "-ICNTL14") == 0) {
	if (Tcl_GetInt(interp, argv[currentArg+1], &icntl14) != TCL_OK)
	  opserr << "Mumps Warning: failed to get -ICNTL14 value\n";
	currentArg += 2;
      } else if (strcmp(opt, "-ICNTL7") == 0) {
	if (Tcl_GetInt(interp, argv[currentArg+1], &icntl7) != TCL_OK)
	  opserr << "Mumps Warning: failed to get -ICNTL7 value\n";
	currentArg += 2;
      } else if (strcmp(opt, "-matrixType") == 0) {
	if (Tcl_GetInt(interp, argv[currentArg+1], &matType) != TCL_OK)
	  opserr << "Mumps Warning: failed to get -matrixType. Unsymmetric matrix assumed\n";
	if (matType < 0 || matType > 2) {
	  opserr << "Mumps Warning: wrong -matrixType value (" << matType << "). Unsymmetric matrix assumed\n";
	  matType = 0;
	}
	currentArg += 2;
      } else if (strcmp(opt, "-BLR") == 0) {
	// `-BLR <eps>' = ICNTL(35)=1 + CNTL(7)=eps. This is an APPROXIMATE
	// factorization: it must stay OFF on byte-identical/oracle lanes.
	// A bit-identical answer at a loose eps means BLR never engaged.
	double eps = 0.0;
	if (Tcl_GetDouble(interp, argv[currentArg+1], &eps) != TCL_OK) {
	  opserr << "Mumps Warning: failed to get -BLR tolerance -- BLR NOT enabled\n";
	} else if (eps < 0.0) {
	  opserr << "Mumps Warning: -BLR tolerance must be >= 0 -- BLR NOT enabled\n";
	} else {
	  cntl7 = eps;
	  icntl35 = 1;   // BLR factorization + solve
	}
	currentArg += 2;
      } else if (strcmp(opt, "-ICNTL35") == 0) {
	if (Tcl_GetInt(interp, argv[currentArg+1], &icntl35) != TCL_OK)
	  opserr << "Mumps Warning: failed to get -ICNTL35 value\n";
	currentArg += 2;
      } else if (strcmp(opt, "-CNTL7") == 0) {
	if (Tcl_GetDouble(interp, argv[currentArg+1], &cntl7) != TCL_OK)
	  opserr << "Mumps Warning: failed to get -CNTL7 value\n";
	currentArg += 2;
      } else if (strcmp(opt, "-stats") == 0 || strcmp(opt, "-mumpsStats") == 0) {
	// Ladruno ADR-75 P2h: bare FLAG -- consumes no value. The Python ladder
	// had to relax its `> 1' loop guard for the same reason.
	mumpsStats = 1;
	currentArg++;
      } else if (strcmp(opt, "-precision") == 0) {
	// Ladruno WP-194: factor precision (residual/update stay double)
	const char *val = argv[currentArg+1];
	if (strcmp(val, "single") == 0 || strcmp(val, "mixed") == 0)
	  mumpsPrecision = 1;
	else if (strcmp(val, "double") == 0)
	  mumpsPrecision = 0;
	else {
	  opserr << "Mumps ERROR: -precision takes single or double, got " << val << "\n";
	  mumpsRefuse = true;
	}
	currentArg += 2;
      } else if (strcmp(opt, "-mixed") == 0) {
	mumpsPrecision = 1;   // Ladruno WP-194: alias of -precision single
	currentArg++;
      } else if (strcmp(opt, "-refine") == 0) {
	// Ladruno WP-194: inner mixed-precision refinement steps (default 0)
	if (Tcl_GetInt(interp, argv[currentArg+1], &mumpsRefine) != TCL_OK || mumpsRefine < 0) {
	  opserr << "Mumps ERROR: -refine needs an integer >= 0\n";
	  mumpsRefuse = true;
	}
	mumpsSawRefine = true;
	currentArg += 2;
      } else {
	// Ladruno ADR-75 P2h: this arm used to skip SILENTLY, so a mistyped or
	// not-yet-wired option cost you the setting without a trace -- which is
	// precisely how -BLR/-stats were lost on the cluster. Still non-fatal
	// (a deck may legitimately carry options this build does not know), but
	// it now leaves a mark in the log.
	opserr << "Mumps Warning: unrecognized option '" << opt << "' -- ignored\n";
	currentArg++;
      }
    }

    // Ladruno ADR-75 P2h: -commSplit (ADR-43 P3a) is deliberately NOT wired
    // here -- it is collective (every rank must call MPI_Comm_split with a
    // colour or the run deadlocks) and its gate is a Python test, so porting
    // it blind was out of scope. But apeGmsh's typed emitter CAN put it in a
    // Tcl deck (`ops.system.Mumps(comm_split=...)` -> `-commSplit <color>`,
    // apeGmsh src/apeGmsh/opensees/analysis/system.py), so this is a LIVE
    // mismatch, not a theoretical one -- and the failure is silent-wrong: the
    // user believes they have concurrent solve groups and instead every rank
    // solves one system on WORLD. Call that out specifically rather than let
    // it blend into the generic "unrecognized option" line above.
    for (int a = 2; a < argc; a++) {
      if (strcmp(argv[a], "-commSplit") == 0) {
	opserr << "Mumps ERROR: -commSplit is NOT supported by the Tcl `system Mumps' command "
	       << "(openseespy/openseesmp only). The sub-communicator split will NOT happen and "
	       << "every rank will solve on MPI_COMM_WORLD -- which is a DIFFERENT analysis from "
	       << "the one you asked for, not a slower one. Use the Python interpreter for "
	       << "-commSplit, or drop it.\n";
	break;
      }
    }

    // Ladruno WP-194: refuse rather than factor in a precision not asked for
    if (mumpsSawRefine && mumpsPrecision == 0) {
      opserr << "Mumps ERROR: -refine applies to -precision single only\n";
      mumpsRefuse = true;
    }
#if defined(_PARALLEL_PROCESSING) || defined(_PARALLEL_INTERPRETERS)
    if (mumpsPrecision != 0 && !MumpsParallelSolver::singlePrecisionAvailable()) {
      opserr << "Mumps ERROR: -precision single needs single-precision MUMPS (libsmumps); "
	     << "this build has none -- rebuild with MUMPS BUILD_SINGLE=ON, or drop the option\n";
      mumpsRefuse = true;
    }
#else
    if (mumpsPrecision != 0) {
      opserr << "Mumps ERROR: -precision single is implemented for the parallel MUMPS solver "
	     << "(OpenSeesSP/OpenSeesMP) only\n";
      mumpsRefuse = true;
    }
#endif
    if (mumpsRefuse)
      return TCL_ERROR;

#ifdef _PARALLEL_PROCESSING
    // Ladruno ADR-75 P2h: the SP SOE ctor takes no matType (vanilla asymmetry,
    // untouched here) -- say so rather than drop it silently.
    if (matType != 0)
      opserr << "Mumps Warning: -matrixType is not honoured on the _PARALLEL_PROCESSING (SP) path -- ignored\n";
    MumpsParallelSolver *theSolver = new MumpsParallelSolver(icntl7, icntl14,
							     icntl35, cntl7,
							     mumpsStats);
    theSolver->setPrecision(mumpsPrecision, mumpsRefine);   // Ladruno WP-194
    theSOE = new MumpsParallelSOE(*theSolver);
#elif _PARALLEL_INTERPRETERS
    MumpsParallelSolver *theSolver = new MumpsParallelSolver(icntl7, icntl14,
							     icntl35, cntl7,
							     mumpsStats);
    theSolver->setPrecision(mumpsPrecision, mumpsRefine);   // Ladruno WP-194
    MumpsParallelSOE *theParallelSOE = new MumpsParallelSOE(*theSolver, matType);
    theParallelSOE->setProcessID(OPS_rank);
    theParallelSOE->setChannels(numChannels, theChannels);
    theSOE = theParallelSOE;
#else
    // Ladruno ADR-75 P2h: the serial MumpsSolver ctor carries no BLR/stats
    // parameters, so these would be dropped here. Checked where we DEPEND on
    // it, not where it happens to be true today.
    if (icntl35 != 0 || cntl7 != 0.0 || mumpsStats != 0)
      opserr << "Mumps Warning: -BLR/-ICNTL35/-CNTL7/-stats are not supported by the serial MumpsSolver -- ignored\n";
    MumpsSolver *theSolver = new MumpsSolver(icntl7, icntl14);
    theSOE = new MumpsSOE(*theSolver, matType);
#endif

  }

#endif

  
  else {

    //
    // maybe a package
    //

    // try existing loaded packages
    ExternalClassFunction  *solverCommands = theExternalSolverCommands;
    bool found = false;
    //    int result = TCL_ERROR;
    while (solverCommands != NULL && found == false) {

      if (strcmp(argv[1], solverCommands->funcName) == 0) {
	
          OPS_ResetInputNoBuilder(clientData, interp, 2, argc, argv, &theDomain);
	void *theRes = (*(solverCommands->funcPtr))();
	if (theRes != 0) {

	  theSOE = (LinearSOE *)theRes;
	  found = true;
	}
      } else
	solverCommands = solverCommands->next;
    }

    //
    // if not there try loading package
    //

    if (found == false) {

      void *libHandle;
      void *(*funcPtr)();
      int solverNameLength = int(strlen(argv[1]));
      char *tclFuncName = new char[solverNameLength+5];
      strcpy(tclFuncName, "OPS_");
      strcpy(&tclFuncName[4], argv[1]);    

      int res = getLibraryFunction(argv[1], tclFuncName, &libHandle, (void **)&funcPtr);
      
      delete [] tclFuncName;
      
      if (res == 0) {

	char *solverName = new char[solverNameLength+1];
	strcpy(solverName, argv[1]);
	ExternalClassFunction *theSolverCommand = new ExternalClassFunction;
	theSolverCommand->funcPtr = funcPtr;
	theSolverCommand->funcName = solverName;	
	theSolverCommand->next = theExternalSolverCommands;
	theExternalSolverCommands = theSolverCommand;
	
    OPS_ResetInputNoBuilder(clientData, interp, 2, argc, argv, &theDomain);
	
	void *theRes = (*funcPtr)();
	if (theRes != 0) {
	  theSOE = (LinearSOE *)theRes;
	}
      }
    }
  }
    
  // if the analysis exists - we want to change the SOEif

  if (theSOE != 0) {
    if (theStaticAnalysis != 0)
      theStaticAnalysis->setLinearSOE(*theSOE);
    if (theTransientAnalysis != 0)
      theTransientAnalysis->setLinearSOE(*theSOE);

#ifdef _PARALLEL_PROCESSING
    if (theStaticAnalysis != 0 || theTransientAnalysis != 0) {
      SubdomainIter &theSubdomains = theDomain.getSubdomains();
      Subdomain *theSub;
      while ((theSub = theSubdomains()) != 0) {
	theSub->setAnalysisLinearSOE(*theSOE);
      }
    }
#endif
    
    return TCL_OK;
  } else {
	opserr << "WARNING system " << argv[1] << " is unknown or not installed\n";
	return TCL_ERROR;
  }
}

// Ladruno WP-172: `system` must not report success without a NEW system. The
// global is cleared before the impl runs so that "created" is simply
// theSOE != 0 and the impl can never re-install the previous pointer; when
// nothing was created the previous SOE is restored (the analysis, if any,
// never stopped holding it) and the command fails.
int
specifySOE(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  LinearSOE *prevSOE = theSOE;
  theSOE = 0;

  int res = ladrunoSpecifySOEImpl(clientData, interp, argc, argv);
  if (theSOE != 0)
    return res;

  theSOE = prevSOE;
  if (prevSOE != 0)
    opserr << "WARNING system " << (argc > 1 ? argv[1] : "")
           << " - failed to create the system - previous system left unchanged\n";
  return TCL_ERROR;
}



//
// command invoked to allow the Numberer objects to be built
//
int 
specifyNumberer(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  // make sure at least one other argument to contain numberer
  if (argc < 2) {
      opserr << "WARNING need to specify a Nemberer type \n";
      return TCL_ERROR;
  }    

#ifdef _PARALLEL_PROCESSING
  // check argv[1] for type of Numberer and create the object
  if (strcmp(argv[1],"Plain") == 0) {
    theNumberer = new ParallelNumberer();       
  } else if (strcmp(argv[1],"RCM") == 0) {
    RCM *theRCM = new RCM(false);	
    theNumberer = new ParallelNumberer(*theRCM);    	
  } else {
    opserr << "WARNING No Numberer type exists (Plain, RCM only) \n";
    return TCL_ERROR;
  }    

#else

  // check argv[1] for type of Numberer and create the object
  if (strcmp(argv[1],"Plain") == 0) {
    theNumberer = new PlainNumberer();       
  } else if (strcmp(argv[1],"RCM") == 0) {
    RCM *theRCM = new RCM(false);	
    theNumberer = new DOF_Numberer(*theRCM);    	
  } else if (strcmp(argv[1],"AMD") == 0) {
    AMD *theAMD = new AMD();	
    theNumberer = new DOF_Numberer(*theAMD);    	
  } 

#ifdef _PARALLEL_INTERPRETERS

  else if ((strcmp(argv[1],"ParallelPlain") == 0) || (strcmp(argv[1],"Parallel") == 0)) {
    ParallelNumberer *theParallelNumberer = new ParallelNumberer;
    theNumberer = theParallelNumberer;       
    theParallelNumberer->setProcessID(OPS_rank);
    theParallelNumberer->setChannels(numChannels, theChannels);
  } else if (strcmp(argv[1],"ParallelRCM") == 0) {
    RCM *theRCM = new RCM(false);
    ParallelNumberer *theParallelNumberer = new ParallelNumberer(*theRCM);
    theNumberer = theParallelNumberer;
    theParallelNumberer->setProcessID(OPS_rank);
    theParallelNumberer->setChannels(numChannels, theChannels);
  }

  // Ladruno (ADR-74): the O(V) numberer verbs. N1 = delegate (bit-identical
  // to the stock verbs above, G1-gated); T0/T1 swap the engine underneath.
  else if (strcmp(argv[1],"LadrunoParallelRCM") == 0) {
    RCM *theRCM = new RCM(false);
    LadrunoParallelNumberer *theLadrunoNumberer = new LadrunoParallelNumberer(*theRCM);
    theNumberer = theLadrunoNumberer;
    theLadrunoNumberer->setProcessID(OPS_rank);
    theLadrunoNumberer->setChannels(numChannels, theChannels);
  } else if (strcmp(argv[1],"LadrunoParallelPlain") == 0) {
    LadrunoParallelNumberer *theLadrunoNumberer = new LadrunoParallelNumberer();
    theNumberer = theLadrunoNumberer;
    theLadrunoNumberer->setProcessID(OPS_rank);
    theLadrunoNumberer->setChannels(numChannels, theChannels);
  }

#endif

  else {
    opserr << "WARNING No Numberer type exists (Plain, RCM only) \n";
    return TCL_ERROR;
  }    
#endif

  return TCL_OK;
}




//
// command invoked to allow the ConstraintHandler object to be built
//
// Ladruno WP-172: the body below is the stock specifyConstraintHandler,
// renamed; the `constraints` command is the wrapper after it. Its Auto /
// LadrunoProjection / LadrunoContact branches assign the factory result to the
// GLOBAL and only then check for null, so a refused handler returned
// TCL_ERROR with the previous handler already discarded (under `catch`, the
// next `analysis` silently used the PlainHandler default).
static int
ladrunoSpecifyConstraintHandlerImpl(ClientData clientData, Tcl_Interp *interp, int argc,
			 TCL_Char **argv)
{
  // make sure at least one other argument to contain numberer
  if (argc < 2) {
      opserr << "WARNING need to specify a Nemberer type \n";
      return TCL_ERROR;
  }    

  // check argv[1] for type of Numberer and create the object
  if (strcmp(argv[1],"Plain") == 0) 
    theHandler = new PlainHandler();       

  else if (strcmp(argv[1],"Penalty") == 0) {
    if (argc < 4) {
      opserr << "WARNING: need to specify alpha: handler Penalty alpha \n";
      return TCL_ERROR;
    }    
    double alpha1, alpha2;
    if (Tcl_GetDouble(interp, argv[2], &alpha1) != TCL_OK)	
      return TCL_ERROR;	
    if (Tcl_GetDouble(interp, argv[3], &alpha2) != TCL_OK)	
      return TCL_ERROR;	
    theHandler = new PenaltyConstraintHandler(alpha1, alpha2);
  }

  /****** adding later
  else if (strcmp(argv[1],"PenaltyNoHomoSPMultipliers") == 0) {
    if (argc < 4) {
      opserr << "WARNING: need to specify alpha: handler Penalty alpha \n";
      return TCL_ERROR;
    }    
    double alpha1, alpha2;
    if (Tcl_GetDouble(interp, argv[2], &alpha1) != TCL_OK)	
      return TCL_ERROR;	
    if (Tcl_GetDouble(interp, argv[3], &alpha2) != TCL_OK)	
      return TCL_ERROR;	
    theHandler = new PenaltyHandlerNoHomoSPMultipliers(alpha1, alpha2);
  }
  ***********************/
  else if (strcmp(argv[1],"Lagrange") == 0) {
    double alpha1 = 1.0;
    double alpha2 = 1.0;
    if (argc == 4) {
      if (Tcl_GetDouble(interp, argv[2], &alpha1) != TCL_OK)	
	return TCL_ERROR;	
      if (Tcl_GetDouble(interp, argv[3], &alpha2) != TCL_OK)	
	return TCL_ERROR;	
    }
    theHandler = new LagrangeConstraintHandler(alpha1, alpha2);
  }  
  
  else if (strcmp(argv[1],"Transformation") == 0) {
    theHandler = new TransformationConstraintHandler();
  }    

  else if (strcmp(argv[1],"Auto") == 0) {
      OPS_ResetInputNoBuilder(clientData, interp, 2, argc, argv, &theDomain);
      theHandler = (ConstraintHandler*)OPS_AutoConstraintHandler();
      if (theHandler == 0)
          return TCL_ERROR;
  }

  else if (strcmp(argv[1],"LadrunoProjection") == 0) {   // Ladruno: ADR-30
      extern void *OPS_LadrunoProjectionHandler(void);
      OPS_ResetInputNoBuilder(clientData, interp, 2, argc, argv, &theDomain);
      theHandler = (ConstraintHandler*)OPS_LadrunoProjectionHandler();
      if (theHandler == 0)
          return TCL_ERROR;
  }

  else if (strcmp(argv[1],"LadrunoContact") == 0) {   // Ladruno: ADR-39
      extern void *OPS_LadrunoContactHandler(void);
      OPS_ResetInputNoBuilder(clientData, interp, 2, argc, argv, &theDomain);
      theHandler = (ConstraintHandler*)OPS_LadrunoContactHandler();
      if (theHandler == 0)
          return TCL_ERROR;
  }

  else {
    opserr << "WARNING No ConstraintHandler type exists (Plain, Penalty,\n";
    opserr << " Lagrange, Transformation) only\n";
    return TCL_ERROR;
  }
  return TCL_OK;
}

// Ladruno WP-172: `constraints` must not fail with the previous handler gone.
// "Created" = a non-null handler that was not there before (the previous one
// is still alive, so a new object cannot alias it) -- the WP-171 shape.
int
specifyConstraintHandler(ClientData clientData, Tcl_Interp *interp, int argc,
			 TCL_Char **argv)
{
  ConstraintHandler *prevHandler = theHandler;

  int res = ladrunoSpecifyConstraintHandlerImpl(clientData, interp, argc, argv);
  if (res == TCL_OK && theHandler != 0 && theHandler != prevHandler)
    return res;

  theHandler = prevHandler;
  if (prevHandler != 0)
    opserr << "WARNING constraints " << (argc > 1 ? argv[1] : "")
           << " - failed to create the constraint handler - previous constraint handler left unchanged\n";
  return TCL_ERROR;
}



//
// command invoked to allow the SolnAlgorithm object to be built
//
int
specifyAlgorithm(ClientData clientData, Tcl_Interp *interp, int argc, 
		 TCL_Char **argv)
{
  // make sure at least one other argument to contain numberer
  if (argc < 2) {
      opserr << "WARNING need to specify an Algorithm type \n";
      return TCL_ERROR;
  }

  ops_profilerAlgorithmName = argv[1];   // Ladruno: profiler run-header identity
  EquiSolnAlgo *theNewAlgo = 0;
  OPS_ResetInputNoBuilder(clientData, interp, 2, argc, argv, &theDomain);

  // check argv[1] for type of Algorithm and create the object
  if (strcmp(argv[1],"Linear") == 0) {
    int formTangent = CURRENT_TANGENT;
    int factorOnce = 0;
    int count = 2;
    while (count < argc) {
      if ((strcmp(argv[count],"-secant") == 0) || (strcmp(argv[count],"-Secant") == 0)) {
	formTangent = CURRENT_SECANT;
      } else if ((strcmp(argv[count],"-initial") == 0) || (strcmp(argv[count],"-Initial") == 0)) {
	formTangent = INITIAL_TANGENT;
      } else if ((strcmp(argv[count],"-factorOnce") == 0) || (strcmp(argv[count],"-FactorOnce") ==0 )) {
	factorOnce = 1;
      }
      count++;
    }
    theNewAlgo = new Linear(formTangent, factorOnce);
  }

  else if (strcmp(argv[1],"Newton") == 0) {
    void *theNewtonAlgo = OPS_NewtonRaphsonAlgorithm();
    if (theNewtonAlgo == 0)
      return TCL_ERROR;

    theNewAlgo = (EquiSolnAlgo *)theNewtonAlgo;
    if (theTest != 0)
      theNewAlgo->setConvergenceTest(theTest);
  }

  else if ((strcmp(argv[1],"NewtonHallM") == 0) || (strcmp(argv[1],"NewtonHall") == 0)) {
    void *theNewtonAlgo = OPS_NewtonHallM();
    if (theNewtonAlgo == 0)
      return TCL_ERROR;

    theNewAlgo = (EquiSolnAlgo *)theNewtonAlgo;
    if (theTest != 0)
      theNewAlgo->setConvergenceTest(theTest);
  }

  else if (strcmp(argv[1],"ModifiedNewton") == 0) {
    void *theNewtonAlgo = OPS_ModifiedNewton();
    if (theNewtonAlgo == 0)
      return TCL_ERROR;

    theNewAlgo = (EquiSolnAlgo *)theNewtonAlgo;
    if (theTest != 0)
      theNewAlgo->setConvergenceTest(theTest);
  }

  else if (strcmp(argv[1],"KrylovNewton") == 0) {
    int incrementTangent = CURRENT_TANGENT;
    int iterateTangent = CURRENT_TANGENT;
    int maxDim = 3;
    LadrunoFactorReuseOptions reuseOpts;   // Ladruno WP-188
    for (int i = 2; i < argc; i++) {
      if (strcmp(argv[i],"-iterate") == 0 && i+1 < argc) {
	i++;
	if (strcmp(argv[i],"current") == 0)
	  iterateTangent = CURRENT_TANGENT;
	if (strcmp(argv[i],"initial") == 0)
	  iterateTangent = INITIAL_TANGENT;
	if (strcmp(argv[i],"noTangent") == 0)
	  iterateTangent = NO_TANGENT;
      } 
      else if (strcmp(argv[i],"-increment") == 0 && i+1 < argc) {
	i++;
	if (strcmp(argv[i],"current") == 0)
	  incrementTangent = CURRENT_TANGENT;
	if (strcmp(argv[i],"initial") == 0)
	  incrementTangent = INITIAL_TANGENT;
	if (strcmp(argv[i],"noTangent") == 0)
	  incrementTangent = NO_TANGENT;
      }
      else if (strcmp(argv[i],"-maxDim") == 0 && i+1 < argc) {
	i++;
	maxDim = atoi(argv[i]);
      }
      else if (LadrunoFactorReuse::parseArgv(argc, (const char **)argv, i, reuseOpts) < 0)  // Ladruno WP-188
	return TCL_ERROR;
    }
    if (!reuseOpts.consistent())   // Ladruno WP-188
      return TCL_ERROR;

    if (theTest == 0) {
      opserr << "ERROR: No ConvergenceTest yet specified\n";
      return TCL_ERROR;	  
    }

    Accelerator *theAccel;
    theAccel = new KrylovAccelerator(maxDim, iterateTangent);

    AcceleratedNewton *theKrylovAlgo = new AcceleratedNewton(*theTest, theAccel, incrementTangent);
    if (reuseOpts.maxSteps > 0)   // Ladruno WP-188
      theKrylovAlgo->setFactorReuse(reuseOpts);
    theNewAlgo = theKrylovAlgo;
  }

  else if (strcmp(argv[1],"RaphsonNewton") == 0) {
    int incrementTangent = CURRENT_TANGENT;
    int iterateTangent = CURRENT_TANGENT;
    for (int i = 2; i < argc; i++) {
      if (strcmp(argv[i],"-iterate") == 0 && i+1 < argc) {
	i++;
	if (strcmp(argv[i],"current") == 0)
	  iterateTangent = CURRENT_TANGENT;
	if (strcmp(argv[i],"initial") == 0)
	  iterateTangent = INITIAL_TANGENT;
	if (strcmp(argv[i],"noTangent") == 0)
	  iterateTangent = NO_TANGENT;
      } 
      else if (strcmp(argv[i],"-increment") == 0 && i+1 < argc) {
	i++;
	if (strcmp(argv[i],"current") == 0)
	  incrementTangent = CURRENT_TANGENT;
	if (strcmp(argv[i],"initial") == 0)
	  incrementTangent = INITIAL_TANGENT;
	if (strcmp(argv[i],"noTangent") == 0)
	  incrementTangent = NO_TANGENT;
      }
    }

    if (theTest == 0) {
      opserr << "ERROR: No ConvergenceTest yet specified\n";
      return TCL_ERROR;	  
    }

    Accelerator *theAccel;
    theAccel = new RaphsonAccelerator(iterateTangent);

    theNewAlgo = new AcceleratedNewton(*theTest, theAccel, incrementTangent);
  }

  else if (strcmp(argv[1],"MillerNewton") == 0) {
    int incrementTangent = CURRENT_TANGENT;
    int iterateTangent = CURRENT_TANGENT;
    int maxDim = 3;

    for (int i = 2; i < argc; i++) {
      if (strcmp(argv[i],"-iterate") == 0 && i+1 < argc) {
	i++;
	if (strcmp(argv[i],"current") == 0)
	  iterateTangent = CURRENT_TANGENT;
	if (strcmp(argv[i],"initial") == 0)
	  iterateTangent = INITIAL_TANGENT;
	if (strcmp(argv[i],"noTangent") == 0)
	  iterateTangent = NO_TANGENT;
      } 
      else if (strcmp(argv[i],"-increment") == 0 && i+1 < argc) {
	i++;
	if (strcmp(argv[i],"current") == 0)
	  incrementTangent = CURRENT_TANGENT;
	if (strcmp(argv[i],"initial") == 0)
	  incrementTangent = INITIAL_TANGENT;
	if (strcmp(argv[i],"noTangent") == 0)
	  incrementTangent = NO_TANGENT;
      }
      else if (strcmp(argv[i],"-maxDim") == 0 && i+1 < argc) {
	i++;
	maxDim = atoi(argv[i]);
      }
    }

    if (theTest == 0) {
      opserr << "ERROR: No ConvergenceTest yet specified\n";
      return TCL_ERROR;	  
    }

    Accelerator *theAccel = 0;
    //theAccel = new MillerAccelerator(maxDim, 0.01, iterateTangent);

    theNewAlgo = new AcceleratedNewton(*theTest, theAccel, incrementTangent);
  }

  else if (strcmp(argv[1],"SecantNewton") == 0) {
    int incrementTangent = CURRENT_TANGENT;
    int iterateTangent = CURRENT_TANGENT;
    int maxDim = 3;
    int numTerms = 2;
    bool cutOut = false;
    double R[2];
    for (int i = 2; i < argc; i++) {
      if (strcmp(argv[i],"-iterate") == 0 && i+1 < argc) {
	i++;
	if (strcmp(argv[i],"current") == 0)
	  iterateTangent = CURRENT_TANGENT;
	if (strcmp(argv[i],"initial") == 0)
	  iterateTangent = INITIAL_TANGENT;
	if (strcmp(argv[i],"noTangent") == 0)
	  iterateTangent = NO_TANGENT;
      } 
      else if (strcmp(argv[i],"-increment") == 0 && i+1 < argc) {
	i++;
	if (strcmp(argv[i],"current") == 0)
	  incrementTangent = CURRENT_TANGENT;
	if (strcmp(argv[i],"initial") == 0)
	  incrementTangent = INITIAL_TANGENT;
	if (strcmp(argv[i],"noTangent") == 0)
	  incrementTangent = NO_TANGENT;
      }
      else if (strcmp(argv[i],"-maxDim") == 0 && i+1 < argc) {
	i++;
	maxDim = atoi(argv[i]);
      }
      else if (strcmp(argv[i],"-numTerms") == 0 && i+1 < argc) {
	i++;
	numTerms = atoi(argv[i]);
      }
      else if ((strcmp(argv[i],"-cutOut") ==0 || strcmp(argv[i],"-cutout") == 0) && i+2 < argc) {
	i++;
	R[0] = atof(argv[i]);
	i++;
	R[1] = atof(argv[i]);
	cutOut = true;
      }         
    }

    if (theTest == 0) {
      opserr << "ERROR: No ConvergenceTest yet specified\n";
      return TCL_ERROR;	  
    }

    Accelerator *theAccel = 0;
    if (numTerms <= 1)
      if (cutOut)
	theAccel = new SecantAccelerator1(maxDim, iterateTangent, R[0], R[1]);
      else
	theAccel = new SecantAccelerator1(maxDim, iterateTangent);
    if (numTerms >= 3)
      if (cutOut)
	theAccel = new SecantAccelerator3(maxDim, iterateTangent, R[0], R[1]);
      else
	theAccel = new SecantAccelerator3(maxDim, iterateTangent);
    if (numTerms == 2)
      if (cutOut)
	theAccel = new SecantAccelerator2(maxDim, iterateTangent, R[0], R[1]);
      else
	theAccel = new SecantAccelerator2(maxDim, iterateTangent);            

    theNewAlgo = new AcceleratedNewton(*theTest, theAccel, incrementTangent);
  }

  else if (strcmp(argv[1],"PeriodicNewton") == 0) {
    int incrementTangent = CURRENT_TANGENT;
    int iterateTangent = CURRENT_TANGENT;
    int maxDim = 3;
    for (int i = 2; i < argc; i++) {
      if (strcmp(argv[i],"-iterate") == 0 && i+1 < argc) {
	i++;
	if (strcmp(argv[i],"current") == 0)
	  iterateTangent = CURRENT_TANGENT;
	if (strcmp(argv[i],"initial") == 0)
	  iterateTangent = INITIAL_TANGENT;
	if (strcmp(argv[i],"noTangent") == 0)
	  iterateTangent = NO_TANGENT;
      } 
      else if (strcmp(argv[i],"-increment") == 0 && i+1 < argc) {
	i++;
	if (strcmp(argv[i],"current") == 0)
	  incrementTangent = CURRENT_TANGENT;
	if (strcmp(argv[i],"initial") == 0)
	  incrementTangent = INITIAL_TANGENT;
	if (strcmp(argv[i],"noTangent") == 0)
	  incrementTangent = NO_TANGENT;
      }
      else if (strcmp(argv[i],"-maxDim") == 0 && i+1 < argc) {
	i++;
	maxDim = atoi(argv[i]);
      }
    }

    if (theTest == 0) {
      opserr << "ERROR: No ConvergenceTest yet specified\n";
      return TCL_ERROR;	  
    }

    Accelerator *theAccel;
    theAccel = new PeriodicAccelerator(maxDim, iterateTangent); 

    theNewAlgo = new AcceleratedNewton(*theTest, theAccel, incrementTangent);
  }

  else if (strcmp(argv[1],"Broyden") == 0) {
    int formTangent = CURRENT_TANGENT;
    int count = -1;

    if (theTest == 0) {
      opserr << "ERROR: No ConvergenceTest yet specified\n";
      return TCL_ERROR;	  
    }
    for (int i = 2; i < argc; i++) {
      if (strcmp(argv[i],"-secant") == 0) {
	formTangent = CURRENT_SECANT;
      } else if (strcmp(argv[i],"-initial") == 0) {
	formTangent = INITIAL_TANGENT;
      } else if (strcmp(argv[i++],"-count") == 0 && i < argc) {
	count = atoi(argv[i]);
      }
    }

    if (count == -1)
      theNewAlgo = new Broyden(*theTest, formTangent); 
    else
      theNewAlgo = new Broyden(*theTest, formTangent, count); 
  }

  else if (strcmp(argv[1],"BFGS") == 0) {
    int formTangent = CURRENT_TANGENT;
    int count = -1;
    for (int i = 2; i < argc; i++) {
      if (strcmp(argv[i],"-secant") == 0) {
	formTangent = CURRENT_SECANT;
      } else if (strcmp(argv[i],"-initial") == 0) {
	formTangent = INITIAL_TANGENT;
      } else if (strcmp(argv[i++],"-count") == 0 && i < argc) {
	count = atoi(argv[i]);
      }
    }

    if (theTest == 0) {
      opserr << "ERROR: No ConvergenceTest yet specified\n";
      return TCL_ERROR;	  
    }

    if (count == -1)
      theNewAlgo = new BFGS(*theTest, formTangent); 
    else
      theNewAlgo = new BFGS(*theTest, formTangent, count); 
  }
  
  else if (strcmp(argv[1],"NewtonLineSearch") == 0) {
      if (theTest == 0) {
	  opserr << "ERROR: No ConvergenceTest yet specified\n";
	  return TCL_ERROR;	  
      }

      int    count = 2;
      
      // set some default variable
      double tol        = 0.8;
      int    maxIter    = 10;
      double maxEta     = 10.0;
      double minEta     = 0.1;
      int    pFlag      = 1;
      int    typeSearch = 0;
      
      while (count < argc) {
	if (strcmp(argv[count], "-tol") == 0) {
	  count++;
	  if (Tcl_GetDouble(interp, argv[count], &tol) != TCL_OK)	
	    return TCL_ERROR;	      	  
	  count++;
	} else if (strcmp(argv[count], "-maxIter") == 0) {
	  count++;
	  if (Tcl_GetInt(interp, argv[count], &maxIter) != TCL_OK)	
	    return TCL_ERROR;	      	  
	  count++;	  
	} else if (strcmp(argv[count], "-pFlag") == 0) {
	  count++;
	  if (Tcl_GetInt(interp, argv[count], &pFlag) != TCL_OK)	
	    return TCL_ERROR;	      	  
	  count++;
	} else if (strcmp(argv[count], "-minEta") == 0) {
	  count++;
	  if (Tcl_GetDouble(interp, argv[count], &minEta) != TCL_OK)	
	    return TCL_ERROR;	      	  
	  count++;
	} else if (strcmp(argv[count], "-maxEta") == 0) {
	  count++;
	  if (Tcl_GetDouble(interp, argv[count], &maxEta) != TCL_OK)	
	    return TCL_ERROR;	      	  
	  count++;
	} else if (strcmp(argv[count], "-type") == 0) {
	  count++;
	  if (strcmp(argv[count], "Bisection") == 0) 
	    typeSearch = 1;
	  else if (strcmp(argv[count], "Secant") == 0) 
	    typeSearch = 2;
	  else if (strcmp(argv[count], "RegulaFalsi") == 0) 
	    typeSearch = 3;
	  else if (strcmp(argv[count], "LinearInterpolated") == 0) 
	    typeSearch = 3;
	  else if (strcmp(argv[count], "InitialInterpolated") == 0) 
	    typeSearch = 0;
	  count++;
	} else
	  count++;
      }
      
      LineSearch *theLineSearch = 0;      
      if (typeSearch == 0)
	theLineSearch = new InitialInterpolatedLineSearch(tol, maxIter, minEta, maxEta, pFlag);
							  
      else if (typeSearch == 1)
	theLineSearch = new BisectionLineSearch(tol, maxIter, minEta, maxEta, pFlag);
      else if (typeSearch == 2)
	theLineSearch = new SecantLineSearch(tol, maxIter, minEta, maxEta, pFlag);
      else if (typeSearch == 3)
	theLineSearch = new RegulaFalsiLineSearch(tol, maxIter, minEta, maxEta, pFlag);

      theNewAlgo = new NewtonLineSearch(*theTest, theLineSearch); 
  }

  else if (strcmp(argv[1],"ExpressNewton") == 0) {
    void *theNewtonAlgo = OPS_ExpressNewton();
    if (theNewtonAlgo == 0)
      return TCL_ERROR;

    theNewAlgo = (EquiSolnAlgo *)theNewtonAlgo;
    if (theTest != 0)
      theNewAlgo->setConvergenceTest(theTest);
  }

  else {
    opserr << "WARNING No EquiSolnAlgo type " << argv[1] << " exists\n";
      return TCL_ERROR;
  }    


  if (theNewAlgo != 0) {
    theAlgorithm = theNewAlgo;
    
    // if the analysis exists - we want to change the SOE
    if (theStaticAnalysis != 0)
      theStaticAnalysis->setAlgorithm(*theAlgorithm);
    else if (theTransientAnalysis != 0)
      theTransientAnalysis->setAlgorithm(*theAlgorithm);  

#ifdef _PARALLEL_PROCESSING
    if (theStaticAnalysis != 0 || theTransientAnalysis != 0) {
      SubdomainIter &theSubdomains = theDomain.getSubdomains();
      Subdomain *theSub;
      while ((theSub = theSubdomains()) != 0) {
	theSub->setAnalysisAlgorithm(*theAlgorithm);
      }
    }
#endif
  }

  return TCL_OK;
}


//
// command invoked to allow the SolnAlgorithm object to be built
//
int
specifyCTest(ClientData clientData, Tcl_Interp *interp, int argc, 
	     TCL_Char **argv)
{
  // make sure at least one other argument to contain numberer
  if (argc < 2) {
      opserr << "WARNING need to specify a ConvergenceTest Type type \n";
      return TCL_ERROR;
  }    

  // get the tolerance first
  double tol = 0.0;
  double tol2 = 0.0;
  double tolp = 0.0;
  double tolp2 = 0.0;
  double tolrel = 0.0;
  double tolprel = 0.0;
  double maxTol = OPS_MAXTOL;

  int numIter = 0;
  int printIt = 0;
  int normType = 2;
  int maxIncr = -1;

  if ((strcmp(argv[1],"NormDispAndUnbalance") == 0) || 
      (strcmp(argv[1],"NormDispOrUnbalance") == 0)) {
    if (argc == 5) {
      if (Tcl_GetDouble(interp, argv[2], &tol) != TCL_OK)	
	return TCL_ERROR;			  
      if (Tcl_GetDouble(interp, argv[3], &tol2) != TCL_OK)	
	return TCL_ERROR;			  
      if (Tcl_GetInt(interp, argv[4], &numIter) != TCL_OK)	
	return TCL_ERROR;			  
    } else if (argc == 6) {
      if (Tcl_GetDouble(interp, argv[2], &tol) != TCL_OK)	
	return TCL_ERROR;			  
      if (Tcl_GetDouble(interp, argv[3], &tol2) != TCL_OK)	
	return TCL_ERROR;			  
      if (Tcl_GetInt(interp, argv[4], &numIter) != TCL_OK)	
	return TCL_ERROR;			  
      if (Tcl_GetInt(interp, argv[5], &printIt) != TCL_OK)	
	return TCL_ERROR;			  
    } else if (argc == 7) {
      if (Tcl_GetDouble(interp, argv[2], &tol) != TCL_OK)	
	return TCL_ERROR;			  
      if (Tcl_GetDouble(interp, argv[3], &tol2) != TCL_OK)	
	return TCL_ERROR;			  
      if (Tcl_GetInt(interp, argv[4], &numIter) != TCL_OK)	
	return TCL_ERROR;			  
      if (Tcl_GetInt(interp, argv[5], &printIt) != TCL_OK)	
	return TCL_ERROR;			  
      if (Tcl_GetInt(interp, argv[6], &normType) != TCL_OK)	
	return TCL_ERROR;			  
    } else if (argc == 8) {
      if (Tcl_GetDouble(interp, argv[2], &tol) != TCL_OK)	
	return TCL_ERROR;			  
      if (Tcl_GetDouble(interp, argv[3], &tol2) != TCL_OK)	
	return TCL_ERROR;			  
      if (Tcl_GetInt(interp, argv[4], &numIter) != TCL_OK)	
	return TCL_ERROR;			  
      if (Tcl_GetInt(interp, argv[5], &printIt) != TCL_OK)	
	return TCL_ERROR;			  
      if (Tcl_GetInt(interp, argv[6], &normType) != TCL_OK)	
	return TCL_ERROR;
      if (Tcl_GetInt(interp, argv[7], &maxIncr) != TCL_OK)	
	return TCL_ERROR;
    }
  } else if (strcmp(argv[1],"PFEM") == 0) {
      if(argc > 8) {
          if(Tcl_GetDouble(interp, argv[2], &tol) != TCL_OK)	
              return TCL_ERROR;
          if(Tcl_GetDouble(interp, argv[3], &tolp) != TCL_OK)	
              return TCL_ERROR;
          if(Tcl_GetDouble(interp, argv[4], &tol2) != TCL_OK)	
              return TCL_ERROR;
          if(Tcl_GetDouble(interp, argv[5], &tolp2) != TCL_OK)	
              return TCL_ERROR;
          if(Tcl_GetDouble(interp, argv[6], &tolrel) != TCL_OK)	
              return TCL_ERROR;
          if(Tcl_GetDouble(interp, argv[7], &tolprel) != TCL_OK)	
              return TCL_ERROR;
          if(Tcl_GetInt(interp, argv[8], &numIter) != TCL_OK)	
              return TCL_ERROR;
      }
      if(argc > 9) {
          if(Tcl_GetInt(interp, argv[9], &maxIncr) != TCL_OK)	
              return TCL_ERROR;
      }
      if(argc > 10) {
          if(Tcl_GetInt(interp, argv[10], &printIt) != TCL_OK)	
              return TCL_ERROR;
      }
      if(argc > 11) {
          if(Tcl_GetInt(interp, argv[11], &normType) != TCL_OK)	
              return TCL_ERROR;
      }

  } else if (strcmp(argv[1],"FixedNumIter") == 0) {

    if (argc == 3) {
      if (Tcl_GetInt(interp, argv[2], &numIter) != TCL_OK)	
	return TCL_ERROR;			  
    } else if (argc == 4) {
      if (Tcl_GetInt(interp, argv[2], &numIter) != TCL_OK)	
	return TCL_ERROR;			  
      if (Tcl_GetInt(interp, argv[3], &printIt) != TCL_OK)	
	return TCL_ERROR;			  
    } else if (argc == 5) {
      if (Tcl_GetInt(interp, argv[2], &numIter) != TCL_OK)	
	return TCL_ERROR;			  
      if (Tcl_GetInt(interp, argv[3], &printIt) != TCL_OK)	
	return TCL_ERROR;			  
      if (Tcl_GetInt(interp, argv[4], &normType) != TCL_OK)	
	return TCL_ERROR;			  		  
    } else if (argc == 6) {
      if (Tcl_GetInt(interp, argv[2], &numIter) != TCL_OK)	
	return TCL_ERROR;			  
      if (Tcl_GetInt(interp, argv[3], &printIt) != TCL_OK)	
	return TCL_ERROR;			  
      if (Tcl_GetInt(interp, argv[4], &normType) != TCL_OK)	
	return TCL_ERROR;			  		  
      if (Tcl_GetDouble(interp, argv[5], &maxTol) != TCL_OK)	
	return TCL_ERROR;			  		  
    }    

  } else {
    if (argc == 4) {
      if (Tcl_GetDouble(interp, argv[2], &tol) != TCL_OK)	
	return TCL_ERROR;			  
      if (Tcl_GetInt(interp, argv[3], &numIter) != TCL_OK)	
	return TCL_ERROR;			  
    } else if (argc == 5) {
      if (Tcl_GetDouble(interp, argv[2], &tol) != TCL_OK)	
	return TCL_ERROR;			  
      if (Tcl_GetInt(interp, argv[3], &numIter) != TCL_OK)	
	return TCL_ERROR;			  
      if (Tcl_GetInt(interp, argv[4], &printIt) != TCL_OK)	
	return TCL_ERROR;			  
    } else if (argc == 6) {
      if (Tcl_GetDouble(interp, argv[2], &tol) != TCL_OK)	
	return TCL_ERROR;			  
      if (Tcl_GetInt(interp, argv[3], &numIter) != TCL_OK)	
	return TCL_ERROR;			  
      if (Tcl_GetInt(interp, argv[4], &printIt) != TCL_OK)	
	return TCL_ERROR;			  
      if (Tcl_GetInt(interp, argv[5], &normType) != TCL_OK)	
	return TCL_ERROR;	
    } else if (argc == 7) {
      if (Tcl_GetDouble(interp, argv[2], &tol) != TCL_OK)	
	return TCL_ERROR;			  
      if (Tcl_GetInt(interp, argv[3], &numIter) != TCL_OK)	
	return TCL_ERROR;			  
      if (Tcl_GetInt(interp, argv[4], &printIt) != TCL_OK)	
	return TCL_ERROR;			  
      if (Tcl_GetInt(interp, argv[5], &normType) != TCL_OK)	
	return TCL_ERROR;
      if (Tcl_GetDouble(interp, argv[6], &maxTol) != TCL_OK)	
	return TCL_ERROR;		  
    }
  }


  ConvergenceTest *theNewTest = 0;
  
  if (numIter == 0) {
    opserr << "ERROR: no numIter specified in test command\n";
    return TCL_ERROR;
  }

  if (strcmp(argv[1],"FixedNumIter") == 0)
    theNewTest = new CTestFixedNumIter(numIter,printIt,normType);             
  else {
    if (tol == 0.0) {
      opserr << "ERROR: no tolerance specified in test command\n";
      return TCL_ERROR;
    }
    if (strcmp(argv[1],"NormUnbalance") == 0)
      theNewTest = new CTestNormUnbalance(tol,numIter,printIt,normType,maxIncr, maxTol);
    else if (strcmp(argv[1],"LadrunoStabilizedUnbalance") == 0)   // Ladruno
      theNewTest = new LadrunoStabilizedUnbalance(tol,numIter,printIt,normType,maxTol);
    else if (strcmp(argv[1],"NormDispIncr") == 0)
      theNewTest = new CTestNormDispIncr(tol,numIter,printIt,normType, maxTol);             
    else if (strcmp(argv[1],"NormDispAndUnbalance") == 0) 
        theNewTest = new NormDispAndUnbalance(tol,tol2, numIter,printIt,normType,maxIncr);       
    else if (strcmp(argv[1],"NormDispOrUnbalance") == 0) 
        theNewTest = new NormDispOrUnbalance(tol,tol2, numIter,printIt,normType,maxIncr);       
    else if (strcmp(argv[1],"EnergyIncr") == 0) 
      theNewTest = new CTestEnergyIncr(tol,numIter,printIt,normType, maxTol);             
    else if (strcmp(argv[1],"RelativeNormUnbalance") == 0) 
      theNewTest = new CTestRelativeNormUnbalance(tol,numIter,printIt,normType);       
    else if (strcmp(argv[1],"RelativeNormDispIncr") == 0) 
      theNewTest = new CTestRelativeNormDispIncr(tol,numIter,printIt,normType);             
    else if (strcmp(argv[1],"RelativeEnergyIncr") == 0) 
      theNewTest = new CTestRelativeEnergyIncr(tol,numIter,printIt,normType);             
    else if (strcmp(argv[1],"RelativeTotalNormDispIncr") == 0) 
      theNewTest = new CTestRelativeTotalNormDispIncr(tol,numIter,printIt,normType);
    else if (strcmp(argv[1],"PFEM") == 0) 
        theNewTest = new CTestPFEM(tol,tolp,tol2,tolp2,tolrel,tolprel,numIter,maxIncr,printIt,normType);
    else {
      opserr << "WARNING No ConvergenceTest type (NormUnbalance, NormDispIncr, EnergyIncr, \n";
      opserr << "RelativeNormUnbalance, RelativeNormDispIncr, RelativeEnergyIncr, \n";
      opserr << "RelativeTotalNormDispIncr, FixedNumIter)\n";
      return TCL_ERROR;
    }    
  }

  if (theNewTest != 0) {
    theTest = theNewTest;

  // if the analysis exists - we want to change the Test
  if (theStaticAnalysis != 0)
    theStaticAnalysis->setConvergenceTest(*theTest);

  else if (theTransientAnalysis != 0)
    theTransientAnalysis->setConvergenceTest(*theTest); 

#ifdef _PARALLEL_PROCESSING
    if (theStaticAnalysis != 0 || theTransientAnalysis != 0) {
      SubdomainIter &theSubdomains = theDomain.getSubdomains();
      Subdomain *theSub;
      while ((theSub = theSubdomains()) != 0) {
	theSub->setAnalysisConvergenceTest(*theTest);;
      }
    }
#endif
  }
  
  return TCL_OK;
}



//
// command invoked to allow the Integrator object to be built
//
// Ladruno WP-171: the body below is the stock specifyIntegrator, renamed; the
// `integrator` command is the wrapper after it. Two defects in the stock body:
//   * ~55 branches assign the factory result and then call
//     `theXAnalysis->setIntegrator(*theXIntegrator)` with no null check, so a
//     REFUSED integrator (e.g. `ExplicitBathe 0.54 -lnvd 1.5`) dereferenced null
//     and SEGFAULTED whenever an analysis already existed;
//   * with no analysis yet it returned TCL_OK and left the global pointer null,
//     silently discarding the previous integrator (`analysis` then fell back to
//     a default Newmark).
// The per-branch calls now go through ladrunoSetIntegratorIfAny (null-safe),
// and the wrapper restores the previous integrator + returns TCL_ERROR when no
// new one was created -- the classic-Tcl twin of the OPS_Integrator fix.
template <class Analysis, class Integrator>
static void
ladrunoSetIntegratorIfAny(Analysis *theAnalysis, Integrator *theIntegrator)
{
  if (theAnalysis != 0 && theIntegrator != 0)
    theAnalysis->setIntegrator(*theIntegrator);
}

static int
ladrunoSpecifyIntegratorImpl(ClientData clientData, Tcl_Interp *interp, int argc,
		  TCL_Char **argv)
{

    OPS_ResetInputNoBuilder(clientData, interp, 2, argc, argv, &theDomain);

  // make sure at least one other argument to contain integrator
  if (argc < 2) {
      opserr << "WARNING need to specify an Integrator type \n";
      return TCL_ERROR;
  }

  ops_profilerIntegratorName = argv[1];   // Ladruno: profiler run-header identity

  // check argv[1] for type of Numberer and create the object
  if (strcmp(argv[1],"LoadControl") == 0) {
      double dLambda;
      double minIncr, maxIncr;
      int numIter;
      if (argc < 3) {
	opserr << "WARNING incorrect # args - integrator LoadControl dlam <Jd dlamMin dlamMax>\n";
	return TCL_ERROR;
      }    
      if (Tcl_GetDouble(interp, argv[2], &dLambda) != TCL_OK)	
	return TCL_ERROR;	
      if (argc > 5) {
	if (Tcl_GetInt(interp, argv[3], &numIter) != TCL_OK)	
	  return TCL_ERROR;	
	if (Tcl_GetDouble(interp, argv[4], &minIncr) != TCL_OK)	
	  return TCL_ERROR;	
	if (Tcl_GetDouble(interp, argv[5], &maxIncr) != TCL_OK)	
	  return TCL_ERROR;	  
      }
      else {
	minIncr = dLambda;
	maxIncr = dLambda;
	numIter = 1;
      }
      theStaticIntegrator = new LoadControl(dLambda, numIter, minIncr, maxIncr);       

  // if the analysis exists - we want to change the Integrator
  if (theStaticAnalysis != 0)
    ladrunoSetIntegratorIfAny(theStaticAnalysis, theStaticIntegrator);   // Ladruno WP-171
      } else if (strcmp(argv[1],"StagedLoadControl") == 0) {
      double dLambda;
      double minIncr, maxIncr;
      int numIter;
      if (argc < 3) {
	opserr << "WARNING incorrect # args - integrator StagedLoadControl dlam <Jd dlamMin dlamMax>\n";
	return TCL_ERROR;
  }
      if (Tcl_GetDouble(interp, argv[2], &dLambda) != TCL_OK)	
	return TCL_ERROR;	
      if (argc > 5) {
	if (Tcl_GetInt(interp, argv[3], &numIter) != TCL_OK)	
	  return TCL_ERROR;	
	if (Tcl_GetDouble(interp, argv[4], &minIncr) != TCL_OK)	
	  return TCL_ERROR;	
	if (Tcl_GetDouble(interp, argv[5], &maxIncr) != TCL_OK)	
	  return TCL_ERROR;	  
      }
      else {
	minIncr = dLambda;
	maxIncr = dLambda;
	numIter = 1;
      }
      theStaticIntegrator = new StagedLoadControl(dLambda, numIter, minIncr, maxIncr);       

  
      if (theStaticAnalysis != 0)
        ladrunoSetIntegratorIfAny(theStaticAnalysis, theStaticIntegrator);   // Ladruno WP-171
      }

  //else if (strcmp(argv[1],"HarmonicSteadyState") == 0 || strcmp(argv[1],"HarmonicSS") == 0) {
  //  theStaticIntegrator = (StaticIntegrator*)OPS_HarmonicSteadyState();
  // }

  else if (strcmp(argv[1],"ArcLength") == 0) {
      double arcLength;
      double alpha;
      if (argc != 4) {
	opserr << "WARNING integrator ArcLength arcLength alpha \n";
	return TCL_ERROR;
      }    
      if (Tcl_GetDouble(interp, argv[2], &arcLength) != TCL_OK)	
	return TCL_ERROR;	
      if (Tcl_GetDouble(interp, argv[3], &alpha) != TCL_OK)	
	return TCL_ERROR;	
      theStaticIntegrator = new ArcLength(arcLength,alpha);

  // if the analysis exists - we want to change the Integrator
  if (theStaticAnalysis != 0)
    ladrunoSetIntegratorIfAny(theStaticAnalysis, theStaticIntegrator);   // Ladruno WP-171
  }

  else if (strcmp(argv[1],"LadrunoArcLength") == 0) {   // Ladruno
    theStaticIntegrator = (StaticIntegrator *)OPS_LadrunoArcLength();
    if (theStaticIntegrator != 0 && theStaticAnalysis != 0)
      ladrunoSetIntegratorIfAny(theStaticAnalysis, theStaticIntegrator);   // Ladruno WP-171
  }

  else if (strcmp(argv[1],"LadrunoLoadControl") == 0) {   // Ladruno (ADR-80 S1)
    theStaticIntegrator = (StaticIntegrator *)OPS_LadrunoLoadControl();
    if (theStaticIntegrator == 0)
      return TCL_ERROR;
    // if the analysis exists - we want to change the Integrator
    if (theStaticAnalysis != 0)
      ladrunoSetIntegratorIfAny(theStaticAnalysis, theStaticIntegrator);   // Ladruno WP-171
  }
  else if (strcmp(argv[1],"LadrunoIndirectControl") == 0) {   // Ladruno
    theStaticIntegrator = (StaticIntegrator *)OPS_LadrunoIndirectControl();
    if (theStaticIntegrator != 0 && theStaticAnalysis != 0)
      ladrunoSetIntegratorIfAny(theStaticAnalysis, theStaticIntegrator);   // Ladruno WP-171
  }

  else if (strcmp(argv[1],"ArcLength1") == 0) {
      double arcLength;
      double alpha;
      if (argc != 4) {
	opserr << "WARNING integrator ArcLength1 arcLength alpha \n";
	return TCL_ERROR;
      }    
      if (Tcl_GetDouble(interp, argv[2], &arcLength) != TCL_OK)	
	return TCL_ERROR;	
      if (Tcl_GetDouble(interp, argv[3], &alpha) != TCL_OK)	
	return TCL_ERROR;	
      theStaticIntegrator = new ArcLength1(arcLength,alpha);       

  // if the analysis exists - we want to change the Integrator
  if (theStaticAnalysis != 0)
    ladrunoSetIntegratorIfAny(theStaticAnalysis, theStaticIntegrator);   // Ladruno WP-171
  }
  /************************added for HSConstraint*************************************/
  
  else if (strcmp(argv[1],"HSConstraint") == 0) {
      double arcLength;
      double psi_u;
      double psi_f;
      double u_ref;
      if (argc < 3) {
	opserr << "WARNING integrator HSConstraint <arcLength> <psi_u> <psi_f> <u_ref> \n";
	return TCL_ERROR;
      }    
      if (argc >= 3 && Tcl_GetDouble(interp, argv[2], &arcLength) != TCL_OK)	
	return TCL_ERROR;	
      if (argc>=4 && Tcl_GetDouble(interp, argv[3], &psi_u) != TCL_OK)	
	return TCL_ERROR;	
      if (argc>=5 && Tcl_GetDouble(interp, argv[4], &psi_f) != TCL_OK)	
	return TCL_ERROR;	
      if (argc==6 && Tcl_GetDouble(interp, argv[5], &u_ref) != TCL_OK)	
	return TCL_ERROR;	

      switch(argc)
	{
		case 3:
		    	theStaticIntegrator = new HSConstraint(arcLength);       
		case 4:
		      	theStaticIntegrator = new HSConstraint(arcLength, psi_u);       
		case 5:
		      	theStaticIntegrator = new HSConstraint(arcLength, psi_u, psi_f);       
		case 6:
		      	theStaticIntegrator = new HSConstraint(arcLength, psi_u, psi_f, u_ref);       
	}
    // if the analysis exists - we want to change the Integrator
    if (theStaticAnalysis != 0)
    	ladrunoSetIntegratorIfAny(theStaticAnalysis, theStaticIntegrator);   // Ladruno WP-171
  }
  /*********************************************************************************/
  
  else if (strcmp(argv[1],"MinUnbalDispNorm") == 0) {
      double lambda11, minlambda, maxlambda;
      int numIter;
      if (argc < 3) {
	opserr << "WARNING integrator MinUnbalDispNorm lambda11 <Jd minLambda1j maxLambda1j>\n";
	return TCL_ERROR;
      }    
      if (Tcl_GetDouble(interp, argv[2], &lambda11) != TCL_OK)	
	return TCL_ERROR;	
      if (argc > 5) {
	if (Tcl_GetInt(interp, argv[3], &numIter) != TCL_OK)	
	  return TCL_ERROR;	
	if (Tcl_GetDouble(interp, argv[4], &minlambda) != TCL_OK)	
	  return TCL_ERROR;	
	if (Tcl_GetDouble(interp, argv[5], &maxlambda) != TCL_OK)	
	  return TCL_ERROR;	
      }
      else {
	minlambda = lambda11;
	maxlambda = lambda11;
	numIter = 1;
	argc += 3;
      }

      int signFirstStepMethod = SIGN_LAST_STEP;
      if (argc == 7)
	if ((strcmp(argv[argc-1],"-determinant") == 0) ||
	    (strcmp(argv[argc-1],"-det") == 0))
	    signFirstStepMethod = CHANGE_DETERMINANT;	    

      theStaticIntegrator = new MinUnbalDispNorm(lambda11,numIter,minlambda,maxlambda,signFirstStepMethod);

      // if the analysis exists - we want to change the Integrator
      if (theStaticAnalysis != 0)
	ladrunoSetIntegratorIfAny(theStaticAnalysis, theStaticIntegrator);   // Ladruno WP-171
  }

  else if (strcmp(argv[1], "EQPath") == 0) {
		double arcLength;
		int type;
		if (argc != 4) {
			opserr << "WARNING integrator EQPath $arc_length $type \n";
			opserr << "REFS : \n";
			opserr << " https://doi.org/10.12989/sem.2013.48.6.849	 \n";
			opserr << " https://doi.org/10.12989/sem.2013.48.6.879	 \n";
			return TCL_ERROR;
		}

		if (Tcl_GetDouble(interp, argv[2], &arcLength) != TCL_OK)
		{
			opserr << "WARNING integrator EQPath $arc_length $type \n";
			opserr << " https://doi.org/10.12989/sem.2013.48.6.849	 \n";
			opserr << " https://doi.org/10.12989/sem.2013.48.6.879	 \n";
			return TCL_ERROR;
			return TCL_ERROR;
		}

		if (Tcl_GetInt(interp, argv[3], &type) != TCL_OK)
		{
			opserr << "WARNING integrator $arc_length $type \n";
			opserr << "$type = 1 Minimum Residual Displacement \n";
			opserr << "$type = 2 Normal Plain \n";
			opserr << "$type = 3 Update Normal Plain \n";
			opserr << "$type = 4 Cylindrical Arc-Length \n";

			return TCL_ERROR;
		}

		theStaticIntegrator = new EQPath(arcLength, type);

		// if the analysis exists - we want to change the Integrator
		if (theStaticAnalysis != 0)
			ladrunoSetIntegratorIfAny(theStaticAnalysis, theStaticIntegrator);   // Ladruno WP-171
  }	
  
  else if (strcmp(argv[1],"DisplacementControl") == 0) {
      int node;
      int dof;
      double increment, minIncr, maxIncr;
      int numIter;
      if (argc < 5) {
	opserr << "WARNING integrator DisplacementControl node dof dU \n";
	opserr << "<Jd minIncrement maxIncrement>\n";
	return TCL_ERROR;
      }    
      int tangFlag = 0;
      
      if (Tcl_GetInt(interp, argv[2], &node) != TCL_OK)	
	return TCL_ERROR;	
      if (Tcl_GetInt(interp, argv[3], &dof) != TCL_OK)	
	return TCL_ERROR;	
      if (Tcl_GetDouble(interp, argv[4], &increment) != TCL_OK)	
	return TCL_ERROR;

      if (argc == 6 || argc == 9)
	if (argc == 6) {
	  if (strcmp(argv[5],"-initial") == 0)
	    tangFlag = 1;
	} else if (strcmp(argv[8],"-initial") == 0)
	  tangFlag = 1;

      if (argc > 6) {
	if (Tcl_GetInt(interp, argv[5], &numIter) != TCL_OK)	
	  return TCL_ERROR;	
	if (Tcl_GetDouble(interp, argv[6], &minIncr) != TCL_OK)	
	  return TCL_ERROR;	
	if (Tcl_GetDouble(interp, argv[7], &maxIncr) != TCL_OK)	
	  return TCL_ERROR;	  
      }
      else {
	minIncr = increment;
	maxIncr = increment;
	numIter = 1;
      }



#ifdef _PARALLEL_PROCESSING

      theStaticIntegrator = new DistributedDisplacementControl(node,dof-1,increment,
							       numIter, minIncr, maxIncr);
#else
      Node *theNode = theDomain.getNode(node);
      if (theNode == 0) {
	opserr << "WARNING integrator DisplacementControl node dof dU : Node does not exist\n";
	return TCL_ERROR;	  
      }


      int numDOF = theNode->getNumberDOF();
      if (dof <= 0 || dof > numDOF) {
	opserr << "WARNING integrator DisplacementControl node dof dU : invalid dof given\n";
	return TCL_ERROR;	  
      }

      theStaticIntegrator = new DisplacementControl(node, dof-1, increment, &theDomain,
						    numIter, minIncr, maxIncr, tangFlag);
#endif

      // if the analysis exists - we want to change the Integrator
      if (theStaticAnalysis != 0) 
	ladrunoSetIntegratorIfAny(theStaticAnalysis, theStaticIntegrator);   // Ladruno WP-171
  }  


#ifdef _PARALLEL_INTERPRETERS

  else if ((strcmp(argv[1],"ParallelDisplacementControl") == 0) || (strcmp(argv[1],"ParallelDisplacementControl") == 0)) {
      int node;
      int dof;
      double increment, minIncr, maxIncr;
      int numIter;
      if (argc < 5) {
	opserr << "WARNING integrator DisplacementControl node dof dU \n";
	opserr << "<Jd minIncrement maxIncrement>\n";
	return TCL_ERROR;
      }    
      if (Tcl_GetInt(interp, argv[2], &node) != TCL_OK)	
	return TCL_ERROR;	
      if (Tcl_GetInt(interp, argv[3], &dof) != TCL_OK)	
	return TCL_ERROR;	
      if (Tcl_GetDouble(interp, argv[4], &increment) != TCL_OK)	
	return TCL_ERROR;	      
      if (argc > 7) {
	if (Tcl_GetInt(interp, argv[5], &numIter) != TCL_OK)	
	  return TCL_ERROR;	
	if (Tcl_GetDouble(interp, argv[6], &minIncr) != TCL_OK)	
	  return TCL_ERROR;	
	if (Tcl_GetDouble(interp, argv[7], &maxIncr) != TCL_OK)	
	  return TCL_ERROR;	  
      }
      else {
	minIncr = increment;
	maxIncr = increment;
	numIter = 1;
      }


      DistributedDisplacementControl *theDDC  = new DistributedDisplacementControl(node,dof-1,increment,
										   numIter, minIncr, maxIncr);

      theDDC->setProcessID(OPS_rank);
      theDDC->setChannels(numChannels, theChannels);
      theStaticIntegrator = theDDC;

      // if the analysis exists - we want to change the Integrator
      if (theStaticAnalysis != 0)
	ladrunoSetIntegratorIfAny(theStaticAnalysis, theStaticIntegrator);   // Ladruno WP-171
  }
#endif

  else if ((strcmp(argv[1],"TRBDF2") == 0) || (strcmp(argv[1],"Bathe") == 0)) {
    theTransientIntegrator = new TRBDF2();           
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171 follow-up
  }

  else if ((strcmp(argv[1],"TRBDF3") == 0) || (strcmp(argv[1],"Bathe3") == 0)) {
      theTransientIntegrator = new TRBDF3();     
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171 follow-up
  }

  else if (strcmp(argv[1],"Houbolt") == 0) {
      theTransientIntegrator = new Houbolt();     
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171 follow-up
  }
  
  /*else if (strcmp(argv[1],"ParkLMS3") == 0) {
      theTransientIntegrator = new ParkLMS3();     
  }*/
  
  else if (strcmp(argv[1],"BackwardEuler") == 0) {
      int optn = 0;
      if (argc == 3) {
          if (Tcl_GetInt(interp, argv[2], &optn) != TCL_OK) {
              opserr << "WARNING integrator BackwardEuler <option> - undefined option specified\n";	  
              return TCL_ERROR;	
          }
      }
      theTransientIntegrator = new BackwardEuler(optn);     
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171 follow-up
  }

  
  else if (strcmp(argv[1],"Newmark") == 0) {
    theTransientIntegrator = (TransientIntegrator*)OPS_Newmark();
    
    // if the analysis exists - we want to change the Integrator
    if (theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }
  
  else if (strcmp(argv[1],"GimmeMCK") == 0 || strcmp(argv[1],"ZZTop") == 0) {
    theTransientIntegrator = (TransientIntegrator*)OPS_GimmeMCK();
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171 follow-up
   }
  else if (strcmp(argv[1],"StagedNewmark") == 0) {
    theTransientIntegrator = (TransientIntegrator*)OPS_StagedNewmark();
    
    // if the analysis exists - we want to change the Integrator
    if (theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }
  else if (strcmp(argv[1],"PFEM") == 0) {
    theTransientIntegrator = new PFEMIntegrator();

    // if the analysis exists - we want to change the Integrator
    if (theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  } 

  else if (strcmp(argv[1],"NewmarkExplicit") == 0) {
    theTransientIntegrator = (TransientIntegrator *)OPS_NewmarkExplicit();
    
    if (theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }
  
  else if (strcmp(argv[1],"NewmarkHSIncrReduct") == 0) {
    theTransientIntegrator = (TransientIntegrator *)OPS_NewmarkHSIncrReduct();
    
    if (theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }
  
  else if (strcmp(argv[1],"NewmarkHSIncrLimit") == 0) {
    theTransientIntegrator = (TransientIntegrator *)OPS_NewmarkHSIncrLimit();
    
    if (theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }
  
  else if (strcmp(argv[1],"NewmarkHSFixedNumIter") == 0) {
    theTransientIntegrator = (TransientIntegrator *)OPS_NewmarkHSFixedNumIter();
    
    if (theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }
  
// #ifdef _RELIABILITY
//   else if (strcmp(argv[1],"NewmarkWithSensitivity") == 0) {
// 	  int assemblyFlag = 0;
//       double gamma;
//       double beta;
//       double alphaM, betaK, betaKi, betaKc;
//       if (argc != 4 && argc != 6 && argc != 8 && argc != 10) {
// 	     interp->result = "WARNING integrator Newmark gamma beta <alphaM?  betaKcurrent?  betaKi? betaKlastCommitted?> <-assemble tag?> ";
// 	     return TCL_ERROR;
//       }
	  
// 	  // Take care of argc == 4, the basic case
//       if (Tcl_GetDouble(interp, argv[2], &gamma) != TCL_OK) {
// 		  opserr << "WARNING: Error in input to Newmark sensitivity integrator" << endln;	  
// 		  return TCL_ERROR;	
//       }
//       if (Tcl_GetDouble(interp, argv[3], &beta) != TCL_OK) {
// 		  opserr << "WARNING: Error in input to Newmark sensitivity integrator" << endln;
// 		  return TCL_ERROR;	
//       }

// 	  // If only assembly flag is given extra
// 	  if (argc == 6) {
// 		  if (strcmp(argv[4],"-assemble") != 0) {
// 			  opserr << "WARNING: Error in input to Newmark sensitivity integrator" << endln;
// 		  }
// 		  if (Tcl_GetInt(interp, argv[5], &assemblyFlag) != TCL_OK) {
// 			  opserr << "WARNING: Error in input to Newmark sensitivity integrator" << endln;
// 			  return TCL_ERROR;	
// 		  }
// 	  }
// 	  // If only extra integrator (damping) parameters are given extra
//       if (argc == 8) {
// 		  if (Tcl_GetDouble(interp, argv[4], &alphaM) != TCL_OK) {
// 			  opserr << "WARNING: Error in input to Newmark sensitivity integrator" << endln;
// 			  return TCL_ERROR;	
// 		  }
// 		  if (Tcl_GetDouble(interp, argv[5], &betaK) != TCL_OK) {
// 			  opserr << "WARNING: Error in input to Newmark sensitivity integrator" << endln;
// 			  return TCL_ERROR;	
// 		  }
// 		  if (Tcl_GetDouble(interp, argv[6], &betaKi) != TCL_OK) {
// 			  opserr << "WARNING: Error in input to Newmark sensitivity integrator" << endln;
// 			  return TCL_ERROR;	
// 		  }
// 		  if (Tcl_GetDouble(interp, argv[7], &betaKc) != TCL_OK) {
// 			  opserr << "WARNING: Error in input to Newmark sensitivity integrator" << endln;
// 			  return TCL_ERROR;	
// 		  }
//       }
// 	  // If everything is given extra
// 	  if (argc == 10) {
// 		  if (Tcl_GetDouble(interp, argv[4], &alphaM) != TCL_OK) {
// 			  opserr << "WARNING: Error in input to Newmark sensitivity integrator" << endln;
// 			  return TCL_ERROR;	
// 		  }
// 		  if (Tcl_GetDouble(interp, argv[5], &betaK) != TCL_OK) {
// 			  opserr << "WARNING: Error in input to Newmark sensitivity integrator" << endln;
// 			  return TCL_ERROR;	
// 		  }
// 		  if (Tcl_GetDouble(interp, argv[6], &betaKi) != TCL_OK) {
// 			  opserr << "WARNING: Error in input to Newmark sensitivity integrator" << endln;
// 			  return TCL_ERROR;	
// 		  }
// 		  if (Tcl_GetDouble(interp, argv[7], &betaKc) != TCL_OK) {
// 			  opserr << "WARNING: Error in input to Newmark sensitivity integrator" << endln;
// 			  return TCL_ERROR;	
// 		  }
// 		  if (strcmp(argv[8],"-assemble") != 0) {
// 			  opserr << "WARNING: Error in input to Newmark sensitivity integrator" << endln;
// 		  }
// 		  if (Tcl_GetInt(interp, argv[9], &assemblyFlag) != TCL_OK) {
// 			  opserr << "WARNING: Error in input to Newmark sensitivity integrator" << endln;
// 			  return TCL_ERROR;	
// 		  }
// 	  }

//       if (argc == 4 || argc == 6) {
// 	theNSI = new NewmarkSensitivityIntegrator(assemblyFlag,gamma,beta);       
//       }
//       else {
// 	theNSI = new NewmarkSensitivityIntegrator(assemblyFlag,gamma,beta,alphaM,betaK,betaKi,betaKc);
//       }
//       theTransientIntegrator = theNSI;


//       // if the analysis exists - we want to change the Integrator
// 	  if (theTransientAnalysis != 0)
// 		theTransientAnalysis->setIntegrator(*theTransientIntegrator);
//   }  

//   else if (strcmp(argv[1],"NewNewmarkWithSensitivity") == 0) {
// 	  int assemblyFlag = 0;
//       double gamma;
//       double beta;
//       double alphaM, betaK, betaKi, betaKc;
//       if (argc != 4 && argc != 6 && argc != 8 && argc != 10) {
// 	     interp->result = "WARNING integrator Newmark gamma beta <alphaM?  betaKcurrent?  betaKi? betaKlastCommitted?> <-assemble tag?> ";
// 	     return TCL_ERROR;
//       }
	  
// 	  // Take care of argc == 4, the basic case
//       if (Tcl_GetDouble(interp, argv[2], &gamma) != TCL_OK) {
// 		  opserr << "WARNING: Error in input to Newmark sensitivity integrator" << endln;	  
// 		  return TCL_ERROR;	
//       }
//       if (Tcl_GetDouble(interp, argv[3], &beta) != TCL_OK) {
// 		  opserr << "WARNING: Error in input to Newmark sensitivity integrator" << endln;
// 		  return TCL_ERROR;	
//       }

// 	  // If only assembly flag is given extra
// 	  if (argc == 6) {
// 		  if (strcmp(argv[4],"-assemble") != 0) {
// 			  opserr << "WARNING: Error in input to Newmark sensitivity integrator" << endln;
// 		  }
// 		  if (Tcl_GetInt(interp, argv[5], &assemblyFlag) != TCL_OK) {
// 			  opserr << "WARNING: Error in input to Newmark sensitivity integrator" << endln;
// 			  return TCL_ERROR;	
// 		  }
// 	  }
// 	  // If only extra integrator (damping) parameters are given extra
//       if (argc == 8) {
// 		  if (Tcl_GetDouble(interp, argv[4], &alphaM) != TCL_OK) {
// 			  opserr << "WARNING: Error in input to Newmark sensitivity integrator" << endln;
// 			  return TCL_ERROR;	
// 		  }
// 		  if (Tcl_GetDouble(interp, argv[5], &betaK) != TCL_OK) {
// 			  opserr << "WARNING: Error in input to Newmark sensitivity integrator" << endln;
// 			  return TCL_ERROR;	
// 		  }
// 		  if (Tcl_GetDouble(interp, argv[6], &betaKi) != TCL_OK) {
// 			  opserr << "WARNING: Error in input to Newmark sensitivity integrator" << endln;
// 			  return TCL_ERROR;	
// 		  }
// 		  if (Tcl_GetDouble(interp, argv[7], &betaKc) != TCL_OK) {
// 			  opserr << "WARNING: Error in input to Newmark sensitivity integrator" << endln;
// 			  return TCL_ERROR;	
// 		  }
//       }
// 	  // If everything is given extra
// 	  if (argc == 10) {
// 		  if (Tcl_GetDouble(interp, argv[4], &alphaM) != TCL_OK) {
// 			  opserr << "WARNING: Error in input to Newmark sensitivity integrator" << endln;
// 			  return TCL_ERROR;	
// 		  }
// 		  if (Tcl_GetDouble(interp, argv[5], &betaK) != TCL_OK) {
// 			  opserr << "WARNING: Error in input to Newmark sensitivity integrator" << endln;
// 			  return TCL_ERROR;	
// 		  }
// 		  if (Tcl_GetDouble(interp, argv[6], &betaKi) != TCL_OK) {
// 			  opserr << "WARNING: Error in input to Newmark sensitivity integrator" << endln;
// 			  return TCL_ERROR;	
// 		  }
// 		  if (Tcl_GetDouble(interp, argv[7], &betaKc) != TCL_OK) {
// 			  opserr << "WARNING: Error in input to Newmark sensitivity integrator" << endln;
// 			  return TCL_ERROR;	
// 		  }
// 		  if (strcmp(argv[8],"-assemble") != 0) {
// 			  opserr << "WARNING: Error in input to Newmark sensitivity integrator" << endln;
// 		  }
// 		  if (Tcl_GetInt(interp, argv[9], &assemblyFlag) != TCL_OK) {
// 			  opserr << "WARNING: Error in input to Newmark sensitivity integrator" << endln;
// 			  return TCL_ERROR;	
// 		  }
// 	  }

//       if (argc == 4 || argc == 6) {
// 	theNNSI = new NewNewmarkSensitivityIntegrator(assemblyFlag,gamma,beta);       
//       }
//       else {
// 	theNNSI = new NewNewmarkSensitivityIntegrator(assemblyFlag,gamma,beta,alphaM,betaK,betaKi,betaKc);
//       }
//       theTransientIntegrator = theNNSI;

// 	  //// added by K Fujimura
// 	  if (theTransientAnalysis != 0){
// 	    opserr << "For the TransientAnalysis, the integrator must be \n";
// 	    opserr << "NewmarkSensitivityIntegrator \n";
// 	    return TCL_ERROR;	
// 	  }
//       // if the analysis exists - we want to change the Integrator
// 	  if (theReliabilityTransientAnalysis != 0)
// 		theReliabilityTransientAnalysis->setIntegrator(*theTransientIntegrator);
//   }  
  
//   else if(strcmp(argv[1], "PFEMWithSensitivity") == 0) {
//       int flag = 0;
//       if(argc > 4) {
//           if(strcmp(argv[2],"-assemble") != TCL_OK) {
//               opserr<<"WARNING: Error in input to PFEMSensitivityIntegrator\n";
//               return TCL_ERROR;
//           }
//           if(Tcl_GetInt(interp, argv[3], &flag) != TCL_OK) {
//               opserr<<"WARNING: Error in input to PFEMSensitivityIntegrator\n";
//               return TCL_ERROR;	
//           }
//       }

//       thePFEMSI = new PFEMSensitivityIntegrator(flag);
//       theTransientIntegrator = thePFEMSI;
//       if (theTransientAnalysis != 0) {
//           theTransientAnalysis->setIntegrator(*theTransientIntegrator);
//       }
//   }

// #endif
  
  else if (strcmp(argv[1],"HHT") == 0) {
    theTransientIntegrator = (TransientIntegrator *)OPS_HHT();

    if (theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }

  else if (strcmp(argv[1],"LadrunoHHT") == 0) {   // Ladruno (ADR-52 W3-I2): sensitivity/DDM HHT
    theTransientIntegrator = (TransientIntegrator *)OPS_LadrunoHHT();

    if (theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }

  else if (strcmp(argv[1],"LadrunoGeneralizedAlpha") == 0) {   // Ladruno (ADR-52 W3-I2): sensitivity/DDM generalized-alpha
    theTransientIntegrator = (TransientIntegrator *)OPS_LadrunoGeneralizedAlpha();

    if (theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }

  else if (strcmp(argv[1],"HHT_TP") == 0) {
    theTransientIntegrator = (TransientIntegrator *)OPS_HHT_TP();
    
    if (theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }
  
  else if (strcmp(argv[1],"HHTGeneralized") == 0) {
    theTransientIntegrator = (TransientIntegrator *)OPS_HHTGeneralized();
    
    if (theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }
  
  else if (strcmp(argv[1],"HHTGeneralized_TP") == 0) {
    theTransientIntegrator = (TransientIntegrator *)OPS_HHTGeneralized_TP();
    
    if (theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }
  
  else if (strcmp(argv[1],"HHTExplicit") == 0) {
    theTransientIntegrator = (TransientIntegrator *)OPS_HHTExplicit();
    
    if (theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }
  
  else if (strcmp(argv[1],"HHTExplicit_TP") == 0) {
    theTransientIntegrator = (TransientIntegrator *)OPS_HHTExplicit_TP();
    
    if (theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }
  
  else if (strcmp(argv[1],"HHTGeneralizedExplicit") == 0) {
    theTransientIntegrator = (TransientIntegrator *)OPS_HHTGeneralizedExplicit();
    
    if (theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }
  
  else if (strcmp(argv[1],"HHTGeneralizedExplicit_TP") == 0) {
    theTransientIntegrator = (TransientIntegrator *)OPS_HHTGeneralizedExplicit_TP();
    
    if (theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }
  
  else if (strcmp(argv[1],"HHTHSIncrLimit") == 0) {
    theTransientIntegrator = (TransientIntegrator *)OPS_HHTHSIncrLimit();
    
    if (theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }
  
  else if (strcmp(argv[1],"HHTHSIncrLimit_TP") == 0) {
    theTransientIntegrator = (TransientIntegrator *)OPS_HHTHSIncrLimit_TP();
    
    if (theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }
  
  else if (strcmp(argv[1],"HHTHSIncrReduct") == 0) {
    theTransientIntegrator = (TransientIntegrator *)OPS_HHTHSIncrReduct();
    
    if (theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }
  
  else if (strcmp(argv[1],"HHTHSIncrReduct_TP") == 0) {
    theTransientIntegrator = (TransientIntegrator *)OPS_HHTHSIncrReduct_TP();
    
    if (theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }
  
  else if (strcmp(argv[1],"HHTHSFixedNumIter") == 0) {
    theTransientIntegrator = (TransientIntegrator *)OPS_HHTHSFixedNumIter();
    
    if (theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }
  
  else if (strcmp(argv[1],"HHTHSFixedNumIter_TP") == 0) {
    theTransientIntegrator = (TransientIntegrator *)OPS_HHTHSFixedNumIter_TP();
    
    if (theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }
  
  else if (strcmp(argv[1],"GeneralizedAlpha") == 0) {
    theTransientIntegrator = (TransientIntegrator *)OPS_GeneralizedAlpha();
    
    if (theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }
  
  else if (strcmp(argv[1],"KRAlphaExplicit") == 0) {
    theTransientIntegrator = (TransientIntegrator *)OPS_KRAlphaExplicit();
    
    if (theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }
  
  else if (strcmp(argv[1],"KRAlphaExplicit_TP") == 0) {
    theTransientIntegrator = (TransientIntegrator *)OPS_KRAlphaExplicit_TP();
    
    if (theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }
  
  else if (strcmp(argv[1],"AlphaOS") == 0) {
    theTransientIntegrator = (TransientIntegrator *)OPS_AlphaOS();
    
    if (theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }
  
  else if (strcmp(argv[1],"AlphaOS_TP") == 0) {
    theTransientIntegrator = (TransientIntegrator *)OPS_AlphaOS_TP();
    
    if (theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }
  
  else if (strcmp(argv[1],"AlphaOSGeneralized") == 0) {
    theTransientIntegrator = (TransientIntegrator *)OPS_AlphaOSGeneralized();
    
    if (theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }
  
  else if (strcmp(argv[1],"AlphaOSGeneralized_TP") == 0) {
    theTransientIntegrator = (TransientIntegrator *)OPS_AlphaOSGeneralized_TP();
    
    if (theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }
  
  else if (strcmp(argv[1],"Collocation") == 0) {
    theTransientIntegrator = (TransientIntegrator *)OPS_Collocation();
    
    if (theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }
  
  else if (strcmp(argv[1],"CollocationHSIncrReduct") == 0) {
    theTransientIntegrator = (TransientIntegrator *)OPS_CollocationHSIncrReduct();
    
    if (theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }
  
  else if (strcmp(argv[1],"CollocationHSIncrLimit") == 0) {
    theTransientIntegrator = (TransientIntegrator *)OPS_CollocationHSIncrLimit();
    
    if (theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }
  
  else if (strcmp(argv[1],"CollocationHSFixedNumIter") == 0) {
    theTransientIntegrator = (TransientIntegrator *)OPS_CollocationHSFixedNumIter();
    
    if (theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }
  
  else if (strcmp(argv[1],"Newmark1") == 0) {
      double gamma;
      double beta;
      double alphaM, betaK, betaKi, betaKc;
      if (argc != 4 && argc != 8) {
	opserr << "WARNING integrator Newmark1 gamma beta <alphaM> <betaKcurrent> <betaKi> <betaKlastCommitted>\n";
	return TCL_ERROR;
      }    
      if (Tcl_GetDouble(interp, argv[2], &gamma) != TCL_OK) {
	  opserr << "WARNING integrator Newmark1 gamma beta - undefined gamma\n";	  
	  return TCL_ERROR;	
      }
      if (Tcl_GetDouble(interp, argv[3], &beta) != TCL_OK) {
	  opserr << "WARNING integrator Newmark1 gamma beta - undefined beta\n";
	  return TCL_ERROR;	
      }

      if (argc == 8 || argc == 7) {
	  if (Tcl_GetDouble(interp, argv[4], &alphaM) != TCL_OK) {
	      opserr << "WARNING integrator Newmark1 gamma beta alphaM betaK betaKi betaKc - alphaM\n";	  
	      return TCL_ERROR;	
	  }
	  if (Tcl_GetDouble(interp, argv[5], &betaK) != TCL_OK) {
	      opserr << "WARNING integrator Newmark1 gamma beta alphaM betaK betaKi betaKc - betaK\n";
	      return TCL_ERROR;	
	  }
	  if (Tcl_GetDouble(interp, argv[6], &betaKi) != TCL_OK) {
	      opserr << "WARNING integrator Newmark1 gamma beta alphaM betaK betaKi betaKc - betaKi\n";
	      return TCL_ERROR;	
	  }
	  if (Tcl_GetDouble(interp, argv[7], &betaKc) != TCL_OK) {
	    opserr << "WARNING integrator Newmark1 gamma beta alphaM betaK betaKi betaKc - betaKc\n";
	    return TCL_ERROR;	
	  }
      }
      if (argc == 4)
	  theTransientIntegrator = new Newmark1(gamma,beta);       
      else
	  theTransientIntegrator = new Newmark1(gamma,beta,alphaM,betaK,betaKi, betaKc);

      // if the analysis exists - we want to change the Integrator
	  if (theTransientAnalysis != 0)
		ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }
  
  else if (strcmp(argv[1],"WilsonTheta") == 0) {
    theTransientIntegrator = (TransientIntegrator *)OPS_WilsonTheta();
    
    if (theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }
  
  else if (strcmp(argv[1],"ExplicitDifference") == 0) {
    theTransientIntegrator = (TransientIntegrator *)OPS_ExplicitDifference();
    
    if (theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }

  else if (strcmp(argv[1],"CentralDifference") == 0) {
    theTransientIntegrator = (TransientIntegrator *)OPS_CentralDifference();
    
    if (theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }  
  
  else if (strcmp(argv[1], "Explicitdifference") == 0) {
  theTransientIntegrator = new ExplicitDifference();

  if (theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }

  else if (strcmp(argv[1],"CentralDifferenceAlternative") == 0) {
    theTransientIntegrator = (TransientIntegrator *)OPS_CentralDifferenceAlternative();
    
    if (theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }
  
  else if (strcmp(argv[1],"CentralDifferenceNoDamping") == 0) {
    theTransientIntegrator = (TransientIntegrator *)OPS_CentralDifferenceNoDamping();
    
    if (theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }

  else if (strcmp(argv[1],"ExplicitBathe") == 0) {
    theTransientIntegrator = (TransientIntegrator *)OPS_ExplicitBathe();

    if (theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }

  else if (strcmp(argv[1],"ExplicitBatheLNVD") == 0) {
    theTransientIntegrator = (TransientIntegrator *)OPS_ExplicitBatheLNVD();

    if (theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }

  else if (strcmp(argv[1],"CentralDifferenceLadruno") == 0) {
    theTransientIntegrator = (TransientIntegrator *)OPS_CentralDifferenceLadruno();

    if (theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }

  // Ladruno: selective mass scaling (lumped + consistent) on the three explicit
  // integrators. Mirrors the openseespy registration in OpenSeesCommands.cpp so the
  // SMS integrators the splash banner advertises are reachable from classic Tcl too.
  // Null-guard the factory: it returns 0 on a bad argument set (avoids a deref).
  else if (strcmp(argv[1],"CentralDifferenceSMS") == 0) {
    theTransientIntegrator = (TransientIntegrator *)OPS_CentralDifferenceSMS();
    if (theTransientIntegrator != 0 && theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }

  else if (strcmp(argv[1],"CentralDifferenceSMSConsistent") == 0) {
    theTransientIntegrator = (TransientIntegrator *)OPS_CentralDifferenceSMSConsistent();
    if (theTransientIntegrator != 0 && theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }

  else if (strcmp(argv[1],"ExplicitBatheSMS") == 0) {
    theTransientIntegrator = (TransientIntegrator *)OPS_ExplicitBatheSMS();
    if (theTransientIntegrator != 0 && theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }

  else if (strcmp(argv[1],"ExplicitBatheSMSConsistent") == 0) {
    theTransientIntegrator = (TransientIntegrator *)OPS_ExplicitBatheSMSConsistent();
    if (theTransientIntegrator != 0 && theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }

  else if (strcmp(argv[1],"ExplicitBatheLNVDSMS") == 0) {
    theTransientIntegrator = (TransientIntegrator *)OPS_ExplicitBatheLNVDSMS();
    if (theTransientIntegrator != 0 && theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }

  else if (strcmp(argv[1],"ExplicitBatheLNVDSMSConsistent") == 0) {
    theTransientIntegrator = (TransientIntegrator *)OPS_ExplicitBatheLNVDSMSConsistent();
    if (theTransientIntegrator != 0 && theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }

  else if (strcmp(argv[1],"LadrunoDynamicRelaxation") == 0) {   // Ladruno
    theTransientIntegrator = (TransientIntegrator *)OPS_LadrunoDynamicRelaxation();

    if (theTransientIntegrator != 0 && theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }

  else if (strcmp(argv[1],"ExplicitDifferenceStatic") == 0) {
    theTransientIntegrator = (TransientIntegrator *) OPS_ExplicitDifferenceStatic();
    
    if (theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }
  
  else if (strcmp(argv[1],"Transient") == 0) {

    theTransientIntegrator = 0;
    
    // try existing loaded packages
    ExternalClassFunction  *integratorCommands = theExternalTransientIntegratorCommands;
    bool found = false;
    //    int result = TCL_ERROR;
    while (integratorCommands != NULL && found == false) {

      if (strcmp(argv[2], integratorCommands->funcName) == 0) {
	
          OPS_ResetInputNoBuilder(clientData, interp, 3, argc, argv, &theDomain);
	void *theRes = (*(integratorCommands->funcPtr))();
	if (theRes != 0) {
	  theTransientIntegrator = (TransientIntegrator *)theRes;
	  found = true;
	}
      } else
	integratorCommands = integratorCommands->next;
    }

    //
    // if not there try loading package
    //

    if (found == false) {

      void *libHandle;
      void *(*funcPtr)();
      int integratorNameLength = int(strlen(argv[2]));
      char *tclFuncName = new char[integratorNameLength+5];
      strcpy(tclFuncName, "OPS_");
      strcpy(&tclFuncName[4], argv[2]);    

      int res = getLibraryFunction(argv[2], tclFuncName, &libHandle, (void **)&funcPtr);
      
      delete [] tclFuncName;
      
      if (res == 0) {

	char *integratorName = new char[integratorNameLength+1];
	strcpy(integratorName, argv[2]);
	ExternalClassFunction *theIntegratorCommand = new ExternalClassFunction;
	theIntegratorCommand->funcPtr = funcPtr;
	theIntegratorCommand->funcName = integratorName;	
	theIntegratorCommand->next = theExternalTransientIntegratorCommands;
	theExternalTransientIntegratorCommands = theIntegratorCommand;
	
    OPS_ResetInputNoBuilder(clientData, interp, 3, argc, argv, &theDomain);
	
	void *theRes = (*funcPtr)();
	if (theRes != 0) {
	  theTransientIntegrator = (TransientIntegrator *)theRes;
	}
      }
    }

    if (theTransientIntegrator == 0) {
      opserr << "Transient Integrator Not Found \n";
      return TCL_ERROR;      
    }

    // if the analysis exists - we want to change the Integrator
    if (theTransientAnalysis != 0)
      ladrunoSetIntegratorIfAny(theTransientAnalysis, theTransientIntegrator);   // Ladruno WP-171
  }

  else if (strcmp(argv[1],"Static") == 0) {

    theStaticIntegrator = 0;

    // try existing loaded packages
    ExternalClassFunction  *integratorCommands = theExternalStaticIntegratorCommands;
    bool found = false;

    while (integratorCommands != NULL && found == false) {

      if (strcmp(argv[2], integratorCommands->funcName) == 0) {
	
    OPS_ResetInputNoBuilder(clientData, interp, 3, argc, argv, &theDomain);
	void *theRes = (*(integratorCommands->funcPtr))();
	if (theRes != 0) {
	  theStaticIntegrator = (StaticIntegrator *)theRes;
	  found = true;
	}
      } else
	integratorCommands = integratorCommands->next;
    }

    //
    // if not there try loading package
    //

    if (found == false) {

      void *libHandle;
      void *(*funcPtr)();
      int integratorNameLength = int(strlen(argv[2]));
      char *tclFuncName = new char[integratorNameLength+5];
      strcpy(tclFuncName, "OPS_");
      strcpy(&tclFuncName[4], argv[2]);    

      int res = getLibraryFunction(argv[2], tclFuncName, &libHandle, (void **)&funcPtr);
      
      delete [] tclFuncName;
      
      if (res == 0) {

	char *integratorName = new char[integratorNameLength+1];
	strcpy(integratorName, argv[2]);
	ExternalClassFunction *theIntegratorCommand = new ExternalClassFunction;
	theIntegratorCommand->funcPtr = funcPtr;
	theIntegratorCommand->funcName = integratorName;	
	theIntegratorCommand->next = theExternalStaticIntegratorCommands;
	theExternalStaticIntegratorCommands = theIntegratorCommand;
	
    OPS_ResetInputNoBuilder(clientData, interp, 3, argc, argv, &theDomain);
	
	void *theRes = (*funcPtr)();
	if (theRes != 0) {
	  theStaticIntegrator = (StaticIntegrator *)theRes;
	}
      }
    }

    if (theStaticIntegrator == 0) {
      opserr << "Static Integrator Not Found \n";
      return TCL_ERROR;      
    }

    // if the analysis exists - we want to change the Integrator
    if (theStaticAnalysis != 0)
      ladrunoSetIntegratorIfAny(theStaticAnalysis, theStaticIntegrator);   // Ladruno WP-171
  }

  else {
    opserr << "WARNING No Integrator type exists \n";
    return TCL_ERROR;
  }    

#ifdef _PARALLEL_PROCESSING

  if (theStaticAnalysis != 0 && theStaticIntegrator != 0) {

    IncrementalIntegrator *theIntegrator;
    theIntegrator = theStaticIntegrator;

    SubdomainIter &theSubdomains = theDomain.getSubdomains();
    Subdomain *theSub;
    while ((theSub = theSubdomains()) != 0) {
      theSub->setAnalysisIntegrator(*theIntegrator);
    }
  } else if (theTransientAnalysis != 0 && theTransientIntegrator != 0) {
    IncrementalIntegrator *theIntegrator;
    theIntegrator = theTransientIntegrator;
    
    SubdomainIter &theSubdomains = theDomain.getSubdomains();
    Subdomain *theSub;
    while ((theSub = theSubdomains()) != 0) {
      theSub->setAnalysisIntegrator(*theIntegrator);
    }
  }
#endif

  return TCL_OK;
}

// Ladruno WP-171: `integrator` must not report success without an integrator.
// Restore the previous integrator and fail when the factory produced nothing.
// "Created" = a pointer now holds an object that was not there before; a new
// object cannot alias `prev*` because those are still alive (the impl only
// hands a NON-null result to the analysis).
int
specifyIntegrator(ClientData clientData, Tcl_Interp *interp, int argc,
		  TCL_Char **argv)
{
  StaticIntegrator *prevSI = theStaticIntegrator;
  TransientIntegrator *prevTI = theTransientIntegrator;

  int res = ladrunoSpecifyIntegratorImpl(clientData, interp, argc, argv);

  bool created = (theStaticIntegrator != 0 && theStaticIntegrator != prevSI) ||
                 (theTransientIntegrator != 0 && theTransientIntegrator != prevTI);
  if (created)
    return res;

  // A branch that already returned TCL_ERROR printed its own reason; say what
  // happened to the integrator either way (same wording as OPS_Integrator).
  theStaticIntegrator = prevSI;
  theTransientIntegrator = prevTI;
  opserr << "WARNING integrator " << (argc > 1 ? argv[1] : "")
         << " - failed to create the integrator - previous integrator left unchanged\n";
  return TCL_ERROR;
}


extern int
TclAddRecorder(ClientData clientData, Tcl_Interp *interp, int argc, 
	       TCL_Char **argv, Domain &theDomain);

int 
addRecorder(ClientData clientData, Tcl_Interp *interp, int argc, 
	    TCL_Char **argv)
{
  return TclAddRecorder(clientData, interp, argc, argv, theDomain);
}

extern int
TclAddAlgorithmRecorder(ClientData clientData, Tcl_Interp *interp, int argc, 
			TCL_Char **argv, Domain &theDomain, EquiSolnAlgo *theAlgorithm);

int 
addAlgoRecorder(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
	if (theAlgorithm != 0)
		return TclAddAlgorithmRecorder(clientData, interp, argc, argv,
			theDomain, theAlgorithm);

	else
		return 0;
}

extern int
TclAddDatabase(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv, 
	       Domain &theDomain, 
	       FEM_ObjectBroker &theBroker);

int 
addDatabase(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  return TclAddDatabase(clientData, interp, argc, argv, theDomain, theBroker);
}


/*
int 
groundExcitation(ClientData clientData, Tcl_Interp *interp, int argc, 
		  TCL_Char **argv)
{
  // make sure at least one other argument to contain integrator
  if (argc < 2) {
      opserr << "WARNING need to specify the commitTag \n";
      return TCL_ERROR;
  }    

  if (strcmp(argv[1],"Single") == 0) {
      if (argc < 4) {
	opserr << "WARNING quake single dof motion\n";
	return TCL_ERROR;
      }    

      int dof;
      if (Tcl_GetInt(interp, argv[2], &dof) != TCL_OK)	
	  return TCL_ERROR;	      
      
      // read in the ground motion
      GroundMotion *theMotion;
      if (strcmp(argv[3],"ElCentro") == 0) {
	  double fact = 1.0;
	  if (argc == 5) {
	      if (Tcl_GetDouble(interp, argv[4], &fact) != TCL_OK)	
		  return TCL_ERROR;	
	  }
	  theMotion = new ElCentroGroundMotion(fact);
      } else {
	  opserr << "WARNING quake Single motion - no motion type exists \n";
	  return TCL_ERROR;      
      }

      Load *theLoad = new SingleExcitation(*theMotion, dof, nextTag++);
      theDomain.addOtherLoad(theLoad);
      return TCL_OK;
  }  
  
  else {
    opserr << "WARNING No quake type exists \n";
    return TCL_ERROR;
  }    
}
*/

int 
eigenAnalysis(ClientData clientData, Tcl_Interp *interp, int argc, 
	      TCL_Char **argv)
{
  // make sure at least one other argument to contain type of system
  if (argc < 2) {
    opserr << "WARNING want - eigen <type> numModes?\n";
    return TCL_ERROR;
  }    
  
  bool generalizedAlgo = true; // 0 - frequency/generalized (default),1 - standard, 2 - buckling
  int typeSolver = EigenSOE_TAGS_ArpackSOE;
  int loc = 1;
  double shift = 0.0;
  bool findSmallest = true;

#if defined(_PARALLEL_INTERPRETERS) && defined(_LADRUNO_CMS)
  bool cms = strcmp(argv[1], "-ladrunoCMS") == 0 ||
             strcmp(argv[1], "ladrunoCMS") == 0;
  ladruno_cms::Options cmsOptions;
  if (cms) {
    std::vector<std::string> arguments;
    for (int argument = 2; argument < argc; ++argument)
      arguments.emplace_back(argv[argument]);
    std::string message;
    if (ladruno_cms::parseCommandOptions(
            arguments, cmsOptions, numEigen, message) < 0) {
      opserr << "WARNING eigen -ladrunoCMS: " << message.c_str() << endln;
      return TCL_ERROR;
    }
    int worldSize = 0;
    MPI_Comm_size(MPI_COMM_WORLD, &worldSize);
    if (cmsOptions.validate(worldSize, numEigen, message) < 0) {
      opserr << "WARNING eigen -ladrunoCMS: " << message.c_str() << endln;
      return TCL_ERROR;
    }
    typeSolver = EigenSOE_TAGS_LadrunoCMS;
  }
#else
  const bool cms = false;
#endif

  // Ladruno ADR-43 (apeGmsh ADR 0077): band-targeted FEAST classic-Tcl parity.
  //   eigen -feast fmin fmax [-m0 n][-nq n][-tol exp][-maxiter n]
  //         [-verbose][-certify][-blockZGate][-rci]
  // Mirrors OPS_eigenFeast (SRC/interpreter/OpenSeesCommands.cpp): the band
  // (Hz) defines the mode count (no trailing numModes), so it cannot share the
  // ARPACK "eigen [flags] numModes" arg shape and is parsed up front.
  bool   feast = false;
  double feastFmin = 0.0, feastFmax = 0.0;
  int    feastM0 = 0, feastNq = 0, feastMaxRefine = 0;
  double feastTolExp = 0.0;
  bool   feastVerbose = false, feastCertify = false;
  bool   feastBlockZGate = false, feastRci = false;
  bool   feastTraceStop = false;   // Ladruno WP-203
  for (int fl = 1; fl < argc; fl++) {
    if (strcmp(argv[fl], "-feast") == 0 || strcmp(argv[fl], "feast") == 0) {
      feast = true;
      break;
    }
  }

  if (feast) {
    typeSolver = EigenSOE_TAGS_FeastEigenSOE;
    int p = 1;
    while (p < argc) {
      if (strcmp(argv[p], "-feast") == 0 || strcmp(argv[p], "feast") == 0) {
        if (p + 2 >= argc ||
            Tcl_GetDouble(interp, argv[p+1], &feastFmin) != TCL_OK ||
            Tcl_GetDouble(interp, argv[p+2], &feastFmax) != TCL_OK) {
          opserr << "WARNING eigen -feast fmin fmax - need the frequency band (Hz)\n";
          return TCL_ERROR;
        }
        p += 3;
      } else if (strcmp(argv[p], "-m0") == 0 && p + 1 < argc) {
        if (Tcl_GetInt(interp, argv[p+1], &feastM0) != TCL_OK || feastM0 < 1) {
          opserr << "WARNING eigen -feast: bad -m0 value\n";
          return TCL_ERROR;
        }
        p += 2;
      } else if (strcmp(argv[p], "-nq") == 0 && p + 1 < argc) {
        if (Tcl_GetInt(interp, argv[p+1], &feastNq) != TCL_OK || feastNq < 2) {
          opserr << "WARNING eigen -feast: bad -nq value\n";
          return TCL_ERROR;
        }
        p += 2;
      } else if (strcmp(argv[p], "-tol") == 0 && p + 1 < argc) {
        // the value is the stopping EXPONENT (fpm[2] = 10^-exp); a raw
        // tolerance like 1e-8 would truncate to 0 and silently mean 10^0 = 1.
        if (Tcl_GetDouble(interp, argv[p+1], &feastTolExp) != TCL_OK ||
            feastTolExp < 1.0) {
          opserr << "WARNING eigen -feast: -tol takes the stopping EXPONENT "
                 << "(e.g. 12 for a 1e-12 trace tolerance), not a raw tolerance\n";
          return TCL_ERROR;
        }
        p += 2;
      } else if (strcmp(argv[p], "-maxiter") == 0 && p + 1 < argc) {
        if (Tcl_GetInt(interp, argv[p+1], &feastMaxRefine) != TCL_OK ||
            feastMaxRefine < 1) {
          opserr << "WARNING eigen -feast: bad -maxiter value\n";
          return TCL_ERROR;
        }
        p += 2;
      } else if (strcmp(argv[p], "-verbose") == 0) {
        feastVerbose = true;    p += 1;
      } else if (strcmp(argv[p], "-certify") == 0) {
        feastCertify = true;    p += 1;
      } else if (strcmp(argv[p], "-blockZGate") == 0) {
        feastBlockZGate = true; p += 1;
      } else if (strcmp(argv[p], "-traceStop") == 0) {
        feastTraceStop = true; p += 1;   // Ladruno WP-203
      } else if (strcmp(argv[p], "-rci") == 0) {
        feastRci = true;        p += 1;
      } else {
        opserr << "WARNING eigen -feast: unknown option '" << argv[p] << "'\n";
        return TCL_ERROR;
      }
    }
    if (feastFmin < 0.0 || feastFmax <= feastFmin) {
      opserr << "WARNING eigen -feast: invalid band [" << feastFmin << ", "
             << feastFmax << "] Hz - need 0 <= fmin < fmax\n";
      return TCL_ERROR;
    }
    // analysis-side mode-loop cap; the reconcile below trims to the found
    // count. NOT tied to m0 (the FEAST subspace seed auto-enlarges on
    // saturation, so a small user m0 must not cap the report).
    numEigen = (feastM0 > 128) ? feastM0 : 128;

  } else if (cms) {
    // Parsed in one pass above; numEigen and options are already validated.
  } else {
  // Check type of eigenvalue analysis
  while (loc < (argc-1)) {
    if ((strcmp(argv[loc],"frequency") == 0) || 
	(strcmp(argv[loc],"-frequency") == 0) ||
	(strcmp(argv[loc],"generalized") == 0) ||
	(strcmp(argv[loc],"-generalized") == 0))
      generalizedAlgo = true;
    
    else if ((strcmp(argv[loc],"standard") == 0) || 
	     (strcmp(argv[loc],"-standard") == 0))
      generalizedAlgo = false;

    else if ((strcmp(argv[loc],"-findLargest") == 0))
      findSmallest = false;
    
    else if ((strcmp(argv[loc],"genBandArpack") == 0) || 
         (strcmp(argv[loc],"-genBandArpack") == 0) ||
         (strcmp(argv[loc],"genBandArpackEigen") == 0) || 
         (strcmp(argv[loc],"-genBandArpackEigen") == 0))
      typeSolver = EigenSOE_TAGS_ArpackSOE;
    
    else if ((strcmp(argv[loc],"symmBandLapack") == 0) || 
         (strcmp(argv[loc],"-symmBandLapack") == 0) ||
         (strcmp(argv[loc],"symmBandLapackEigen") == 0) || 
         (strcmp(argv[loc],"-symmBandLapackEigen") == 0))
      typeSolver = EigenSOE_TAGS_SymBandEigenSOE;
    
    else if ((strcmp(argv[loc],"fullGenLapack") == 0) || 
         (strcmp(argv[loc],"-fullGenLapack") == 0) ||
         (strcmp(argv[loc],"fullGenLapackEigen") == 0) || 
         (strcmp(argv[loc],"-fullGenLapackEigen") == 0))
      typeSolver = EigenSOE_TAGS_FullGenEigenSOE;
    
    else {
      opserr << "eigen - unknown option specified " << argv[loc] << endln;
    }
    
    loc++;
  }
  
    // check argv[loc] for number of modes
  //    int numEigen;
    if ((Tcl_GetInt(interp, argv[loc], &numEigen) != TCL_OK) || numEigen < 0) {
      opserr << "WARNING eigen numModes?  - illegal numModes\n";
      return TCL_ERROR;
    }
    } // end else (non-FEAST arg parse)

    //
    // create a transient analysis if no analysis exists
    //

    if (theStaticAnalysis == 0 && theTransientAnalysis == 0) {

	if (theAnalysisModel == 0) 
	    theAnalysisModel = new AnalysisModel();
	if (theTest == 0) 
	  theTest = new CTestNormUnbalance(1.0e-6,25,0);       
	if (theAlgorithm == 0) {
	  theAlgorithm = new NewtonRaphson(*theTest); 
	}
	if (theHandler == 0) {
	  theHandler = new TransformationConstraintHandler();       
	}
	if (theNumberer == 0) {
	  RCM *theRCM = new RCM(false);	
	  theNumberer = new DOF_Numberer(*theRCM);    	
	}
	if (theTransientIntegrator == 0) {
	  theTransientIntegrator = new Newmark(0.5,0.25);       
	}
	if (theSOE == 0) {
	  ProfileSPDLinSolver *theSolver;
	  theSolver = new ProfileSPDLinDirectSolver(); 	
#ifdef _PARALLEL_PROCESSING
	  theSOE = new DistributedProfileSPDLinSOE(*theSolver);
#else
	  theSOE = new ProfileSPDLinSOE(*theSolver);      
#endif
	}
	
	theTransientAnalysis = new DirectIntegrationAnalysis(theDomain,
							     *theHandler,
							     *theNumberer,
							     *theAnalysisModel,
							     *theAlgorithm,
							     *theSOE,
							     *theTransientIntegrator,
							     theTest);
	// apeGmsh #2034: openseespy deletes this analysis after the solve; here
	// it stays, so mark it: not a running analysis for the Ladruno recorder.
	LADRUNO_EIGEN_ONLY_ANALYSIS(theTransientAnalysis);
    }

    //
    // create a new eigen system and solver
    //

    bool setEigen = false;
    if (theEigenSOE != 0) {
      if (cms || theEigenSOE->getClassTag() != typeSolver) {
	//	delete theEigenSOE;
	theEigenSOE = 0;
	setEigen = true;
      } else if (typeSolver == EigenSOE_TAGS_FeastEigenSOE) {
	// Ladruno ADR-43: FEAST carries per-call command parameters (the
	// band, m0, nq, tol, flags) on the SOE, unlike ARPACK/SymBand/
	// FullGen. The classic reuse-on-classTag-match pattern would
	// silently solve a SECOND `eigen -feast` with the FIRST call's
	// band. Forcing a fresh SOE is a TRAP: the persistent analysis's
	// setEigenSOE also keeps its OLD SOE on classTag match, silently
	// dropping (and leaking) the new one while solve() runs stale.
	// Correct minimal fix: MUTATE the existing SOE in place —
	// re-apply every parameter, using the constructor defaults
	// (FeastEigenSOE.cpp) for flags absent from this call so call-1
	// settings cannot bleed into call 2.
	FeastEigenSOE *f = static_cast<FeastEigenSOE *>(theEigenSOE);
	const double twoPi = 8.0 * atan(1.0);
	f->setBand((twoPi*feastFmin)*(twoPi*feastFmin),
		   (twoPi*feastFmax)*(twoPi*feastFmax));
	f->setSubspaceSize(feastM0);                        // 0 = auto seed
	f->setNumQuad(feastNq > 0 ? feastNq : 8);
	f->setTol(feastTolExp > 0.0 ? feastTolExp : 12.0);
	f->setMaxRefine(feastMaxRefine > 0 ? feastMaxRefine : 20);
	f->setVerbose(feastVerbose);
	f->setCertify(feastCertify);
	f->setBlockZGate(feastBlockZGate);
	f->setRci(feastRci);
	f->setTraceStop(feastTraceStop); // Ladruno WP-203
      }
#ifdef _PARALLEL_INTERPRETERS
      else if (typeSolver == EigenSOE_TAGS_ArpackSOE) {
	// Ladruno ADR-1000 §31.5 (apeGmsh ADR 0077 F1): re-gate on REUSE.
	// The SOE is reused across `system` changes, so a deck that
	// switches between a serial system and Mumps between eigen calls
	// must re-gate the MP wiring here; setProcessID(-1) restores the
	// serial semantics (merge and lockstep guard go dormant).
	// NOTE (PR #668 review): that `else` is correct for a REPLICATED
	// deck on a serial system, but it is the old broken path on a
	// PARTITIONED deck with a non-Mumps distributed system
	// (DistributedProfileSPD, MPIDiagonal are also reachable here) —
	// recorded as a known scope hole in ADR-1000 §34.4.
	ArpackSOE *theArpSOE = (ArpackSOE *)theEigenSOE;
	if (theSOE != 0 &&
	    theSOE->getClassTag() == LinSOE_TAGS_MumpsParallelSOE) {
	  theArpSOE->setProcessID(OPS_rank);
	  theArpSOE->setChannels(numChannels, theChannels);
	} else {
	  theArpSOE->setProcessID(-1);
	}
      }
#endif
    }

	
    if (theEigenSOE == 0) {
                       
      if (typeSolver == EigenSOE_TAGS_SymBandEigenSOE) {
	SymBandEigenSolver *theEigenSolver = new SymBandEigenSolver(); 
	theEigenSOE = new SymBandEigenSOE(*theEigenSolver, *theAnalysisModel); 
	
      } else if (typeSolver == EigenSOE_TAGS_FullGenEigenSOE) {
	
	FullGenEigenSolver *theEigenSolver = new FullGenEigenSolver();
	theEigenSOE = new FullGenEigenSOE(*theEigenSolver, *theAnalysisModel);

#if defined(_PARALLEL_INTERPRETERS) && defined(_LADRUNO_CMS)
      } else if (typeSolver == EigenSOE_TAGS_LadrunoCMS) {

	LadrunoCMSEigenSolver *cmsSolver = new LadrunoCMSEigenSolver();
	theEigenSOE = new LadrunoCMSEigenSOE(*cmsSolver, cmsOptions);
#endif

      } else if (typeSolver == EigenSOE_TAGS_FeastEigenSOE) {

	// Ladruno ADR-43 (apeGmsh ADR 0077): band-targeted FEAST. Mirrors
	// OPS_eigenFeast; under _PARALLEL_INTERPRETERS (OpenSeesMP) the -rci
	// inner contour solve routes through the distributed dmumps kernel.
	FeastEigenSolver *theFeastSolver = new FeastEigenSolver();
	FeastEigenSOE *theFeastSOE = new FeastEigenSOE(*theFeastSolver);
	const double twoPi = 8.0 * atan(1.0);
	theFeastSOE->setBand((twoPi*feastFmin)*(twoPi*feastFmin),
			     (twoPi*feastFmax)*(twoPi*feastFmax));
	if (feastM0 > 0)        theFeastSOE->setSubspaceSize(feastM0);
	if (feastNq > 0)        theFeastSOE->setNumQuad(feastNq);
	if (feastTolExp > 0.0)  theFeastSOE->setTol(feastTolExp);
	if (feastMaxRefine > 0) theFeastSOE->setMaxRefine(feastMaxRefine);
	theFeastSOE->setVerbose(feastVerbose);
	theFeastSOE->setCertify(feastCertify);
	theFeastSOE->setBlockZGate(feastBlockZGate);
	theFeastSOE->setRci(feastRci);
	theFeastSOE->setTraceStop(feastTraceStop); // Ladruno WP-203
	theEigenSOE = theFeastSOE;

      } else {

	theEigenSOE = new ArpackSOE(shift);

#ifdef _PARALLEL_INTERPRETERS
	// Ladruno ADR-1000 §31.5 (apeGmsh ADR 0077 F1): vanilla MP `eigen`
	// left ArpackSOE at processID -1, so the M*v merge and the ido
	// lockstep guard in ArpackSolver stayed dormant -- on a partitioned
	// deck every rank ran a private Lanczos over global-K/local-M.
	// Wire the P0-star collectives ONLY when the analysis LinearSOE is
	// the distributed MUMPS SOE: with a serial system each rank already
	// holds the full replicated problem and the merge would sum np
	// copies of M*v.
	if (theSOE != 0 &&
	    theSOE->getClassTag() == LinSOE_TAGS_MumpsParallelSOE) {
	  ArpackSOE *theArpSOE = (ArpackSOE *)theEigenSOE;
	  theArpSOE->setProcessID(OPS_rank);
	  theArpSOE->setChannels(numChannels, theChannels);
	}
#endif

      }
      
      //
      // set the eigen soe in the system
      //

      if (theStaticAnalysis != 0) {
	theStaticAnalysis->setEigenSOE(*theEigenSOE);
      } else if (theTransientAnalysis != 0) {
	theTransientAnalysis->setEigenSOE(*theEigenSOE);
      }
 


#ifdef _PARALLEL_PROCESSING

      if (OPS_PARTITIONED == false && OPS_NUM_SUBDOMAINS > 1) {
	if (partitionModel(0) < 0) {
	  opserr << "WARNING before analysis; partition failed - too few elements\n";
	  OpenSeesExit(clientData, interp, argc, argv);
	  return TCL_ERROR;
	}
      }

      if (theStaticAnalysis != 0 || theTransientAnalysis != 0) {
	SubdomainIter &theSubdomains = theDomain.getSubdomains();
	Subdomain *theSub;
	while ((theSub = theSubdomains()) != 0) {
	  theSub->setAnalysisEigenSOE(*theEigenSOE);
	}
      }
#endif

    } // theEigenSOE != 0    


    int requiredDataSize = 40*numEigen;
    if (requiredDataSize > resDataSize) {
      if (resDataPtr != 0) {
	delete [] resDataPtr;
      }
      resDataPtr = new char[requiredDataSize];
      resDataSize = requiredDataSize;
    }
    
    for (int i=0; i<requiredDataSize; i++)
      resDataPtr[i] = '\n';
    
    int result = 0;

    if (theStaticAnalysis != 0) {
      result = theStaticAnalysis->eigen(numEigen, generalizedAlgo, findSmallest);      
    } else if (theTransientAnalysis != 0) {
      result = theTransientAnalysis->eigen(numEigen, generalizedAlgo, findSmallest);
    }

    // Ladruno ADR-43 (apeGmsh ADR 0077): FEAST — the band defines the count,
    // but the analysis loop ran with a requested cap. Trim the domain's
    // eigenvalue list to the found count (mirrors OpenSeesCommands::eigen) so
    // scripts and modalProperties see exactly the modes in the band; entries
    // beyond the found count are solver zeros, never real modes.
    if (result == 0 && theEigenSOE != 0 &&
	theEigenSOE->getClassTag() == EigenSOE_TAGS_FeastEigenSOE) {
      FeastEigenSOE *fsoe = static_cast<FeastEigenSOE *>(theEigenSOE);
      const int mFound = fsoe->getNumFoundModes();
      if (mFound < numEigen) {
	// WP-203: trims the node eigenvectors too (modalProperties abort)
	FeastEigenSOE::trimDomainModes(theDomain, mFound);
	numEigen = mFound;
      }
    }

    if (result == 0) {
      //      char *eigenvalueS = new char[15 * numEigen];
      const Vector &eigenvalues = theDomain.getEigenvalues();
      int cnt = 0;
      for (int i=0; i<numEigen; i++) {
	cnt += sprintf(&resDataPtr[cnt], "%35.20f  ", eigenvalues[i]);
      }
      // Ladruno ADR-43: terminate even when ZERO modes printed (an empty
      // FEAST band trims numEigen to 0 — the loop then never runs and the
      // '\n'-prefilled buffer has no NUL, so Tcl_SetResult reads past it
      // into heap garbage). A no-op overwrite for every non-empty case.
      resDataPtr[cnt] = '\0';

      Tcl_SetResult(interp, resDataPtr, TCL_STATIC);
    }

    // Ladruno ADR-43: a FEAST failure (including a -certify Sturm/inertia
    // REFUSE) must stop the deck — mirroring OPS_eigenFeast's "analysis
    // failed" error. Upstream classic swallows ARPACK failures (falls
    // through to TCL_OK); that behavior is kept byte-identical for the
    // non-FEAST solvers.
    if (result != 0 && typeSolver == EigenSOE_TAGS_LadrunoCMS) {
      opserr << "WARNING eigen -ladrunoCMS: analysis failed\n";
      return TCL_ERROR;
    }
    if (result != 0 && typeSolver == EigenSOE_TAGS_FeastEigenSOE) {
      opserr << "WARNING eigen -feast: analysis failed\n";
      return TCL_ERROR;
    }

    return TCL_OK;
}

// Ladruno (relativeMassDamping): classic-Tcl bridge, as modalProperties
int
relativeMassDampingCmd(ClientData clientData, Tcl_Interp* interp, int argc, TCL_Char** argv)
{
    OPS_ResetInputNoBuilder(clientData, interp, 1, argc, argv, &theDomain);
    if (OPS_RelativeMassDamping() < 0)
	    return TCL_ERROR;
    return TCL_OK;
}

int
modalProperties(ClientData clientData, Tcl_Interp* interp, int argc, TCL_Char** argv)
{
    OPS_ResetInputNoBuilder(clientData, interp, 1, argc, argv, &theDomain);
    if (OPS_DomainModalProperties() < 0)
	    return TCL_ERROR;
    return TCL_OK;
}

int
responseSpectrumAnalysis(ClientData clientData, Tcl_Interp* interp, int argc, TCL_Char** argv)
{
    OPS_ResetInputNoBuilder(clientData, interp, 1, argc, argv, &theDomain);
    if (OPS_ResponseSpectrumAnalysis() < 0)
	    return TCL_ERROR;
    return TCL_OK;
}

// Ladruno (ADR 44): classic-Tcl bridges for the modal-response family. Each
// mirrors responseSpectrumAnalysis exactly — OPS_ResetInputNoBuilder plumbs the
// argv into the elementAPI arg cursor (and pins the static theInterp), then the
// OPS_* entry point parses/runs. The frequency-domain commands publish their
// {f, ...} result table via OPS_SetDoubleListsOutput, whose classic-Tcl backend
// (elementAPI_TCL.cpp) calls Tcl_SetObjResult(theInterp, ...) — so the returned
// list IS delivered to the interpreter here, just as `-out` writes the file.
int
modalResponseHistory(ClientData clientData, Tcl_Interp* interp, int argc, TCL_Char** argv)
{
    OPS_ResetInputNoBuilder(clientData, interp, 1, argc, argv, &theDomain);
    if (OPS_LadrunoModalResponseHistory() < 0)
	    return TCL_ERROR;
    return TCL_OK;
}

int
frequencyResponse(ClientData clientData, Tcl_Interp* interp, int argc, TCL_Char** argv)
{
    OPS_ResetInputNoBuilder(clientData, interp, 1, argc, argv, &theDomain);
    if (OPS_LadrunoFrequencyResponse() < 0)
	    return TCL_ERROR;
    return TCL_OK;
}

int
steadyStateDynamics(ClientData clientData, Tcl_Interp* interp, int argc, TCL_Char** argv)
{
    OPS_ResetInputNoBuilder(clientData, interp, 1, argc, argv, &theDomain);
    if (OPS_LadrunoSteadyStateDynamics() < 0)
	    return TCL_ERROR;
    return TCL_OK;
}

int
randomResponse(ClientData clientData, Tcl_Interp* interp, int argc, TCL_Char** argv)
{
    OPS_ResetInputNoBuilder(clientData, interp, 1, argc, argv, &theDomain);
    if (OPS_LadrunoRandomResponse() < 0)
	    return TCL_ERROR;
    return TCL_OK;
}

// Ladruno WP-213: residualModes, the same OPS_ResetInputNoBuilder bridge.
int
residualModes(ClientData clientData, Tcl_Interp* interp, int argc, TCL_Char** argv)
{
    OPS_ResetInputNoBuilder(clientData, interp, 1, argc, argv, &theDomain);
    if (OPS_LadrunoResidualModes() < 0)
	    return TCL_ERROR;
    return TCL_OK;
}

// Ladruno WP-215: ritzVectors, the same OPS_ResetInputNoBuilder bridge.
int
ritzVectors(ClientData clientData, Tcl_Interp* interp, int argc, TCL_Char** argv)
{
    OPS_ResetInputNoBuilder(clientData, interp, 1, argc, argv, &theDomain);
    if (OPS_LadrunoRitzVectors() < 0)
	    return TCL_ERROR;
    return TCL_OK;
}

// Ladruno WP-216: responseSpectrumPerMode, the same OPS_ResetInputNoBuilder bridge.
int
responseSpectrumPerMode(ClientData clientData, Tcl_Interp* interp, int argc, TCL_Char** argv)
{
    OPS_ResetInputNoBuilder(clientData, interp, 1, argc, argv, &theDomain);
    if (OPS_LadrunoResponseSpectrumPerMode() < 0)
	    return TCL_ERROR;
    return TCL_OK;
}

// Ladruno (ADR-78 P0.5): classic-Tcl bridges for the contact family. Each is the
// same two-line shape as responseSpectrumAnalysis / the ADR-44 modal bridges
// above — OPS_ResetInputNoBuilder plumbs argv into the elementAPI arg cursor
// (skipping argv[0], the command name) and pins the static theDomain/theInterp,
// then the shared OPS_* entry point parses and acts. The query commands publish
// through OPS_SetIntOutput / OPS_SetDoubleOutput, whose classic-Tcl backend
// (elementAPI_TCL.cpp) appends to the interpreter result, so their return values
// reach .tcl exactly as they do under the Python/DL engine.
//
// Registering the whole family, not just the three definition verbs: the ALM
// workflow (`ladrunoBeginAugment` / `ladrunoMortarPenetration` /
// `ladrunoEndAugment`) is how a mortar contact is actually driven, so a deck
// that could DEFINE a contact but not augment it would be a trap.
int
ladrunoContactSurface(ClientData clientData, Tcl_Interp* interp, int argc, TCL_Char** argv)
{
    OPS_ResetInputNoBuilder(clientData, interp, 1, argc, argv, &theDomain);
    if (OPS_LadrunoContactSurface() < 0)
	    return TCL_ERROR;
    return TCL_OK;
}

int
ladrunoContact(ClientData clientData, Tcl_Interp* interp, int argc, TCL_Char** argv)
{
    OPS_ResetInputNoBuilder(clientData, interp, 1, argc, argv, &theDomain);
    if (OPS_LadrunoContact() < 0)
	    return TCL_ERROR;
    return TCL_OK;
}

int
ladrunoContactPlane(ClientData clientData, Tcl_Interp* interp, int argc, TCL_Char** argv)
{
    OPS_ResetInputNoBuilder(clientData, interp, 1, argc, argv, &theDomain);
    if (OPS_LadrunoContactPlane() < 0)
	    return TCL_ERROR;
    return TCL_OK;
}

int
ladrunoContactInfo(ClientData clientData, Tcl_Interp* interp, int argc, TCL_Char** argv)
{
    OPS_ResetInputNoBuilder(clientData, interp, 1, argc, argv, &theDomain);
    if (OPS_LadrunoContactInfo() < 0)
	    return TCL_ERROR;
    return TCL_OK;
}

int
ladrunoContactForce(ClientData clientData, Tcl_Interp* interp, int argc, TCL_Char** argv)
{
    OPS_ResetInputNoBuilder(clientData, interp, 1, argc, argv, &theDomain);
    if (OPS_LadrunoContactForce() < 0)
	    return TCL_ERROR;
    return TCL_OK;
}

// Ladruno #1227: ladrunoNtsOwner contactTag slaveTag -> {committedSeg trialSeg}
int
ladrunoNtsOwner(ClientData clientData, Tcl_Interp* interp, int argc, TCL_Char** argv)
{
    OPS_ResetInputNoBuilder(clientData, interp, 1, argc, argv, &theDomain);
    if (OPS_LadrunoNtsOwner() < 0)
	    return TCL_ERROR;
    return TCL_OK;
}

// Ladruno WP-274: contactTangent. OPS_GetAnalysisModel / OPS_GetStaticIntegrator resolve to
// this engine's own state through elementAPI_TCL.cpp, so the shared OPS_ form serves here.
int
ladrunoContactTangent(ClientData clientData, Tcl_Interp* interp, int argc, TCL_Char** argv)
{
#ifdef _PARALLEL_PROCESSING
    // Ladruno WP-274 (owner, 2026-11-30): OpenSeesSP is not a supported build. Refused.
    opserr << "WARNING contactTangent: the WP-274 tangent switch is not supported under "
              "OpenSeesSP; use OpenSees or OpenSeesMP\n";
    return TCL_ERROR;
#endif
    OPS_ResetInputNoBuilder(clientData, interp, 1, argc, argv, &theDomain);
    if (OPS_LadrunoContactTangent() < 0)
	    return TCL_ERROR;
    return TCL_OK;
}

int
ladrunoMortarPenetration(ClientData clientData, Tcl_Interp* interp, int argc, TCL_Char** argv)
{
    OPS_ResetInputNoBuilder(clientData, interp, 1, argc, argv, &theDomain);
    if (OPS_LadrunoMortarPenetration() < 0)
	    return TCL_ERROR;
    return TCL_OK;
}

int
ladrunoMortarTieResidual(ClientData clientData, Tcl_Interp* interp, int argc, TCL_Char** argv)
{
    OPS_ResetInputNoBuilder(clientData, interp, 1, argc, argv, &theDomain);
    if (OPS_LadrunoMortarTieResidual() < 0)
	    return TCL_ERROR;
    return TCL_OK;
}

int
ladrunoEdgePenetration(ClientData clientData, Tcl_Interp* interp, int argc, TCL_Char** argv)
{
    OPS_ResetInputNoBuilder(clientData, interp, 1, argc, argv, &theDomain);
    if (OPS_LadrunoEdgePenetration() < 0)
	    return TCL_ERROR;
    return TCL_OK;
}

int
ladrunoBeginAugment(ClientData clientData, Tcl_Interp* interp, int argc, TCL_Char** argv)
{
    OPS_ResetInputNoBuilder(clientData, interp, 1, argc, argv, &theDomain);
    if (OPS_LadrunoBeginAugment() < 0)
	    return TCL_ERROR;
    return TCL_OK;
}

int
ladrunoEndAugment(ClientData clientData, Tcl_Interp* interp, int argc, TCL_Char** argv)
{
    OPS_ResetInputNoBuilder(clientData, interp, 1, argc, argv, &theDomain);
    if (OPS_LadrunoEndAugment() < 0)
	    return TCL_ERROR;
    return TCL_OK;
}

// Ladruno (#729): classic-Tcl bridges for the two solver-state query commands.
// Same OPS_ResetInputNoBuilder shape as the contact family above — so the
// subcommand string and any value argument come off the elementAPI cursor, and
// OPS_SetDoubleOutput publishes through elementAPI_TCL.cpp into the interpreter
// result exactly as under the Python/DL engine.
//
// The ONE difference is deliberate and load-bearing: these pass THIS engine's
// integrator globals into the shared dispatch. The no-arg OPS_Ladruno*Cmd() forms
// read the `cmds` singleton, which classic Tcl never constructs, so they would
// return 0 (success) having written nothing — a command that exists and silently
// answers nothing. A swapped-in no-arg call compiles and links, so this cannot be
// left to the compiler; it is covered by tests/tcl/ladruno_solver_queries.tcl,
// which fails on an EMPTY result and not merely on a Tcl error.
int
ladrunoArcLength(ClientData clientData, Tcl_Interp* interp, int argc, TCL_Char** argv)
{
    OPS_ResetInputNoBuilder(clientData, interp, 1, argc, argv, &theDomain);
    if (Ladruno::arcLengthCommand(theStaticIntegrator) < 0)
	    return TCL_ERROR;
    return TCL_OK;
}

int
ladrunoDR(ClientData clientData, Tcl_Interp* interp, int argc, TCL_Char** argv)
{
    OPS_ResetInputNoBuilder(clientData, interp, 1, argc, argv, &theDomain);
    if (Ladruno::drCommand(theTransientIntegrator) < 0)
	    return TCL_ERROR;
    return TCL_OK;
}

// Ladruno WP-221: classic Tcl owns its systems in the file-scope `theSOE` /
// `theEigenSOE`.
int
ladrunoSymmetryGuard(ClientData clientData, Tcl_Interp* interp, int argc, TCL_Char** argv)
{
    OPS_ResetInputNoBuilder(clientData, interp, 1, argc, argv, &theDomain);
    if (Ladruno::symmetryGuardCommand(theSOE, theEigenSOE) < 0)
	    return TCL_ERROR;
    return TCL_OK;
}

// Ladruno WP-296 (ADR-296): classic-Tcl twin of OPS_LadrunoActivate. The
// shared core returns its answer; it is set here AFTER the core ran, because a
// failed Tcl_GetInt probe (the `-range` keyword) leaves an error string in the
// interpreter result.
int
ladrunoActivate(ClientData clientData, Tcl_Interp* interp, int argc, TCL_Char** argv)
{
    OPS_ResetInputNoBuilder(clientData, interp, 1, argc, argv, &theDomain);
    int result = 0;
    const int rc = Ladruno::activateCommand(&theDomain, result);
    Tcl_ResetResult(interp);
    if (rc < 0)
	    return TCL_ERROR;
    Tcl_SetObjResult(interp, Tcl_NewIntObj(result));
    return TCL_OK;
}

int 
videoPlayer(ClientData clientData, Tcl_Interp *interp, int argc, 
	    TCL_Char **argv)
{
    // make sure at least one other argument to contain type of system
    if (argc < 5) {
	opserr << "WARNING want - video -window windowTitle? -file fileName?\n";
	return TCL_ERROR;
    }    

    TCL_Char *wTitle =0;
    TCL_Char *fName = 0;
    TCL_Char *imageName = 0;
    TCL_Char *offsetName = 0;

    int endMarker = 1;
    while (endMarker < (argc-1)) {
      if (strcmp(argv[endMarker],"-window") == 0) {
	wTitle = argv[endMarker+1];
	endMarker+=2;
      } else if (strcmp(argv[endMarker],"-file") == 0) {
	fName = argv[endMarker+1];
	endMarker+=2;
      } else if (strcmp(argv[endMarker],"-image") == 0) {
	imageName = argv[endMarker+1];
	endMarker += 2;
      } else if (strcmp(argv[endMarker],"-offset") == 0) {
	offsetName = argv[endMarker+1];
	endMarker += 2;
      }
      else {
	opserr << "WARNING unknown " << argv[endMarker] << 
	  " want - video -window windowTitle? -file fileName?\n";
				
	return TCL_ERROR;
      }
    }


#ifdef _NOGRAPHICS

#else    
    if (wTitle != 0 && fName != 0) {
      // delete the old video player if one exists
      if (theTclVideoPlayer != 0)
	delete theTclVideoPlayer;

      // create a new player
      theTclVideoPlayer = new TclVideoPlayer(wTitle, fName, imageName, interp, offsetName);
    }
    else
      return TCL_ERROR;
#endif
    return TCL_OK;
}


extern bool OPS_removeTimeSeries(int tag);

int 
removeObject(ClientData clientData, Tcl_Interp *interp, int argc, 
	     TCL_Char **argv)
{
  // make sure at least one other argument to contain type of system
  if (argc < 2) {
    opserr << "WARNING want - remove objectType?\n";
    return TCL_ERROR;
  }    
  
  int tag;
  if ((strcmp(argv[1],"element") == 0) || (strcmp(argv[1],"ele") == 0)) {
    if (argc < 3) {
      opserr << "WARNING want - remove element eleTag?\n";
      return TCL_ERROR;
    }    
    
    if (Tcl_GetInt(interp, argv[2], &tag) != TCL_OK) {
      opserr << "WARNING remove element tag? failed to read tag: " << argv[2] << endln;
      return TCL_ERROR;
    }      
    Element *theEle = theDomain.removeElement(tag);
    if (theEle != 0) {
      // we also have to remove any elemental loads from the domain
      LoadPatternIter &theLoadPatterns = theDomain.getLoadPatterns();
      LoadPattern *thePattern;
      
      // go through all load patterns
      while ((thePattern = theLoadPatterns()) != 0) {
	ElementalLoadIter theEleLoads = thePattern->getElementalLoads();
	ElementalLoad *theLoad;
	
	// go through all elemental loads in the pattern
	while ((theLoad = theEleLoads()) != 0) {
	  
	  // remove & destroy elemental from elemental load if there
	  // note - if last element in load, remove the load and delete it
	  
	  /* *****************
	     int numLoadsLeft = theLoad->removeElement(tag);
	     if (numLoadsLeft == 0) {
	     thePattern->removeElementalLoad(theLoad->getTag());
	     delete theLoad;
	     }
	  *********************/
	}
      }
      
      // finally invoke the destructor on the element
      delete theEle;
    }
  }
  
  else if (strcmp(argv[1],"loadPattern") == 0 || strcmp(argv[1],"pattern") == 0) {
    if (argc < 3) {
      opserr << "WARNING want - remove loadPattern patternTag?\n";
      return TCL_ERROR;
    }    
    if (Tcl_GetInt(interp, argv[2], &tag) != TCL_OK) {
	opserr << "WARNING remove loadPattern tag? failed to read tag: " << argv[2] << endln;
	return TCL_ERROR;
    }      
    LoadPattern *thePattern = theDomain.removeLoadPattern(tag);
    if (thePattern != 0) {
      thePattern->clearAll();
      delete thePattern;
    }
  }

  else if ((strcmp(argv[1],"TimeSeries") == 0) ||
	   (strcmp(argv[1],"timeSeries") == 0)) {
    if (argc < 3) {
      opserr << "WARNING want - remove loadPattern patternTag?\n";
      return TCL_ERROR;
    }    
    if (Tcl_GetInt(interp, argv[2], &tag) != TCL_OK) {
	opserr << "WARNING remove loadPattern tag? failed to read tag: " << argv[2] << endln;
	return TCL_ERROR;
    }      
    bool ok =  OPS_removeTimeSeries(tag);
    if (ok == true)
      return TCL_OK;
    else
      return TCL_ERROR;
  }
  
  else if (strcmp(argv[1],"parameter") == 0) {
    if (argc < 3) {
      opserr << "WARNING want - remove parameter paramTag?\n";
      return TCL_ERROR;
    }    
    if (Tcl_GetInt(interp, argv[2], &tag) != TCL_OK) {
      opserr << "WARNING remove parameter tag? failed to read tag: " << argv[2] << endln;
      return TCL_ERROR;
    }      
    Parameter *theParameter = theDomain.removeParameter(tag);
    if (theParameter != 0) {
      delete theParameter;
    }
  }
  
  else if (strcmp(argv[1],"node") == 0) {
    if (argc < 3) {
      opserr << "WARNING want - remove node nodeTag?\n";
      return TCL_ERROR;
    }    
    if (Tcl_GetInt(interp, argv[2], &tag) != TCL_OK) {
      opserr << "WARNING remove node tag? failed to read tag: " << argv[2] << endln;
      return TCL_ERROR;
    }      
    Node *theNode = theDomain.removeNode(tag);
    if (theNode != 0) {
      delete theNode;
    }
    Pressure_Constraint* thePC = theDomain.removePressure_Constraint(tag);
    if(thePC != 0) {
        delete thePC;
    }
  }
  
  
  else if (strcmp(argv[1],"recorders") == 0) {
    theDomain.removeRecorders();
  }
  
  else if ((strcmp(argv[1],"recorder") == 0)) {
    if (argc < 3) {
      opserr << "WARNING want - remove recorder recorderTag?\n";
      return TCL_ERROR;
    }    
    
    if (Tcl_GetInt(interp, argv[2], &tag) != TCL_OK) {
      opserr << "WARNING remove recorder tag? failed to read tag: " << argv[2] << endln;
      return TCL_ERROR;
    }      
    return theDomain.removeRecorder(tag);
  }

  else if ((strcmp(argv[1],"timeSeries") == 0)) {
    if (argc < 3) {
      opserr << "WARNING want - remove timeSeries $tag\n";
      return TCL_ERROR;
    }    
    
    if (Tcl_GetInt(interp, argv[2], &tag) != TCL_OK) {
      opserr << "WARNING remove timeSeries tag? failed to read tag: " << argv[2] << endln;
      return TCL_ERROR;
    }      
    return OPS_removeTimeSeries(tag);
  }
  
  
  else if ((strcmp(argv[1],"SPconstraint") == 0) || (strcmp(argv[1],"sp") == 0)) {
    if (argc < 3) {
      opserr << "WARNING want - remove SPconstraint spTag? -or- remove SPconstraint nodeTag? dofTag? <patternTag?>\n";
      return TCL_ERROR;
    }    
    if (argc == 3) {
      if (Tcl_GetInt(interp, argv[2], &tag) != TCL_OK) {
	opserr << "WARNING remove sp tag? failed to read tag: " << argv[2] << endln;
	return TCL_ERROR;
      }      

      SP_Constraint *theSPconstraint = theDomain.removeSP_Constraint(tag);
      if (theSPconstraint != 0) {
	delete theSPconstraint;
      }
    } else {
      int nodeTag, dofTag;
      int patternTag = -1;
      
      if (Tcl_GetInt(interp, argv[2], &nodeTag) != TCL_OK) {
	opserr << "WARNING remove sp tag? failed to read node tag: " << argv[2] << endln;
	return TCL_ERROR;
      }      
      if (Tcl_GetInt(interp, argv[3], &dofTag) != TCL_OK) {
	opserr << "WARNING remove sp tag? failed to read dof tag: " << argv[3] << endln;
	return TCL_ERROR;
      }      
      
      if (argc == 5) {
	if (Tcl_GetInt(interp, argv[4], &patternTag) != TCL_OK) {
	  opserr << "WARNING remove sp tag? failed to read pattern tag: " << argv[4] << endln;
	  return TCL_ERROR;
	}      
	
      }
      dofTag--;  // one for C++ indexing of dof
      
      theDomain.removeSP_Constraint(nodeTag, dofTag, patternTag);
      
      return TCL_OK;
    }
  }

  else if ((strcmp(argv[1],"MPconstraint") == 0) || (strcmp(argv[1],"mp") == 0)) {
    if (argc < 3) {
      opserr << "WARNING want - remove MPconstraint nNodeTag? -or- remove MPconstraint -tag mpTag\n";
      return TCL_ERROR;
    }    
    int nodTag = 0;
    if (argc == 3) {
      if (Tcl_GetInt(interp, argv[2], &nodTag) != TCL_OK) {
	opserr << "WARNING remove mp nodeTag? failed to read nodeTag: " << argv[2] << endln;
	return TCL_ERROR;
      }      
      
      theDomain.removeMP_Constraints(nodTag);
      return TCL_OK;
    }
    if (strcmp(argv[2],"-tag") == 0 && argc > 3) {
      if (Tcl_GetInt(interp, argv[3], &nodTag) != TCL_OK) {
	opserr << "WARNING remove mp -tag mpTag? failed to read mpTag: " << argv[3] << endln;
	return TCL_ERROR;
      }      
      
      theDomain.removeMP_Constraint(nodTag);
      return TCL_OK;
    }
  }

#ifdef _RELIABILITY
// AddingSensitivity:BEGIN ///////////////////////////////////////
    else if (strcmp(argv[1],"randomVariable") == 0) {
		int rvTag;
		if (Tcl_GetInt(interp, argv[2], &rvTag) != TCL_OK) {
			opserr << "WARNING invalid input: rvTag \n";
			return TCL_ERROR;
		}
		ReliabilityDomain *theReliabilityDomain = theReliabilityBuilder->getReliabilityDomain();
		theReliabilityDomain->removeRandomVariable(rvTag);
	}
    else if (strcmp(argv[1],"performanceFunction") == 0) {
		int lsfTag;
		if (Tcl_GetInt(interp, argv[2], &lsfTag) != TCL_OK) {
			opserr << "WARNING invalid input: lsfTag \n";
			return TCL_ERROR;
		}
		ReliabilityDomain *theReliabilityDomain = theReliabilityBuilder->getReliabilityDomain();
		theReliabilityDomain->removeLimitStateFunction(lsfTag);
	}
	else if (strcmp(argv[1],"cutset") == 0) {
		int cutTag;
		if (Tcl_GetInt(interp, argv[2], &cutTag) != TCL_OK) {
			opserr << "WARNING invalid input: cutTag \n";
			return TCL_ERROR;
		}
		ReliabilityDomain *theReliabilityDomain = theReliabilityBuilder->getReliabilityDomain();
		theReliabilityDomain->removeCutset(cutTag);
	}
    else if (strcmp(argv[1],"sensitivityAlgorithm") == 0) {
		if (theSensitivityAlgorithm != 0) {
		    //theStaticAnalysis->setSensitivityAlgorithm(0);
			theSensitivityAlgorithm = 0;
			theSensitivityIntegrator = 0;
		}
	}
// AddingSensitivity:END ///////////////////////////////////////
#endif

    else
      opserr << "WARNING remove " << argv[1] << " not supported" << endln;

    return TCL_OK;
}


int
getCTestNorms(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  if (theTest != 0) {
    const Vector &data = theTest->getNorms();
      
    char buffer [40];
    int size = data.Size();
    for (int i=0; i<size; i++) {
      sprintf(buffer,"%35.20e",data(i));
      Tcl_AppendResult(interp, buffer, NULL);
    }
	
    return TCL_OK;
  } 

  opserr << "ERROR testNorms - no convergence test!\n";
  return TCL_ERROR;
}

int
getCTestIter(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  if (theTest != 0) {
    int res = theTest->getNumTests();
  
    char buffer [10];
    sprintf(buffer,"%d",res);
    Tcl_AppendResult(interp, buffer, NULL);

    return TCL_OK;
  }

  opserr << "ERROR testIter - no convergence test!\n";
  return TCL_ERROR;
}

int 
nodeDisp(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
    // make sure at least one other argument to contain type of system
    if (argc < 2) {
	opserr << "WARNING want - nodeDisp nodeTag? <dof?>\n";
	return TCL_ERROR;
   }    

    int tag;
    int dof = -1;

    if (Tcl_GetInt(interp, argv[1], &tag) != TCL_OK) {
	opserr << "WARNING nodeDisp nodeTag? dof? - could not read nodeTag? \n";
	return TCL_ERROR;	        
    } 

    if (argc > 2) {
      if (Tcl_GetInt(interp, argv[2], &dof) != TCL_OK) {
	opserr << "WARNING nodeDisp nodeTag? dof? - could not read dof? \n";
	return TCL_ERROR;	        
      }   
    }     
    
    dof--;

    const Vector *nodalResponse = theDomain.getNodeResponse(tag, Disp);

    if (nodalResponse == 0)
      return TCL_ERROR;

    int size = nodalResponse->Size();

    if (dof >= 0) {

      if (dof >= size) {
	opserr << "WARNING nodeDisp nodeTag? dof? - dofTag? too large\n";
	return TCL_ERROR;
      }
      
      double value = (*nodalResponse)(dof);
      
      // now we copy the value to the tcl string that is returned

      char buffer [40];
      sprintf(buffer,"%35.20f", value);
      Tcl_SetResult(interp, buffer, TCL_VOLATILE);
      //  sprintf(interp->result,"%35.20f ",value);
    } else {
      char buffer [40];
      for (int i=0; i<size; i++) {
	sprintf(buffer,"%35.20f",(*nodalResponse)(i));
	Tcl_AppendResult(interp, buffer, NULL);
      }
    }	
	
    return TCL_OK;
}

int 
nodeReaction(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
    // make sure at least one other argument to contain type of system
    if (argc < 2) {
	opserr << "WARNING want - nodeReaction nodeTag? <dof?>\n";
	return TCL_ERROR;
   }    

    int tag;
    int dof = -1;

    if (Tcl_GetInt(interp, argv[1], &tag) != TCL_OK) {
	opserr << "WARNING nodeReaction nodeTag? dof? - could not read nodeTag? \n";
	return TCL_ERROR;	        
    } 

    if (argc > 2) {
      if (Tcl_GetInt(interp, argv[2], &dof) != TCL_OK) {
	opserr << "WARNING nodeReaction nodeTag? dof? - could not read dof? \n";
	return TCL_ERROR;	        
      }   
    }     
    
    dof--;

    const Vector *nodalResponse = theDomain.getNodeResponse(tag, Reaction);

    if (nodalResponse == 0)
      return TCL_ERROR;

    int size = nodalResponse->Size();

    if (dof >= 0) {

      if (dof >= size) {
	opserr << "WARNING nodeReaction nodeTag? dof? - dofTag? too large\n";
	return TCL_ERROR;
      }
      
      double value = (*nodalResponse)(dof);
      
      // now we copy the value to the tcl string that is returned

      char buffer [40];
      sprintf(buffer,"%35.20f", value);
      Tcl_SetResult(interp, buffer, TCL_VOLATILE);
      //      sprintf(interp->result,"%35.20f ",value);
    } else {
      char buffer [40];
      for (int i=0; i<size; i++) {
	sprintf(buffer,"%35.20f",(*nodalResponse)(i));
	Tcl_AppendResult(interp, buffer, NULL);
      }
    }	
	
    return TCL_OK;
}

int 
nodeUnbalance(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
    // make sure at least one other argument to contain type of system
    if (argc < 2) {
	opserr << "WARNING want - nodeUnbalance nodeTag? <dof?>\n";
	return TCL_ERROR;
   }    

    int tag;
    int dof = -1;

    if (Tcl_GetInt(interp, argv[1], &tag) != TCL_OK) {
	opserr << "WARNING nodeUnbalance nodeTag? dof? - could not read nodeTag? \n";
	return TCL_ERROR;	        
    } 

    if (argc > 2) {
      if (Tcl_GetInt(interp, argv[2], &dof) != TCL_OK) {
	opserr << "WARNING nodeUnbalance nodeTag? dof? - could not read dof? \n";
	return TCL_ERROR;	        
      }   
    }     
    
    dof--;

    const Vector *nodalResponse = theDomain.getNodeResponse(tag, Unbalance);

    if (nodalResponse == 0)
      return TCL_ERROR;

    int size = nodalResponse->Size();

    if (dof >= 0) {

      if (dof >= size) {
	opserr << "WARNING nodeUnbalance nodeTag? dof? - dofTag? too large\n";
	return TCL_ERROR;
      }
      
      double value = (*nodalResponse)(dof);
      
      // now we copy the value to the tcl string that is returned
      //      sprintf(interp->result,"%35.20f ",value);

      char buffer [40];
      sprintf(buffer,"%35.20f", value);
      Tcl_SetResult(interp, buffer, TCL_VOLATILE);
    } else {
      char buffer [40];
      for (int i=0; i<size; i++) {
	sprintf(buffer,"%35.20f",(*nodalResponse)(i));
	Tcl_AppendResult(interp, buffer, NULL);
      }
    }	
	
    return TCL_OK;
}

int 
nodeEigenvector(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
    // make sure at least one other argument to contain type of system
    if (argc < 3) {
	opserr << "WARNING want - nodeEigenVector nodeTag? eigenVector? <dof?>\n";
	return TCL_ERROR;
   }    

    int tag;
    int eigenvector = 0;
    int dof = -1;

    if (Tcl_GetInt(interp, argv[1], &tag) != TCL_OK) {
	opserr << "WARNING nodeEigenvector nodeTag? dof? - could not read nodeTag? \n";
	return TCL_ERROR;	        
    } 

    if (Tcl_GetInt(interp, argv[2], &eigenvector) != TCL_OK) {
	opserr << "WARNING nodeEigenvector nodeTag? dof? - could not read dof? \n";
	return TCL_ERROR;	        
    }        

    if (argc > 3) {
      if (Tcl_GetInt(interp, argv[3], &dof) != TCL_OK) {
	opserr << "WARNING nodeEigenvector nodeTag? dof? - could not read dof? \n";
	return TCL_ERROR;	        
      }   
    }     
    
    dof--; eigenvector--;
    Node *theNode = theDomain.getNode(tag);
    const Matrix &theEigenvectors = theNode->getEigenvectors();

    int size = theEigenvectors.noRows();
    int numEigen = theEigenvectors.noCols();

    if (eigenvector < 0 || eigenvector >= numEigen) {
	opserr << "WARNING nodeEigenvector nodeTag? dof? - eigenvecor too large\n";
	return TCL_ERROR;
    }

    if (dof >= 0) {
      if (dof >= size) {
	opserr << "WARNING nodeEigenvector nodeTag? dof? - dofTag? too large\n";
	return TCL_ERROR;
      }

      double value = theEigenvectors(dof, eigenvector);      
      // now we copy the value to the tcl string that is returned
      //      sprintf(interp->result,"%35.20f ",value);
      char buffer [40];
      sprintf(buffer,"%35.20f", value);
      Tcl_SetResult(interp, buffer, TCL_VOLATILE);
    } else {

      char buffer [40];
      for (int i=0; i<size; i++) {
	double value = theEigenvectors(i, eigenvector);      
	sprintf(buffer,"%35.20f", value);
	Tcl_AppendResult(interp, buffer, NULL);
      }
    }	

    return TCL_OK;
}



int 
eleForce(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
    // make sure at least one other argument to contain type of system
    if (argc < 2) {
	opserr << "WARNING want - eleForce eleTag? <dof?>\n";
	return TCL_ERROR;
   }    

    int tag;
    int dof = -1;

    if (Tcl_GetInt(interp, argv[1], &tag) != TCL_OK) {
	opserr << "WARNING eleForce eleTag? dof? - could not read nodeTag? \n";
	return TCL_ERROR;	        
    }    

    if (argc > 2) {
      if (Tcl_GetInt(interp, argv[2], &dof) != TCL_OK) {
	opserr << "WARNING eleForce eleTag? dof? - could not read dof? \n";
	return TCL_ERROR;	        
      }   
    }     
    
    dof--;

    /*
    Element *theEle = theDomain.getElement(tag);
    if (theEle == 0)
      return TCL_ERROR;
    
    const Vector &force = theEle->getResistingForce();
    */

    const char *myArgv[1];
    char myArgv0[8]; 
    strcpy(myArgv0,"forces");
    myArgv[0] = myArgv0;

    const Vector *force = theDomain.getElementResponse(tag, &myArgv[0], 1);
    if (force != 0) {
      int size = force->Size();
      
      if (dof >= 0) {
	
	if (size < dof)
	  return TCL_ERROR;
	
	double value = (*force)(dof);
	
	// now we copy the value to the tcl string that is returned
	//	sprintf(interp->result,"%35.20f",value);

	char buffer [40];
	sprintf(buffer,"%35.20f", value);
	Tcl_SetResult(interp, buffer, TCL_VOLATILE);	

      } else {
	char buffer[40];
	for (int i=0; i<size; i++) {
	  sprintf(buffer,"%35.20f",(*force)(i));
	  Tcl_AppendResult(interp, buffer, NULL);
	}
      }
    }

    return TCL_OK;
}

int 
localForce(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
    // make sure at least one other argument to contain type of system
    if (argc < 2) {
	opserr << "WARNING want - localForce eleTag? <dof?>\n";
	return TCL_ERROR;
   }    

    int tag;
    int dof = -1;

    if (Tcl_GetInt(interp, argv[1], &tag) != TCL_OK) {
	opserr << "WARNING localForce eleTag? dof? - could not read eleTag? \n";
	return TCL_ERROR;	        
    }    

    if (argc > 2) {
      if (Tcl_GetInt(interp, argv[2], &dof) != TCL_OK) {
	opserr << "WARNING localForce eleTag? dof? - could not read dof? \n";
	return TCL_ERROR;	        
      }   
    }     
    
    dof--;

    /*
    Element *theEle = theDomain.getElement(tag);
    if (theEle == 0)
      return TCL_ERROR;
    
    const Vector &force = theEle->getResistingForce();
    */

    const char *myArgv[1];
    char myArgv0[80]; 
    strcpy(myArgv0,"localForces");
    myArgv[0] = myArgv0;

    const Vector *force = theDomain.getElementResponse(tag, &myArgv[0], 1);
    if (force != 0) {
      int size = force->Size();
      
      if (dof >= 0) {
	
	if (size < dof)
	  return TCL_ERROR;
	
	double value = (*force)(dof);
	
	// now we copy the value to the tcl string that is returned
	//	sprintf(interp->result,"%35.20f",value);

	char buffer [40];
	sprintf(buffer,"%35.20f", value);
	Tcl_SetResult(interp, buffer, TCL_VOLATILE);
	
      } else {
	char buffer[40];
	for (int i=0; i<size; i++) {
	  sprintf(buffer,"%35.20f",(*force)(i));
	  Tcl_AppendResult(interp, buffer, NULL);
	}
      }
    }

    return TCL_OK;
}

int 
eleDynamicalForce(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
    // make sure at least one other argument to contain type of system
    if (argc < 2) {
	opserr << "WARNING want - eleForce eleTag? <dof?>\n";
	return TCL_ERROR;
   }    

    int tag;
    int dof = -1;

    if (Tcl_GetInt(interp, argv[1], &tag) != TCL_OK) {
	opserr << "WARNING eleForce eleTag? dof? - could not read nodeTag? \n";
	return TCL_ERROR;	        
    }    

    if (argc > 2) {
      if (Tcl_GetInt(interp, argv[2], &dof) != TCL_OK) {
	opserr << "WARNING eleForce eleTag? dof? - could not read dof? \n";
	return TCL_ERROR;	        
      }   
    }     
    
    dof--;
    Element *theEle = theDomain.getElement(tag);
    if (theEle == 0)
      return TCL_ERROR;
    
    const Vector &force = theEle->getResistingForceIncInertia();
    int size = force.Size();

    if (dof >= 0) {

      if (size < dof)
	return TCL_ERROR;

      double value = force(dof);
      
      // now we copy the value to the tcl string that is returned
      //      sprintf(interp->result,"%35.20f",value);
      char buffer [40];
      sprintf(buffer,"%35.20f", value);
      Tcl_SetResult(interp, buffer, TCL_VOLATILE);

    } else {
      char buffer[40];
      for (int i=0; i<size; i++) {
	sprintf(buffer,"%35.20f",force(i));
	Tcl_AppendResult(interp, buffer, NULL);
      }
    }

    return TCL_OK;
}



int 
eleResponse(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
    // make sure at least one other argument to contain type of system
    if (argc < 2) {
	opserr << "WARNING want - eleResponse eleTag? eleArgs...\n";
	return TCL_ERROR;
   }    

    int tag;

    if (Tcl_GetInt(interp, argv[1], &tag) != TCL_OK) {
	opserr << "WARNING eleForce eleTag? dof? - could not read nodeTag? \n";
	return TCL_ERROR;	        
    }    

    /*
    Element *theEle = theDomain.getElement(tag);
    if (theEle == 0)
      return TCL_ERROR;
    
    DummyStream dummy;
    Response *theResponse = theEle->setResponse(argv+2, argc-2, dummy);
    if (theResponse == 0) {
      return TCL_ERROR;	  
    }

    if (theResponse->getResponse() < 0) {
      delete theResponse;
      return TCL_ERROR;
    }

    Information &eleInfo = theResponse->getInformation();
    const Vector &data = eleInfo.getData();
    */

    const Vector *data = theDomain.getElementResponse(tag, argv+2, argc-2);
    if (data != 0) {
      int size = data->Size();
      char buffer[40];
      for (int i=0; i<size; i++) {
	sprintf(buffer,"%35.20f",(*data)(i));
	Tcl_AppendResult(interp, buffer, NULL);
      }
    }

    return TCL_OK;
}



int 
findID(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
    // make sure at least one other argument to contain type of system
    if (argc < 2) {
	opserr << "WARNING want - findNodesWithID ?id\n";
	return TCL_ERROR;
   }    

    int tag;

    if (Tcl_GetInt(interp, argv[1], &tag) != TCL_OK) {
	opserr << "WARNING eleForce eleTag? dof? - could not read nodeTag? \n";
	return TCL_ERROR;	        
    }    

    NodeIter &theNodes = theDomain.getNodes();
    Node *theNode;
    char buffer[20] ={0};
    

    while ((theNode = theNodes()) != 0) {
      DOF_Group *theGroup = theNode->getDOF_GroupPtr();
      if (theGroup != 0) {
	const ID &nodeID =  theGroup->getID();
	for (int i=0; i<nodeID.Size(); i++) {
	  if (nodeID(i) == tag) {
	    sprintf(buffer, "%d ", theNode->getTag());
	    Tcl_AppendResult(interp, buffer, NULL);
	    break;
	  }
	}
      }
    }
      
    return TCL_OK;
}

int 
nodeCoord(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  // make sure at least one other argument to contain type of system
  if (argc < 2) {
    opserr << "WARNING want - nodeCoord nodeTag? <dim?>\n";
    return TCL_ERROR;
  }    
  
  int tag;
  
  if (Tcl_GetInt(interp, argv[1], &tag) != TCL_OK) {
    opserr << "WARNING nodeCoord nodeTag? dim? - could not read nodeTag? \n";
    return TCL_ERROR;	        
  }    

  int dim = -1;

  if (argc > 2) {
    if (strcmp(argv[2],"X") == 0 || strcmp(argv[2],"x") == 0 ||
	strcmp(argv[2],"1") == 0)
      dim = 0;
    else if (strcmp(argv[2],"Y") == 0 || strcmp(argv[2],"y") == 0 ||
	     strcmp(argv[2],"2") == 0)
      dim = 1;
    else if (strcmp(argv[2],"Z") == 0 || strcmp(argv[2],"z") == 0 ||
	     strcmp(argv[2],"3") == 0)
      dim = 2;
    else {
      opserr << "WARNING nodeCoord nodeTag? dim? - could not read dim? \n";
      return TCL_ERROR;	        
    }        
  }    


  Node *theNode = theDomain.getNode(tag);

  if (theNode == 0) {
    return TCL_ERROR;
  }

  const Vector &coords = theNode->getCrds();
  
  int size = coords.Size();
  if (dim == -1) {
    char buffer[40];
    for (int i=0; i<size; i++) {
      sprintf(buffer,"%35.20f",coords(i));
      Tcl_AppendResult(interp, buffer, NULL);
    }
    return TCL_OK;
  }
  else if (dim < size) {
    double value = coords(dim); // -1 for OpenSees vs C indexing
    //    sprintf(interp->result,"%35.20f",value);
    char buffer [40];
    sprintf(buffer,"%35.20f", value);
    Tcl_SetResult(interp, buffer, TCL_VOLATILE);

    return TCL_OK;
  }

  return TCL_ERROR;
}


int
fixedNodes(ClientData clientData, Tcl_Interp* interp, int argc, TCL_Char** argv)
{
    SP_Constraint* theSP;
    SP_ConstraintIter& spIter = theDomain.getDomainAndLoadPatternSPs();

    // get unique constrained nodes with set
    set<int> tags;
    int tag;
    while ((theSP = spIter()) != 0) {
        tag = theSP->getNodeTag();
        tags.insert(tag);
    }
    // assign set to vector and sort
    vector<int> tagv;
    tagv.assign(tags.begin(), tags.end());
    sort(tagv.begin(), tagv.end());
    // loop through unique, sorted tags, adding to output
    char buffer[20];
    for (int tag : tagv) {
        sprintf(buffer, "%d ", tag);
        Tcl_AppendResult(interp, buffer, NULL);
    }

    return TCL_OK;
}

int
fixedDOFs(ClientData clientData, Tcl_Interp* interp, int argc, TCL_Char** argv)
{
    if (argc < 2) {
        opserr << "WARNING want - fixedDOFs fNode?\n";
        return TCL_ERROR;
    }

    int fNode;
    if (Tcl_GetInt(interp, argv[1], &fNode) != TCL_OK) {
        opserr << "WARNING fixedDOFs fNode? - could not read fNode? \n";
        return TCL_ERROR;
    }
    
    SP_Constraint* theSP;
    SP_ConstraintIter& spIter = theDomain.getDomainAndLoadPatternSPs();

    int tag;
    Vector fixed(6);
    while ((theSP = spIter()) != 0) {
        tag = theSP->getNodeTag();
        if (tag == fNode) {
            fixed(theSP->getDOF_Number()) = 1;
        }
    }

    char buffer[20];
    for (int i = 0; i < 6; i++) {
        if (fixed(i) == 1) {
            sprintf(buffer, "%d ", i + 1);
            Tcl_AppendResult(interp, buffer, NULL);
        }
    }

    return TCL_OK;
}

int
constrainedNodes(ClientData clientData, Tcl_Interp* interp, int argc, TCL_Char** argv)
{
    bool all = 1;
    int rNode;
    if (argc > 1) {
        if (Tcl_GetInt(interp, argv[1], &rNode) != TCL_OK) {
            opserr << "WARNING constrainedNodes <rNode?> - could not read rNode? \n";
            return TCL_ERROR;
        }
        all = 0;
    }

    MP_Constraint* theMP;
    MP_ConstraintIter& mpIter = theDomain.getMPs();

    // get unique constrained nodes with set
    set<int> tags;
    int tag;
    while ((theMP = mpIter()) != 0) {
        tag = theMP->getNodeConstrained();
        if (all || rNode == theMP->getNodeRetained()) {
            tags.insert(tag);
        }
    }
    // assign set to vector and sort
    vector<int> tagv;
    tagv.assign(tags.begin(), tags.end());
    sort(tagv.begin(), tagv.end());
    // loop through unique, sorted tags, adding to output
    char buffer[20];
    for (int tag : tagv) {
        sprintf(buffer, "%d ", tag);
        Tcl_AppendResult(interp, buffer, NULL);
    }

    return TCL_OK;
}

int
constrainedDOFs(ClientData clientData, Tcl_Interp* interp, int argc, TCL_Char** argv)
{
    if (argc < 2) {
        opserr << "WARNING want - constrainedDOFs cNode? <rNode?> <rDOF?>\n";
        return TCL_ERROR;
    }

    int cNode;
    if (Tcl_GetInt(interp, argv[1], &cNode) != TCL_OK) {
        opserr << "WARNING constrainedDOFs cNode? <rNode?> <rDOF?> - could not read cNode? \n";
        return TCL_ERROR;
    }

    int rNode;
    bool allNodes = 1;
    if (argc > 2) {
        if (Tcl_GetInt(interp, argv[2], &rNode) != TCL_OK) {
            opserr << "WARNING constrainedDOFs cNode? <rNode?> <rDOF?> - could not read rNode? \n";
            return TCL_ERROR;
        }
        allNodes = 0;
    }

    int rDOF;
    bool allDOFs = 1;
    if (argc > 3) {
        if (Tcl_GetInt(interp, argv[3], &rDOF) != TCL_OK) {
            opserr << "WARNING constrainedDOFs cNode? <rNode?> <rDOF?> - could not read rDOF? \n";
            return TCL_ERROR;
        }
        rDOF--;
        allDOFs = 0;
    }

    MP_Constraint* theMP;
    MP_ConstraintIter& mpIter = theDomain.getMPs();

    int tag;
    int i;
    int n;
    Vector constrained(6);
    while ((theMP = mpIter()) != 0) {
        tag = theMP->getNodeConstrained();
        if (tag == cNode) {
            if (allNodes || rNode == theMP->getNodeRetained()) {
                const ID &cDOFs = theMP->getConstrainedDOFs();
                n = cDOFs.Size();
                if (allDOFs) {
                    for (i = 0; i < n; i++) {
                        constrained(cDOFs(i)) = 1;
                    }
                }
                else {
                    const ID &rDOFs = theMP->getRetainedDOFs();
                    for (i = 0; i < n; i++) {
                        if (rDOF == rDOFs(i))
                            constrained(cDOFs(i)) = 1;
                    }
                }
            }
        }
    }
    char buffer[20];
    for (int i = 0; i < 6; i++) {
        if (constrained(i) == 1) {
            sprintf(buffer, "%d ", i + 1);
            Tcl_AppendResult(interp, buffer, NULL);
        }
    }

    return TCL_OK;
}

int
retainedNodes(ClientData clientData, Tcl_Interp* interp, int argc, TCL_Char** argv)
{
    bool all = 1;
    int cNode;
    if (argc > 1) {
        if (Tcl_GetInt(interp, argv[1], &cNode) != TCL_OK) {
            opserr << "WARNING retainedNodes <cNode?> - could not read cNode? \n";
            return TCL_ERROR;
        }
        all = 0;
    }

    MP_Constraint* theMP;
    MP_ConstraintIter& mpIter = theDomain.getMPs();

    // get unique constrained nodes with set
    set<int> tags;
    int tag;
    while ((theMP = mpIter()) != 0) {
        tag = theMP->getNodeRetained();
        if (all || cNode == theMP->getNodeConstrained()) {
            tags.insert(tag);
        }
    }
    // assign set to vector and sort
    vector<int> tagv;
    tagv.assign(tags.begin(), tags.end());
    sort(tagv.begin(), tagv.end());
    // loop through unique, sorted tags, adding to output
    char buffer[20];
    for (int tag : tagv) {
        sprintf(buffer, "%d ", tag);
        Tcl_AppendResult(interp, buffer, NULL);
    }

    return TCL_OK;
}

int
retainedDOFs(ClientData clientData, Tcl_Interp* interp, int argc, TCL_Char** argv)
{

    if (argc < 2) {
        opserr << "WARNING want - retainedDOFs rNode? <cNode?> <cDOF?>\n";
        return TCL_ERROR;
    }

    int rNode;
    if (Tcl_GetInt(interp, argv[1], &rNode) != TCL_OK) {
        opserr << "WARNING retainedDOFs rNode? <cNode?> <cDOF?> - could not read rNode? \n";
        return TCL_ERROR;
    }

    int cNode;
    bool allNodes = 1;
    if (argc > 2) {
        if (Tcl_GetInt(interp, argv[2], &cNode) != TCL_OK) {
            opserr << "WARNING retainedDOFs rNode? <cNode?> <cDOF?> - could not read cNode? \n";
            return TCL_ERROR;
        }
        allNodes = 0;
    }

    int cDOF;
    bool allDOFs = 1;
    if (argc > 3) {
        if (Tcl_GetInt(interp, argv[3], &cDOF) != TCL_OK) {
            opserr << "WARNING retainedDOFs rNode? <cNode?> <cDOF?> - could not read cDOF? \n";
            return TCL_ERROR;
        }
        cDOF--;
        allDOFs = 0;
    }

    MP_Constraint* theMP;
    MP_ConstraintIter& mpIter = theDomain.getMPs();

    int tag;
    int i;
    int n;
    Vector retained(6);
    while ((theMP = mpIter()) != 0) {
        tag = theMP->getNodeRetained();
        if (tag == rNode) {
            if (allNodes || cNode == theMP->getNodeConstrained()) {
                const ID& rDOFs = theMP->getRetainedDOFs();
                n = rDOFs.Size();
                if (allDOFs) {
                    for (i = 0; i < n; i++) {
                        retained(rDOFs(i)) = 1;
                    }
                }
                else {
                    const ID& cDOFs = theMP->getConstrainedDOFs();
                    for (i = 0; i < n; i++) {
                        if (cDOF == cDOFs(i))
                            retained(rDOFs(i)) = 1;
                    }
                }
            }
        }
    }
    char buffer[20];
    for (int i = 0; i < 6; i++) {
        if (retained(i) == 1) {
            sprintf(buffer, "%d ", i + 1);
            Tcl_AppendResult(interp, buffer, NULL);
        }
    }

    return TCL_OK;
}

int 
setNodeCoord(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  // make sure at least one other argument to contain type of system
  if (argc < 4) {
    opserr << "WARNING want - setNodeCoord nodeTag? dim? value?\n";
    return TCL_ERROR;
  }    
  
  int tag;
  
  if (Tcl_GetInt(interp, argv[1], &tag) != TCL_OK) {
    opserr << "WARNING setNodeCoord nodeTag? dim? value? - could not read nodeTag? \n";
    return TCL_ERROR;	        
  }    

	int dim; 
	double value;

	if (Tcl_GetInt(interp, argv[2], &dim) != TCL_OK) {
	    opserr << "WARNING setNodeCoord nodeTag? dim? value? - could not read dim? \n";
		return TCL_ERROR;
	}
	if (Tcl_GetDouble(interp, argv[3], &value) != TCL_OK) {
	    opserr << "WARNING setNodeCoord nodeTag? dim? value? - could not read value? \n";
		return TCL_ERROR;
	}

  Node *theNode = theDomain.getNode(tag);

  if (theNode == 0) {
    return TCL_ERROR;
  }

  Vector coords(theNode->getCrds());
  coords(dim-1) = value;
  theNode->setCrds(coords);
  
  return TCL_OK;
}

int 
updateElementDomain(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
    // Need to "setDomain" to make the change take effect. 
    ElementIter &theElements = theDomain.getElements();
    Element *theElement;
    while ((theElement = theElements()) != 0) {
      theElement->setDomain(&theDomain);
    }

	return 0;
}

int
getNDM(ClientData clientData, Tcl_Interp* interp, int argc, TCL_Char** argv)
{
    int ndm;

    if (argc > 1) {
        int tag;
        if (Tcl_GetInt(interp, argv[1], &tag) != TCL_OK) {
            opserr << "WARNING getNDM nodeTag? \n";
            return TCL_ERROR;
        }
        Node* theNode = theDomain.getNode(tag);
        if (theNode == 0) {
            opserr << "WARNING nodeTag " << tag << " does not exist \n";
            return TCL_ERROR;
        }
        const Vector& coords = theNode->getCrds();
        ndm = coords.Size();
    } else {
        if (theBuilder == 0) {
            return TCL_OK;
        }
        else {
            ndm = OPS_GetNDM();
        }
    }

    char buffer[20];
    sprintf(buffer, "%d", ndm);
    Tcl_AppendResult(interp, buffer, NULL);

    return TCL_OK;
}

int
getNDF(ClientData clientData, Tcl_Interp* interp, int argc, TCL_Char** argv)
{
    int ndf;

    if (argc > 1) {
        int tag;
        if (Tcl_GetInt(interp, argv[1], &tag) != TCL_OK) {
            opserr << "WARNING getNDF nodeTag? \n";
            return TCL_ERROR;
        }
        Node* theNode = theDomain.getNode(tag);
        if (theNode == 0) {
            opserr << "WARNING nodeTag " << tag << " does not exist \n";
            return TCL_ERROR;
        }
        ndf = theNode->getNumberDOF();
    } else {
        if (theBuilder == 0) {
            return TCL_OK;
        }
        else {
            ndf = OPS_GetNDF();
        }
    }

    char buffer[20];
    sprintf(buffer, "%d", ndf);
    Tcl_AppendResult(interp, buffer, NULL);

    return TCL_OK;
}

int
eleType(ClientData clientData, Tcl_Interp* interp, int argc, TCL_Char** argv)
{
    if (argc < 2) {
        opserr << "WARNING want - eleType eleTag?\n";
        return TCL_ERROR;
    }

    int tag;

    if (Tcl_GetInt(interp, argv[1], &tag) != TCL_OK) {
        opserr << "WARNING eleType eleTag? \n";
        return TCL_ERROR;
    }

    char buffer[80];
    Element* theElement = theDomain.getElement(tag);
    if (theElement == 0) {
        opserr << "WARNING eleType ele " << tag << " not found" << endln;
        return TCL_ERROR;
    }
    const char* type = theElement->getClassType();
    sprintf(buffer, "%s", type);
    Tcl_AppendResult(interp, buffer, NULL);

    return TCL_OK;
}

int 
eleNodes(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  if (argc < 2) {
    opserr << "WARNING want - eleNodes eleTag?\n";
    return TCL_ERROR;
  }    
  
  int tag;
  
  if (Tcl_GetInt(interp, argv[1], &tag) != TCL_OK) {
    opserr << "WARNING eleNodes eleTag? \n";
    return TCL_ERROR;	        
  }    
  
  char buffer[20];

  const char *myArgv[1];
  char myArgv0[80]; 
  strcpy(myArgv0,"nodeTags");
  myArgv[0] = myArgv0;

  //const Vector *tags = theDomain.getElementResponse(tag, &myArgv[0], 1);
  Element *theElement = theDomain.getElement(tag);
  if (theElement == 0) {
      opserr << "WARNING eleNodes ele " << tag << " not found" << endln;
      return TCL_ERROR;
  }
  int numTags = theElement->getNumExternalNodes();
  const ID &tags = theElement->getExternalNodes();
  for (int i = 0; i < numTags; i++) {
    sprintf(buffer, "%d ", tags(i));
    Tcl_AppendResult(interp, buffer, NULL);
  }
  
  return TCL_OK;
}

int 
nodeDOFs(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  if (argc < 2) {
    opserr << "WARNING want - nodeDOFs nodeTag?\n";
    return TCL_ERROR;
  }    
  
  int tag;
  
  if (Tcl_GetInt(interp, argv[1], &tag) != TCL_OK) {
    opserr << "WARNING nodeDOFs nodeTag? nodeDOF? \n";
    return TCL_ERROR;	        
  }    
  
  char buffer[40];

  Node *theNode = theDomain.getNode(tag);
  if (theNode == 0) {
    opserr << "WARNING nodeDOFs node " << tag << " not found" << endln;
    return TCL_ERROR;
  }
  int numDOF = theNode->getNumberDOF();

  DOF_Group *theDOFgroup = theNode->getDOF_GroupPtr();
  if (theDOFgroup == 0) {
    opserr << "WARNING nodeDOFs DOF group null" << endln;
    return -1;
  }
  const ID &eqnNumbers = theDOFgroup->getID();
  for (int i = 0; i < numDOF; i++) {
    sprintf(buffer, "%d ", eqnNumbers(i));
    Tcl_AppendResult(interp, buffer, NULL);
  }
  
  return TCL_OK;
}

int 
nodeMass(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  if (argc < 2) {
    opserr << "WARNING want - nodeMass nodeTag? <nodeDOF?>\n";
    return TCL_ERROR;
  }    
  
  int tag;
  int dof = -1;
  
  if (Tcl_GetInt(interp, argv[1], &tag) != TCL_OK) {
    opserr << "WARNING nodeMass nodeTag? nodeDOF? \n";
    return TCL_ERROR;	        
  }

  if (argc == 3)
    if (Tcl_GetInt(interp, argv[2], &dof) != TCL_OK) {
      opserr << "WARNING nodeMass nodeTag? nodeDOF? \n";
      return TCL_ERROR;	        
    }    
  
  char buffer[40];

  Node *theNode = theDomain.getNode(tag);
  if (theNode == 0) {
    opserr << "WARNING nodeMass node " << tag << " not found" << endln;
    return TCL_ERROR;
  }
  int numDOF = theNode->getNumberDOF();
  if (dof == -1) {
      const Matrix &mass = theNode->getMass();
      for (int i =0; i<mass.noRows(); i++) {
	sprintf(buffer, "%35.20f", mass(i,i));
	Tcl_AppendResult(interp, buffer, NULL);
      }
	
  } else {
    if (dof < 1 || dof > numDOF) {
      opserr << "WARNING nodeMass dof " << dof << " not in range" << endln;
      return TCL_ERROR;
    }
    else {
      const Matrix &mass = theNode->getMass();
      
      sprintf(buffer, "%35.20f", mass(dof-1,dof-1));
      Tcl_AppendResult(interp, buffer, NULL);
    }
  }
  
  return TCL_OK;
}

int 
nodePressure(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
    if(argc < 2) {
        opserr << "WARNING: want - nodePressure nodeTag?\n";
        return TCL_ERROR;
    }
    int tag;
    if(Tcl_GetInt(interp, argv[1], &tag) != TCL_OK) {
        opserr << "WARNING: nodePressure "<<argv[1]<<"\n";
        return TCL_ERROR;
    }
    double pressure = 0.0;
    Pressure_Constraint* thePC = theDomain.getPressure_Constraint(tag);
    if(thePC != 0) {
        pressure = thePC->getPressure();
        // int ptag = thePC->getPressureNode();
        // Node* pNode = theDomain.getNode(ptag);
        // if(pNode != 0) {
        //     const Vector& vel = pNode->getVel();
        //     if(vel.Size() > 0)  {
        //         pressure = vel(0);
        //         // opserr<<"pressure = "<<pressure<<"\n";
        //     }
        // }
    }
    char buffer[80];
    sprintf(buffer, "%35.20f", pressure);
    Tcl_SetResult(interp, buffer, TCL_VOLATILE);

    return TCL_OK;
}

int 
nodeBounds(ClientData clientData, Tcl_Interp *interp, int argc, 
	   TCL_Char **argv)
{
  int requiredDataSize = 20*6;
  if (requiredDataSize > resDataSize) {
    if (resDataPtr != 0) {
      delete [] resDataPtr;
    }
    resDataPtr = new char[requiredDataSize];
    resDataSize = requiredDataSize;
  }
  
  for (int i=0; i<requiredDataSize; i++)
    resDataPtr[i] = '\n';
  
  const Vector &bounds = theDomain.getPhysicalBounds();
  
  int cnt = 0;
  for (int j=0; j<6; j++) {
    cnt += sprintf(&resDataPtr[cnt], "%.6e  ", bounds(j));
  }
  
  Tcl_SetResult(interp, resDataPtr, TCL_STATIC);
  
  return TCL_OK;
}

int 
nodeVel(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
    // make sure at least one other argument to contain type of system
    if (argc < 2) {
	opserr << "WARNING want - nodeVel nodeTag? <dof?>\n";
	return TCL_ERROR;
   }    

    int tag;
    int dof = -1;

    if (Tcl_GetInt(interp, argv[1], &tag) != TCL_OK) {
	opserr << "WARNING nodeVel nodeTag? dof? - could not read nodeTag? \n";
	return TCL_ERROR;	        
    }    
    if (argc > 2) {
      if (Tcl_GetInt(interp, argv[2], &dof) != TCL_OK) {
	opserr << "WARNING nodeVel nodeTag? dof? - could not read dof? \n";
	return TCL_ERROR;	        
      }        
    }    

    dof--;

    const Vector *nodalResponse = theDomain.getNodeResponse(tag, Vel);

    if (nodalResponse == 0)
      return TCL_ERROR;

    int size = nodalResponse->Size();

    if (dof >= 0) {
      if (size < dof)
	return TCL_ERROR;

      double value = (*nodalResponse)(dof);
      
      // now we copy the value to the tcl string that is returned
      //      sprintf(interp->result,"%35.20f",value);
      char buffer [40];
      sprintf(buffer,"%35.20f", value);
      Tcl_SetResult(interp, buffer, TCL_VOLATILE);

    } else {

      char buffer[40];
      for (int i=0; i<size; i++) {
	sprintf(buffer,"%35.20f",(*nodalResponse)(i));
	Tcl_AppendResult(interp, buffer, NULL);
      }
    }
	
    return TCL_OK;
}

int 
setNodeVel(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
    // make sure at least one other argument to contain type of system
    if (argc < 4) {
	opserr << "WARNING want - setNodeVel nodeTag? dof? value? <-commit>\n";
	return TCL_ERROR;
   }    

    int tag;
    int dof = -1;
    double value = 0.0;
    bool commit = false;

    if (Tcl_GetInt(interp, argv[1], &tag) != TCL_OK) {
	opserr << "WARNING setNodeVel nodeTag? dof? value?- could not read nodeTag? \n";
	return TCL_ERROR;	        
    }    

    Node *theNode = theDomain.getNode(tag);
    if (theNode == 0) {
      opserr << "WARNING setNodeVel -- node with tag " << tag << " not found" << endln;
      return TCL_ERROR;
    }

    if (Tcl_GetInt(interp, argv[2], &dof) != TCL_OK) {
      opserr << "WARNING setNodeVel nodeTag? dof? value?- could not read dof? \n";
      return TCL_ERROR;	        
    }        
    if (Tcl_GetDouble(interp, argv[3], &value) != TCL_OK) {
      opserr << "WARNING setNodeVel nodeTag? dof? value?- could not read value? \n";
      return TCL_ERROR;	        
    }        
    if (argc > 4 && strcmp(argv[4],"-commit") == 0)
      commit = true;

    dof--;

    int numDOF = theNode->getNumberDOF();

    if (dof >= 0 && dof < numDOF) {
      Vector vel(numDOF);
      vel = theNode->getVel();
      vel(dof) = value;
      theNode->setTrialVel(vel);
    }
    if (commit)
      theNode->commitState();
	
    return TCL_OK;
}

int 
setNodeDisp(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
    // make sure at least one other argument to contain type of system
    if (argc < 4) {
	opserr << "WARNING want - setNodeDisp nodeTag? dof? value? <-commit>\n";
	return TCL_ERROR;
   }    

    int tag;
    int dof = -1;
    double value = 0.0;
    bool commit = false;

    if (Tcl_GetInt(interp, argv[1], &tag) != TCL_OK) {
	opserr << "WARNING setNodeDisp nodeTag? dof? value?- could not read nodeTag? \n";
	return TCL_ERROR;	        
    }    

    Node *theNode = theDomain.getNode(tag);
    if (theNode == 0) {
      opserr << "WARNING setNodeDisp -- node with tag " << tag << " not found" << endln;
      return TCL_ERROR;
    }

    if (Tcl_GetInt(interp, argv[2], &dof) != TCL_OK) {
      opserr << "WARNING setNodeDisp nodeTag? dof? value?- could not read dof? \n";
      return TCL_ERROR;	        
    }        
    if (Tcl_GetDouble(interp, argv[3], &value) != TCL_OK) {
      opserr << "WARNING setNodeDisp nodeTag? dof? value?- could not read value? \n";
      return TCL_ERROR;	        
    }        
    if (argc > 4 && strcmp(argv[4],"-commit") == 0)
      commit = true;

    dof--;

    int numDOF = theNode->getNumberDOF();

    if (dof >= 0 && dof < numDOF) {
      Vector vel(numDOF);
      vel = theNode->getDisp();
      vel(dof) = value;
      theNode->setTrialDisp(vel);
    }
    if (commit)
      theNode->commitState();

    return TCL_OK;
}

int 
setNodeAccel(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
    // make sure at least one other argument to contain type of system
    if (argc < 4) {
	opserr << "WARNING want - setNodeAccel nodeTag? dof? value? <-commit>\n";
	return TCL_ERROR;
   }    

    int tag;
    int dof = -1;
    double value = 0.0;
    bool commit = false;

    if (Tcl_GetInt(interp, argv[1], &tag) != TCL_OK) {
	opserr << "WARNING setNodeAccel nodeTag? dof? value?- could not read nodeTag? \n";
	return TCL_ERROR;	        
    }    

    Node *theNode = theDomain.getNode(tag);
    if (theNode == 0) {
      opserr << "WARNING setNodeAccel -- node with tag " << tag << " not found" << endln;
      return TCL_ERROR;
    }

    if (Tcl_GetInt(interp, argv[2], &dof) != TCL_OK) {
      opserr << "WARNING setNodeDisp nodeTag? dof? value?- could not read dof? \n";
      return TCL_ERROR;	        
    }        
    if (Tcl_GetDouble(interp, argv[3], &value) != TCL_OK) {
      opserr << "WARNING setNodeAccel nodeTag? dof? value?- could not read value? \n";
      return TCL_ERROR;	        
    }        
    if (argc > 4 && strcmp(argv[4],"-commit") == 0)
      commit = true;

    dof--;

    int numDOF = theNode->getNumberDOF();

    if (dof >= 0 && dof < numDOF) {
      Vector vel(numDOF);
      vel = theNode->getAccel();
      vel(dof) = value;
      theNode->setTrialAccel(vel);
    }
    if (commit)
      theNode->commitState();
	
    return TCL_OK;
}

int 
nodeAccel(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
    // make sure at least one other argument to contain type of system
    if (argc < 2) {
	opserr << "WARNING want - nodeAccel nodeTag? dof?\n";
	return TCL_ERROR;
   }    

    int tag;
    int dof = -1;

    if (Tcl_GetInt(interp, argv[1], &tag) != TCL_OK) {
	opserr << "WARNING nodeAccel nodeTag? dof? - could not read nodeTag? \n";
	return TCL_ERROR;	        
    }    
    if (argc > 2) {
      if (Tcl_GetInt(interp, argv[2], &dof) != TCL_OK) {
	opserr << "WARNING nodeAccel nodeTag? dof? - could not read dof? \n";
	return TCL_ERROR;	        
      }   
    }     
    
    dof--;

    const Vector *nodalResponse = theDomain.getNodeResponse(tag, Accel);
    if (nodalResponse == 0)
      return TCL_ERROR;


    int size =  nodalResponse->Size();

    if (dof >= 0) {
      if (size < dof)
	return TCL_ERROR;

      double value = (*nodalResponse)(dof);
    
      // now we copy the value to the tcl string that is returned
      //sprintf(interp->result,"%35.20f",value);
      char buffer [40];
      sprintf(buffer,"%35.20f", value);
      Tcl_SetResult(interp, buffer, TCL_VOLATILE);

    } else {
      char buffer[40];
      for (int i=0; i<size; i++) {
	sprintf(buffer,"%35.20f",(*nodalResponse)(i));
	Tcl_AppendResult(interp, buffer, NULL);
      }
    }
	
    return TCL_OK;
}


int 
nodeResponse(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
    // make sure at least one other argument to contain type of system
    if (argc < 4) {
	opserr << "WARNING want - nodeResponse nodeTag? dof? responseID?\n";
	return TCL_ERROR;
   }    

    int tag, dof, responseID;

    if (Tcl_GetInt(interp, argv[1], &tag) != TCL_OK) {
	opserr << "WARNING nodeResponse nodeTag? dof? - could not read nodeTag? \n";
	return TCL_ERROR;	        
    }    
    if (Tcl_GetInt(interp, argv[2], &dof) != TCL_OK) {
	opserr << "WARNING nodeResponse nodeTag? dof? - could not read dof? \n";
	return TCL_ERROR;	        
    }        
    if (Tcl_GetInt(interp, argv[3], &responseID) != TCL_OK) {
	opserr << "WARNING nodeResponse nodeTag? dof? responseID? - could not read responseID? \n";
	return TCL_ERROR;	        
    }        
    
    dof--;

    const Vector *nodalResponse = theDomain.getNodeResponse(tag, (NodeResponseType)responseID);
    if (nodalResponse == 0 || nodalResponse->Size() < dof || dof < 0)
      return TCL_ERROR;

    double value = (*nodalResponse)(dof);
    
    // now we copy the value to the tcl string that is returned
    //    sprintf(interp->result,"%35.20f",value);
    char buffer [40];
    sprintf(buffer,"%35.20f", value);
    Tcl_SetResult(interp, buffer, TCL_VOLATILE);	

    return TCL_OK;
}

int 
calculateNodalReactions(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
    // make sure at least one other argument to contain type of system
  int incInertia = 0;

  if (argc == 2)  {
    if ((strcmp(argv[1],"-incInertia") == 0)
	|| (strcmp(argv[1],"-dynamical") == 0)
	|| (strcmp(argv[1],"-Dynamic") == 0)
	|| (strcmp(argv[1],"-dynamic") == 0))

      incInertia = 1;
    
    else if ((strcmp(argv[1],"-rayleigh") == 0))

      incInertia = 2;
  }

  theDomain.calculateNodalReactions(incInertia);

  return TCL_OK;
}


// AddingSensitivity:BEGIN ////////////////////////////////////
int 
sensNodeDisp(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{

    // make sure at least one other argument to contain type of system
    if (argc < 4) {
      opserr << "WARNING want - sensNodeDisp nodeTag? dof? paramTag?\n";
      return TCL_ERROR;
    }    

     int tag, dof, paramTag;

     if (Tcl_GetInt(interp, argv[1], &tag) != TCL_OK) {
	 opserr << "WARNING nodeDisp nodeTag? dof? paramTag?- could not read nodeTag? ";
	 return TCL_ERROR;	        
     }    
     if (Tcl_GetInt(interp, argv[2], &dof) != TCL_OK) {
	 opserr << "WARNING nodeDisp nodeTag? dof? paramTag?- could not read dof? ";
	 return TCL_ERROR;	        
     }        
     if (Tcl_GetInt(interp, argv[3], &paramTag) != TCL_OK) {
	 opserr << "WARNING nodeDisp paramTag? dof? paramTag?- could not read paramTag? ";
	 return TCL_ERROR;	        
     }        

     Node *theNode = theDomain.getNode(tag);
     if (theNode == 0) {
       opserr << "sensNodeDisp: node " << tag << " not found" << endln;
       return TCL_ERROR;
     }

     Parameter *theParam = theDomain.getParameter(paramTag);
     if (theParam == 0) {
       opserr << "sensNodeDisp: parameter " << paramTag << " not found" << endln;
       return TCL_ERROR;
     }

     int gradIndex = theParam->getGradIndex();

     double value = theNode->getDispSensitivity(dof,gradIndex);

     char buffer[40];
     sprintf(buffer,"%35.20f",value);
     Tcl_SetResult(interp, buffer, TCL_VOLATILE);

     return TCL_OK;
 }

 int 
 sensNodeVel(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
 {

     // make sure at least one other argument to contain type of system
     if (argc < 4) {
       opserr << "WARNING want - sensNodeVel nodeTag? dof? paramTag?\n";
       return TCL_ERROR;
    }    

     int tag, dof, paramTag;

     if (Tcl_GetInt(interp, argv[1], &tag) != TCL_OK) {
	 opserr << "WARNING sensNodeVel nodeTag? dof? paramTag? - could not read nodeTag? \n";
	 return TCL_ERROR;	        
     }    
     if (Tcl_GetInt(interp, argv[2], &dof) != TCL_OK) {
	 opserr << "WARNING sensNodeVel nodeTag? dof? paramTag? - could not read dof? \n";
	 return TCL_ERROR;	        
     }        
     if (Tcl_GetInt(interp, argv[3], &paramTag) != TCL_OK) {
	 opserr << "WARNING sensNodeVel nodeTag? dof? paramTag? - could not read paramTag? \n";
	 return TCL_ERROR;	        
     }        

     Node *theNode = theDomain.getNode(tag);
     if (theNode == 0) {
       opserr << "sensNodeVel: node " << tag << " not found" << endln;
       return TCL_ERROR;
     }

     Parameter *theParam = theDomain.getParameter(paramTag);
     if (theParam == 0) {
       opserr << "sensNodeVel: parameter " << paramTag << " not found" << endln;
       return TCL_ERROR;
     }

     int gradIndex = theParam->getGradIndex();

     double value = theNode->getVelSensitivity(dof,gradIndex);

     char buffer[40];
     sprintf(buffer,"%35.20f",value);

     Tcl_SetResult(interp, buffer, TCL_VOLATILE);

     return TCL_OK;
 }

 int 
 sensNodeAccel(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
 {

     // make sure at least one other argument to contain type of system
     if (argc < 4) {
       opserr <<  "WARNING want - sensNodeAccel nodeTag? dof? paramTag?\n";
       return TCL_ERROR;
   }    

    int tag, dof, paramTag;

    if (Tcl_GetInt(interp, argv[1], &tag) != TCL_OK) {
	opserr << "WARNING sensNodeAccel nodeTag? dof? paramTag? - could not read nodeTag? \n";
	return TCL_ERROR;	        
    }    
    if (Tcl_GetInt(interp, argv[2], &dof) != TCL_OK) {
	opserr << "WARNING sensNodeAccel nodeTag? dof? paramTag? - could not read dof? \n";
	return TCL_ERROR;	        
    }        
    if (Tcl_GetInt(interp, argv[3], &paramTag) != TCL_OK) {
	opserr << "WARNING sendNodeAccel nodeTag? dof? paramTag? - could not read paramTag? \n";
	return TCL_ERROR;	        
    }        
    
    Node *theNode = theDomain.getNode(tag);
    if (theNode == 0) {
      opserr << "sensNodeAccel: node " << tag << " not found" << endln;
      return TCL_ERROR;
    }

    Parameter *theParam = theDomain.getParameter(paramTag);
    if (theParam == 0) {
      opserr << "sensNodeAccel: parameter " << paramTag << " not found" << endln;
      return TCL_ERROR;
    }

    int gradIndex = theParam->getGradIndex();
    
    double value = theNode->getAccSensitivity(dof,gradIndex);
    
    char buffer[40];
    sprintf(buffer,"%35.20f",value);

    Tcl_SetResult(interp, buffer, TCL_VOLATILE);

    return TCL_OK;
}

int
sensNodePressure(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{

    // make sure at least one other argument to contain type of system
    if (argc < 3) {
      opserr << "WARNING want - sensNodePressure nodeTag? paramTag?\n";
      return TCL_ERROR;
    }    

    int tag, paramTag;

    if (Tcl_GetInt(interp, argv[1], &tag) != TCL_OK) {
	opserr << "WARNING sensNodePressure nodeTag? paramTag?- could not read nodeTag? ";
	return TCL_ERROR;	        
    }    
    if (Tcl_GetInt(interp, argv[2], &paramTag) != TCL_OK) {
	opserr << "WARNING sensNodePressure paramTag? paramTag?- could not read paramTag? ";
	return TCL_ERROR;	        
    }        
    
    double dp = 0.0;
    Pressure_Constraint* thePC = theDomain.getPressure_Constraint(tag);
    if(thePC != 0) {
        // int ptag = thePC->getPressureNode();
        // Node* pNode = theDomain.getNode(ptag);
        Node* pNode = thePC->getPressureNode();
        if(pNode != 0) {

            Parameter *theParam = theDomain.getParameter(paramTag);
            if (theParam == 0) {
                opserr << "sensNodePressure: parameter " << paramTag << " not found" << endln;
                return TCL_ERROR;
            }

            int gradIndex = theParam->getGradIndex();
            dp = pNode->getVelSensitivity(1,gradIndex);
        }
    }
    
    char buffer[40];
    sprintf(buffer,"%35.20f",dp);

    Tcl_SetResult(interp, buffer, TCL_VOLATILE);

    return TCL_OK;
}


int 
sensSectionForce(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
#ifdef _RELIABILITY
  // make sure at least one other argument to contain type of system
  if (argc < 4) {
    opserr << "WARNING want - sensSectionForce eleTag? <secNum?> dof? paramTag?\n";
    return TCL_ERROR;
  }    
  
  //opserr << "sensSectionForce: ";
  //for (int i = 0; i < argc; i++) 
  //  opserr << argv[i] << ' ' ;
  //opserr << endln;

  int tag, dof, paramTag;
  int secNum = 0;

  if (Tcl_GetInt(interp, argv[1], &tag) != TCL_OK) {
    opserr << "WARNING sensSectionForce eleTag? secNum? dof? paramTag?- could not read eleTag? \n";
    return TCL_ERROR;	        
  }    

  // Make this work for zeroLengthSection too
  int currentArg = 2;
  if (argc > 4) {
    if (Tcl_GetInt(interp, argv[currentArg++], &secNum) != TCL_OK) {
      opserr << "WARNING sensSectionForce eleTag? secNum? dof? paramTag?- could not read secNum? \n";
      return TCL_ERROR;	        
    }
  }
  if (Tcl_GetInt(interp, argv[currentArg++], &dof) != TCL_OK) {
    opserr << "WARNING sensSectionForce eleTag? secNum? dof? paramTag?- could not read dof? \n";
    return TCL_ERROR;	        
  }        
  if (Tcl_GetInt(interp, argv[currentArg++], &paramTag) != TCL_OK) {
    opserr << "WARNING sensSectionForce eleTag? secNum? dof? paramTag?- could not read paramTag? \n";
    return TCL_ERROR;	        
  }

  ParameterIter &pIter = theDomain.getParameters();
  Parameter *theParam;
  while ((theParam = pIter()) != 0)
    theParam->activate(false);

  theParam = theDomain.getParameter(paramTag);
  int gradIndex = theParam->getGradIndex();
  theParam->activate(true);

  Element *theElement = theDomain.getElement(tag);
  if (theElement == 0) {
    opserr << "WARNING sensSectionForce element with tag " << tag << " not found in domain \n";
    return TCL_ERROR; 
  }

  char a[80] = "section";
  char b[80];
  sprintf(b, "%d", secNum);
  char c[80] = "dsdh";
  const char *argvv[3];
  int argcc = 3;
  argvv[0] = a;
  argvv[1] = b;
  argvv[2] = c;
  if (argc < 5) { // For zeroLengthSection
    argcc = 2;
    argvv[1] = c;
  }

  DummyStream dummy;

  Response *theResponse = theElement->setResponse(argvv, argcc, dummy);
  if (theResponse == 0) {
    char buffer [10];
    sprintf(buffer,"%.2f", 0.0);	    
    Tcl_SetResult(interp, buffer, TCL_VOLATILE);
    return TCL_OK;
  }

  theResponse->getResponseSensitivity(gradIndex);
  Information &info = theResponse->getInformation();

  const Vector &theVec = *(info.theVector);

  char buffer[40];
  sprintf(buffer,"%12.8g",theVec(dof-1));

  Tcl_SetResult(interp, buffer, TCL_VOLATILE);

  theParam->activate(false);

  delete theResponse;
#endif
  return TCL_OK;
}

int 
sectionForce(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  // make sure at least one other argument to contain type of system
  if (argc < 3) {
    opserr <<  "WARNING want - sectionForce eleTag? <secNum?> dof? \n";
    return TCL_ERROR;
  }    
  
  //opserr << "sectionForce: ";
  //for (int i = 0; i < argc; i++) 
  //  opserr << argv[i] << ' ' ;
  //opserr << endln;

  int tag, dof;
  int secNum = 0;

  if (Tcl_GetInt(interp, argv[1], &tag) != TCL_OK) {
    opserr << "WARNING sectionForce eleTag? secNum? dof? - could not read eleTag? \n";
    return TCL_ERROR;	        
  }

  // Make this work for zeroLengthSection too
  int currentArg = 2;
  if (argc > 3) {
    if (Tcl_GetInt(interp, argv[currentArg++], &secNum) != TCL_OK) {
      opserr << "WARNING sectionForce eleTag? secNum? dof? - could not read secNum? \n";
      return TCL_ERROR;	        
    }
  }
  if (Tcl_GetInt(interp, argv[currentArg++], &dof) != TCL_OK) {
    opserr << "WARNING sectionForce eleTag? secNum? dof? - could not read dof? \n";
    return TCL_ERROR;	        
  }        

  Element *theElement = theDomain.getElement(tag);
  if (theElement == 0) {
    opserr << "WARNING sectionForce element with tag " << tag << " not found in domain \n";
    return TCL_ERROR; 
  }

  int argcc = 3;
  char a[80] = "section";
  char b[80];
  sprintf(b, "%d", secNum);
  char c[80] = "force";
  const char *argvv[3];
  argvv[0] = a;
  argvv[1] = b;
  argvv[2] = c;
  if (argc < 4) { // For zeroLengthSection
    argcc = 2;
    argvv[1] = c;
  }

  DummyStream dummy;

  Response *theResponse = theElement->setResponse(argvv, argcc, dummy);
  if (theResponse == 0) {
    char buffer[] = "0.0";
    Tcl_SetResult(interp, buffer, TCL_VOLATILE);
    return TCL_OK;
  }

  theResponse->getResponse();
  Information &info = theResponse->getInformation();

  const Vector &theVec = *(info.theVector);

  char buffer[40];
  sprintf(buffer,"%12.8g",theVec(dof-1));

  Tcl_SetResult(interp, buffer, TCL_VOLATILE);

  delete theResponse;

  return TCL_OK;
}

int 
sectionDeformation(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  // make sure at least one other argument to contain type of system
  if (argc < 4) {
    opserr <<"WARNING want - sectionDeformation eleTag? secNum? dof? \n";
    return TCL_ERROR;
  }    
  
  //opserr << "sectionDeformation: ";
  //for (int i = 0; i < argc; i++) 
  //  opserr << argv[i] << ' ' ;
  //opserr << endln;

  int tag, secNum, dof;

  if (Tcl_GetInt(interp, argv[1], &tag) != TCL_OK) {
    opserr << "WARNING sectionDeformation eleTag? secNum? dof? - could not read eleTag? \n";
    return TCL_ERROR;	        
  }    
  if (Tcl_GetInt(interp, argv[2], &secNum) != TCL_OK) {
    opserr << "WARNING sectionDeformation eleTag? secNum? dof? - could not read secNum? \n";
    return TCL_ERROR;	        
  }    
  if (Tcl_GetInt(interp, argv[3], &dof) != TCL_OK) {
    opserr << "WARNING sectionDeformation eleTag? secNum? dof? - could not read dof? \n";
    return TCL_ERROR;	        
  }        

  Element *theElement = theDomain.getElement(tag);
  if (theElement == 0) {
    opserr << "WARNING sectionDeformation element with tag " << tag << " not found in domain \n";
    return TCL_ERROR; 
  }

  int argcc = 3;
  char a[80] = "section";
  char b[80];
  sprintf(b, "%d", secNum);
  char c[80] = "deformation";
  const char *argvv[3];
  argvv[0] = a;
  argvv[1] = b;
  argvv[2] = c;

  DummyStream dummy;

  Response *theResponse = theElement->setResponse(argvv, argcc, dummy);
  if (theResponse == 0) {
    char buffer[] = "0.0";
    Tcl_SetResult(interp, buffer, TCL_VOLATILE);
    return TCL_OK;
  }

  theResponse->getResponse();
  Information &info = theResponse->getInformation();

  const Vector &theVec = *(info.theVector);

  char buffer[40];
  sprintf(buffer,"%12.8g",theVec(dof-1));

  Tcl_SetResult(interp, buffer, TCL_VOLATILE);

  delete theResponse;

  return TCL_OK;
}


int 
sectionLocation(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  OPS_ResetInputNoBuilder(clientData, interp, 1, argc, argv, &theDomain);
  
  if (OPS_sectionLocation() < 0)
    return TCL_ERROR;

  return TCL_OK;
}

int 
sectionWeight(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  OPS_ResetInputNoBuilder(clientData, interp, 1, argc, argv, &theDomain);
  
  if (OPS_sectionWeight() < 0)
    return TCL_ERROR;

  return TCL_OK;
}

int 
sectionTag(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  OPS_ResetInputNoBuilder(clientData, interp, 1, argc, argv, &theDomain);
  
  if (OPS_sectionTag() < 0)
    return TCL_ERROR;

  return TCL_OK;
}

int 
sectionDisplacement(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  OPS_ResetInputNoBuilder(clientData, interp, 1, argc, argv, &theDomain);
  
  if (OPS_sectionDisplacement() < 0)
    return TCL_ERROR;

  return TCL_OK;
}

int 
sectionStiffness(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  // make sure at least one other argument to contain type of system
  if (argc < 3) {
    opserr << "WARNING want - sectionStiffness eleTag? secNum? \n";
    return TCL_ERROR;
  }    
  
  //opserr << "sectionDeformation: ";
  //for (int i = 0; i < argc; i++) 
  //  opserr << argv[i] << ' ' ;
  //opserr << endln;

  int tag, secNum;

  if (Tcl_GetInt(interp, argv[1], &tag) != TCL_OK) {
    opserr << "WARNING sectionStiffness eleTag? secNum? - could not read eleTag? \n";
    return TCL_ERROR;	        
  }    
  if (Tcl_GetInt(interp, argv[2], &secNum) != TCL_OK) {
    opserr << "WARNING sectionStiffness eleTag? secNum? - could not read secNum? \n";
    return TCL_ERROR;	        
  }    

  Element *theElement = theDomain.getElement(tag);
  if (theElement == 0) {
    opserr << "WARNING sectionStiffness element with tag " << tag << " not found in domain \n";
    return TCL_ERROR; 
  }

  int argcc = 3;
  char a[80] = "section";
  char b[80];
  sprintf(b, "%d", secNum);
  char c[80] = "stiffness";
  const char *argvv[3];
  argvv[0] = a;
  argvv[1] = b;
  argvv[2] = c;

  DummyStream dummy;

  Response *theResponse = theElement->setResponse(argvv, argcc, dummy);
  if (theResponse == 0) {
    char buffer [] = "0.0";
    Tcl_SetResult(interp, buffer, TCL_VOLATILE);
    return TCL_OK;
  }

  theResponse->getResponse();
  Information &info = theResponse->getInformation();

  const Matrix &theMat = *(info.theMatrix);
  int nsdof = theMat.noCols();

  char buffer[200];
  for (int i = 0; i < nsdof; i++) {
    for (int j = 0; j < nsdof; j++) {
      sprintf(buffer,"%12.8g ",theMat(i,j));
      Tcl_AppendResult(interp, buffer, NULL);
    }
  }
  
  delete theResponse;

  return TCL_OK;
}

int 
sectionFlexibility(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  // make sure at least one other argument to contain type of system
  if (argc < 3) {
    opserr << "WARNING want - sectionFlexibility eleTag? secNum? \n";
    return TCL_ERROR;
  }    
  
  //opserr << "sectionDeformation: ";
  //for (int i = 0; i < argc; i++) 
  //  opserr << argv[i] << ' ' ;
  //opserr << endln;

  int tag, secNum;

  if (Tcl_GetInt(interp, argv[1], &tag) != TCL_OK) {
    opserr << "WARNING sectionFlexibility eleTag? secNum? - could not read eleTag? \n";
    return TCL_ERROR;	        
  }    
  if (Tcl_GetInt(interp, argv[2], &secNum) != TCL_OK) {
    opserr << "WARNING sectionFlexibility eleTag? secNum? - could not read secNum? \n";
    return TCL_ERROR;	        
  }    

  Element *theElement = theDomain.getElement(tag);
  if (theElement == 0) {
    opserr << "WARNING sectionFlexibility element with tag " << tag << " not found in domain \n";
    return TCL_ERROR; 
  }

  int argcc = 3;
  char a[80] = "section";
  char b[80];
  sprintf(b, "%d", secNum);
  char c[80] = "flexibility";
  const char *argvv[3];
  argvv[0] = a;
  argvv[1] = b;
  argvv[2] = c;

  DummyStream dummy;

  Response *theResponse = theElement->setResponse(argvv, argcc, dummy);
  if (theResponse == 0) {
    char buffer[] = "0.0";
    Tcl_SetResult(interp, buffer, TCL_VOLATILE);
    return TCL_OK;
  }

  theResponse->getResponse();
  Information &info = theResponse->getInformation();

  const Matrix &theMat = *(info.theMatrix);
  int nsdof = theMat.noCols();

  char buffer[200];
  for (int i = 0; i < nsdof; i++) {
    for (int j = 0; j < nsdof; j++) {
      sprintf(buffer,"%12.8g ",theMat(i,j));
      Tcl_AppendResult(interp, buffer, NULL);
    }
  }
  
  delete theResponse;

  return TCL_OK;
}


int 
basicDeformation(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  // make sure at least one other argument to contain type of system
  if (argc < 2) {
    opserr << "WARNING want - basicDeformation eleTag? \n";
    return TCL_ERROR;
  }    
  
  //opserr << "sectionDeformation: ";
  //for (int i = 0; i < argc; i++) 
  //  opserr << argv[i] << ' ' ;
  //opserr << endln;

  int tag;

  if (Tcl_GetInt(interp, argv[1], &tag) != TCL_OK) {
    opserr << "WARNING basicDeformation eleTag? dofNum? - could not read eleTag? \n";
    return TCL_ERROR;	        
  }
  /*    
  if (Tcl_GetInt(interp, argv[2], &secNum) != TCL_OK) {
    opserr << "WARNING basicDeformation eleTag? dofNum? - could not read dofNum? \n";
    return TCL_ERROR;	        
  }    
  */

  Element *theElement = theDomain.getElement(tag);
  if (theElement == 0) {
    opserr << "WARNING basicDeformation element with tag " << tag << " not found in domain \n";
    return TCL_ERROR; 
  }

  int argcc = 1;
  char a[80] = "basicDeformation";
  const char *argvv[1];
  argvv[0] = a;

  DummyStream dummy;

  Response *theResponse = theElement->setResponse(argvv, argcc, dummy);
  if (theResponse == 0) {
    char buffer [] = "0.0";
    Tcl_SetResult(interp, buffer, TCL_VOLATILE);
    return TCL_OK;
  }

  theResponse->getResponse();
  Information &info = theResponse->getInformation();

  const Vector &theVec = *(info.theVector);
  int nbf = theVec.Size();

  char buffer[200];
  for (int i = 0; i < nbf; i++) {
    sprintf(buffer, "%12.8f ", theVec(i));
    Tcl_AppendResult(interp, buffer, NULL);
  }

  delete theResponse;

  return TCL_OK;
}

int 
basicForce(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  // make sure at least one other argument to contain type of system
  if (argc < 2) {
    opserr << "WARNING want - basicForce eleTag? \n";
    return TCL_ERROR;
  }    
  
  //opserr << "sectionDeformation: ";
  //for (int i = 0; i < argc; i++) 
  //  opserr << argv[i] << ' ' ;
  //opserr << endln;

  int tag;

  if (Tcl_GetInt(interp, argv[1], &tag) != TCL_OK) {
    opserr << "WARNING basicForce eleTag? dofNum? - could not read eleTag? \n";
    return TCL_ERROR;	        
  }
  /*    
  if (Tcl_GetInt(interp, argv[2], &secNum) != TCL_OK) {
    opserr << "WARNING basicDeformation eleTag? dofNum? - could not read dofNum? \n";
    return TCL_ERROR;	        
  }    
  */

  Element *theElement = theDomain.getElement(tag);
  if (theElement == 0) {
    opserr << "WARNING basicDeformation element with tag " << tag << " not found in domain \n";
    return TCL_ERROR; 
  }

  int argcc = 1;
  char a[80] = "basicForce";
  const char *argvv[1];
  argvv[0] = a;

  DummyStream dummy;

  Response *theResponse = theElement->setResponse(argvv, argcc, dummy);
  if (theResponse == 0) {
    char buffer[] = "0.0";
    Tcl_SetResult(interp, buffer, TCL_VOLATILE);
    return TCL_OK;
  }

  theResponse->getResponse();
  Information &info = theResponse->getInformation();

  const Vector &theVec = *(info.theVector);
  int nbf = theVec.Size();

  char buffer[200];
  for (int i = 0; i < nbf; i++) {
    sprintf(buffer, "%12.8f ", theVec(i));
    Tcl_AppendResult(interp, buffer, NULL);
  }

  delete theResponse;

  return TCL_OK;
}

int 
basicStiffness(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  // make sure at least one other argument to contain type of system
  if (argc < 2) {
    opserr << "WARNING want - basicStiffness eleTag? \n";
    return TCL_ERROR;
  }    
  
  //opserr << "sectionDeformation: ";
  //for (int i = 0; i < argc; i++) 
  //  opserr << argv[i] << ' ' ;
  //opserr << endln;

  int tag;

  if (Tcl_GetInt(interp, argv[1], &tag) != TCL_OK) {
    opserr << "WARNING basicStiffness eleTag? - could not read eleTag? \n";
    return TCL_ERROR;	        
  }
  /*    
  if (Tcl_GetInt(interp, argv[2], &secNum) != TCL_OK) {
    opserr << "WARNING basicDeformation eleTag? dofNum? - could not read dofNum? \n";
    return TCL_ERROR;	        
  }    
  */

  Element *theElement = theDomain.getElement(tag);
  if (theElement == 0) {
    opserr << "WARNING basicStiffness element with tag " << tag << " not found in domain \n";
    return TCL_ERROR; 
  }

  int argcc = 1;
  char a[80] = "basicStiffness";
  const char *argvv[1];
  argvv[0] = a;

  DummyStream dummy;

  Response *theResponse = theElement->setResponse(argvv, argcc, dummy);
  if (theResponse == 0) {
    char buffer[] = "0.0";
    Tcl_SetResult(interp, buffer, TCL_VOLATILE);
    return TCL_OK;
  }

  theResponse->getResponse();
  Information &info = theResponse->getInformation();

  const Matrix &theMatrix = *(info.theMatrix);
  int nbf = theMatrix.noCols();

  char buffer[200];
  for (int i = 0; i < nbf; i++) {
    for (int j = 0; j < nbf; j++) {
      sprintf(buffer, "%12.8f ", theMatrix(i,j));
      Tcl_AppendResult(interp, buffer, NULL);
    }
  }

  delete theResponse;

  return TCL_OK;
}

// added by C.McGann, U.Washington
int
InitialStateAnalysis(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  if (argc < 2) {
    opserr << "WARNING: Incorrect number of arguments for InitialStateAnalysis command" << endln;
    return TCL_ERROR;
  }
  
  if (strcmp(argv[1],"on") == 0) {
    opserr << "InitialStateAnalysis ON" << endln;

    // set global variable to true
    // FMK changes for parallel:
    // ops_InitialStateAnalysis = true;

    // Ladruno: backport upstream 191c67c2d — addParameter stored the pointer, the
    // delete left the domain map dangling (double free at wipe); setDomain only
    // flips the ops_InitialStateAnalysis global, nothing needs to stay registered
    InitialStateParameter theP(true);
    theP.setDomain(&theDomain);

    return TCL_OK;
    
  } else if (strcmp(argv[1],"off") == 0) {
    opserr << "InitialStateAnalysis OFF" <<endln;
    
    // call revert to start to zero the displacements
    theDomain.revertToStart();
    
    // set global variable to false
    // FMK changes for parallel
    // ops_InitialStateAnalysis = false;
    // Ladruno: backport upstream 191c67c2d (see "on" branch above)
    InitialStateParameter theP(false);
    theP.setDomain(&theDomain);

    return TCL_OK;
    
  } else {
    opserr << "WARNING: Incorrect arguments - want InitialStateAnalysis on, or InitialStateAnalysis off" << endln;
    
    return TCL_ERROR;		
  }
}

int 
computeGradients(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
#ifdef _RELIABILITY
  if (theSensitivityAlgorithm != 0)
    theSensitivityAlgorithm->computeSensitivities();
#endif
    return TCL_OK;
}
// AddingSensitivity:END //////////////////////////////////////


int 
startTimer(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  if (theTimer == 0)
    theTimer = new Timer();
  
  theTimer->start();
  return TCL_OK;
}

int 
stopTimer(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  if (theTimer == 0)
    return TCL_OK;
  
  theTimer->pause();
  opserr << *theTimer;
  return TCL_OK;
}

int 
rayleighDamping(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  if (argc < 5) { 
    opserr << "WARNING rayleigh alphaM? betaK? betaK0? betaKc? - not enough arguments to command\n";
    return TCL_ERROR;
  }
  double alphaM, betaK, betaK0, betaKc;
  if (Tcl_GetDouble(interp, argv[1], &alphaM) != TCL_OK) {
    opserr << "WARNING rayleigh alphaM? betaK? betaK0? betaKc? - could not read alphaM? \n";
    return TCL_ERROR;	        
  }    
  if (Tcl_GetDouble(interp, argv[2], &betaK) != TCL_OK) {
    opserr << "WARNING rayleigh alphaM? betaK? betaK0? betaKc? - could not read betaK? \n";
    return TCL_ERROR;	        
  }        
  if (Tcl_GetDouble(interp, argv[3], &betaK0) != TCL_OK) {
    opserr << "WARNING rayleigh alphaM? betaK? betaK0? betaKc? - could not read betaK0? \n";
    return TCL_ERROR;	        
  }        
  if (Tcl_GetDouble(interp, argv[4], &betaKc) != TCL_OK) {
    opserr << "WARNING rayleigh alphaM? betaK? betaK0? betaKc? - could not read betaKc? \n";
    return TCL_ERROR;	        
  }        
  
  theDomain.setRayleighDampingFactors(alphaM, betaK, betaK0, betaKc);

  return TCL_OK;
}



int 
modalDamping(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  if (argc < 2) { 
    opserr << "WARNING modalDamping ?factor - not enough arguments to command\n";
    return TCL_ERROR;
  }

  if (numEigen == 0 || theEigenSOE == 0) {
    opserr << "WARNING - modalDamping - eigen command needs to be called first - NO MODAL DAMPING APPLIED\n ";
  }

  int numModes = argc - 1;
  double factor;
  Vector modalDampingValues(numEigen);

  if (numModes != 1 && numModes < numEigen) {
    opserr << "WARNING modalDamping - fewer damping factors than modes were specified\n";
    opserr << "                     - zero damping will be applied to un-specified modes" << endln;
  }
  if (numModes > numEigen) {
    opserr << "WARNING modalDamping - more damping factors than modes were specifed\n";
    opserr << "                     - ignoring additional damping factors" << endln;
  }    

  // 
  // read in values and set factors
  //

  if (numModes == 1) {
    if (Tcl_GetDouble(interp, argv[1], &factor) != TCL_OK) {
      opserr << "WARNING modalDamping - could not read factor for all modes \n";
      return TCL_ERROR;	        
    }        
    
    for (int i=0; i<numEigen; i++)
      modalDampingValues[i] = factor;
  }
  else {
    for (int i=0; i<numModes; i++) {
      if (Tcl_GetDouble(interp, argv[1+i], &factor) != TCL_OK) {
	opserr << "WARNING modalDamping - could not read factor for model " << i+1 << endln;
	return TCL_ERROR;	        
      }        
      modalDampingValues[i] = factor;    
    } 
    for (int i = numModes; i < numEigen; i++)
      modalDampingValues[i] = 0.0;
  }
  
  // set factors in domain
  theDomain.setModalDampingFactors(&modalDampingValues, true);

  return TCL_OK;
}

int 
modalDampingQ(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  if (argc < 2) { 
    opserr << "WARNING modalDampingQ ?factor - not enough arguments to command\n";
    return TCL_ERROR;
  }

  if (numEigen == 0 || theEigenSOE == 0) {
    opserr << "WARNING - modalDampingQ - eigen command needs to be called first - NO MODAL DAMPING APPLIED\n ";
  }


  int numModes = argc - 1;
  double factor = 0;
  Vector modalDampingValues(numEigen);

  if (numModes != 1 && numModes < numEigen) {
    opserr << "WARNING modalDampingQ - fewer damping factors than modes were specified\n";
    opserr << "                      - zero damping will be applied to un-specified modes" << endln;
  }
  if (numModes > numEigen) {
    opserr << "WARNING modalDampingQ - more damping factors than modes were specifed\n";
    opserr << "                      - ignoring additional damping factors" << endln;
  }    

  // 
  // read in values and set factors
  //

  if (numModes == 1) {
    if (Tcl_GetDouble(interp, argv[1], &factor) != TCL_OK) {
      opserr << "WARNING modalDampingQ - could not read factor for all modes \n";
      return TCL_ERROR;	        
    }        
    
    for (int i=0; i<numEigen; i++)
      modalDampingValues[i] = factor;
  }
  else {
    for (int i=0; i<numModes; i++) {
      if (Tcl_GetDouble(interp, argv[1+i], &factor) != TCL_OK) {
	opserr << "WARNING modalDampingQ - could not read factor for model " << i+1 << endln;
	return TCL_ERROR;	        
      }        
      modalDampingValues[i] = factor;    
    } 
    for (int i = numModes; i < numEigen; i++)
      modalDampingValues[i] = 0.0;
  }

  // set factors in domain
  theDomain.setModalDampingFactors(&modalDampingValues, false);

  return TCL_OK;
}





int 
setElementRayleighDampingFactors(ClientData clientData, 
				 Tcl_Interp *interp, 
				 int argc, 
				 TCL_Char **argv)
{
  if (argc < 6) { 
    opserr << "WARNING setElementRayleighDampingFactors eleTag? alphaM? betaK? betaK0? betaKc? - not enough arguments to command\n";
    return TCL_ERROR;
  }
  int eleTag;
  double alphaM, betaK, betaK0, betaKc;

  if (Tcl_GetInt(interp, argv[1], &eleTag) != TCL_OK) {
    opserr << "WARNING rayleigh alphaM? betaK? betaK0? betaKc? - could not read eleTag? \n";
    return TCL_ERROR;	        
  }    


  if (Tcl_GetDouble(interp, argv[2], &alphaM) != TCL_OK) {
    opserr << "WARNING rayleigh alphaM? betaK? betaK0? betaKc? - could not read alphaM? \n";
    return TCL_ERROR;	        
  }    
  if (Tcl_GetDouble(interp, argv[3], &betaK) != TCL_OK) {
    opserr << "WARNING rayleigh alphaM? betaK? betaK0? betaKc? - could not read betaK? \n";
    return TCL_ERROR;	        
  }        
  if (Tcl_GetDouble(interp, argv[4], &betaK0) != TCL_OK) {
    opserr << "WARNING rayleigh alphaM? betaK? betaK0? betaKc? - could not read betaK0? \n";
    return TCL_ERROR;	        
  }        
  if (Tcl_GetDouble(interp, argv[5], &betaKc) != TCL_OK) {
    opserr << "WARNING rayleigh alphaM? betaK? betaK0? betaKc? - could not read betaKc? \n";
    return TCL_ERROR;	        
  }        

  Element *theEle = theDomain.getElement(eleTag);
  theEle->setRayleighDampingFactors(alphaM, betaK, betaK0, betaKc);
  return TCL_OK;
}


extern int
TclAddMeshRegion(ClientData clientData, Tcl_Interp *interp, int argc, 
	     TCL_Char **argv, Domain &theDomain);

int 
addRegion(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
    OPS_ResetInputNoBuilder(clientData, interp, 1, argc, argv, &theDomain);
  return TclAddMeshRegion(clientData, interp, argc, argv, theDomain);
}

int 
logFile(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{

  if (argc < 2) { 
    opserr << "WARNING logFile fileName? - no filename supplied\n";
    return TCL_ERROR;
  }
  openMode mode = OVERWRITE;
  bool echo = true;

  int cArg = 2;
  while (cArg < argc) {
    if (strcmp(argv[cArg],"-append") == 0) 
      mode = APPEND;
    if (strcmp(argv[cArg],"-noEcho") == 0) 
      echo = false;
    cArg++;
  }

  if (opserr.setFile(argv[1], mode, echo) < 0) 
    opserr << "WARNING logFile " << argv[1] << " failed to set the file\n";

  const char *pwd = getInterpPWD(interp);  
  simulationInfo.addOutputFile(argv[1], pwd);

  return TCL_OK;
}


int 
setPrecision(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{

  if (argc < 2) { 
    opserr << "WARNING setPrecision precision? - no precision value supplied\n";
    return TCL_ERROR;
  }
  int precision;
  if (Tcl_GetInt(interp, argv[1], &precision) != TCL_OK) {
    opserr << "WARNING setPrecision precision? - error reading precision value supplied\n";
    return TCL_ERROR;
  }
  opserr.setPrecision(precision);

  return TCL_OK;
}


int 
exit(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  Tcl_Finalize();
  return TCL_OK;
}



int 
getPID(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  int pid = 0;
#ifdef _PARALLEL_INTERPRETERS
  if (theMachineBroker != 0)
    pid =  theMachineBroker->getPID();
#endif

#ifdef _PARALLEL_PROCESSING
  if (theMachineBroker != 0)
    pid =  theMachineBroker->getPID();
#endif

  // now we copy the value to the tcl string that is returned
  char buffer[30];
  sprintf(buffer,"%d",pid);
  Tcl_SetResult(interp, buffer, TCL_VOLATILE);

  return TCL_OK;  
}


int 
getNP(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  int np = 1;
#ifdef _PARALLEL_INTERPRETERS
  if (theMachineBroker != 0)
    np =  theMachineBroker->getNP();
#endif

#ifdef _PARALLEL_PROCESSING
  if (theMachineBroker != 0)
    np =  theMachineBroker->getNP();
#endif

  // now we copy the value to the tcl string that is returned
  char buffer[30];
  sprintf(buffer,"%d",np);
  Tcl_SetResult(interp, buffer, TCL_VOLATILE);

  return TCL_OK;  
}

int
getNumElements(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  char buffer[20];

  sprintf(buffer, "%d ", theDomain.getNumElements());
  Tcl_AppendResult(interp, buffer, NULL);

  return TCL_OK;
}

int
getEleClassTags(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{

  if (argc == 1) {
	Element *theEle;
	ElementIter &eleIter = theDomain.getElements();

	char buffer[20];

        while ((theEle = eleIter()) != 0) {
          sprintf(buffer, "%d ", theEle->getClassTag());
          Tcl_AppendResult(interp, buffer, NULL);
        }
  } else if (argc == 2) {
	int eleTag;

	if (Tcl_GetInt(interp, argv[1], &eleTag) != TCL_OK) {
	  opserr << "WARNING getParamValue -- could not read paramTag \n";
	  return TCL_ERROR;
	}

	Element *theEle = theDomain.getElement(eleTag);

	char buffer[20];

	sprintf(buffer, "%d ", theEle->getClassTag());
	Tcl_AppendResult(interp, buffer, NULL);

  } else {
    opserr << "WARNING want - getEleClassTags <eleTag?>\n" << endln;
    return TCL_ERROR;
  }

  return TCL_OK;
}

int
getEleLoadClassTags(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{

  if (argc == 1) {
	LoadPattern *thePattern;
	LoadPatternIter &thePatterns = theDomain.getLoadPatterns();

	char buffer[20];

	while ((thePattern = thePatterns()) != 0) {
	  ElementalLoadIter theEleLoads = thePattern->getElementalLoads();
	  ElementalLoad *theLoad;

	  while ((theLoad = theEleLoads()) != 0) {
		sprintf(buffer, "%d ", theLoad->getClassTag());
		Tcl_AppendResult(interp, buffer, NULL);
	  }
	}

  } else if (argc == 2) {
	int patternTag;

	if (Tcl_GetInt(interp, argv[1], &patternTag) != TCL_OK) {
	  opserr << "WARNING getEleLoadClassTags -- could not read patternTag\n";
	  return TCL_ERROR;
	}

	LoadPattern *thePattern = theDomain.getLoadPattern(patternTag);
    if (thePattern == nullptr) {
	  opserr << "ERROR load pattern with tag " << patternTag << " not found in domain -- getEleLoadClassTags\n";
	  return TCL_ERROR;
	}

	ElementalLoadIter theEleLoads = thePattern->getElementalLoads();
	ElementalLoad* theLoad;

	char buffer[20];

	while ((theLoad = theEleLoads()) != 0) {
	  sprintf(buffer, "%d ", theLoad->getClassTag());
	  Tcl_AppendResult(interp, buffer, NULL);
	}

  } else {
    opserr << "WARNING want - getEleLoadClassTags <patternTag?>\n" << endln;
    return TCL_ERROR;
  }

  return TCL_OK;
}

int
getEleLoadTags(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{

  if (argc == 1) {
	LoadPattern *thePattern;
	LoadPatternIter &thePatterns = theDomain.getLoadPatterns();

	char buffer[20];

	while ((thePattern = thePatterns()) != 0) {
	  ElementalLoadIter theEleLoads = thePattern->getElementalLoads();
	  ElementalLoad *theLoad;

	  while ((theLoad = theEleLoads()) != 0) {
		sprintf(buffer, "%d ", theLoad->getElementTag());
		Tcl_AppendResult(interp, buffer, NULL);
	  }
	}

  } else if (argc == 2) {
	int patternTag;

	if (Tcl_GetInt(interp, argv[1], &patternTag) != TCL_OK) {
	  opserr << "WARNING getEleLoadTags -- could not read patternTag \n";
	  return TCL_ERROR;
	}

	LoadPattern *thePattern = theDomain.getLoadPattern(patternTag);
    if (thePattern == nullptr) {
	  opserr << "ERROR load pattern with tag " << patternTag << " not found in domain -- getEleLoadTags\n";
	  return TCL_ERROR;
	}

	ElementalLoadIter theEleLoads = thePattern->getElementalLoads();
	ElementalLoad* theLoad;

	char buffer[20];

	while ((theLoad = theEleLoads()) != 0) {
	  sprintf(buffer, "%d ", theLoad->getElementTag());
	  Tcl_AppendResult(interp, buffer, NULL);
	}

  } else {
    opserr << "WARNING want - getEleLoadTags <patternTag?>\n" << endln;
    return TCL_ERROR;
  }

  return TCL_OK;
}

int
getEleLoadData(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{

  if (argc == 1) {
	LoadPattern *thePattern;
	LoadPatternIter &thePatterns = theDomain.getLoadPatterns();

	char buffer[40];
	int typeEL;

	while ((thePattern = thePatterns()) != 0) {
	  ElementalLoadIter &theEleLoads = thePattern->getElementalLoads();
	  ElementalLoad *theLoad;

	  while ((theLoad = theEleLoads()) != 0) {
		const Vector &eleLoadData = theLoad->getData(typeEL, 1.0);

		int eleLoadDataSize = eleLoadData.Size();
		opserr << "eleLoadDataSize: "<< eleLoadDataSize << "\n";
		for (int i = 0; i < eleLoadDataSize; i++) {
		  sprintf(buffer, "%35.20f ", eleLoadData(i));
		  Tcl_AppendResult(interp, buffer, NULL);
		}
	  }
	}

  } else if (argc == 2) {
	int patternTag;

	if (Tcl_GetInt(interp, argv[1], &patternTag) != TCL_OK) {
	  opserr << "WARNING getEleLoadData -- could not read patternTag \n";
	  return TCL_ERROR;
	}

	LoadPattern *thePattern = theDomain.getLoadPattern(patternTag);
    if (thePattern == nullptr) {
	  opserr << "ERROR load pattern with tag " << patternTag << " not found in domain -- getEleLoadData\n";
	  return TCL_ERROR;
	}

	ElementalLoadIter theEleLoads = thePattern->getElementalLoads();
	ElementalLoad* theLoad;

	int typeEL;
	char buffer[40];

	while ((theLoad = theEleLoads()) != 0) {
		const Vector &eleLoadData = theLoad->getData(typeEL, 1.0);

		int eleLoadDataSize = eleLoadData.Size();
		for (int i = 0; i < eleLoadDataSize; i++) {
		  sprintf(buffer, "%35.20f ", eleLoadData(i));
		  Tcl_AppendResult(interp, buffer, NULL);
		}

	}

  } else {
    opserr << "WARNING want - getEleLoadTags <patternTag?>\n" << endln;
    return TCL_ERROR;
  }

  return TCL_OK;
}

int
getNodeLoadTags(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{

  if (argc == 1) {
	LoadPattern *thePattern;
	LoadPatternIter &thePatterns = theDomain.getLoadPatterns();

	char buffer[20];

	while ((thePattern = thePatterns()) != 0) {
	  NodalLoadIter theNodLoads = thePattern->getNodalLoads();
	  NodalLoad *theNodLoad;

	  while ((theNodLoad = theNodLoads()) != 0) {
		sprintf(buffer, "%d ", theNodLoad->getNodeTag());
		Tcl_AppendResult(interp, buffer, NULL);
	  }
	}

  } else if (argc == 2) {
	int patternTag;

	if (Tcl_GetInt(interp, argv[1], &patternTag) != TCL_OK) {
	  opserr << "WARNING getNodeLoadTags -- could not read patternTag \n";
	  return TCL_ERROR;
	}

	LoadPattern *thePattern = theDomain.getLoadPattern(patternTag);
    if (thePattern == nullptr) {
	  opserr << "ERROR load pattern with tag " << patternTag << " not found in domain -- getNodeLoadTags\n";
	  return TCL_ERROR;
	}

	NodalLoadIter theNodLoads = thePattern->getNodalLoads();
	NodalLoad* theNodLoad;

	char buffer[20];

	while ((theNodLoad = theNodLoads()) != 0) {
	  sprintf(buffer, "%d ", theNodLoad->getNodeTag());
	  Tcl_AppendResult(interp, buffer, NULL);
	}

  } else {
    opserr << "WARNING want - getNodeLoadTags <patternTag?>\n" << endln;
    return TCL_ERROR;
  }

  return TCL_OK;
}

int
getNodeLoadData(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{

  if (argc == 1) {
	LoadPattern *thePattern;
	LoadPatternIter &thePatterns = theDomain.getLoadPatterns();

	char buffer[40];
	int typeEL;

	while ((thePattern = thePatterns()) != 0) {
	  NodalLoadIter &theNodeLoads = thePattern->getNodalLoads();
	  NodalLoad *theNodLoad;

	  while ((theNodLoad = theNodeLoads()) != 0) {
		const Vector &eleLoadData = theNodLoad->getData(typeEL);

		int eleLoadDataSize = eleLoadData.Size();
		opserr << "eleLoadDataSize: "<< eleLoadDataSize << "\n";
		for (int i = 0; i < eleLoadDataSize; i++) {
		  sprintf(buffer, "%35.20f ", eleLoadData(i));
		  Tcl_AppendResult(interp, buffer, NULL);
		}
	  }
	}

  } else if (argc == 2) {
	int patternTag;

	if (Tcl_GetInt(interp, argv[1], &patternTag) != TCL_OK) {
	  opserr << "WARNING getNodeLoadData -- could not read patternTag \n";
	  return TCL_ERROR;
	}

	LoadPattern *thePattern = theDomain.getLoadPattern(patternTag);
    if (thePattern == nullptr) {
	  opserr << "ERROR load pattern with tag " << patternTag << " not found in domain -- getNodeLoadData\n";
	  return TCL_ERROR;
	}

	NodalLoadIter theNodeLoads = thePattern->getNodalLoads();
	NodalLoad* theNodLoad;

	int typeEL;
	char buffer[40];

	while ((theNodLoad = theNodeLoads()) != 0) {
		const Vector &eleLoadData = theNodLoad->getData(typeEL);

		int eleLoadDataSize = eleLoadData.Size();
		for (int i = 0; i < eleLoadDataSize; i++) {
		  sprintf(buffer, "%35.20f ", eleLoadData(i));
		  Tcl_AppendResult(interp, buffer, NULL);
		}

	}

  } else {
    opserr << "WARNING want - getNodeLoadTags <patternTag?>\n" << endln;
    return TCL_ERROR;
  }

  return TCL_OK;
}

int
getEleTags(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  Element *theEle;
  ElementIter &eleIter = theDomain.getElements();

  char buffer[20];

  while ((theEle = eleIter()) != 0) {
    sprintf(buffer, "%d ", theEle->getTag());
    Tcl_AppendResult(interp, buffer, NULL);
  }

  return TCL_OK;
}

int
getNodeTags(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  Node *theEle;
  NodeIter &eleIter = theDomain.getNodes();

  char buffer[20];

  while ((theEle = eleIter()) != 0) {
    sprintf(buffer, "%d ", theEle->getTag());
    Tcl_AppendResult(interp, buffer, NULL);
  }

  return TCL_OK;
}

int
getCrdTransfTags(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  ID crdTransfTags = OPS_getAllCrdTransfTags();  // Function defined in CrdTransf.h

  char buffer[20];

  for (int i = 0; i < crdTransfTags.Size(); ++i)
  {
    sprintf(buffer, "%d ", crdTransfTags(i));
    Tcl_AppendResult(interp, buffer, NULL);
  }

  return TCL_OK;
}

int
getParamTags(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  Parameter *theEle;
  ParameterIter &eleIter = theDomain.getParameters();

  char buffer[20];

  while ((theEle = eleIter()) != 0) {
    sprintf(buffer, "%d ", theEle->getTag());
    Tcl_AppendResult(interp, buffer, NULL);
  }

  return TCL_OK;
}

int
getParamValue(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  if (argc < 2) {
    opserr << "Insufficient arguments to getParamValue" << endln;
    return TCL_ERROR;
  }

  int paramTag;

  if (Tcl_GetInt(interp, argv[1], &paramTag) != TCL_OK) {
    opserr << "WARNING getParamValue -- could not read paramTag \n";
    return TCL_ERROR;	        
  }

  Parameter *theEle = theDomain.getParameter(paramTag);

  char buffer[40];

  sprintf(buffer, "%35.20f", theEle->getValue());
  Tcl_SetResult(interp, buffer, TCL_VOLATILE);

  return TCL_OK;
}

int
sdfResponse(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  OPS_ResetInputNoBuilder(clientData, interp, 1, argc, argv, &theDomain);
  if (OPS_sdfResponse() < 0)
    return TCL_ERROR;
  return TCL_OK;
}

int 
opsBarrier(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
#ifdef _PARALLEL_INTERPRETERS
  return MPI_Barrier(MPI_COMM_WORLD);
#endif

  return TCL_OK;  
}


int 
opsSend(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
#ifdef _PARALLEL_INTERPRETERS
  if (argc < 2)
    return TCL_OK;

  int otherPID = -1;
  int myPID =  theMachineBroker->getPID();
  int np =  theMachineBroker->getNP();
  const char *dataToSend = argv[argc-1];
  int msgLength = strlen(dataToSend)+1;
  
  const char *gMsg = dataToSend;
  //  strcpy(gMsg, dataToSend);
  
  if (strcmp(argv[1], "-pid") == 0 && argc > 3) {

    if (Tcl_GetInt(interp, argv[2], &otherPID) != TCL_OK) {
      opserr << "send -pid pid? data? - pid: " << argv[2] << " invalid\n";
      return TCL_ERROR;
    }

    if (otherPID > -1 && otherPID != myPID && otherPID < np) {
      
      MPI_Send((void *)(&msgLength), 1, MPI_INT, otherPID, 0, MPI_COMM_WORLD);
      MPI_Send((void *)gMsg, msgLength, MPI_CHAR, otherPID, 1, MPI_COMM_WORLD);

    } else {
      opserr << "send -pid pid? data? - pid: " << otherPID << " invalid\n";
      return TCL_ERROR;
    }

  } else {
    if (myPID == 0) { 
      MPI_Bcast((void *)(&msgLength), 1, MPI_INT,  0, MPI_COMM_WORLD);
      MPI_Bcast((void *)gMsg, msgLength, MPI_CHAR, 0, MPI_COMM_WORLD);
    } else {
      opserr << "send data - only process 0 can do a broadcast - you may need to kill the application";
      return TCL_ERROR;
    }
  }

#endif

  return TCL_OK;  
}


int 
opsRecv(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
#ifdef _PARALLEL_INTERPRETERS
  if (argc < 2)
    return TCL_OK;

  int otherPID = 0;
  int myPID =  theMachineBroker->getPID();
  int np =  theMachineBroker->getNP();
  TCL_Char *varToSet = argv[argc-1];

  int msgLength = 0;
  char *gMsg = 0;

  if (strcmp(argv[1], "-pid") == 0 && argc > 3) {

    bool fromAny = false;

    if ((strcmp(argv[2], "ANY") == 0) || (strcmp(argv[2],"ANY_SOURCE") == 0) ||
	(strcmp(argv[2], "MPI_ANY_SOURCE") == 0)) {
      fromAny = true;
    } else {
      if (Tcl_GetInt(interp, argv[2], &otherPID) != TCL_OK) {
	opserr << "recv -pid pid? data? - pid: " << argv[2] << " invalid\n";
	return TCL_ERROR;
      }
	}

    if (otherPID > -1 && otherPID < np) {
      MPI_Status status;
      
      if (fromAny == false)
		if (myPID != otherPID)
		MPI_Recv((void *)(&msgLength), 1, MPI_INT, otherPID, 0, MPI_COMM_WORLD, &status);
        else {
	  opserr << "recv -pid pid? data? - " << otherPID << " can't receive from self!\n";
	  return TCL_ERROR;
	}
      else {
	MPI_Recv((void *)(&msgLength), 1, MPI_INT, MPI_ANY_SOURCE, 0, MPI_COMM_WORLD, &status);
	otherPID = status.MPI_SOURCE;
	  }

      if (msgLength > 0) {
	gMsg = new char [msgLength];
	
	  MPI_Recv((void *)gMsg, msgLength, MPI_CHAR, otherPID, 1, MPI_COMM_WORLD, &status);

	Tcl_SetVar(interp, varToSet, gMsg, TCL_LEAVE_ERR_MSG);
      }

    } else {
      opserr << "recv -pid pid? data? - " << otherPID << " invalid\n";
      return TCL_ERROR;
    }
  } else {

    if (myPID != 0) {
      MPI_Bcast((void *)(&msgLength), 1, MPI_INT, 0, MPI_COMM_WORLD);

      if (msgLength > 0) {
	gMsg = new char [msgLength];

	MPI_Bcast((void *)gMsg, msgLength, MPI_CHAR, 0, MPI_COMM_WORLD);

	Tcl_SetVar(interp, varToSet, gMsg, TCL_LEAVE_ERR_MSG);
      }

    } else {
      opserr << "recv data - only process 0 can do a broadcast - you may need to kill the application";
      return TCL_ERROR;
    }
  }

#endif

  return TCL_OK;  
}


int
defaultUnits(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
    if (argc < 7) {
        opserr << "defaultUnits - missing a unit type want: defaultUnits -Force type? -Length type? -Time type?\n";
        return -1;
    }

    const char *force = 0;
    const char *length = 0;
    const char *time = 0;
    const char *temperature = "N/A";

    int count = 1;
    while (count < argc) {
        if ((strcmp(argv[count], "-force") == 0) || (strcmp(argv[count], "-Force") == 0)
            || (strcmp(argv[count], "-FORCE") == 0)) {
            force = argv[count + 1];
        }
        else if ((strcmp(argv[count], "-length") == 0) || (strcmp(argv[count], "-Length") == 0)
            || (strcmp(argv[count], "-LENGTH") == 0)) {
            length = argv[count + 1];
        }
        else if ((strcmp(argv[count], "-time") == 0) || (strcmp(argv[count], "-Time") == 0)
            || (strcmp(argv[count], "-TIME") == 0)) {
            time = argv[count + 1];
        }
        else if ((strcmp(argv[count], "-temperature") == 0) || (strcmp(argv[count], "-Temperature") == 0)
            || (strcmp(argv[count], "-TEMPERATURE") == 0) || (strcmp(argv[count], "-temp") == 0)
            || (strcmp(argv[count], "-Temp") == 0) || (strcmp(argv[count], "-TEMP") == 0)) {
            temperature = argv[count + 1];
        }
        else {
            opserr << "defaultUnits - unrecognized unit: " << argv[count] << " want: defaultUnits -Force type? -Length type? -Time type?\n";
            return -1;
        }
        count += 2;
    }

    if (length == 0 || force == 0 || time == 0) {
        opserr << "defaultUnits - missing a unit type want: defaultUnits -Force type? -Length type? -Time type?\n";
        return -1;
    }

    double lb, kip, n, kn, mn, kgf, tonf;
    double in, ft, mm, cm, m;
    double sec, msec;

    if ((strcmp(force, "lb") == 0) || (strcmp(force, "lbs") == 0)) {
        lb = 1.0;
    }
    else if ((strcmp(force, "kip") == 0) || (strcmp(force, "kips") == 0)) {
        lb = 0.001;
    }
    else if ((strcmp(force, "N") == 0)) {
        lb = 4.4482216152605;
    }
    else if ((strcmp(force, "kN") == 0) || (strcmp(force, "KN") == 0) || (strcmp(force, "kn") == 0)) {
        lb = 0.0044482216152605;
    }
    else if ((strcmp(force, "mN") == 0) || (strcmp(force, "MN") == 0) || (strcmp(force, "mn") == 0)) {
        lb = 0.0000044482216152605;
    }
    else if ((strcmp(force, "kgf") == 0)) {
        lb = 4.4482216152605 / 9.80665;
    }
    else if ((strcmp(force, "tonf") == 0)) {
        lb = 4.4482216152605 / 9.80665 / 1000.0;
    }
    else {
        lb = 1.0;
        opserr << "defaultUnits - unknown force type, valid options: lb, kip, N, kN, MN, kgf, tonf\n";
        return TCL_ERROR;
    }

    if ((strcmp(length, "in") == 0) || (strcmp(length, "inch") == 0)) {
        in = 1.0;
    }
    else if ((strcmp(length, "ft") == 0) || (strcmp(length, "feet") == 0)) {
        in = 1.0 / 12.0;
    }
    else if ((strcmp(length, "mm") == 0)) {
        in = 25.4;
    }
    else if ((strcmp(length, "cm") == 0)) {
        in = 2.54;
    }
    else if ((strcmp(length, "m") == 0)) {
        in = 0.0254;
    }
    else {
        in = 1.0;
        opserr << "defaultUnits - unknown length type, valid options: in, ft, mm, cm, m\n";
        return TCL_ERROR;
    }

    if ((strcmp(time, "sec") == 0) || (strcmp(time, "Sec") == 0)) {
        sec = 1.0;
    }
    else if ((strcmp(time, "msec") == 0) || (strcmp(time, "mSec") == 0)) {
        sec = 1000.0;
    }
    else {
        sec = 1.0;
        opserr << "defaultUnits - unknown time type, valid options: sec, msec\n";
        return TCL_ERROR;
    }

    kip = lb / 0.001;
    n = lb / 4.4482216152605;
    kn = lb / 0.0044482216152605;
    mn = lb / 0.0000044482216152605;
    kgf = lb / (4.4482216152605 / 9.80665);
    tonf = lb / (4.4482216152605 / 9.80665 / 1000.0);

    ft = in * 12.0;
    mm = in / 25.4;
    cm = in / 2.54;
    m = in / 0.0254;

    msec = sec * 0.001;

    char string[50];

    sprintf(string, "set lb %.18e", lb);   Tcl_Eval(interp, string);
    sprintf(string, "set lbf %.18e", lb);   Tcl_Eval(interp, string);
    sprintf(string, "set kip %.18e", kip);   Tcl_Eval(interp, string);
    sprintf(string, "set N %.18e", n);   Tcl_Eval(interp, string);
    sprintf(string, "set kN %.18e", kn);   Tcl_Eval(interp, string);
    sprintf(string, "set Newton %.18e", n);   Tcl_Eval(interp, string);
    sprintf(string, "set kNewton %.18e", kn);   Tcl_Eval(interp, string);
    sprintf(string, "set MN %.18e", mn);   Tcl_Eval(interp, string);
    sprintf(string, "set kgf %.18e", kgf);   Tcl_Eval(interp, string);
    sprintf(string, "set tonf %.18e", tonf);   Tcl_Eval(interp, string);

    sprintf(string, "set in %.18e", in);   Tcl_Eval(interp, string);
    sprintf(string, "set inch %.18e", in);   Tcl_Eval(interp, string);
    sprintf(string, "set ft %.18e", ft);   Tcl_Eval(interp, string);
    sprintf(string, "set mm %.18e", mm);   Tcl_Eval(interp, string);
    sprintf(string, "set cm %.18e", cm);   Tcl_Eval(interp, string);
    sprintf(string, "set m  %.18e", m);   Tcl_Eval(interp, string);
    sprintf(string, "set meter  %.18e", m);   Tcl_Eval(interp, string);

    sprintf(string, "set sec %.18e", sec);   Tcl_Eval(interp, string);
    sprintf(string, "set msec %.18e", msec);   Tcl_Eval(interp, string);

    double g = 32.174049*ft / (sec*sec);
    sprintf(string, "set g %.18e", g);   Tcl_Eval(interp, string);
    sprintf(string, "set kg %.18e", n*sec*sec / m);   Tcl_Eval(interp, string);
    sprintf(string, "set Mg %.18e", 1e3*n*sec*sec / m);   Tcl_Eval(interp, string);
    sprintf(string, "set slug %.18e", lb*sec*sec / ft);   Tcl_Eval(interp, string);
    sprintf(string, "set Pa %.18e", n / (m*m));   Tcl_Eval(interp, string);
    sprintf(string, "set kPa %.18e", 1e3*n / (m*m));   Tcl_Eval(interp, string);
    sprintf(string, "set MPa %.18e", 1e6*n / (m*m));   Tcl_Eval(interp, string);
    sprintf(string, "set psi %.18e", lb / (in*in));   Tcl_Eval(interp, string);
    sprintf(string, "set ksi %.18e", kip / (in*in));   Tcl_Eval(interp, string);
    sprintf(string, "set psf %.18e", lb / (ft*ft));   Tcl_Eval(interp, string);
    sprintf(string, "set ksf %.18e", kip / (ft*ft));   Tcl_Eval(interp, string);
    sprintf(string, "set pcf %.18e", lb / (ft*ft*ft));   Tcl_Eval(interp, string);
    sprintf(string, "set in2 %.18e", in*in);   Tcl_Eval(interp, string);
    sprintf(string, "set ft2 %.18e", ft*ft);   Tcl_Eval(interp, string);
    sprintf(string, "set mm2 %.18e", mm*mm);   Tcl_Eval(interp, string);
    sprintf(string, "set cm2 %.18e", cm*cm);   Tcl_Eval(interp, string);
    sprintf(string, "set m2 %.18e", m*m);   Tcl_Eval(interp, string);
    sprintf(string, "set in4 %.18e", in*in*in*in);   Tcl_Eval(interp, string);
    sprintf(string, "set ft4 %.18e", ft*ft*ft*ft);   Tcl_Eval(interp, string);
    sprintf(string, "set mm4 %.18e", mm*mm*mm*mm);   Tcl_Eval(interp, string);
    sprintf(string, "set cm4 %.18e", cm*cm*cm*cm);   Tcl_Eval(interp, string);
    sprintf(string, "set m4 %.18e", m*m*m*m);   Tcl_Eval(interp, string);
    sprintf(string, "set pi %.18e", 2.0*asin(1.0));   Tcl_Eval(interp, string);
    sprintf(string, "set PI %.18e", 2.0*asin(1.0));   Tcl_Eval(interp, string);

    int res = simulationInfo.setForceUnit(force);
    res += simulationInfo.setLengthUnit(length);
    res += simulationInfo.setTimeUnit(time);
    res += simulationInfo.setTemperatureUnit(temperature);

    return res;
}



const char * getInterpPWD(Tcl_Interp *interp) {
  static char *pwd = 0;

  if (pwd != 0)
    delete [] pwd;

#ifdef _TCL84
  Tcl_Obj *cwd = Tcl_FSGetCwd(interp);
  if (cwd != NULL) {
    int length;
    const char *objPWD = Tcl_GetStringFromObj(cwd, &length);
    pwd = new char[length+1];
    strcpy(pwd, objPWD);
    Tcl_DecrRefCount(cwd);	
  }
#else

  Tcl_DString buf;
  const char *objPWD = Tcl_GetCwd(interp, &buf);

  pwd = new char[strlen(objPWD)+1];
  strcpy(pwd, objPWD);

  Tcl_DStringFree(&buf);

#endif
  return pwd;
}


int 
OpenSeesExit(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  theDomain.clearAll();

#ifdef _PARALLEL_PROCESSING
  //
  // mpi clean up
  //

  if (theMachineBroker != 0) {
    theMachineBroker->shutdown();
    fprintf(stderr, "Process Terminating\n");
    //    delete theMachineBroker;
    //    theMachineBroker = 0;
  }
  MPI_Finalize();
#endif

#ifdef _PARALLEL_INTERPRETERS
  //
  // mpi clean up
  //

  if (theMachineBroker != 0) {
    theMachineBroker->shutdown();
    fprintf(stderr, "Process Terminating\n");
    //    delete theMachineBroker;
    //    theMachineBroker = 0;
  }
  MPI_Finalize();
#endif

  if (simulationInfoOutputFilename != 0) {
    simulationInfo.end();
    XmlFileStream simulationInfoOutputFile;
    simulationInfoOutputFile.setFile(simulationInfoOutputFilename);
    simulationInfoOutputFile.open();
    simulationInfoOutputFile << simulationInfo;
    simulationInfoOutputFile.close();
    simulationInfoOutputFilename = 0;
  }

  int returnCode = 0;
  if (argc > 1) {
    if (Tcl_GetInt(interp, argv[1], &returnCode) != TCL_OK) {
      opserr << "WARNING: OpenSeesExit - failed to read return code\n";
    }
  }
  Tcl_Exit(returnCode);

  return 0;
}



int stripOpenSeesXML(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{

  if (argc < 3) {
    opserr << "ERROR incorrect # args - stripXML input.xml output.dat <output.xml>\n";
    return -1;
  }

  const char *inputFile = argv[1];
  const char *outputDataFile = argv[2];
  const char *outputDescriptiveFile = 0;

  if (argc == 4)
    outputDescriptiveFile = argv[3];
  

  // open files
  ifstream theInputFile; 
  theInputFile.open(inputFile, ios::in);  
  if (theInputFile.bad()) {
    opserr << "stripXML - error opening input file: " << inputFile << endln;
    return -1;
  }

  ofstream theOutputDataFile; 
  theOutputDataFile.open(outputDataFile, ios::out);  
  if (theOutputDataFile.bad()) {
    opserr << "stripXML - error opening input file: " << outputDataFile << endln;
    return -1;
  }

  ofstream theOutputDescriptiveFile;
  if (outputDescriptiveFile != 0) {
    theOutputDescriptiveFile.open(outputDescriptiveFile, ios::out);  
    if (theOutputDescriptiveFile.bad()) {
      opserr << "stripXML - error opening input file: " << outputDescriptiveFile << endln;
      return -1;
    }
  }

  string line;
  bool spitData = false;
  while (! theInputFile.eof() ) {
    getline(theInputFile, line);
    const char *inputLine = line.c_str();

    if (spitData == true) {
      if (strstr(inputLine,"</Data>") != 0) 
	spitData = false;
    // else 
	// theOutputDataFile << line << endln;
    } else {
      const char *inputLine = line.c_str();
      if (strstr(inputLine,"<Data>") != 0) 
	spitData = true;
    // else if (outputDescriptiveFile != 0)
	// theOutputDescriptiveFile << line << endln;
    }
  }      
  
  theInputFile.close();
  theOutputDataFile.close();

  if (outputDescriptiveFile != 0)
    theOutputDescriptiveFile.close();

  return 0;
}

extern int binaryToText(const char *inputFilename, const char *outputFilename);
extern int textToBinary(const char *inputFilename, const char *outputFilename);

int convertBinaryToText(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  if (argc < 3) {
    opserr << "ERROR incorrect # args - convertBinaryToText inputFile outputFile\n";
    return -1;
  }

  const char *inputFile = argv[1];
  const char *outputFile = argv[2];

  return binaryToText(inputFile, outputFile);
}


int convertTextToBinary(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  if (argc < 3) {
    opserr << "ERROR incorrect # args - convertTextToBinary inputFile outputFile\n";
    return -1;
  }

  const char *inputFile = argv[1];
  const char *outputFile = argv[2];

  return textToBinary(inputFile, outputFile);
}

// apeGmsh #2034: a user `domainChange` is a stage barrier for the Ladruno
// recorder. Only this user command bumps it; internal Domain::domainChange()
// calls do not.
int domainChange(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  theDomain.domainChange();
  LADRUNO_STAGE_BARRIER();
  return TCL_OK;
}


int record(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  theDomain.record(false);
  return TCL_OK;
}


extern 
int peerSearchNGA(const char *eq,
		  const char *soilType,
		  const char *fault,
		  const char *magLo,
		  const char *magHi,
		  const char *distLo,
		  const char *distHi,
		  const char *vsLo,
		  const char *vsHi,
		  const char *pgaLo,
		  const char *pgaHi,
		  const char *latSW,
		  const char *latNE,
		  const char *lngSW,
		  const char *lngNW,
		  StringContainer &recordNames);

int 
peerNGA(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  StringContainer ngaRecordNames;
  const char *eq =0;
  const char *soilType = 0;
  const char *fault =0;
  const char *magLo =0;
  const char *magHi =0;
  const char *distLo =0;
  const char *distHi =0;
  const char *vsLo =0;
  const char *vsHi =0;
  const char *pgaLo =0;
  const char *pgaHi =0;
  const char *latSW =0;
  const char *latNE =0;
  const char *lngSW =0;
  const char *lngNW =0;

  int currentArg = 1;
  while (currentArg+1 < argc) {
    if (strcmp(argv[currentArg],"-eq") == 0) {
      eq = argv[currentArg+1];
    } else if (strcmp(argv[currentArg],"-fault") == 0) {
      fault = argv[currentArg+1];
    } else if (strcmp(argv[currentArg],"-soil") == 0) {
      soilType = argv[currentArg+1];
    } else if (strcmp(argv[currentArg],"-magLo") == 0) {
      magLo = argv[currentArg+1];      
    } else if (strcmp(argv[currentArg],"-magHi") == 0) {
      magHi = argv[currentArg+1];      
    } else if (strcmp(argv[currentArg],"-distLo") == 0) {
      distLo  = argv[currentArg+1];      
    } else if (strcmp(argv[currentArg],"-distHi") == 0) {
      distHi = argv[currentArg+1];      
    } else if (strcmp(argv[currentArg],"-vsLo") == 0) {
      vsLo = argv[currentArg+1];      
    } else if (strcmp(argv[currentArg],"-vsHi") == 0) {
      vsHi = argv[currentArg+1];      
    } else if (strcmp(argv[currentArg],"-pgaLo") == 0) {
      pgaLo = argv[currentArg+1];      
    } else if (strcmp(argv[currentArg],"-pgaHi") == 0) {
      pgaHi = argv[currentArg+1];      
    } else if (strcmp(argv[currentArg],"-latSW") == 0) {
      latSW = argv[currentArg+1];      
    } else if (strcmp(argv[currentArg],"-latNE") == 0) {
      latNE = argv[currentArg+1];      
    } else if (strcmp(argv[currentArg],"-lngSW") == 0) {
      lngSW = argv[currentArg+1];      
    } else if (strcmp(argv[currentArg],"-lngNW") == 0) {
      lngNW = argv[currentArg+1];     
    } 
    // unrecognized
    currentArg+=2;
  }        

  peerSearchNGA(eq,
		soilType,
		fault,
		magLo,
		magHi,
		distLo,
		distHi,
		vsLo,
		vsHi,
		pgaLo,
		pgaHi,
		latSW,
		latNE,
		lngSW,
		lngNW,
		ngaRecordNames);

  int numStrings = ngaRecordNames.getNumStrings();
  for (int i=0; i<numStrings; i++) {
    Tcl_AppendResult(interp, ngaRecordNames.getString(i), NULL);
    Tcl_AppendResult(interp, " ", NULL);
  }

  return TCL_OK;
}

int
totalCPU(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  char buffer[20];

  if (theAlgorithm == 0)
    return TCL_ERROR;

  sprintf(buffer, "%f", theAlgorithm->getTotalTimeCPU());
  Tcl_SetResult(interp, buffer, TCL_VOLATILE);

  return TCL_OK;
}

int
solveCPU(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  char buffer[20];

  if (theAlgorithm == 0)
    return TCL_ERROR;

  sprintf(buffer, "%f", theAlgorithm->getSolveTimeCPU());
  Tcl_SetResult(interp, buffer, TCL_VOLATILE);

  return TCL_OK;
}

int
accelCPU(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  char buffer[20];

  if (theAlgorithm == 0)
    return TCL_ERROR;

  sprintf(buffer, "%f", theAlgorithm->getAccelTimeCPU());
  Tcl_SetResult(interp, buffer, TCL_VOLATILE);

  return TCL_OK;
}

int
numFact(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  char buffer[20];

  if (theAlgorithm == 0)
    return TCL_ERROR;

  sprintf(buffer, "%d", theAlgorithm->getNumFactorizations());
  Tcl_SetResult(interp, buffer, TCL_VOLATILE);

  return TCL_OK;
}

int
systemSize(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  char buffer[20];

  if (theSOE == 0) {
    sprintf(buffer, "NO SYSTEM SET");
    return TCL_OK;
  }


  sprintf(buffer, "%d", theSOE->getNumEqn());
  Tcl_SetResult(interp, buffer, TCL_VOLATILE);

  return TCL_OK;
}

int
numIter(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  char buffer[20];

  if (theAlgorithm == 0)
    return TCL_ERROR;

  sprintf(buffer, "%d", theAlgorithm->getNumIterations());
  Tcl_SetResult(interp, buffer, TCL_VOLATILE);

  return TCL_OK;
}

int
elementActivate(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
	int eleTag;
	int argLoc = 1;
	int Nelements = argc;
	ID activate_us(0, Nelements);

	while (argLoc < argc && Tcl_GetInt(interp, argv[argLoc], &eleTag) == TCL_OK) {
		activate_us.insert(eleTag);
		++argLoc;
	}

	theDomain.activateElements(activate_us);

  return TCL_OK;
}

int 
elementDeactivate(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{

	int eleTag;
	int argLoc = 1;
	int Nelements = argc;
	ID deactivate_us(0, Nelements);

	while (argLoc < argc && Tcl_GetInt(interp, argv[argLoc], &eleTag) == TCL_OK) {
		deactivate_us.insert(eleTag);
		++argLoc;
	}

	theDomain.deactivateElements(deactivate_us);
  return TCL_OK;}

int
version(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  char buffer[20];


  sprintf(buffer, "%s", OPS_VERSION);
  Tcl_SetResult(interp, buffer, TCL_VOLATILE);

  return TCL_OK;
}

// Ladruno: build-stamp query — the git commit hash this binary was compiled from
// (CMake stamps `git log -1 --format=%H` into the OPENSEES_VERSION define, the same
// constant the banner prints). Machine-readable provenance: works with the banner
// suppressed and is plain ASCII.
int
ladrunoBuild(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  char buffer[64];

#ifdef OPENSEES_VERSION
  snprintf(buffer, sizeof(buffer), "%s", OPENSEES_VERSION);
#else
  snprintf(buffer, sizeof(buffer), "unknown");
#endif
  Tcl_SetResult(interp, buffer, TCL_VOLATILE);

  return TCL_OK;
}

// Ladruno WP-185 (apeGmsh#1667): classic-Tcl twin of `ladrunoSchema`. Same
// generator as the DL engines (SRC/interpreter/LadrunoSchema.h), with
// "engine":"classic" and this engine's command rows. No arguments.
int
ladrunoSchema(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  if (argc > 1) {
    opserr << "WARNING ladrunoSchema: takes no arguments, got '" << argv[1]
           << "' (schema v" << ladruno_schema::kSchemaVersion << ")\n";
    return TCL_ERROR;
  }
  std::string json, err;
  if (!ladruno_schema::render(ladruno_schema::ENGINE_CLASSIC, json, err)) {
    opserr << "WARNING ladrunoSchema: " << err.c_str() << "\n";
    return TCL_ERROR;
  }
  Tcl_SetResult(interp, (char *)json.c_str(), TCL_VOLATILE);
  return TCL_OK;
}

// Ladruno WP-107 (ADR-75b L3-1): classic-Tcl twin of `ladrunoThreads`. The ONE
// knob for the element state-determination loop's thread count.
//   ladrunoThreads       -> query
//   ladrunoThreads <n>   -> request n (clamped to >= 1); returns what was stored
//   ladrunoThreads <n> -hybrid -> also allow threads on an MPI binary (WP-192)
int
ladrunoThreads(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  char buffer[32];

  if (argc >= 2) {
    int n = 1;
    if (Tcl_GetInt(interp, argv[1], &n) != TCL_OK) {
      opserr << "WARNING ladrunoThreads: could not read the thread count as an "
             << "integer -- ignored, the count is unchanged.\n";
      return TCL_ERROR;
    }
    // The < 1 and > hardware-concurrency warnings live in
    // ladruno_setNumThreads (WP-107 red-team S7), so the env path and both
    // interpreter verbs say the same thing in the same words.
    int stored = ladruno_setNumThreads(n);
    // Ladruno WP-192: `-hybrid` acknowledges hybrid MPI+threads, the one way an
    // MPI binary honours the count (ladruno_hybridAllowed).
    for (int a = 2; a < argc; a++) {
      if (strcmp(argv[a], "-hybrid") == 0)
        ladruno_setHybridAllowed(true);
      else
        opserr << "WARNING ladrunoThreads: unknown option " << argv[a]
               << " -- ignored (known: -hybrid)\n";
    }
    if (stored > 1 && !ladruno_openmpCompiledIn())
      opserr << "WARNING ladrunoThreads: this binary was built WITHOUT "
             << "LADRUNO_OPENMP, so the element loop stays SERIAL no matter "
             << "what is requested.\n";
  }

  snprintf(buffer, sizeof(buffer), "%d", ladruno_getNumThreads());
  Tcl_SetResult(interp, buffer, TCL_VOLATILE);
  return TCL_OK;
}

// Ladruno (ADR-87 D2): classic-Tcl twin of `ladrunoMutation`. See
// OPS_LadrunoMutation in OpenSeesOutputCommands.cpp for why the gate must be
// able to ask a binary whether it is a mutant before trusting any result.
int
ladrunoMutation(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  char buffer[256];
  buffer[0] = '\0';

  struct { const char *name; int mode; } fams[] = {
    {"CONTINUUM", LADRUNO_MUTATE_CONTINUUM},
    {"UP",        LADRUNO_MUTATE_UP},
    {"CONTACT",   LADRUNO_MUTATE_CONTACT},
    {"EXPLICIT",  LADRUNO_MUTATE_EXPLICIT},
    {"SANISAND",  LADRUNO_MUTATE_SANISAND},
    {"SHELLMOD",  LADRUNO_MUTATE_SHELLMOD},   // Ladruno: ADR 91
    {"CPML",      LADRUNO_MUTATE_CPML},       // Ladruno: C-PML wave absorbing element
    {"MPM",       LADRUNO_MUTATE_MPM},        // Ladruno WP-232: explicit MPM engine
  };
  // Ladruno WP-232m (C10): modes 4-6 are the MPM contact mutants; Ladruno WP-301 (G1m): 7-9 the restart mutants
  const char *modeName[] = {"NONE", "ZERO", "SCALE", "IDENT", "NOAPPROACH", "NORMALFLIP", "NOFRICTION",
                              "RSTFRESH", "RSTNOTALLY", "RSTNOROWS", "RSTNOMF",   // Ladruno WP-303: + RSTNOMF
                              "GVSTARTLESS", "RSTSILENT"};   // Ladruno WP-306 (H5): + 11, 12

  // Ladruno: count derived from the table -- see the twin in
  // OpenSeesOutputCommands.cpp for why the hardcoded bound was a live hazard.
  const int nfams = (int)(sizeof(fams) / sizeof(fams[0]));
  for (int i = 0; i < nfams; i++) {
    if (fams[i].mode == LADRUNO_MUT_NONE)
      continue;
    if (buffer[0] != '\0')
      strncat(buffer, ",", sizeof(buffer) - strlen(buffer) - 1);
    strncat(buffer, fams[i].name, sizeof(buffer) - strlen(buffer) - 1);
    strncat(buffer, "=", sizeof(buffer) - strlen(buffer) - 1);
    const int m = fams[i].mode;
    strncat(buffer, (m >= 0 && m < (int)(sizeof(modeName) / sizeof(modeName[0]))) ? modeName[m] : "?",
            sizeof(buffer) - strlen(buffer) - 1);
  }

  if (buffer[0] == '\0')
    snprintf(buffer, sizeof(buffer), "none");
  buffer[sizeof(buffer) - 1] = '\0';
  Tcl_SetResult(interp, buffer, TCL_VOLATILE);

  return TCL_OK;
}

extern "C" int OpenSeesParseArgv(int argc, char **argv)
{
   if (argc > 1) {
	int currentArg = 1;
	while (currentArg < argc && argv[currentArg] != NULL) {

	  if ((strcmp(argv[currentArg], "-par") == 0) || (strcmp(argv[currentArg], "-Par") == 0)) {
	    
	    if (argc > (currentArg+2)) {
	      
	      char *parName = argv[currentArg+1];
	      char *parValue = argv[currentArg+2];
	      
	      // add a OpenSeesTcl_Parameter to end of list of parameters
	      OpenSeesTcl_Parameter *nextParam = new OpenSeesTcl_Parameter;
	      nextParam->name = new char [strlen(parName)+1];
	      strcpy(nextParam->name, parName);
	      nextParam->values = 0;
	      
	      if (theParameters == 0)
		theParameters = nextParam;
	      if (endParameters != 0)
		endParameters->next = nextParam;
	      nextParam->next = 0;
	      endParameters = nextParam;
	      
	      // now open par values files to create the values
	      char nextLine[1000];
	      FILE *valueFP = fopen(parValue,"r");
	      if (valueFP != 0) {
		OpenSeesTcl_ParameterValues *endValues = 0;
		
		while (fscanf(valueFP, "%s", nextLine) != EOF) {
		  
		  OpenSeesTcl_ParameterValues *nextValue = new OpenSeesTcl_ParameterValues;
		  nextValue->value = new char [strlen(nextLine)+1];
		  strcpy(nextValue->value, nextLine);
		  
		  if (nextParam->values == 0) {
		    nextParam->values = nextValue;
		  }
		if (endValues != 0)
		  endValues->next = nextValue;
		endValues = nextValue;
		nextValue->next = 0;	      
		}
		fclose(valueFP);
	      } else {
		
		OpenSeesTcl_ParameterValues *nextValue = new OpenSeesTcl_ParameterValues;		
		nextValue->value = new char [strlen(parValue)+1];
		
		strcpy(nextValue->value, parValue);
		
		nextParam->values = nextValue;
		nextValue->next = 0;
		
	      }
	      numParam++;
	    }
	    currentArg += 3;
	  } else if ((strcmp(argv[currentArg], "-info") == 0) || (strcmp(argv[currentArg], "-INFO") == 0)) {
	    if (argc > (currentArg+1)) {
	      simulationInfoOutputFilename = argv[currentArg+1];	    
	    }			   
	    currentArg+=2;
	  } else 
	    currentArg++;
	}
   }
   if (numParam != 0) {
     paramNames = new char *[numParam];
	 paramValues = new char *[numParam];
   }
	return numParam;
}


extern "C" int
EvalFileWithParameters(Tcl_Interp *interp, 
				char *tclStartupFileScript, 
				OpenSeesTcl_Parameter *theInputParameters,  
				int currentParam, 
				int rank, 
				int np)
{
  if (theInputParameters == 0)
	  theInputParameters = theParameters;

  if (currentParam < numParam) {
    OpenSeesTcl_Parameter *theCurrentParam = theInputParameters;
    OpenSeesTcl_Parameter *theNextParam = theParameters->next;
    char *paramName = theCurrentParam->name;
    paramNames[currentParam] = paramName;

    OpenSeesTcl_ParameterValues *theValue = theCurrentParam->values;
    int nextParam = currentParam+1;
    while (theValue != 0) {
      char *paramValue = theValue->value;
      paramValues[currentParam] = paramValue;
      EvalFileWithParameters(interp, 
			     tclStartupFileScript, 
			     theNextParam, 
			     nextParam, 
			     rank, 
			     np);

      theValue=theValue->next;
    } 
  } else {
    
    simulationInfo.start();
    static int count = 0;
    
    if ((count % np) == rank) {
      Tcl_Eval(interp, "wipe");
     
	  
      for (int i=0; i<numParam; i++) {
		  
	Tcl_SetVar(interp, paramNames[i], paramValues[i], TCL_GLOBAL_ONLY);	
    
	simulationInfo.addParameter(paramNames[i], paramValues[i]); 
     }

      count++;

      const char *pwd = getInterpPWD(interp);
      simulationInfo.addInputFile(tclStartupFileScript, pwd);

      int ok = Tcl_EvalFile(interp, tclStartupFileScript);

      simulationInfo.end();
      
      return ok;
    }
    else
      count++;
  }

  return 0;
}


int
setParameter(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  int argLoc = 1;
  double newValue = 0.0;
  ID eleIDs(0, 32);
  int numEle = 0;
  int flag = 0;

  if (strstr(argv[argLoc],"-val") != 0) {
    if (Tcl_GetDouble(interp, argv[argLoc+1], &newValue) != TCL_OK) {
      opserr << "WARNING setParameter: invalid parameter value\n";
      return TCL_ERROR;
    } 
  } else {
    opserr << "WARNING setParameter:  -val not found " << endln;
    return TCL_ERROR;
  } 

  argLoc += 2;

  bool eleSelector = false;   // Ladruno WP-274
  bool eleListGiven = false;  // Ladruno WP-274
  if (argLoc < argc && strstr(argv[argLoc],"-ele") != 0) {    // Ladruno WP-274: argc guard
    eleSelector = true;       // Ladruno WP-274

    if ((strcmp(argv[argLoc],"-ele") == 0) ||
	(strcmp(argv[argLoc],"-eles") == 0) ||
	(strcmp(argv[argLoc],"-element") == 0)) {
      eleListGiven = true;    // Ladruno WP-274
      
      //
      // read in a list of ele until end of command or other flag
      //
      
      argLoc++;
      int eleTag;
      
      while (argLoc < argc && Tcl_GetInt(interp, argv[argLoc], &eleTag) == TCL_OK) {
	eleIDs[numEle] = eleTag;
	numEle++;
	argLoc++;
      }

      if (numEle > 0)
	flag = 1;

    } else if (strcmp(argv[argLoc],"-eleRange") == 0) {
      
      flag = 2;

      // ensure no segmentation fault if user messes up
      if (argc < argLoc+3) {
	opserr << "WARNING recorder Element .. -eleRange start? end?  .. - no ele tags specified\n";
	return TCL_ERROR;
      }
      
      //
      // read in start and end tags of two elements & add set [start,end]
      //
      
      int start, end;
      if (Tcl_GetInt(interp, argv[argLoc+1], &start) != TCL_OK) {
	opserr << "WARNING recorder Element -eleRange start? end? - invalid start " << argv[argLoc+1] << endln;
	return TCL_ERROR;
      }      
      if (Tcl_GetInt(interp, argv[argLoc+2], &end) != TCL_OK) {
	opserr << "WARNING recorder Element -eleRange start? end? - invalid end " << argv[argLoc+2] << endln;
	return TCL_ERROR;
      }      
      if (start > end) {
	int swap = end;
	end = start;
	start = swap;
      }
      eleIDs[0] = start;
      eleIDs[1] = end;

      argLoc += 3;
    }

  }

  // Ladruno WP-274 (#1204 sibling, WP-274 scope ONLY): for a WP-274 switch token
  // the element loop runs with its counts kept (LadrunoTangentSwitch.h): a
  // refusal, or a token no element claims, fails the command, and with no
  // selector the token reaches every element (flag 0). Every other name keeps
  // the vanilla path below verbatim: nothing without -ele, refusals discarded
  // (owner, 2026-11-30: the general fix is #1204's follow-up).
  if (argLoc >= argc)
    return TCL_OK;
  if (const char *tok = ladruno_tangent_switch::switchTokenIn((const char **)&argv[argLoc], argc - argLoc)) {
    if (ladruno_tangent_switch::refuseRobustUnderDDM(tok, newValue))   // D-B: refused, untouched
      return TCL_ERROR;
#ifdef _PARALLEL_PROCESSING
    // Ladruno WP-274 (owner, 2026-11-30): OpenSeesSP is not a supported build (the fork
    // runs OpenSeesMP); its partitioned elements are out of this loop's reach. Refused.
    opserr << "WARNING setParameter " << tok << ": the WP-274 tangent switch is not supported "
              "under OpenSeesSP; use OpenSees or OpenSeesMP\n";
    return TCL_ERROR;
#endif
    if (ladruno_tangent_switch::refuseSelection(&theDomain, tok, eleListGiven, flag, eleIDs))
      return TCL_ERROR;                             // empty -ele / a missing tag: untouched
    ladruno_tangent_switch::ApplyResult res =
        ladruno_tangent_switch::applyElementState(&theDomain, newValue, (const char **)&argv[argLoc],
                                                  argc - argLoc, flag, eleIDs);
    if (ladruno_tangent_switch::verdict(res, newValue, (const char **)&argv[argLoc], argc - argLoc) < 0)
      return TCL_ERROR;
    return TCL_OK;
  }
  if (!eleSelector)
    return TCL_OK;

    int tempParamId = 0;
    Parameter* tempParam;
    ParameterIter& tempParamIter = theDomain.getParameters();
    while ((tempParam = tempParamIter()) != 0) {
        if (tempParam->getTag() > tempParamId)
            tempParamId = tempParam->getTag();
    }
    ++tempParamId;
    ElementStateParameter theParameter(tempParamId, newValue, &argv[argLoc], argc-argLoc, flag, &eleIDs);
    theDomain.addParameter(&theParameter);
    theDomain.removeParameter(tempParamId);

  return TCL_OK;
}

int
maxOpenFiles(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  int maxOpenFiles;

  if (Tcl_GetInt(interp, argv[1], &maxOpenFiles) != TCL_OK) {
      return TCL_ERROR;
  } 

  #ifdef _WIN32
  int newMax = _setmaxstdio(maxOpenFiles);
  if (maxOpenFiles > 2048) {
		opserr << "setMaxOpenFiles: too many files specified (2048 max)\n";
  } else {
	 if (newMax != maxOpenFiles) {
		opserr << "setMaxOpenFiles FAILED: max allowed files: " << newMax;
		return TCL_ERROR;
	}
  }
  return TCL_OK;
  #endif

  opserr << "setMaxOpenFiles FAILED: - command not available on this machine\n";
  return TCL_OK;
}

// Talledo Start
int 
printModelGID(ClientData clientData, Tcl_Interp *interp, int argc, TCL_Char **argv)
{
  // This function print's a file with node and elements in a format useful for GID
	int res = 0;
	bool hasLinear = 0;
	bool hasTri3  = 0;
	bool hasQuad4 = 0;
	bool hasQuad8 = 0;
	bool hasQuad9 = 0;
	bool hasBrick = 0;
	int startEle = 1;
	int endEle = 1;
	int eleRange = 0;
	int i = 2;

    FileStream outputFile;
    OPS_Stream *output = &opserr;

	if (argc < 2) {
		opserr << "WARNING printGID fileName? - no filename supplied\n";
		return TCL_ERROR;
	}
	openMode mode = OVERWRITE;
	if (argc >= 3)
	{
		if (strcmp(argv[i],"-append") == 0) 
		{
			mode = APPEND;
			i++;
		}
		if (strcmp(argv[i],"-eleRange") == 0) {
			//opserr<<"WARNING:commands: eleRange defined"<<endln;
			eleRange = 1;
			if (Tcl_GetInt(interp, argv[i+1], &startEle) != TCL_OK) {
				opserr << "WARNING print node failed to get integer: " << argv[i+1] << endln;
				return TCL_ERROR;
			}
			if (Tcl_GetInt(interp, argv[i+2], &endEle) != TCL_OK) {
				opserr << "WARNING print node failed to get integer: " << argv[i+2] << endln;
				return TCL_ERROR;
			}
			//opserr<<"startEle = "<<startEle<<" endEle = "<<endEle<<endln;
		}
	}
		
    if (outputFile.setFile(argv[1], mode) < 0) {
        opserr << "WARNING printGID " << argv[1] << " failed to set the file\n";
		return TCL_ERROR;
	}
    
	// Cycle over Elements to understand what type of elements are there
	ElementIter &theElements = theDomain.getElements();
	Element *theElement;
	while ((theElement = theElements()) != 0) {
		
		// Check type of Element with Number of Nodes
		// if 2 Nodes print the Element
		int nNode = theElement->getNumExternalNodes();
		if (nNode == 2) {
			hasLinear = 1;
		} else if (nNode == 4) {
			hasQuad4 = 1;
		} else if (nNode == 3) {
			hasTri3 = 1;
		} else if (nNode == 9) {
			hasQuad9 = 1;
		} else if (nNode == 8) {
			const char *name = theElement->getClassType();
			if (strcmp(name,"Brick") == 0) {
				hasBrick = 1;
			} else {
				hasQuad8 = 1;
			}
		}
	}
	// **** Linear Elements - 2 Nodes
	if (hasLinear == 1) {
		// Print HEADER
		outputFile << "MESH \"2NMESH\" dimension 3 ElemType Linear Nnode 2" << endln;
		outputFile << "#color 0 0 255" << endln << endln;
    
		// Print node coordinates
		outputFile << "Coordinates" << endln;
		NodeIter &theNodes = theDomain.getNodes();
		Node *theNode;
		while ((theNode = theNodes()) != 0) {
			int tag = theNode->getTag();
			const Vector &crds = theNode->getCrds();
			//outputFile << tag << "\t\t" << crds(0) << "\t" << crds(1) << "\t" << crds(2) << endln;
			int l_tmp = crds.Size();
			outputFile << tag << "\t\t";
			for (int ii = 0; ii<l_tmp; ii++) {
				outputFile << crds(ii) << "\t";
			};
			for (int ii = l_tmp; ii<3; ii++) {
				outputFile << 0.0 << "\t";
			};
			outputFile << endln;
		}
		outputFile << "End coordinates" << endln << endln;

		// Print elements connectivity
		outputFile << "Elements" << endln;
		ElementIter &theElements = theDomain.getElements();
		Element *theElement;
		while ((theElement = theElements()) != 0) {
			int tag = theElement->getTag();
			// Check if element tag is inside theRange
			if (((tag<=endEle) & (tag>=startEle)) || (eleRange == 0)) {
				// Check type of Element with Number of Nodes
				// if 2 Nodes print the Element
				int nNode = theElement->getNumExternalNodes();
				if (nNode == 2) {
					Node **NodePtrs;
					NodePtrs = theElement->getNodePtrs();		
					ID tagNodes(nNode);
					for (int i = 0; i < nNode; i++) {
						tagNodes(i)=NodePtrs[i]->getTag();
					}
					outputFile << tag << "\t\t";
					for (int i = 0; i < nNode; i++) {
						outputFile << tagNodes(i) << "\t";
					}
					outputFile << endln;
				}
			}
		}
		outputFile << "End elements" << endln;
	}
	// **** Quadrilateral Elements - 4 Nodes
	if (hasQuad4 == 1) {
		// Print HEADER
		outputFile << "MESH \"4NMESH\" dimension 3 ElemType Quadrilateral Nnode 4" << endln;
		outputFile << "#color 0 255 0" << endln << endln;
    
		// Print node coordinates
		outputFile << "Coordinates" << endln;
		NodeIter &theNodes = theDomain.getNodes();
		Node *theNode;
		while ((theNode = theNodes()) != 0) {
			int tag = theNode->getTag();
			const Vector &crds = theNode->getCrds();
			//outputFile << tag << "\t\t" << crds(0) << "\t" << crds(1) << "\t" << crds(2) << endln;
			int l_tmp = crds.Size();
			outputFile << tag << "\t\t";
			for (int ii = 0; ii<l_tmp; ii++) {
				outputFile << crds(ii) << "\t";
			};
			for (int ii = l_tmp; ii<3; ii++) {
				outputFile << 0.0 << "\t";
			};
			outputFile << endln;
		}
		outputFile << "End coordinates" << endln << endln;

		// Print elements connectivity
		outputFile << "Elements" << endln;
		ElementIter &theElements = theDomain.getElements();
		Element *theElement;
		while ((theElement = theElements()) != 0) {
			int tag = theElement->getTag();
			// Check if element tag is inside theRange
			if (((tag<=endEle) & (tag>=startEle)) || (eleRange == 0)) {
		
				// Check type of Element with Number of Nodes
				// if 2 Nodes print the Element
				int nNode = theElement->getNumExternalNodes();
				if (nNode == 4) {
					Node **NodePtrs;
					NodePtrs = theElement->getNodePtrs();		
					ID tagNodes(nNode);
					for (int i = 0; i < nNode; i++) {
						tagNodes(i)=NodePtrs[i]->getTag();
					}
					outputFile << tag << "\t\t";
					for (int i = 0; i < nNode; i++) {
						outputFile << tagNodes(i) << "\t";
					}
					outputFile << endln;
				}
			}
		}
		outputFile << "End elements" << endln;
	}
	// **** Triangular Elements - 3 Nodes
	if (hasTri3 == 1) {
		// Print HEADER
		outputFile << "MESH \"3NMESH\" dimension 3 ElemType Triangle Nnode 3" << endln;
		outputFile << "#color 0 255 0" << endln << endln;
    
		// Print node coordinates
		outputFile << "Coordinates" << endln;
		NodeIter &theNodes = theDomain.getNodes();
		Node *theNode;
		while ((theNode = theNodes()) != 0) {
			int tag = theNode->getTag();
			const Vector &crds = theNode->getCrds();
			//outputFile << tag << "\t\t" << crds(0) << "\t" << crds(1) << "\t" << crds(2) << endln;
			int l_tmp = crds.Size();
			outputFile << tag << "\t\t";
			for (int ii = 0; ii<l_tmp; ii++) {
				outputFile << crds(ii) << "\t";
			};
			for (int ii = l_tmp; ii<3; ii++) {
				outputFile << 0.0 << "\t";
			};
			outputFile << endln;
		}
		outputFile << "End coordinates" << endln << endln;

		// Print elements connectivity
		outputFile << "Elements" << endln;
		ElementIter &theElements = theDomain.getElements();
		Element *theElement;
		while ((theElement = theElements()) != 0) {
			int tag = theElement->getTag();
			// Check if element tag is inside theRange
			if (((tag<=endEle) & (tag>=startEle)) || (eleRange ==0)) {
		
				// Check type of Element with Number of Nodes
				// if 3 Nodes print the Element
				int nNode = theElement->getNumExternalNodes();
				if (nNode == 3) {
					Node **NodePtrs;
					NodePtrs = theElement->getNodePtrs();		
					ID tagNodes(nNode);
					for (int i = 0; i < nNode; i++) {
						tagNodes(i)=NodePtrs[i]->getTag();
					}
					outputFile << tag << "\t\t";
					for (int i = 0; i < nNode; i++) {
						outputFile << tagNodes(i) << "\t";
					}
					outputFile << endln;
				}
			}
		}
		outputFile << "End elements" << endln;
	}
	// **** Quadrilateral Elements - 9 Nodes
	if (hasQuad9 == 1) {
		// Print HEADER
		outputFile << "MESH \"9NMESH\" dimension 3 ElemType Linear Nnode 9" << endln;
		outputFile << "#color 0 255 0" << endln << endln;
    
		// Print node coordinates
		outputFile << "Coordinates" << endln;
		NodeIter &theNodes = theDomain.getNodes();
		Node *theNode;
		while ((theNode = theNodes()) != 0) {
			int tag = theNode->getTag();
			const Vector &crds = theNode->getCrds();
			//outputFile << tag << "\t\t" << crds(0) << "\t" << crds(1) << "\t" << crds(2) << endln;
			int l_tmp = crds.Size();
			outputFile << tag << "\t\t";
			for (int ii = 0; ii<l_tmp; ii++) {
				outputFile << crds(ii) << "\t";
			};
			for (int ii = l_tmp; ii<3; ii++) {
				outputFile << 0.0 << "\t";
			};
			outputFile << endln;
		}
		outputFile << "End coordinates" << endln << endln;

		// Print elements connectivity
		outputFile << "Elements" << endln;
		ElementIter &theElements = theDomain.getElements();
		Element *theElement;
		while ((theElement = theElements()) != 0) {
			int tag = theElement->getTag();
			// Check if element tag is inside theRange
			if (((tag<=endEle) & (tag>=startEle)) || (eleRange ==0)) {
		
				// Check type of Element with Number of Nodes
				// if 2 Nodes print the Element
				int nNode = theElement->getNumExternalNodes();
				if (nNode == 9) {
					Node **NodePtrs;
					NodePtrs = theElement->getNodePtrs();		
					ID tagNodes(nNode);
					for (int i = 0; i < nNode; i++) {
						tagNodes(i)=NodePtrs[i]->getTag();
					}
					outputFile << tag << "\t\t";
					for (int i = 0; i < nNode; i++) {
						outputFile << tagNodes(i) << "\t";
					}
					outputFile << endln;
				}
			}
		}
		outputFile << "End elements" << endln;
	}
	// **** Hexahedra Elements - 8 Nodes
	if (hasBrick == 1) {
		// Print HEADER
		outputFile << "MESH \"8NMESH\" dimension 3 ElemType Hexahedra Nnode 8" << endln;
		outputFile << "#color 255 0 0" << endln << endln;
    
		// Print node coordinates
		outputFile << "Coordinates" << endln;
		NodeIter &theNodes = theDomain.getNodes();
		MeshRegion *myRegion = theDomain.getRegion(0);
		Node *theNode;
		while ((theNode = theNodes()) != 0) {
			int tag = theNode->getTag();
			const Vector &crds = theNode->getCrds();
			//outputFile << tag << "\t\t" << crds(0) << "\t" << crds(1) << "\t" << crds(2) << endln;
			int l_tmp = crds.Size();
			outputFile << tag << "\t\t";
			for (int ii = 0; ii<l_tmp; ii++) {
				outputFile << crds(ii) << "\t";
			};
			for (int ii = l_tmp; ii<3; ii++) {
				outputFile << 0.0 << "\t";
			};
			outputFile << endln;
		}
		outputFile << "End coordinates" << endln << endln;

		// Print elements connectivity
		outputFile << "Elements" << endln;
		ElementIter &theElements = theDomain.getElements();
		Element *theElement;
		while ((theElement = theElements()) != 0) {
			int tag = theElement->getTag();
			// Check if element tag is inside theRange
			if (((tag<=endEle) & (tag>=startEle)) || (eleRange == 0)) {
		
				// Check type of Element with Number of Nodes
				// if 2 Nodes print the Element
				int nNode = theElement->getNumExternalNodes();
				if (nNode == 8) {
					Node **NodePtrs;
					NodePtrs = theElement->getNodePtrs();		
					ID tagNodes(nNode);
					for (int i = 0; i < nNode; i++) {
						tagNodes(i)=NodePtrs[i]->getTag();
					}
					outputFile << tag << "\t\t";
					for (int i = 0; i < nNode; i++) {
						outputFile << tagNodes(i) << "\t";
					}
					outputFile << endln;
				}
			}
		}
		outputFile << "End elements" << endln;
	}

	outputFile.close();
	return res;
}
// Talledo End
